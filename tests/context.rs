//! Network context columns on links (task 8.3), on the INVENTED fake library, sites, sequences and networks
//! (`tests/fixtures/networks/context/`). No Kinase Library value, no real network, no network access.
//!
//! The expected values come from an independent dense computation in this file (a linear solve of
//! `(I - (1 - r) M') p = r e_k`, with the edges written out here by hand), not from the code under test.

use arrow_array::{Array, Float64Array, RecordBatch, StringArray, UInt32Array};
use assert_cmd::Command;
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::context::{ContextOptions, RwrParams};
use ptmlink::io::check_bundle;
use ptmlink::pipeline::{ContextRequest, ErrorKind, ScoreRequest, run_context, run_score};
use ptmlink::progress::NoProgress;
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};

const R: f64 = 0.3;
const TOL: f64 = 1e-13;
const MAX_ITER: usize = 100_000;
const THRESHOLD: u32 = 500;
const COLUMNS: [&str; 4] = [
    "context_omnipath",
    "context_omnipath_dc",
    "context_string",
    "context_string_dc",
];

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(rel)
}

fn omnipath() -> PathBuf {
    fixture("networks/context/omnipath")
}
fn string_links() -> PathBuf {
    fixture("networks/context/string/9606.protein.links.v12.0.txt")
}
fn string_aliases() -> PathBuf {
    fixture("networks/context/string/9606.protein.aliases.v12.0.txt")
}

fn params() -> RwrParams {
    RwrParams::new(R, TOL, MAX_ITER).unwrap()
}

fn options(omni: bool, string: bool) -> ContextOptions {
    ContextOptions {
        omnipath: omni.then(omnipath),
        string_links: string.then(string_links),
        string_aliases: string.then(string_aliases),
        string_threshold: string.then_some(THRESHOLD),
        string_known: None,
        rwr: Some(params()),
    }
}

fn request(cache: &Path, out: &Path, context: ContextOptions) -> ScoreRequest {
    ScoreRequest {
        sites: fixture("sites/shape1.csv"),
        sites_label: None,
        sequences: Some(fixture("seq/invented.fasta")),
        sequences_label: None,
        library: Some(fixture("fake_kl")),
        library_version: "1.8.0".into(),
        cache: Some(cache.to_path_buf()),
        out: out.to_path_buf(),
        options: Default::default(),
        csv: true,
        overwrite: false,
        verify: false,
        context,
        expressed: None,
        expressed_label: None,
        calibration: None,
    }
}

/// A link row: the enzyme, the input row, the four context values.
struct Row {
    enzyme: Option<String>,
    input_row: u32,
    ctx: [Option<f64>; 4],
}

fn read_links(dir: &Path) -> Vec<Row> {
    let f = File::open(dir.join("links.parquet")).unwrap();
    let reader = ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap();
    let mut out = Vec::new();
    for b in reader {
        let b = b.unwrap();
        let enzyme = b.column(1).as_any().downcast_ref::<StringArray>().unwrap();
        let input = b.column(9).as_any().downcast_ref::<UInt32Array>().unwrap();
        let ctx: Vec<&Float64Array> = if b.num_columns() == 14 {
            (10..14)
                .map(|c| b.column(c).as_any().downcast_ref::<Float64Array>().unwrap())
                .collect()
        } else {
            Vec::new()
        };
        for i in 0..b.num_rows() {
            let mut v = [None; 4];
            for (c, col) in ctx.iter().enumerate() {
                v[c] = (!col.is_null(i)).then(|| col.value(i));
            }
            out.push(Row {
                enzyme: (!enzyme.is_null(i)).then(|| enzyme.value(i).to_string()),
                input_row: input.value(i),
                ctx: v,
            });
        }
    }
    out
}

/// The UniProt accession of each input row (1-based), from sites.csv.
fn site_accessions(dir: &Path) -> BTreeMap<u32, String> {
    let text = std::fs::read_to_string(dir.join("sites.csv")).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let u = header.iter().position(|h| *h == "uniprot").unwrap();
    lines
        .filter_map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            let acc = c[u];
            (!acc.is_empty()).then(|| (c[0].parse().unwrap(), acc.to_string()))
        })
        .collect()
}

fn manifest(dir: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("manifest.json")).unwrap()).unwrap()
}

// ---- an independent dense computation ---------------------------------------------------------------------------

/// A network as nodes (sorted) and undirected weighted edges.
struct Net {
    nodes: Vec<&'static str>,
    edges: Vec<(&'static str, &'static str, f64)>,
}

impl Net {
    fn index(&self, a: &str) -> Option<usize> {
        self.nodes.iter().position(|n| *n == a)
    }

    fn weight_matrix(&self) -> Vec<Vec<f64>> {
        let n = self.nodes.len();
        let mut w = vec![vec![0.0; n]; n];
        for (a, b, x) in &self.edges {
            let (i, j) = (self.index(a).unwrap(), self.index(b).unwrap());
            w[i][j] = *x;
            w[j][i] = *x;
        }
        w
    }

    /// `p = r (I - (1 - r) M)^-1 e_k` by Gaussian elimination (no dangling source is used here).
    fn rwr(&self, k: usize) -> Vec<f64> {
        let n = self.nodes.len();
        let w = self.weight_matrix();
        let d: Vec<f64> = (0..n).map(|j| (0..n).map(|i| w[i][j]).sum()).collect();
        let mut a = vec![vec![0.0; n + 1]; n];
        for i in 0..n {
            for j in 0..n {
                let m = if d[j] > 0.0 { w[i][j] / d[j] } else { 0.0 };
                a[i][j] = f64::from(u8::from(i == j)) - (1.0 - R) * m;
            }
            a[i][n] = if i == k { R } else { 0.0 };
        }
        for c in 0..n {
            let p = (c..n)
                .max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs()))
                .unwrap();
            a.swap(c, p);
            for r in 0..n {
                if r != c {
                    let f = a[r][c] / a[c][c];
                    for j in c..=n {
                        let t = a[c][j];
                        a[r][j] -= f * t;
                    }
                }
            }
        }
        (0..n).map(|i| a[i][n] / a[i][i]).collect()
    }

    /// Stationary distribution without restart, normalised within each connected component; 0 when isolated.
    fn pi(&self) -> Vec<f64> {
        let n = self.nodes.len();
        let w = self.weight_matrix();
        let d: Vec<f64> = (0..n).map(|j| w[j].iter().sum()).collect();
        let mut comp: Vec<usize> = (0..n).collect();
        loop {
            let mut changed = false;
            for i in 0..n {
                for j in 0..n {
                    if w[i][j] > 0.0 && comp[j] < comp[i] {
                        comp[i] = comp[j];
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        (0..n)
            .map(|i| {
                let vol: f64 = (0..n).filter(|&j| comp[j] == comp[i]).map(|j| d[j]).sum();
                if d[i] > 0.0 { d[i] / vol } else { 0.0 }
            })
            .collect()
    }

    /// Expected `(raw, dc)` of a link, `None` where the context is null.
    fn expect(&self, kinase: Option<&str>, substrate: Option<&str>) -> (Option<f64>, Option<f64>) {
        let (Some(k), Some(s)) = (
            kinase.and_then(|k| self.index(k)),
            substrate.and_then(|s| self.index(s)),
        ) else {
            return (None, None);
        };
        let raw = self.rwr(k)[s];
        let pi = self.pi()[s];
        (Some(raw), (pi > 0.0).then_some(raw / pi))
    }
}

fn omnipath_net() -> Net {
    Net {
        nodes: vec![
            "Q0FAK1", "Q0FAK2", "Q0FAK3", "Q0ISO1", "Q0NETA", "Q0SEQ1", "Q0SEQ2",
        ],
        edges: vec![
            ("Q0FAK1", "Q0FAK2", 0.9),
            ("Q0FAK2", "Q0SEQ1", 0.8),
            ("Q0FAK1", "Q0SEQ1", 0.5),
            ("Q0SEQ1", "Q0SEQ2", 0.4),
            ("Q0FAK2", "Q0SEQ2", 0.6),
            ("Q0FAK3", "Q0NETA", 1.0),
        ],
    }
}

/// STRING at threshold 500 with the known set: the 2-4 link (450) is below it; Q0SEQ1's id maps through the known set.
fn string_net() -> Net {
    Net {
        nodes: vec!["Q0FAK1", "Q0FAK2", "Q0FAK3", "Q0FAK4", "Q0SEQ1"],
        edges: vec![
            ("Q0FAK1", "Q0FAK2", 0.9),
            ("Q0FAK1", "Q0SEQ1", 0.7),
            ("Q0SEQ1", "Q0FAK3", 0.999),
            ("Q0FAK4", "Q0SEQ1", 0.8),
        ],
    }
}

fn close(a: Option<f64>, b: Option<f64>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(x), Some(y)) => (x - y).abs() <= 1e-9 * (1.0 + y.abs()),
        _ => false,
    }
}

fn run(out: &Path, context: ContextOptions) -> ptmlink::pipeline::ScoreOutcome {
    let cache = out.parent().unwrap().join("cache");
    run_score(&request(&cache, out, context), &NoProgress).unwrap()
}

// ---- tests ------------------------------------------------------------------------------------------------------

#[test]
fn context_columns_equal_an_independent_dense_computation() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    let report = check_bundle(&out);
    assert!(report.ok, "{:?}", report.findings);
    let rows = read_links(&out);
    let sites = site_accessions(&out);
    assert!(rows.len() > 5);
    let (omni, string) = (omnipath_net(), string_net());
    let (mut with_value, mut with_null) = (0, 0);
    for r in &rows {
        let sub = sites.get(&r.input_row).map(String::as_str);
        let (o_raw, o_dc) = omni.expect(r.enzyme.as_deref(), sub);
        let (s_raw, s_dc) = string.expect(r.enzyme.as_deref(), sub);
        for (got, want, name) in [
            (r.ctx[0], o_raw, COLUMNS[0]),
            (r.ctx[1], o_dc, COLUMNS[1]),
            (r.ctx[2], s_raw, COLUMNS[2]),
            (r.ctx[3], s_dc, COLUMNS[3]),
        ] {
            assert!(
                close(got, want),
                "{name}: enzyme {:?} site {sub:?}: got {got:?}, want {want:?}",
                r.enzyme
            );
        }
        if o_raw.is_some() {
            with_value += 1;
        } else {
            with_null += 1;
        }
    }
    assert!(with_value > 0 && with_null > 0, "the fixture covers both");
}

#[test]
fn null_is_not_zero_and_a_real_zero_is_kept() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    let rows = read_links(&out);
    // Q0FAK3 is in the OmniPath network but cannot reach the substrates: a real 0, not null.
    let fak3: Vec<&Row> = rows
        .iter()
        .filter(|r| r.enzyme.as_deref() == Some("Q0FAK3"))
        .collect();
    assert!(!fak3.is_empty());
    for r in &fak3 {
        assert_eq!(r.ctx[0], Some(0.0), "unreachable is a real zero");
        assert_eq!(r.ctx[1], Some(0.0));
    }
    // Q0FAK4 and Q0FAK5 are not nodes of OmniPath: null, not zero.
    for r in rows
        .iter()
        .filter(|r| matches!(r.enzyme.as_deref(), Some("Q0FAK4" | "Q0FAK5")))
    {
        assert_eq!((r.ctx[0], r.ctx[1]), (None, None));
    }
    // Q0FAK5 is not a node of STRING either; Q0SEQ2 sites are not in STRING.
    let sites = site_accessions(&out);
    for r in &rows {
        if r.enzyme.as_deref() == Some("Q0FAK5")
            || sites.get(&r.input_row).map(String::as_str) == Some("Q0SEQ2")
        {
            assert_eq!((r.ctx[2], r.ctx[3]), (None, None));
        }
    }
    // The raw values are probabilities.
    for r in &rows {
        for v in [r.ctx[0], r.ctx[2]].into_iter().flatten() {
            assert!((0.0..=1.0).contains(&v));
        }
    }
}

#[test]
fn the_manifest_counts_each_network_with_its_reasons() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let done = run(&out, options(true, true));
    let rows = read_links(&out);
    let m = manifest(&out);
    let ctx = &m["context"];
    assert_eq!(ctx["rwr"]["restart"], R);
    assert_eq!(ctx["rwr"]["max_iter"], MAX_ITER);
    assert!(ctx["parent"].is_null());
    for (name, col) in [("omnipath", 0), ("string", 2)] {
        let n = &ctx["networks"][name];
        let c = &n["counts"];
        let nulls = rows.iter().filter(|r| r.ctx[col].is_none()).count() as u64;
        assert_eq!(c["links"], rows.len() as u64, "{name}");
        assert_eq!(c["links_null_context"], nulls, "{name}");
        let by_reason: u64 = c["null_by_reason"]
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum();
        assert_eq!(by_reason, nulls, "{name}: the reasons add up");
        let k = &c["kinases"];
        assert_eq!(
            k["distinct"].as_u64().unwrap(),
            k["present"].as_u64().unwrap()
                + k["missing"].as_u64().unwrap()
                + k["invalid_accession"].as_u64().unwrap()
        );
    }
    // Kinases of the fake library: Q0FAK1..Q0FAK5. OmniPath has 1..3, STRING 1..4.
    let o = &ctx["networks"]["omnipath"]["counts"]["kinases"];
    assert_eq!(
        (o["present"].as_u64(), o["missing"].as_u64()),
        (Some(3), Some(2))
    );
    let s = &ctx["networks"]["string"]["counts"]["kinases"];
    assert_eq!(
        (s["present"].as_u64(), s["missing"].as_u64()),
        (Some(4), Some(1))
    );
    // The substrates seen: Q0SEQ1 and Q0SEQ2 in OmniPath; only Q0SEQ1 in STRING.
    let os = &ctx["networks"]["omnipath"]["counts"]["substrates"];
    assert_eq!(
        (os["present"].as_u64(), os["missing"].as_u64()),
        (Some(2), Some(0))
    );
    let ss = &ctx["networks"]["string"]["counts"]["substrates"];
    assert_eq!(
        (ss["present"].as_u64(), ss["missing"].as_u64()),
        (Some(1), Some(1))
    );
    // STRING: threshold, mapping, credit and the changes are stated; the licence of STRING is in the licence block.
    let st = &ctx["networks"]["string"];
    assert_eq!(st["threshold"], THRESHOLD);
    assert_eq!(st["licence"], "CC BY 4.0");
    let credit = st["credit"].as_str().unwrap();
    assert!(
        credit.contains("STRING")
            && credit.contains("CC BY 4.0")
            && credit.contains("Changes made by ptmlink")
    );
    let changes = st["changes"].to_string();
    for needle in ["thresholded", "mapped to UniProt", "random-walk"] {
        assert!(changes.contains(needle), "{needle} in {changes}");
    }
    assert!(st["mapping"]["ids_mapped"].as_u64().unwrap() >= 4);
    // Q0SEQ1's STRING id has two accessions and maps only through the known set (kinome + sequences).
    assert_eq!(st["mapping"]["ids_ambiguous"], 0);
    assert!(m["licences"]["licences"].to_string().contains("CC BY 4.0"));
    assert_eq!(
        done.summary.context.as_ref().unwrap().links(),
        rows.len() as u64
    );
}

#[test]
fn one_network_only_leaves_the_other_columns_null_and_the_manifest_says_so() {
    for (omni, string) in [(true, false), (false, true)] {
        let d = tempfile::tempdir().unwrap();
        let out = d.path().join("out");
        run(&out, options(omni, string));
        let report = check_bundle(&out);
        assert!(report.ok, "{:?}", report.findings);
        let rows = read_links(&out);
        let omitted = if omni { [2, 3] } else { [0, 1] };
        assert!(
            rows.iter()
                .all(|r| omitted.iter().all(|&c| r.ctx[c].is_none()))
        );
        assert!(
            rows.iter()
                .any(|r| r.ctx[if omni { 0 } else { 2 }].is_some())
        );
        let m = manifest(&out);
        let name = if omni { "string" } else { "omnipath" };
        assert!(m["context"]["networks"][name].is_null());
    }
}

#[test]
fn a_network_without_parameters_is_refused_before_any_work() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let mut o = options(true, false);
    o.rwr = None;
    let e = run_score(&request(&d.path().join("cache"), &out, o), &NoProgress).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Input);
    assert!(e.message.contains("no default"), "{}", e.message);
    assert!(!out.exists(), "nothing was written");
    // STRING without a threshold, STRING with one file, parameters without a network.
    let mut o = options(false, true);
    o.string_threshold = None;
    let e = run_score(&request(&d.path().join("cache"), &out, o), &NoProgress).unwrap_err();
    assert!(e.message.contains("threshold"), "{}", e.message);
    let mut o = options(false, true);
    o.string_aliases = None;
    assert!(run_score(&request(&d.path().join("cache"), &out, o), &NoProgress).is_err());
    let o = ContextOptions {
        rwr: Some(params()),
        ..Default::default()
    };
    assert!(run_score(&request(&d.path().join("cache"), &out, o), &NoProgress).is_err());
}

#[test]
fn the_links_are_identical_for_any_thread_count() {
    let mut bytes = Vec::new();
    for threads in [1usize, 4] {
        let d = tempfile::tempdir().unwrap();
        let out = d.path().join("out");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| run(&out, options(true, true)));
        bytes.push((
            std::fs::read(out.join("links.parquet")).unwrap(),
            std::fs::read(out.join("links.csv")).unwrap(),
        ));
    }
    assert_eq!(bytes[0].1, bytes[1].1, "links.csv");
    // The parquet footer carries no timestamps, so even the bytes agree.
    assert_eq!(bytes[0].0, bytes[1].0, "links.parquet");
}

fn sha(path: &Path) -> String {
    let mut h = Sha256::new();
    h.update(std::fs::read(path).unwrap());
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// Rewrite links.parquet with `edit` applied to the batch, and fix the manifest's size and sha256 (a re-hashed bundle).
fn tamper_links(dir: &Path, edit: impl Fn(&RecordBatch) -> RecordBatch) {
    let path = dir.join("links.parquet");
    let reader = ParquetRecordBatchReaderBuilder::try_new(File::open(&path).unwrap())
        .unwrap()
        .build()
        .unwrap();
    let batches: Vec<RecordBatch> = reader.map(|b| edit(&b.unwrap())).collect();
    let mut w =
        ArrowWriter::try_new(File::create(&path).unwrap(), batches[0].schema(), None).unwrap();
    for b in &batches {
        w.write(b).unwrap();
    }
    w.close().unwrap();
    let mut m = manifest(dir);
    for o in m["outputs"].as_array_mut().unwrap() {
        if o["file"] == "links.parquet" {
            o["sha256"] = Value::String(sha(&path));
            o["bytes"] = Value::from(std::fs::metadata(&path).unwrap().len());
        }
    }
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_string_pretty(&m).unwrap(),
    )
    .unwrap();
}

fn codes(dir: &Path) -> Vec<&'static str> {
    check_bundle(dir).findings.iter().map(|f| f.code).collect()
}

#[test]
fn check_detects_tampered_context_columns_and_manifest_counts() {
    // A raw context above 1, written and re-hashed.
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    assert!(check_bundle(&out).ok);
    tamper_links(&out, |b| {
        let mut cols = b.columns().to_vec();
        let old = cols[10].as_any().downcast_ref::<Float64Array>().unwrap();
        let new: Float64Array = (0..old.len())
            .map(|i| {
                if i == 0 {
                    Some(7.5)
                } else {
                    (!old.is_null(i)).then(|| old.value(i))
                }
            })
            .collect();
        cols[10] = std::sync::Arc::new(new);
        RecordBatch::try_new(b.schema(), cols).unwrap()
    });
    let c = codes(&out);
    assert!(c.contains(&"links.values"), "{c:?}");

    // A null made into a value changes the null count: the manifest disagrees.
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    tamper_links(&out, |b| {
        let mut cols = b.columns().to_vec();
        let old = cols[12].as_any().downcast_ref::<Float64Array>().unwrap();
        let new: Float64Array = (0..old.len())
            .map(|i| Some(if old.is_null(i) { 0.25 } else { old.value(i) }))
            .collect();
        cols[12] = std::sync::Arc::new(new);
        RecordBatch::try_new(b.schema(), cols).unwrap()
    });
    assert!(codes(&out).contains(&"counts.rows"));

    // A manifest count edited.
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    let mut m = manifest(&out);
    m["context"]["networks"]["omnipath"]["counts"]["links_null_context"] = Value::from(0);
    std::fs::write(
        out.join("manifest.json"),
        serde_json::to_string_pretty(&m).unwrap(),
    )
    .unwrap();
    let c = codes(&out);
    assert!(
        c.contains(&"counts.identity") || c.contains(&"counts.rows"),
        "{c:?}"
    );

    // The context block removed while the columns stay: the tables no longer match the manifest.
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    let mut m = manifest(&out);
    m.as_object_mut().unwrap().remove("context");
    std::fs::write(
        out.join("manifest.json"),
        serde_json::to_string_pretty(&m).unwrap(),
    )
    .unwrap();
    assert!(codes(&out).contains(&"parquet.columns"));

    // And a context block with no columns.
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("scored");
    run(&out, ContextOptions::default());
    let with = d.path().join("with");
    run(&with, options(true, false));
    let mut m = manifest(&out);
    m["context"] = manifest(&with)["context"].clone();
    std::fs::write(
        out.join("manifest.json"),
        serde_json::to_string_pretty(&m).unwrap(),
    )
    .unwrap();
    assert!(codes(&out).contains(&"parquet.columns"));
}

#[test]
fn a_run_without_a_network_has_no_context_columns_and_no_context_block() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let done = run(&out, ContextOptions::default());
    assert!(done.summary.context.is_none());
    assert!(manifest(&out).get("context").is_none());
    assert!(read_links(&out).iter().all(|r| r.ctx == [None; 4]));
    assert!(check_bundle(&out).ok);
}

#[test]
fn the_context_function_gives_the_same_values_as_score_with_context() {
    let d = tempfile::tempdir().unwrap();
    let scored = d.path().join("scored");
    run(&scored, ContextOptions::default());
    let direct = d.path().join("direct");
    run(&direct, options(true, true));
    let derived = d.path().join("derived");
    let done = run_context(
        &ContextRequest {
            bundle: scored.clone(),
            out: derived.clone(),
            overwrite: false,
            context: options(true, true),
        },
        &NoProgress,
    )
    .unwrap();
    let report = check_bundle(&derived);
    assert!(report.ok, "{:?}", report.findings);
    assert_eq!(done.links, read_links(&scored).len() as u64);
    let (a, b) = (read_links(&direct), read_links(&derived));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!((x.input_row, &x.enzyme), (y.input_row, &y.enzyme));
        assert_eq!(x.ctx, y.ctx, "the same walks, the same numbers");
    }
    // The parent is untouched and its hashes are recorded.
    assert!(check_bundle(&scored).ok);
    assert!(read_links(&scored).iter().all(|r| r.ctx == [None; 4]));
    let m = manifest(&derived);
    let parent = &m["context"]["parent"];
    assert_eq!(
        parent["manifest_sha256"],
        sha(&scored.join("manifest.json"))
    );
    let outs = parent["outputs"].as_array().unwrap();
    assert!(
        outs.iter()
            .any(|o| o["file"] == "links.parquet"
                && o["sha256"] == sha(&scored.join("links.parquet")))
    );
    // The links.csv, edges and sites follow.
    assert!(derived.join("links.csv").is_file());
    assert_eq!(
        sha(&derived.join("sites.csv")),
        sha(&scored.join("sites.csv"))
    );
    assert_eq!(
        sha(&derived.join("edges.parquet")),
        sha(&scored.join("edges.parquet"))
    );
}

#[test]
fn the_context_function_refuses_what_it_should() {
    let d = tempfile::tempdir().unwrap();
    let scored = d.path().join("scored");
    run(&scored, ContextOptions::default());
    let ctx = d.path().join("ctx");
    run(&ctx, options(true, false));
    let go = |bundle: &Path, out: &Path, c: ContextOptions| {
        run_context(
            &ContextRequest {
                bundle: bundle.to_path_buf(),
                out: out.to_path_buf(),
                overwrite: false,
                context: c,
            },
            &NoProgress,
        )
    };
    // A parent that already has context.
    let e = go(&ctx, &d.path().join("o1"), options(true, false)).unwrap_err();
    assert!(e.message.contains("already has context"), "{}", e.message);
    // No network.
    let e = go(&scored, &d.path().join("o2"), ContextOptions::default()).unwrap_err();
    assert!(e.message.contains("no network"), "{}", e.message);
    // A damaged parent.
    let bad = d.path().join("bad");
    run(&bad, ContextOptions::default());
    std::fs::write(bad.join("sites.csv"), "x").unwrap();
    let e = go(&bad, &d.path().join("o3"), options(true, false)).unwrap_err();
    assert!(e.message.contains("does not pass"), "{}", e.message);
    // The output inside the parent.
    let e = go(&scored, &scored.join("sub"), options(true, false)).unwrap_err();
    assert!(e.message.contains("inside it"), "{}", e.message);
    assert!(
        !scored.join("sub").exists(),
        "nothing was written into the parent"
    );
    let e = go(&scored, &scored, options(true, false)).unwrap_err();
    assert!(e.message.contains("inside it"), "{}", e.message);
    // Missing parameters.
    let mut o = options(true, false);
    o.rwr = None;
    let e = go(&scored, &d.path().join("o4"), o).unwrap_err();
    assert!(e.message.contains("no default"));
}

// ---- the command line -----------------------------------------------------------------------------------------

fn ptmlink() -> Command {
    let mut c = Command::cargo_bin("ptmlink").unwrap();
    c.env("COLUMNS", "100")
        .env("NO_COLOR", "1")
        .env_remove("RUST_LOG");
    c
}

fn network_flags(c: &mut Command) {
    c.arg("--omnipath")
        .arg(omnipath())
        .arg("--string-links")
        .arg(string_links())
        .arg("--string-aliases")
        .arg(string_aliases())
        .args(["--string-threshold", &THRESHOLD.to_string()])
        .args(["--rwr-restart", &R.to_string()])
        .args(["--rwr-tol", &TOL.to_string()])
        .args(["--rwr-max-iter", &MAX_ITER.to_string()]);
}

fn cli_score(cache: &Path, out: &Path, with_network: bool) -> Command {
    let mut c = ptmlink();
    c.args(["score", "--csv", "--sites"])
        .arg(fixture("sites/shape1.csv"))
        .arg("--sequences")
        .arg(fixture("seq/invented.fasta"))
        .arg("--library")
        .arg(fixture("fake_kl"))
        .arg("--cache")
        .arg(cache)
        .arg("--out")
        .arg(out);
    if with_network {
        network_flags(&mut c);
    }
    c
}

#[test]
fn cli_score_with_context_then_check_and_context_subcommand() {
    let d = tempfile::tempdir().unwrap();
    let cache = d.path().join("cache");
    let out = d.path().join("out");
    let assert = cli_score(&cache, &out, true).assert().success();
    let stdout = String::from_utf8(assert.get_output().stdout.clone()).unwrap();
    assert!(
        stdout.contains("context omnipath:") && stdout.contains("context string:"),
        "{stdout}"
    );
    assert!(
        stdout.contains("kinases in the network 3, not 2"),
        "{stdout}"
    );
    assert!(stdout.contains("kinase_not_in_network"), "{stdout}");
    ptmlink().arg("check").arg(&out).assert().success();
    // The subcommand: score without context, then add it.
    let plain = d.path().join("plain");
    cli_score(&cache, &plain, false).assert().success();
    let ctx = d.path().join("ctx");
    let mut c = ptmlink();
    c.arg("context")
        .arg("--links")
        .arg(&plain)
        .arg("--out")
        .arg(&ctx);
    network_flags(&mut c);
    let assert = c.assert().success();
    let stdout = String::from_utf8(assert.get_output().stdout.clone()).unwrap();
    assert!(
        stdout.contains("context omnipath:") && stdout.contains("bundle:"),
        "{stdout}"
    );
    ptmlink().arg("check").arg(&ctx).assert().success();
    let (a, b) = (read_links(&out), read_links(&ctx));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.ctx, y.ctx);
    }
    assert_eq!(
        std::fs::read(out.join("links.csv")).unwrap(),
        std::fs::read(ctx.join("links.csv")).unwrap(),
        "links.csv: score with context and context after score agree"
    );
}

#[test]
fn cli_refuses_a_network_without_parameters_and_says_why() {
    let d = tempfile::tempdir().unwrap();
    let mut c = cli_score(&d.path().join("cache"), &d.path().join("out"), false);
    c.arg("--omnipath").arg(omnipath());
    c.assert()
        .failure()
        .code(1)
        .stderr(predicates::str::contains("no default"));
    // The three parameters go together.
    let mut c = cli_score(&d.path().join("cache"), &d.path().join("out2"), false);
    c.arg("--omnipath")
        .arg(omnipath())
        .args(["--rwr-restart", "0.3"]);
    c.assert()
        .failure()
        .stderr(predicates::str::contains("go together"));
    // STRING needs its threshold.
    let mut c = cli_score(&d.path().join("cache"), &d.path().join("out3"), false);
    c.arg("--string-links")
        .arg(string_links())
        .arg("--string-aliases")
        .arg(string_aliases())
        .args([
            "--rwr-restart",
            "0.3",
            "--rwr-tol",
            "1e-9",
            "--rwr-max-iter",
            "1000",
        ]);
    c.assert()
        .failure()
        .stderr(predicates::str::contains("threshold"));
}

#[test]
fn the_context_block_shape_agrees_with_the_json_schema() {
    // `check_bundle` validates the manifest with an in-crate shape; on every change the JSON Schema must agree.
    let schema: Value = serde_json::from_str(
        &std::fs::read_to_string(
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("schema/manifest.schema.json"),
        )
        .unwrap(),
    )
    .unwrap();
    let v = jsonschema::validator_for(&schema).unwrap();
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run(&out, options(true, true));
    let plain = d.path().join("plain");
    run(&plain, ContextOptions::default());
    let derived = d.path().join("derived");
    run_context(
        &ContextRequest {
            bundle: plain,
            out: derived.clone(),
            overwrite: false,
            context: options(true, true),
        },
        &NoProgress,
    )
    .unwrap();
    type Change = (&'static str, fn(&mut Value));
    let changes: Vec<Change> = vec![
        ("unchanged", |_| {}),
        ("context as text", |m| m["context"] = Value::from("yes")),
        ("context null", |m| m["context"] = Value::Null),
        ("no rwr", |m| {
            m["context"].as_object_mut().unwrap().remove("rwr");
        }),
        ("extra key", |m| m["context"]["surprise"] = Value::from(1)),
        ("network kind", |m| {
            m["context"]["networks"]["omnipath"]["kind"] = Value::from("other");
        }),
        ("network as number", |m| {
            m["context"]["networks"]["string"] = Value::from(5);
        }),
        ("omitted network", |m| {
            m["context"]["networks"]["string"] = Value::Null;
        }),
        ("count as text", |m| {
            m["context"]["networks"]["omnipath"]["counts"]["links"] = Value::from("many");
        }),
        ("negative count", |m| {
            m["context"]["networks"]["omnipath"]["counts"]["kinases"]["present"] = Value::from(-1);
        }),
        ("threshold as text", |m| {
            m["context"]["networks"]["string"]["threshold"] = Value::from("500");
        }),
        ("no mapping key", |m| {
            m["context"]["networks"]["string"]
                .as_object_mut()
                .unwrap()
                .remove("mapping");
        }),
        ("file hash", |m| {
            m["context"]["networks"]["omnipath"]["files"][0]["sha256"] = Value::from("abc");
        }),
        ("parent hash", |m| {
            m["context"]["parent"]["manifest_sha256"] = Value::from("abc");
        }),
    ];
    for (name, change) in changes {
        for base in [&out, &derived] {
            let mut m = manifest(base);
            change(&mut m);
            if name.starts_with("parent") && m["context"]["parent"].is_null() {
                continue;
            }
            let by_schema = v.is_valid(&m);
            let by_check = ptmlink::io::check::manifest_errors(&m).is_empty();
            assert_eq!(
                by_schema, by_check,
                "{name}: schema {by_schema}, check {by_check}"
            );
            if name == "unchanged" {
                assert!(by_schema, "the written manifest is valid");
            }
        }
    }
}

// ---- STRING known set (review F89 I1) ---------------------------------------------------------------------------

/// INVENTED STRING files in which most ids have two accessions: the first two ids and the third one are ambiguous
/// until a known set chooses.
fn ambiguous_string(dir: &Path) -> (PathBuf, PathBuf) {
    let aliases = dir.join("9606.protein.aliases.v12.0.txt");
    let mut a = String::from("#string_protein_id\talias\tsource\n");
    for (id, acc) in [
        (1, "Q0FAK1"),
        (2, "Q0FAK2"),
        (2, "Q0AMB2"),
        (3, "Q0SEQ1"),
        (3, "Q0AMB3"),
        (4, "Q0FAK3"),
        (4, "Q0AMB4"),
    ] {
        a.push_str(&format!("9606.ENSP9990002{id:04}\t{acc}\tUniProt_AC\n"));
    }
    std::fs::write(&aliases, a).unwrap();
    let links = dir.join("9606.protein.links.v12.0.txt");
    let mut l = String::from("protein1 protein2 combined_score\n");
    for (x, y) in [(1, 2), (2, 3), (1, 3), (3, 4)] {
        l.push_str(&format!(
            "9606.ENSP9990002{x:04} 9606.ENSP9990002{y:04} 900\n9606.ENSP9990002{y:04} 9606.ENSP9990002{x:04} 900\n"
        ));
    }
    std::fs::write(&links, l).unwrap();
    (links, aliases)
}

fn string_only(links: PathBuf, aliases: PathBuf, known: Option<PathBuf>) -> ContextOptions {
    ContextOptions {
        omnipath: None,
        string_links: Some(links),
        string_aliases: Some(aliases),
        string_threshold: Some(THRESHOLD),
        string_known: known,
        rwr: Some(params()),
    }
}

#[test]
fn string_known_file_resolves_ids_is_recorded_and_the_default_warns_when_most_stay_ambiguous() {
    let d = tempfile::tempdir().unwrap();
    let (links, aliases) = ambiguous_string(d.path());
    // default known set: the kinome and the sequence file's accessions. Q0FAK* are kinome members, so id 4 and id 1 map,
    // id 2 (Q0FAK2 + Q0AMB2) too, and id 3 (Q0SEQ1 is in the sequence file) too: nothing is left ambiguous. Use a list
    // that is not the kinome to see the warning: hide the sequences' accessions by giving no known help at all.
    let out0 = d.path().join("out0");
    let mut req = request(
        &d.path().join("cache"),
        &out0,
        string_only(links.clone(), aliases.clone(), None),
    );
    req.sequences = Some(fixture("seq/invented.fasta"));
    let done = run_score(&req, &NoProgress).unwrap();
    let m0 = manifest(&out0);
    let map0 = &m0["context"]["networks"]["string"]["mapping"];
    assert_eq!(map0["known_set"]["file"], Value::Null);
    assert!(map0["known_set"]["size"].as_u64().unwrap() > 0);
    // ids 2 and 4 have a kinome accession, id 3 a sequence accession: all resolved, no warning
    assert_eq!(map0["ids_ambiguous"], 0, "{map0}");
    assert!(
        done.warnings
            .iter()
            .all(|w| !w.starts_with("WARNING: STRING")),
        "{:?}",
        done.warnings
    );

    // a list that names none of the accessions of the ids with two: with no kinome or sequence help they stay ambiguous
    let none = d.path().join("known.csv");
    std::fs::write(&none, "uniprot\nQ0ZZZ1\n").unwrap();
    let ctx = {
        let mut c = string_only(links.clone(), aliases.clone(), Some(none.clone()));
        c.string_known = Some(none.clone());
        c
    };
    // rewrite the aliases so that no id has a kinome or sequence accession
    let aliases2 = d.path().join("aliases2.txt");
    let text = std::fs::read_to_string(&aliases)
        .unwrap()
        .replace("Q0FAK1", "Q0AMB1")
        .replace("Q0FAK2", "Q0AMB5")
        .replace("Q0SEQ1", "Q0AMB6")
        .replace("Q0FAK3", "Q0AMB7");
    std::fs::write(&aliases2, text).unwrap();
    let out1 = d.path().join("out1");
    let mut c = ctx.clone();
    c.string_aliases = Some(aliases2.clone());
    let done = run_score(&request(&d.path().join("cache"), &out1, c), &NoProgress).unwrap();
    assert!(
        done.warnings
            .iter()
            .any(|w| w.starts_with("WARNING: STRING")),
        "{:?}",
        done.warnings
    );

    // a list that names one accession of each of the three ids that have two: they are resolved, recorded with the file
    let good = d.path().join("reviewed.csv");
    std::fs::write(&good, "uniprot\nQ0AMB5\nQ0AMB6\nQ0AMB7\nQ0AMB1\n").unwrap();
    let out2 = d.path().join("out2");
    let mut c = string_only(links.clone(), aliases2.clone(), Some(good.clone()));
    c.string_threshold = Some(THRESHOLD);
    let done = run_score(&request(&d.path().join("cache"), &out2, c), &NoProgress).unwrap();
    assert!(
        done.warnings
            .iter()
            .all(|w| !w.starts_with("WARNING: STRING"))
    );
    let m = manifest(&out2);
    let map = &m["context"]["networks"]["string"]["mapping"];
    assert_eq!(map["ids_ambiguous"], 0, "{map}");
    assert_eq!(map["ids_resolved_by_known"], 3, "{map}");
    assert_eq!(map["ids_single_accession"], 1, "{map}");
    assert_eq!(map["known_set"]["file"], good.display().to_string());
    assert_eq!(map["known_set"]["sha256"], sha(&good));
    assert!(
        ptmlink::io::check_bundle(&out2).ok,
        "{:?}",
        ptmlink::io::check_bundle(&out2).findings
    );
}

#[test]
fn string_known_file_is_strict_and_needs_string() {
    let d = tempfile::tempdir().unwrap();
    let (links, aliases) = ambiguous_string(d.path());
    let bad = d.path().join("bad.csv");
    std::fs::write(&bad, "accession\nQ0FAK1\n").unwrap();
    let e = run_score(
        &request(
            &d.path().join("cache"),
            &d.path().join("o"),
            string_only(links, aliases, Some(bad)),
        ),
        &NoProgress,
    )
    .unwrap_err();
    assert!(
        e.to_string().contains("--string-known") && e.to_string().contains("uniprot"),
        "{e}"
    );
    // a known list without STRING
    let mut c = options(true, false);
    c.string_known = Some(d.path().join("k.csv"));
    let e = run_score(
        &request(&d.path().join("cache"), &d.path().join("o2"), c),
        &NoProgress,
    )
    .unwrap_err();
    assert!(e.to_string().contains("STRING known-accession list"), "{e}");
}
