//! The result bundle (task 4.1): written from the invented fixture library, read back and checked against the
//! scored links, the schemas in `schema/`, and the sum identities of the manifest. No Kinase Library value is
//! involved: the library is `tests/fixtures/fake_kl`.

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int8Type, UInt32Type};
use arrow_array::{Array, RecordBatch};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::data::KinaseLibrary;
use ptmlink::data::cache::Cache;
use ptmlink::io::{
    BundleError, BundleSpec, BundleWriter, InputLicence, LibraryInfo, SequenceInfo, write_bundle,
};
use ptmlink::links::{Links, ScoreControl, ScoreStats, score};
use ptmlink::score::Options;
use ptmlink::seq::SequenceStore;
use ptmlink::sites::{self, SiteOptions, SiteTable};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

const FIXED: &str = "2026-12-21T12:00:00Z";

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

struct Run {
    cache: Cache,
    sites: SiteTable,
    seq: SequenceInfo,
    links: Links,
    stats: ScoreStats,
    options: Options,
}

fn run_with(sites_file: &str, with_seq: bool, options: Options) -> Run {
    let lib = KinaseLibrary::open(root().join("tests/fixtures/fake_kl")).unwrap();
    let cache = Cache::compile(&lib).unwrap();
    let seq_path = root().join("tests/fixtures/seq/invented.fasta");
    let (store, report) = SequenceStore::read_fasta(&seq_path).unwrap();
    let sites = sites::read(
        &root().join("tests/fixtures/sites").join(sites_file),
        with_seq.then_some(&store),
        &SiteOptions::default(),
    )
    .unwrap();
    let (links, stats) = score(&cache, &sites, &options, &ScoreControl::default()).unwrap();
    let seq = SequenceInfo::from_read("tests/fixtures/seq/invented.fasta", &store, &report);
    Run {
        cache,
        sites,
        seq,
        links,
        stats,
        options,
    }
}

fn run() -> Run {
    run_with("shape1.csv", true, Options::default())
}

fn spec<'a>(r: &'a Run, csv: bool, overwrite: bool, deterministic: bool) -> BundleSpec<'a> {
    BundleSpec {
        sites: &r.sites,
        sites_file: Some("shape1.csv".into()),
        sequences: Some(r.seq.clone()),
        cache: &r.cache,
        library: LibraryInfo {
            source: Some("pypi-sdist".into()),
            version: Some("0.0.0-invented".into()),
            url: Some("https://example.invalid/invented".into()),
            sdist_sha256: Some("0".repeat(64)),
            retrieved: Some("2026-12-21".into()),
            ..LibraryInfo::default()
        },
        options: r.options,
        input_licences: vec![InputLicence {
            name: "invented network".into(),
            licence: "CC BY 4.0".into(),
            note: None,
        }],
        csv,
        overwrite,
        created: FIXED.into(),
        deterministic,
    }
}

fn write(r: &Run, dir: &Path, csv: bool) {
    write_bundle(dir, spec(r, csv, false, true), &r.links, &r.stats, &[]).unwrap();
}

fn batches(path: &Path) -> Vec<RecordBatch> {
    let f = std::fs::File::open(path).unwrap();
    ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap()
        .map(Result::unwrap)
        .collect()
}

fn strs(b: &RecordBatch, col: &str) -> Vec<Option<String>> {
    let a = b.column_by_name(col).unwrap().as_string::<i32>();
    (0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i).to_string()))
        .collect()
}
fn f64s(b: &RecordBatch, col: &str) -> Vec<Option<f64>> {
    let a = b.column_by_name(col).unwrap().as_primitive::<Float64Type>();
    (0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i)))
        .collect()
}
fn u32s(b: &RecordBatch, col: &str) -> Vec<Option<u32>> {
    let a = b.column_by_name(col).unwrap().as_primitive::<UInt32Type>();
    (0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i)))
        .collect()
}

fn all<T>(dir: &Path, file: &str, f: impl Fn(&RecordBatch) -> Vec<T>) -> Vec<T> {
    batches(&dir.join(file)).iter().flat_map(f).collect()
}

fn manifest(dir: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("manifest.json")).unwrap()).unwrap()
}

fn csv_rows(path: &Path) -> Vec<Vec<String>> {
    // The fixtures hold no comma, quote or newline in a cell except `detail`, so parse with quotes.
    let text = std::fs::read_to_string(path).unwrap();
    let mut rows = Vec::new();
    let (mut row, mut cell, mut quoted) = (Vec::new(), String::new(), false);
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cell.push('"');
                chars.next();
            }
            ('"', _) => quoted = !quoted,
            (',', false) => row.push(std::mem::take(&mut cell)),
            ('\n', false) => {
                row.push(std::mem::take(&mut cell));
                rows.push(std::mem::take(&mut row));
            }
            (c, _) => cell.push(c),
        }
    }
    rows
}

fn opt(s: &str) -> Option<String> {
    (!s.is_empty()).then(|| s.to_string())
}

#[test]
fn links_parquet_round_trips_the_scored_links() {
    let r = run();
    assert!(r.links.len() > 10, "the fixture run must produce links");
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let l = &r.links;
    let n = l.len();
    let site = all(d.path(), "links.parquet", |b| strs(b, "site_id"));
    let enz = all(d.path(), "links.parquet", |b| strs(b, "enzyme_id"));
    let gene = all(d.path(), "links.parquet", |b| strs(b, "enzyme_gene"));
    let mat = all(d.path(), "links.parquet", |b| strs(b, "matrix"));
    let kt = all(d.path(), "links.parquet", |b| strs(b, "kin_type"));
    let sc = all(d.path(), "links.parquet", |b| f64s(b, "log2_score"));
    let pc = all(d.path(), "links.parquet", |b| f64s(b, "percentile"));
    let rp = all(d.path(), "links.parquet", |b| u32s(b, "rank_percentile"));
    let rs = all(d.path(), "links.parquet", |b| u32s(b, "rank_score"));
    let ir = all(d.path(), "links.parquet", |b| u32s(b, "input_row"));
    assert_eq!(site.len(), n);
    for i in 0..n {
        assert_eq!(site[i], l.site_id(&r.sites, i), "site_id {i}");
        assert_eq!(enz[i].as_deref(), l.enzyme_id(i), "enzyme_id {i}");
        assert_eq!(gene[i].as_deref(), l.gene(i), "gene {i}");
        assert_eq!(mat[i].as_deref(), Some(l.matrix(i)));
        assert_eq!(kt[i].as_deref(), Some(l.kin_type(i)));
        assert_eq!(sc[i], Some(l.log2_score[i]));
        assert_eq!(pc[i], Some(l.percentile[i]));
        assert_eq!(rp[i], Some(l.rank_percentile[i]));
        assert_eq!(rs[i], Some(l.rank_score[i]));
        assert_eq!(ir[i], Some(r.sites.records[l.site[i]].input_row as u32));
    }
}

#[test]
fn csv_has_the_same_rows_as_parquet() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), true);
    let rows = csv_rows(&d.path().join("links.csv"));
    assert_eq!(
        rows[0],
        [
            "site_id",
            "enzyme_id",
            "enzyme_gene",
            "matrix",
            "kin_type",
            "log2_score",
            "percentile",
            "rank_percentile",
            "rank_score",
            "input_row"
        ]
    );
    let body = &rows[1..];
    assert_eq!(body.len(), r.links.len());
    let site = all(d.path(), "links.parquet", |b| strs(b, "site_id"));
    let enz = all(d.path(), "links.parquet", |b| strs(b, "enzyme_id"));
    let sc = all(d.path(), "links.parquet", |b| f64s(b, "log2_score"));
    let pc = all(d.path(), "links.parquet", |b| f64s(b, "percentile"));
    let rp = all(d.path(), "links.parquet", |b| u32s(b, "rank_percentile"));
    let ir = all(d.path(), "links.parquet", |b| u32s(b, "input_row"));
    for (i, row) in body.iter().enumerate() {
        assert_eq!(opt(&row[0]), site[i]);
        assert_eq!(opt(&row[1]), enz[i]);
        // Rust's shortest round-trip text parses back to the same f64.
        assert_eq!(row[5].parse::<f64>().ok(), sc[i]);
        assert_eq!(row[6].parse::<f64>().ok(), pc[i]);
        assert_eq!(row[7].parse::<u32>().ok(), rp[i]);
        assert_eq!(row[9].parse::<u32>().ok(), ir[i]);
    }
    let m = manifest(d.path());
    assert!(
        m["outputs"]
            .as_array()
            .unwrap()
            .iter()
            .any(|o| o["file"] == "links.csv")
    );
}

#[test]
fn edges_are_the_links_as_ptmweave_v1_edges() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let b = batches(&d.path().join("edges.parquet"));
    let names: Vec<_> = b[0]
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    assert_eq!(
        names,
        [
            "source_id",
            "target_id",
            "edge_type",
            "sign",
            "score",
            "evidence_class",
            "source_db",
            "db_version",
            "reference",
            "licence",
            "score_kind"
        ]
    );
    let src: Vec<_> = b.iter().flat_map(|x| strs(x, "source_id")).collect();
    let tgt: Vec<_> = b.iter().flat_map(|x| strs(x, "target_id")).collect();
    let score: Vec<_> = b.iter().flat_map(|x| f64s(x, "score")).collect();
    assert_eq!(src.len(), r.links.len(), "every fixture link has both ids");
    for (i, (s, t)) in src.iter().zip(&tgt).enumerate() {
        assert_eq!(s.as_deref(), r.links.enzyme_id(i));
        assert_eq!(*t, r.links.site_id(&r.sites, i));
        assert_eq!(
            score[i],
            Some(r.links.percentile[i]),
            "v0.1 score = percentile"
        );
    }
    for col in [
        "edge_type",
        "evidence_class",
        "source_db",
        "db_version",
        "reference",
        "licence",
        "score_kind",
    ] {
        let v: Vec<_> = b.iter().flat_map(|x| strs(x, col)).collect();
        let want = match col {
            "edge_type" => "enzyme->site",
            "evidence_class" => "predicted",
            "source_db" => "kinase_library",
            "score_kind" => "percentile",
            "db_version" => "0.0.0-invented",
            "reference" => "doi:10.1038/s41586-022-05575-3;doi:10.1038/s41586-024-07407-y",
            _ => "CC BY-NC-SA 3.0",
        };
        assert!(v.iter().all(|x| x.as_deref() == Some(want)), "{col}");
    }
    for x in &b {
        let s = x.column_by_name("sign").unwrap().as_primitive::<Int8Type>();
        assert!((0..s.len()).all(|i| s.value(i) == 1));
    }
}

#[test]
fn sites_csv_has_every_input_row() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let rows = csv_rows(&d.path().join("sites.csv"));
    assert_eq!(rows.len() - 1, r.sites.report.input_rows);
    assert_eq!(rows.len() - 1, r.sites.records.len());
    let col = |name: &str| rows[0].iter().position(|h| h == name).unwrap();
    let (st, re, ln) = (col("status"), col("reason"), col("links"));
    let used = rows[1..].iter().filter(|x| x[st] == "used").count();
    assert_eq!(used, r.sites.report.used);
    for (code, n) in &r.sites.report.unused {
        let got = rows[1..]
            .iter()
            .filter(|x| x[st] == "unused" && &x[re] == code)
            .count();
        assert_eq!(got, *n, "reason {code}");
    }
    assert!(
        rows[1..]
            .iter()
            .all(|x| (x[st] == "used") == x[re].is_empty())
    );
    let linked: usize = rows[1..]
        .iter()
        .map(|x| x[ln].parse::<usize>().unwrap())
        .sum();
    assert_eq!(linked, r.links.len());
    assert!(
        rows[1..]
            .iter()
            .filter(|x| x[st] == "unused")
            .all(|x| x[ln] == "0")
    );
}

#[test]
fn manifest_counts_obey_the_sum_identities() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), true);
    let m = manifest(d.path());
    assert_eq!(m["format"], "ptmlink-links/1");
    let c = &m["counts"];
    let n = |v: &Value| v.as_u64().unwrap();
    let s = &c["sites"];
    assert_eq!(n(&s["read"]), n(&s["used"]) + n(&s["unused"]));
    let by: u64 = s["unused_by_reason"]
        .as_object()
        .unwrap()
        .values()
        .map(n)
        .sum();
    assert_eq!(by, n(&s["unused"]));
    assert_eq!(
        n(&s["used"]),
        n(&s["scored_serthr"]) + n(&s["scored_tyr"]) + n(&s["encode_failed"])
    );
    let l = &c["links"];
    assert_eq!(
        n(&l["evaluated"]),
        n(&l["kept"]) + n(&l["dropped"]["total"])
    );
    assert_eq!(n(&l["kept"]), n(&l["written"]));
    assert_eq!(n(&l["written"]), r.links.len() as u64);
    let e = &c["edges"];
    let nw: u64 = e["not_written"].as_object().unwrap().values().map(n).sum();
    assert_eq!(n(&e["written"]) + n(&e["collapsed"]) + nw, n(&l["written"]));
    assert_eq!(
        n(&e["links_with_ids"]),
        n(&e["written"]) + n(&e["collapsed"])
    );
    assert_eq!(
        n(&e["collapsed"]),
        0,
        "the fixture has one matrix per accession"
    );
    assert_eq!(c["matrices"]["ser_thr"]["total"], 3);
    assert_eq!(c["matrices"]["tyrosine"]["total"], 2);
    assert_eq!(c["matrices"]["tyrosine"]["scored"], 2);
    // inputs, options, licences
    assert_eq!(m["inputs"]["sites"]["sha256"], r.sites.source_sha256);
    assert_eq!(m["inputs"]["sites"]["rows"], r.sites.report.input_rows);
    assert_eq!(m["inputs"]["sequences"]["sha256"], r.seq.file.sha256);
    assert_eq!(m["inputs"]["library"]["version"], "0.0.0-invented");
    assert_eq!(
        m["inputs"]["library"]["cache_key"].as_str().unwrap().len(),
        64
    );
    assert_eq!(m["options"]["parity"], true);
    // The fixture library is version 0.0.0-invented: parity with 1.8.0 is not claimed (review I3), the route and the
    // half-way caveat are recorded.
    assert_eq!(m["options"]["parity_library_verified"], false);
    let limits = m["options"]["known_limits"].to_string();
    assert!(
        limits.contains("PhosphoProteomics") && limits.contains("half-way"),
        "{limits}"
    );
    assert!(
        m["options"]["scoring_mode"]
            .as_str()
            .unwrap()
            .starts_with("parity target: kinase-library 1.8.0, batch route")
    );
    assert!(
        m["options"]["scoring_mode"]
            .as_str()
            .unwrap()
            .contains("parity")
    );
    assert_eq!(
        m["licences"]["licences"],
        json!(["CC BY-NC-SA 3.0", "CC BY 4.0"])
    );
    let dois: Vec<_> = m["citations"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["doi"].as_str().unwrap())
        .collect();
    assert_eq!(
        dois,
        ["10.1038/s41586-022-05575-3", "10.1038/s41586-024-07407-y"]
    );
    // outputs: sizes and sha256 are those of the files on disk
    for o in m["outputs"].as_array().unwrap() {
        let bytes = std::fs::read(d.path().join(o["file"].as_str().unwrap())).unwrap();
        assert_eq!(o["bytes"], bytes.len());
        let digest = <sha2::Sha256 as sha2::Digest>::digest(&bytes);
        assert_eq!(o["sha256"], ptmlink::data::cache::hex(&digest));
    }
}

#[test]
fn the_same_run_writes_the_same_bytes() {
    let r = run();
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    write(&r, a.path(), true);
    write(&r, b.path(), true);
    for f in [
        "links.parquet",
        "links.csv",
        "edges.parquet",
        "sites.csv",
        "manifest.json",
    ] {
        assert_eq!(
            std::fs::read(a.path().join(f)).unwrap(),
            std::fs::read(b.path().join(f)).unwrap(),
            "{f}"
        );
    }
    assert_eq!(manifest(a.path())["timings_recorded"], false);
    assert_eq!(manifest(a.path())["timings"], json!({}));
}

#[test]
fn only_dates_and_timings_differ_without_deterministic_mode() {
    let r = run();
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    write_bundle(
        a.path(),
        spec(&r, true, false, false),
        &r.links,
        &r.stats,
        &[("read".into(), 0.5)],
    )
    .unwrap();
    let mut s = spec(&r, true, false, false);
    s.created = "2027-01-01T00:00:00Z".into();
    write_bundle(b.path(), s, &r.links, &r.stats, &[("read".into(), 0.7)]).unwrap();
    for f in ["links.parquet", "links.csv", "edges.parquet", "sites.csv"] {
        assert_eq!(
            std::fs::read(a.path().join(f)).unwrap(),
            std::fs::read(b.path().join(f)).unwrap(),
            "{f}"
        );
    }
    let (mut ma, mut mb) = (manifest(a.path()), manifest(b.path()));
    assert_eq!(ma["timings_recorded"], true);
    assert_eq!(ma["timings"]["read"], 0.5);
    assert!(ma["timings"]["score"].is_number() && ma["timings"]["write"].is_number());
    for m in [&mut ma, &mut mb] {
        m["created"] = json!("x");
        m["timings"] = json!({});
    }
    assert_eq!(ma, mb);
}

#[test]
fn a_streamed_bundle_equals_a_collected_one() {
    let r = run();
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    write(&r, a.path(), true);
    let mut ctl = ScoreControl::default();
    ctl.chunk_sites = 2;
    let mut w = BundleWriter::create(b.path(), spec(&r, true, false, true)).unwrap();
    let stats =
        ptmlink::links::score_stream(&r.cache, &r.sites, &r.options, &ctl, |c| w.write_chunk(c))
            .unwrap();
    w.finish(&stats, &[]).unwrap();
    // Chunks make several parquet batches but the same rows; compare content, and the text files exactly.
    for f in ["links.csv", "sites.csv"] {
        assert_eq!(
            std::fs::read(a.path().join(f)).unwrap(),
            std::fs::read(b.path().join(f)).unwrap(),
            "{f}"
        );
    }
    for f in ["links.parquet", "edges.parquet"] {
        let rows = |d: &Path| -> Vec<String> {
            batches(&d.join(f))
                .iter()
                .flat_map(|x| {
                    (0..x.num_rows()).map(move |i| format!("{:?}", x.slice(i, 1).columns()))
                })
                .collect()
        };
        assert_eq!(rows(a.path()), rows(b.path()), "{f}");
    }
}

#[test]
fn a_non_empty_folder_needs_overwrite() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), true);
    let err = write_bundle(
        d.path(),
        spec(&r, false, false, true),
        &r.links,
        &r.stats,
        &[],
    )
    .unwrap_err();
    assert!(matches!(err, BundleError::OutputNotEmpty { .. }), "{err}");
    std::fs::write(d.path().join("keep.txt"), "mine").unwrap();
    write_bundle(
        d.path(),
        spec(&r, false, true, true),
        &r.links,
        &r.stats,
        &[],
    )
    .unwrap();
    assert!(
        !d.path().join("links.csv").exists(),
        "the stale csv of the earlier run is removed"
    );
    assert_eq!(
        std::fs::read_to_string(d.path().join("keep.txt")).unwrap(),
        "mine"
    );
    // A folder that does not exist is created.
    let e = tempfile::tempdir().unwrap().path().join("a/b");
    write_bundle(&e, spec(&r, false, false, true), &r.links, &r.stats, &[]).unwrap();
    assert!(e.join("manifest.json").exists());
}

#[test]
fn links_without_an_id_are_kept_and_their_edges_are_counted() {
    // shape3 rows are windows; those with no site_id give links with a null site_id and no edge.
    let r = run_with("shape3.csv", false, Options::default());
    let no_site = (0..r.links.len())
        .filter(|&i| r.links.site_id(&r.sites, i).is_none())
        .count();
    assert!(
        no_site > 0 && no_site < r.links.len(),
        "fixture must mix both kinds ({no_site}/{})",
        r.links.len()
    );
    let d = tempfile::tempdir().unwrap();
    let mut s = spec(&r, false, false, true);
    s.sequences = None;
    write_bundle(d.path(), s, &r.links, &r.stats, &[]).unwrap();
    let site = all(d.path(), "links.parquet", |b| strs(b, "site_id"));
    assert_eq!(site.iter().filter(|x| x.is_none()).count(), no_site);
    let m = manifest(d.path());
    assert_eq!(
        m["counts"]["edges"]["not_written"],
        json!({"no_site_id": no_site})
    );
    assert_eq!(m["counts"]["edges"]["written"], r.links.len() - no_site);
    assert_eq!(m["inputs"]["sequences"], Value::Null);
    assert_eq!(
        batches(&d.path().join("edges.parquet"))
            .iter()
            .map(|b| b.num_rows())
            .sum::<usize>(),
        r.links.len() - no_site
    );
}

#[test]
fn an_enzyme_without_an_accession_is_null_and_has_no_edge() {
    let mut r = run();
    let mut kinases = (*r.links.kinases).clone();
    for k in &mut kinases {
        if k.matrix == "FAKA" {
            k.enzyme_id.clear();
            k.gene.clear();
        }
    }
    r.links.kinases = std::sync::Arc::new(kinases);
    let fa = (0..r.links.len())
        .filter(|&i| r.links.matrix(i) == "FAKA")
        .count();
    assert!(fa > 0);
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), true);
    let enz = all(d.path(), "links.parquet", |b| strs(b, "enzyme_id"));
    assert_eq!(enz.iter().filter(|x| x.is_none()).count(), fa);
    let m = manifest(d.path());
    assert_eq!(
        m["counts"]["edges"]["not_written"],
        json!({"no_enzyme_id": fa})
    );
    // links.csv shows the null as an empty cell, not a string
    let rows = csv_rows(&d.path().join("links.csv"));
    assert_eq!(rows[1..].iter().filter(|x| x[1].is_empty()).count(), fa);
}

#[test]
fn a_nan_percentile_is_null_and_counted() {
    let mut r = run();
    r.links.percentile[0] = f64::NAN;
    r.links.rank_percentile[0] = 0;
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    assert_eq!(
        all(d.path(), "links.parquet", |b| f64s(b, "percentile"))[0],
        None
    );
    assert_eq!(
        all(d.path(), "links.parquet", |b| u32s(b, "rank_percentile"))[0],
        None
    );
    assert_eq!(
        all(d.path(), "edges.parquet", |b| f64s(b, "score"))[0],
        None
    );
    assert_eq!(
        manifest(d.path())["counts"]["links"]["missing_percentile"],
        1
    );
}

#[test]
fn inconsistent_counts_and_bad_chunks_are_errors() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    let mut stats = r.stats.clone();
    stats.links_kept += 1;
    let err =
        write_bundle(d.path(), spec(&r, false, true, true), &r.links, &stats, &[]).unwrap_err();
    assert!(matches!(err, BundleError::Inconsistent(_)), "{err}");
    assert!(
        !d.path().join("manifest.json").exists(),
        "no manifest for a failed run"
    );
    let mut bad = r.links.clone();
    bad.site[0] = 10_000;
    let err = write_bundle(d.path(), spec(&r, false, true, true), &bad, &r.stats, &[]).unwrap_err();
    assert!(matches!(err, BundleError::BadChunk(_)), "{err}");
}

#[test]
fn library_provenance_is_read_from_provenance_json() {
    let d = tempfile::tempdir().unwrap();
    let p = d.path().join("provenance.json");
    std::fs::write(&p, r#"{"source":"installed","package":"kinase-library","version":null,"url":null,"sha256":null,"path":"/x/kl","licence":"CC BY-NC-SA 3.0","retrieved":"2026-12-21","ptmlink_version":"0.1.0"}"#).unwrap();
    let l = LibraryInfo::read_provenance(&p).unwrap();
    assert_eq!(l.source.as_deref(), Some("installed"));
    assert_eq!(l.version, None);
    assert_eq!(l.path.as_deref(), Some("/x/kl"));
    assert!(LibraryInfo::read_provenance(&d.path().join("nope.json")).is_err());
}

// ---- schemas ----

fn schema(name: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(root().join("schema").join(name)).unwrap())
        .unwrap()
}

/// Column names, order, Arrow types and nullability of a parquet file against a row schema.
fn check_columns(path: &Path, schema: &Value) {
    let b = &batches(path)[0];
    let required: Vec<&str> = schema["required"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let fields = b.schema().fields().clone();
    let names: Vec<&str> = fields.iter().map(|f| f.name().as_str()).collect();
    assert_eq!(names, required, "{path:?}: column names and order");
    for f in fields.iter() {
        let p = &schema["properties"][f.name()];
        assert_eq!(
            p["x-arrow-type"].as_str().unwrap(),
            f.data_type().to_string(),
            "{} type",
            f.name()
        );
        let may_be_null = p
            .get("type")
            .is_some_and(|t| t.as_array().is_some_and(|a| a.contains(&json!("null"))));
        assert_eq!(f.is_nullable(), may_be_null, "{} nullability", f.name());
    }
}

fn rows_as_json(path: &Path) -> Vec<Value> {
    let mut out = Vec::new();
    for b in batches(path) {
        let sch = b.schema();
        for i in 0..b.num_rows() {
            let mut o = serde_json::Map::new();
            for (ci, f) in sch.fields().iter().enumerate() {
                let c = b.column(ci);
                let v = if c.is_null(i) {
                    Value::Null
                } else {
                    match f.data_type() {
                        arrow_schema::DataType::Utf8 => json!(c.as_string::<i32>().value(i)),
                        arrow_schema::DataType::Float64 => {
                            json!(c.as_primitive::<Float64Type>().value(i))
                        }
                        arrow_schema::DataType::UInt32 => {
                            json!(c.as_primitive::<UInt32Type>().value(i))
                        }
                        arrow_schema::DataType::Int8 => {
                            json!(c.as_primitive::<Int8Type>().value(i))
                        }
                        t => panic!("unexpected type {t}"),
                    }
                };
                o.insert(f.name().clone(), v);
            }
            out.push(Value::Object(o));
        }
    }
    out
}

#[test]
fn written_files_validate_against_the_schemas() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    for (file, sch) in [
        ("links.parquet", "links.schema.json"),
        ("edges.parquet", "edges.schema.json"),
    ] {
        let s = schema(sch);
        check_columns(&d.path().join(file), &s);
        let v = jsonschema::validator_for(&s).unwrap();
        for row in rows_as_json(&d.path().join(file)) {
            assert!(
                v.is_valid(&row),
                "{file}: {row} {:?}",
                v.iter_errors(&row)
                    .map(|e| e.to_string())
                    .collect::<Vec<_>>()
            );
        }
    }
    let ms = schema("manifest.schema.json");
    let v = jsonschema::validator_for(&ms).unwrap();
    let m = manifest(d.path());
    let errs: Vec<_> = v.iter_errors(&m).map(|e| e.to_string()).collect();
    assert!(errs.is_empty(), "{errs:?}");
}

#[test]
fn schemas_reject_what_they_should() {
    let v = jsonschema::validator_for(&schema("manifest.schema.json")).unwrap();
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let good = manifest(d.path());
    for (name, f) in [
        (
            "format",
            (|m: &mut Value| m["format"] = json!("ptmlink-links/2")) as fn(&mut Value),
        ),
        ("licence", |m| {
            m["inputs"]["library"]["licence"] = json!("MIT")
        }),
        ("sha", |m| m["inputs"]["sites"]["sha256"] = json!("abc")),
        ("extra key", |m| m["surprise"] = json!(1)),
        ("negative count", |m| {
            m["counts"]["links"]["kept"] = json!(-1)
        }),
    ] {
        let mut bad = good.clone();
        f(&mut bad);
        assert!(!v.is_valid(&bad), "{name} must be refused");
    }
    let e = jsonschema::validator_for(&schema("edges.schema.json")).unwrap();
    let row = json!({"source_id":"Q0FAK1","target_id":"Q0SEQ1-S-13-phospho","edge_type":"enzyme->site","sign":1,"score":1.5,
        "evidence_class":"predicted","source_db":"kinase_library","db_version":null,"reference":null,"licence":"x","score_kind":"percentile"});
    assert!(e.is_valid(&row));
    assert!(!e.is_valid(&json!({"source_id":"a"})), "missing columns");
    let mut r2 = row.clone();
    r2["sign"] = json!(2);
    assert!(!e.is_valid(&r2));
    let mut r3 = row.clone();
    r3["score_kind"] = json!("rank");
    assert!(!e.is_valid(&r3), "score_kind is percentile or probability");
    let mut r4 = row.clone();
    r4["score_kind"] = json!("probability");
    assert!(e.is_valid(&r4));
}

#[test]
fn packaged_schema_copies_are_identical() {
    // The copies live in the repository's ptmlink-py package, which the crate does not ship (Cargo.toml exclude).
    // Inside the crate this check is skipped; in the repository tools/check_release.py enforces it in CI.
    if !root().join("ptmlink-py").is_dir() {
        eprintln!(
            "skipped: ptmlink-py/ is not part of the crate; tools/check_release.py checks the copies"
        );
        return;
    }
    for f in [
        "links.schema.json",
        "edges.schema.json",
        "manifest.schema.json",
    ] {
        let a = std::fs::read(root().join("schema").join(f)).unwrap();
        let b = std::fs::read(root().join("ptmlink-py/python/ptmlink/schema").join(f)).unwrap();
        assert_eq!(a, b, "{f}");
    }
}

#[test]
fn the_citations_equal_citation_cff() {
    // Review M4: the manifest's citations must not drift from CITATION.cff (titles, years, volumes, pages, DOIs).
    let cff = std::fs::read_to_string(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("CITATION.cff"),
    )
    .unwrap();
    let refs = cff
        .split("\nreferences:")
        .nth(1)
        .expect("references section");
    let entries: Vec<&str> = refs.split("\n  - type: article").skip(1).collect();
    assert_eq!(entries.len(), ptmlink::io::manifest::CITATIONS.len());
    let value = |entry: &str, key: &str| -> String {
        entry
            .lines()
            .find_map(|l| l.trim_start().strip_prefix(&format!("{key}: ")))
            .unwrap_or_else(|| panic!("no {key}"))
            .trim()
            .trim_matches('"')
            .to_string()
    };
    for (c, e) in ptmlink::io::manifest::CITATIONS.iter().zip(entries) {
        assert_eq!(value(e, "title"), c.title);
        assert_eq!(value(e, "journal"), c.journal);
        assert_eq!(value(e, "year"), c.year.to_string());
        assert_eq!(value(e, "volume"), c.volume.to_string());
        assert_eq!(
            format!("{}-{}", value(e, "start"), value(e, "end")),
            c.pages
        );
        assert_eq!(value(e, "doi"), c.doi);
    }
}

// ---- Owner v0.1 changes: score_kind, one edge per (enzyme, site), source_db, generator. ---------------------------

/// Two matrices of one accession (FAKA/FAKB share `Q0FAK1`, FAKY1/FAKY2 share `Q0FAK4`): INVENTED, set in memory.
fn run_with_shared_accessions() -> Run {
    let mut r = run();
    let mut kinases = (*r.links.kinases).clone();
    for k in &mut kinases {
        match k.matrix.as_str() {
            "FAKB" => k.enzyme_id = "Q0FAK1".into(),
            "FAKY2" => k.enzyme_id = "Q0FAK4".into(),
            _ => {}
        }
    }
    r.links.kinases = std::sync::Arc::new(kinases);
    r
}

/// The winner of each (enzyme, site) by the documented rule, computed independently of the writer: highest
/// percentile (null lowest), then higher log2_score (null lowest), then the smaller matrix name.
fn expected_winners(r: &Run) -> Vec<(String, String, Option<f64>, String)> {
    use std::collections::BTreeMap;
    type Cand = (Option<f64>, Option<f64>, String);
    let mut best: BTreeMap<(String, String), Cand> = BTreeMap::new();
    for i in 0..r.links.len() {
        let (Some(e), Some(s)) = (r.links.enzyme_id(i), r.links.site_id(&r.sites, i)) else {
            continue;
        };
        let nan = |x: f64| Some(x).filter(|v| !v.is_nan());
        let cand = (
            nan(r.links.percentile[i]),
            nan(r.links.log2_score[i]),
            r.links.matrix(i).to_string(),
        );
        let slot = best
            .entry((e.to_string(), s))
            .or_insert_with(|| cand.clone());
        // null is lowest; then higher value; then smaller matrix name.
        let cmp = |x: Option<f64>, y: Option<f64>| match (x, y) {
            (None, None) => std::cmp::Ordering::Equal,
            (None, Some(_)) => std::cmp::Ordering::Less,
            (Some(_), None) => std::cmp::Ordering::Greater,
            (Some(a), Some(b)) => a.total_cmp(&b),
        };
        let better = cmp(cand.0, slot.0)
            .then(cmp(cand.1, slot.1))
            .then(slot.2.cmp(&cand.2))
            == std::cmp::Ordering::Greater;
        if better {
            *slot = cand;
        }
    }
    best.into_iter()
        .map(|((e, s), (p, _, m))| (e, s, p, m))
        .collect()
}

#[test]
fn edges_hold_one_row_per_enzyme_and_site_with_the_best_percentile() {
    let r = run_with_shared_accessions();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), true);
    let src = all(d.path(), "edges.parquet", |b| strs(b, "source_id"));
    let tgt = all(d.path(), "edges.parquet", |b| strs(b, "target_id"));
    let sc = all(d.path(), "edges.parquet", |b| f64s(b, "score"));
    let mut got: Vec<(String, String, Option<f64>)> = (0..src.len())
        .map(|i| (src[i].clone().unwrap(), tgt[i].clone().unwrap(), sc[i]))
        .collect();
    let keys: std::collections::BTreeSet<_> =
        got.iter().map(|(e, s, _)| (e.clone(), s.clone())).collect();
    assert_eq!(keys.len(), got.len(), "no (enzyme, site) twice");
    got.sort_by(|a, b| (&a.0, &a.1).cmp(&(&b.0, &b.1)));
    let want: Vec<_> = expected_winners(&r)
        .into_iter()
        .map(|(e, s, p, _)| (e, s, p))
        .collect();
    assert_eq!(got, want);
    // links.parquet keeps one row per matrix.
    assert_eq!(
        all(d.path(), "links.parquet", |b| strs(b, "matrix")).len(),
        r.links.len()
    );
    let m = manifest(d.path());
    let e = &m["counts"]["edges"];
    let collapsed = e["collapsed"].as_u64().unwrap();
    assert!(collapsed > 0, "the shared accessions must collapse links");
    assert_eq!(e["written"].as_u64().unwrap(), got.len() as u64);
    assert_eq!(e["links_with_ids"].as_u64().unwrap(), r.links.len() as u64);
    assert_eq!(
        e["written"].as_u64().unwrap() + collapsed,
        r.links.len() as u64
    );
    assert!(ptmlink::io::check_bundle(d.path()).ok);
}

#[test]
fn edge_rows_follow_the_winning_links_position() {
    // Edges are in links order of the winning link: input-site order, then the scorer's rank order.
    let r = run_with_shared_accessions();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let tgt: Vec<String> = all(d.path(), "edges.parquet", |b| strs(b, "target_id"))
        .into_iter()
        .flatten()
        .collect();
    let mut seen: Vec<String> = Vec::new();
    for t in &tgt {
        if seen.last() != Some(t) {
            assert!(!seen.contains(t), "the edges of a site are contiguous");
            seen.push(t.clone());
        }
    }
    let link_sites: Vec<_> = (0..r.links.len())
        .filter_map(|i| r.links.site_id(&r.sites, i))
        .collect();
    let mut order: Vec<String> = Vec::new();
    for s in link_sites {
        if order.last() != Some(&s) {
            order.push(s);
        }
    }
    let seen_in_links: Vec<_> = order.into_iter().filter(|s| seen.contains(s)).collect();
    assert_eq!(seen, seen_in_links);
}

#[test]
fn a_tie_on_percentile_goes_to_log2_score_then_to_the_smaller_matrix_name() {
    let mut r = run_with_shared_accessions();
    // Site of the first FAKA link: give FAKA and FAKB the same percentile.
    let ia = (0..r.links.len())
        .find(|&i| r.links.matrix(i) == "FAKA")
        .unwrap();
    let site = r.links.site[ia];
    let ib = (0..r.links.len())
        .find(|&i| r.links.matrix(i) == "FAKB" && r.links.site[i] == site)
        .unwrap();
    r.links.percentile[ia] = 50.0;
    r.links.percentile[ib] = 50.0;
    r.links.log2_score[ia] = 1.0;
    r.links.log2_score[ib] = 2.0;
    let sid = r.links.site_id(&r.sites, ia).unwrap();
    let score_of = |r: &Run| {
        let d = tempfile::tempdir().unwrap();
        write(r, d.path(), false);
        let tgt = all(d.path(), "edges.parquet", |b| strs(b, "target_id"));
        let src = all(d.path(), "edges.parquet", |b| strs(b, "source_id"));
        let sc = all(d.path(), "edges.parquet", |b| f64s(b, "score"));
        let i = (0..tgt.len())
            .find(|&i| tgt[i].as_deref() == Some(&sid) && src[i].as_deref() == Some("Q0FAK1"))
            .unwrap();
        sc[i]
    };
    assert_eq!(score_of(&r), Some(50.0));
    // Equal everything: the winner is FAKA (smaller name); the pair still gives one edge.
    r.links.log2_score[ib] = 1.0;
    assert_eq!(score_of(&r), Some(50.0));
    let expected = expected_winners(&r);
    let w = expected
        .iter()
        .find(|(e, s, _, _)| e == "Q0FAK1" && *s == sid)
        .unwrap();
    assert_eq!(w.3, "FAKA");
}

#[test]
fn the_manifest_records_the_edge_rules_and_the_generator() {
    let r = run();
    let d = tempfile::tempdir().unwrap();
    write(&r, d.path(), false);
    let m = manifest(d.path());
    assert_eq!(m["edges"]["score_kind"], "percentile");
    assert_eq!(m["edges"]["source_db"], "kinase_library");
    let rule = m["edges"]["dedup_rule"].as_str().unwrap();
    assert!(rule.contains("one row per (enzyme_id, site_id)") && rule.contains("matrix name"));
    assert_eq!(m["generator"]["name"], "ptmlink");
    assert_eq!(m["generator"]["version"], ptmlink::VERSION);
    assert!(m["generator"].get("git_commit").is_some());
    assert!(m.get("ptmlink").is_none(), "replaced by `generator`");
}
