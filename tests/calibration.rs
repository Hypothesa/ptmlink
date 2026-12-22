//! `ptmlink calibrate` and `ptmlink score --calibration` (task 9.3), end to end on INVENTED data only: the fake Kinase
//! Library (`tests/fixtures/fake_kl`, copied with an invented provenance), invented sequences, networks, expressed list
//! and curated pairs (`tests/fixtures/calibration/`, made by `tests/fixtures/make_calibration_fixtures.py`). No Kinase
//! Library, STRING, OmniPath or curated-pair value is involved, and nothing here uses the network.
//!
//! The expected probabilities are recomputed in this file from the numbers in `calibration.json` with the formula of
//! `schema/calibration.schema.json`, not with the code under test.

use arrow_array::{Array, ArrayRef, BooleanArray, Float64Array, RecordBatch, StringArray};
use assert_cmd::Command;
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::calibrate::run::{CalibrateRequest, run_calibrate};
use ptmlink::calibrate::{ClassWeighting, IsotonicMode};
use ptmlink::context::{ContextOptions, RwrParams};
use ptmlink::io::check_bundle;
use ptmlink::pipeline::{ErrorKind, PipelineError, ScoreOutcome, ScoreRequest, run_score};
use ptmlink::progress::NoProgress;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

const R: f64 = 0.3;
const TOL: f64 = 1e-12;
const MAX_ITER: usize = 100_000;
const THRESHOLD: u32 = 400;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}
fn fx(rel: &str) -> PathBuf {
    root().join("tests/fixtures/calibration").join(rel)
}

fn copy_dir(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        let (a, b) = (e.path(), to.join(e.file_name()));
        if a.is_dir() {
            copy_dir(&a, &b);
        } else {
            std::fs::copy(&a, &b).unwrap();
        }
    }
}

fn provenance(version: &str, sha: &str) -> String {
    format!(
        r#"{{"source":"pypi-sdist","package":"kinase-library","version":"{version}","url":"https://example.invalid/invented.tar.gz","sha256":"{sha}","path":null,"retrieved":"2026-12-22"}}"#
    )
}

/// A `databases/` folder (a copy of the fake library) with an invented `provenance.json` next to it.
fn library(at: &Path, version: &str, sha: &str) -> PathBuf {
    copy_dir(
        &root().join("tests/fixtures/fake_kl"),
        &at.join("databases"),
    );
    std::fs::write(at.join("provenance.json"), provenance(version, sha)).unwrap();
    at.join("databases")
}

const SHA: &str = "abababababababababababababababababababababababababababababababab";

/// What a scoring run asks for.
#[derive(Clone)]
struct Run {
    omnipath: bool,
    string: bool,
    gate: bool,
    restart: f64,
    threshold: u32,
    parity: bool,
    calibration: Option<PathBuf>,
    omnipath_dir: PathBuf,
    library: Option<PathBuf>,
}

impl Run {
    fn full() -> Run {
        Run {
            omnipath: true,
            string: true,
            gate: true,
            restart: R,
            threshold: THRESHOLD,
            parity: true,
            calibration: None,
            omnipath_dir: fx("omnipath"),
            library: None,
        }
    }
}

struct Shared {
    dir: PathBuf,
    lib: PathBuf,
    cache: PathBuf,
    /// A links bundle with omnipath, string and gate (no calibration).
    links: PathBuf,
    /// `ptmlink calibrate` on `links` with the settings of `settings()`.
    cal: PathBuf,
}

fn shared() -> &'static Shared {
    static S: OnceLock<Shared> = OnceLock::new();
    S.get_or_init(|| {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("calibration-tests");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let lib = library(&dir.join("lib"), "9.9.9", SHA);
        let cache = dir.join("cache");
        let sh = Shared {
            links: dir.join("links"),
            cal: dir.join("cal"),
            dir,
            lib,
            cache,
        };
        score(&sh, &sh.links, &Run::full()).unwrap();
        calibrate(std::slice::from_ref(&sh.links), &sh.cal, settings()).unwrap();
        sh
    })
}

fn score(sh: &Shared, out: &Path, run: &Run) -> Result<ScoreOutcome, PipelineError> {
    run_score(&run_request(sh, out, run), &NoProgress)
}

fn run_request(sh: &Shared, out: &Path, run: &Run) -> ScoreRequest {
    let string = |f: &str| fx(&format!("string/{f}"));
    ScoreRequest {
        sites: fx("sites.csv"),
        sites_label: None,
        sequences: Some(fx("sequences.fasta")),
        sequences_label: None,
        library: Some(run.library.clone().unwrap_or_else(|| sh.lib.clone())),
        library_version: "1.8.0".into(),
        cache: Some(sh.cache.clone()),
        out: out.to_path_buf(),
        options: {
            let mut o = ptmlink::score::Options::default();
            o.parity = run.parity;
            o
        },
        csv: true,
        overwrite: false,
        verify: false,
        context: ContextOptions {
            omnipath: run.omnipath.then(|| run.omnipath_dir.clone()),
            string_links: run.string.then(|| string("9606.protein.links.v12.0.txt")),
            string_aliases: run.string.then(|| string("9606.protein.aliases.v12.0.txt")),
            string_threshold: run.string.then_some(run.threshold),
            string_known: None,
            rwr: Some(RwrParams::new(run.restart, TOL, MAX_ITER).unwrap()),
        },
        expressed: run.gate.then(|| fx("expressed.csv")),
        expressed_label: None,
        calibration: run.calibration.clone(),
    }
}

#[derive(Clone, Copy)]
struct Settings {
    seed: u64,
    isotonic: IsotonicMode,
    weighting: ClassWeighting,
}

fn settings() -> Settings {
    Settings {
        seed: 1,
        isotonic: IsotonicMode::Auto,
        weighting: ClassWeighting::None,
    }
}

fn calibrate_with(
    links: &[PathBuf],
    curated: &Path,
    out: &Path,
    s: Settings,
) -> Result<ptmlink::calibrate::run::CalibrateOutcome, PipelineError> {
    run_calibrate(
        &CalibrateRequest {
            links: links.to_vec(),
            curated: curated.to_path_buf(),
            out: out.to_path_buf(),
            folds: 3,
            inner_folds: 3,
            seed: s.seed,
            lambda: (0.01, 100.0, 5),
            percentile_clip: 0.001,
            weighting: s.weighting,
            isotonic: s.isotonic,
            overwrite: false,
            mask: None,
            allow_truncated: false,
        },
        &NoProgress,
    )
}

fn calibrate(
    links: &[PathBuf],
    out: &Path,
    s: Settings,
) -> Result<ptmlink::calibrate::run::CalibrateOutcome, PipelineError> {
    calibrate_with(links, &fx("curated.csv"), out, s)
}

fn json_of(p: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

fn fresh(name: &str) -> PathBuf {
    let p = shared().dir.join(name);
    let _ = std::fs::remove_dir_all(&p);
    p
}

// ---- reading bundles ---------------------------------------------------------------------------------------------

struct Link {
    site: String,
    enzyme: String,
    matrix: String,
    log2: Option<f64>,
    pct: Option<f64>,
    ctx: [Option<f64>; 4],
    gate: Option<bool>,
    prob: Option<f64>,
}

fn read_links(dir: &Path) -> Vec<Link> {
    let f = std::fs::File::open(dir.join("links.parquet")).unwrap();
    let mut out = Vec::new();
    for b in ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap()
    {
        let b = b.unwrap();
        let s = |n: &str| {
            b.column_by_name(n)
                .map(|c| c.as_any().downcast_ref::<StringArray>().unwrap().clone())
        };
        let fl = |n: &str| {
            b.column_by_name(n)
                .map(|c| c.as_any().downcast_ref::<Float64Array>().unwrap().clone())
        };
        let (site, enzyme, matrix) = (
            s("site_id").unwrap(),
            s("enzyme_id").unwrap(),
            s("matrix").unwrap(),
        );
        let (log2, pct) = (fl("log2_score").unwrap(), fl("percentile").unwrap());
        let ctx: Vec<Option<Float64Array>> = [
            "context_omnipath",
            "context_omnipath_dc",
            "context_string",
            "context_string_dc",
        ]
        .iter()
        .map(|n| fl(n))
        .collect();
        let gate = b
            .column_by_name("gate")
            .map(|c| c.as_any().downcast_ref::<BooleanArray>().unwrap().clone());
        let prob = fl("probability");
        for i in 0..b.num_rows() {
            let g = |a: &Float64Array| (!a.is_null(i)).then(|| a.value(i));
            let mut c = [None; 4];
            for (k, a) in ctx.iter().enumerate() {
                c[k] = a.as_ref().and_then(g);
            }
            out.push(Link {
                site: site.value(i).to_string(),
                enzyme: enzyme.value(i).to_string(),
                matrix: matrix.value(i).to_string(),
                log2: g(&log2),
                pct: g(&pct),
                ctx: c,
                gate: gate
                    .as_ref()
                    .and_then(|a| (!a.is_null(i)).then(|| a.value(i))),
                prob: prob.as_ref().and_then(g),
            });
        }
    }
    out
}

/// `(source, target, score, score_kind)` of every edge row.
fn read_edges(dir: &Path) -> Vec<(String, String, Option<f64>, String)> {
    let f = std::fs::File::open(dir.join("edges.parquet")).unwrap();
    let mut out = Vec::new();
    for b in ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap()
    {
        let b = b.unwrap();
        let s = |n: &str| {
            b.column_by_name(n)
                .unwrap()
                .as_any()
                .downcast_ref::<StringArray>()
                .unwrap()
                .clone()
        };
        let score = b
            .column_by_name("score")
            .unwrap()
            .as_any()
            .downcast_ref::<Float64Array>()
            .unwrap()
            .clone();
        let (src, tgt, kind) = (s("source_id"), s("target_id"), s("score_kind"));
        for i in 0..b.num_rows() {
            out.push((
                src.value(i).into(),
                tgt.value(i).into(),
                (!score.is_null(i)).then(|| score.value(i)),
                kind.value(i).into(),
            ));
        }
    }
    out
}

// ---- the independent recomputation -------------------------------------------------------------------------------

/// The probability from the numbers of `calibration.json` and the columns of a calibrated bundle, written out here.
fn recompute(doc: &Value, l: &Link) -> Option<f64> {
    let m = &doc["model"];
    let (pct, log2) = (l.pct?, l.log2?);
    let c = m["percentile_clip"].as_f64().unwrap();
    let q = (pct / 100.0).clamp(c, 1.0 - c);
    let mut eta = m["intercept"].as_f64().unwrap();
    for f in m["features"].as_array().unwrap() {
        let name = f["name"].as_str().unwrap();
        let x = match name {
            "logit_percentile" => (q / (1.0 - q)).ln(),
            "log2_score" => log2,
            "gate" => l.gate.map_or(0.0, |g| f64::from(u8::from(g))),
            "gate_missing" => f64::from(u8::from(l.gate.is_none())),
            n if n.starts_with("context_") || n.starts_with("missing_") => {
                let net = n.split_once('_').unwrap().1;
                let col = m["context"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|e| e["network"] == net)
                    .unwrap()["column"]
                    .as_str()
                    .unwrap();
                let slot = [
                    "context_omnipath",
                    "context_omnipath_dc",
                    "context_string",
                    "context_string_dc",
                ]
                .iter()
                .position(|c| *c == col)
                .unwrap();
                let v = l.ctx[slot];
                if n.starts_with("context_") {
                    v.unwrap_or(0.0)
                } else {
                    f64::from(u8::from(v.is_none()))
                }
            }
            other => panic!("unknown feature {other}"),
        };
        eta += f["coefficient"].as_f64().unwrap() * (x - f["mean"].as_f64().unwrap())
            / f["sd"].as_f64().unwrap();
    }
    let mut p = 1.0 / (1.0 + (-eta).exp());
    if m["isotonic"]["used"] == true {
        let b: Vec<[f64; 3]> = m["isotonic"]["blocks"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                [
                    x[0].as_f64().unwrap(),
                    x[1].as_f64().unwrap(),
                    x[2].as_f64().unwrap(),
                ]
            })
            .collect();
        p = if p <= b[0][0] {
            b[0][2]
        } else if p >= b[b.len() - 1][1] {
            b[b.len() - 1][2]
        } else {
            let i = b.iter().position(|k| k[1] >= p).unwrap();
            if p >= b[i][0] {
                b[i][2]
            } else {
                let prev = b[i - 1];
                prev[2] + (p - prev[1]) / (b[i][0] - prev[1]) * (b[i][2] - prev[2])
            }
        };
    }
    Some(p)
}

// ---- tests -------------------------------------------------------------------------------------------------------

#[test]
fn calibrate_writes_a_calibration_that_matches_its_schema() {
    let sh = shared();
    let doc = json_of(&sh.cal.join("calibration.json"));
    let schema = json_of(&root().join("schema/calibration.schema.json"));
    let v = jsonschema::validator_for(&schema).unwrap();
    let errors: Vec<String> = v
        .iter_errors(&doc)
        .map(|e| format!("{e} at {}", e.instance_path()))
        .collect();
    assert!(errors.is_empty(), "{errors:#?}");
    assert_eq!(doc["format"], "ptmlink-calibration/1");
    // what the spec lists: features, standardiser, coefficients, folds and metrics of both splits, versions, sha256s
    assert!(doc["model"]["features"].as_array().unwrap().len() >= 8);
    for split in ["kinase", "protein"] {
        assert_eq!(doc["folds"][split]["k"], 3);
        assert_eq!(doc["metrics"][split]["folds"].as_array().unwrap().len(), 3);
        assert!(doc["metrics"][split]["pooled"]["brier"].is_number());
        assert_eq!(
            doc["metrics"][split]["reliability"]
                .as_array()
                .unwrap()
                .len(),
            10
        );
    }
    assert_eq!(doc["requires"]["matrix"]["version"], "9.9.9");
    assert_eq!(doc["requires"]["matrix"]["sdist_sha256"], SHA);
    assert_eq!(doc["requires"]["rwr"]["restart"], R);
    assert_eq!(
        doc["requires"]["networks"]["string"]["string_threshold"],
        THRESHOLD
    );
    assert_eq!(doc["parameters"]["rwr"]["source"], "user");
    assert_eq!(doc["settings"]["lambda_grid"]["source"], "user");
    assert_eq!(doc["settings"]["percentile_clip"]["source"], "user");
    assert_eq!(
        doc["inputs"]["curated"]["sha256"].as_str().unwrap().len(),
        64
    );
    assert_eq!(
        doc["inputs"]["links_bundles"][0]["manifest_sha256"]
            .as_str()
            .unwrap()
            .len(),
        64
    );
    // the variant of each network was chosen inside every outer fold, and recorded
    for split in ["kinase", "protein"] {
        for f in doc["context_selection"]["folds_chosen"][split]
            .as_array()
            .unwrap()
        {
            assert!(f["context_variants"]["omnipath"].is_string() && f["lambda"].is_number());
        }
    }
    // the licence block
    let lic = &doc["licence"];
    assert_eq!(lic["licence"], "CC BY-NC-SA 3.0");
    let dois: Vec<&str> = lic["attribution"]["citations"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["doi"].as_str().unwrap())
        .collect();
    assert_eq!(
        dois,
        ["10.1038/s41586-022-05575-3", "10.1038/s41586-024-07407-y"]
    );
    assert!(lic["string"]["credit"].as_str().unwrap().contains("STRING"));
    assert!(
        lic["not_for_redistribution_inside_crate"]
            .as_str()
            .unwrap()
            .contains("not part of the BSD-3-Clause")
    );
    let res: BTreeMap<&str, &Value> = lic["curated_resources"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| (r["source_db"].as_str().unwrap(), r))
        .collect();
    assert_eq!(res["invdb"]["licences"], json!(["CC0-invented"]));
    assert_eq!(res["invdb2"]["licence_unknown"], true);
    assert!(
        !lic["warnings"].as_array().unwrap().is_empty(),
        "a resource without a licence is a warning"
    );
    // the report holds aggregates only
    let report = std::fs::read_to_string(sh.cal.join("report.md")).unwrap();
    assert!(report.contains("AUROC") && report.contains("closed-world"));
}

#[test]
fn the_curated_file_is_counted_row_by_row() {
    let doc = json_of(&shared().cal.join("calibration.json"));
    let c = &doc["inputs"]["curated"];
    // 62 pairs + 5 deliberate extras (predicted, bad accession, bad site, no resource, one duplicate)
    assert_eq!(c["rows_read"], 67);
    assert_eq!(c["pairs"], 62);
    assert_eq!(c["duplicates_merged"], 1);
    assert_eq!(c["skipped"]["not_curated"], 1);
    assert_eq!(c["skipped"]["no_source_db"], 1);
    assert_eq!(c["skipped"]["source_id_not_accession"], 1);
    assert_eq!(c["skipped"]["target_id_site_format"], 1);
    let d = &doc["data"];
    assert_eq!(d["rows"], 174);
    assert_eq!(d["positives"], 62);
    assert_eq!(d["negatives"], 112);
    assert_eq!(d["sites_without_positive"], 0);
    assert_eq!(d["curated_pairs"]["used_as_positive"], 62);
}

#[test]
fn probabilities_equal_an_independent_recomputation_from_the_json() {
    let sh = shared();
    let out = fresh("scored");
    let cal = sh.cal.join("calibration.json");
    let run = Run {
        calibration: Some(cal.clone()),
        ..Run::full()
    };
    let done = score(sh, &out, &run).unwrap();
    let doc = json_of(&cal);
    let links = read_links(&out);
    assert_eq!(links.len(), 174);
    let mut imputed = 0u64;
    for l in &links {
        let want = recompute(&doc, l).unwrap();
        let got = l.prob.unwrap();
        assert!((0.0..=1.0).contains(&got));
        assert!(
            (got - want).abs() < 1e-12,
            "{} {}: {got} vs {want}",
            l.site,
            l.matrix
        );
        if l.ctx[2].is_none() {
            imputed += 1;
        }
    }
    // the four links whose substrate is not in STRING used the recorded imputation, and said so
    assert_eq!(imputed, 4);
    let c = done.summary.calibration.as_ref().unwrap();
    assert_eq!(
        (c.links, c.with_probability, c.imputed["context_string"]),
        (174, 174, 4)
    );
    let m = json_of(&out.join("manifest.json"));
    assert_eq!(m["calibration"]["counts"]["imputed"]["context_string"], 4);
    assert_eq!(m["calibration"]["counts"]["with_probability"], 174);
    assert_eq!(
        m["calibration"]["sha256"],
        sha256(&std::fs::read(&cal).unwrap())
    );
    assert_eq!(m["edges"]["score_kind"], "probability");
    assert_eq!(m["calibration"]["licence"]["licence"], "CC BY-NC-SA 3.0");
    // the bundle still carries the Kinase Library licence per edge and in the manifest
    assert!(
        m["licences"]["licences"]
            .as_array()
            .unwrap()
            .iter()
            .any(|l| l == "CC BY-NC-SA 3.0")
    );
    assert!(
        m["licences"]["inputs"]
            .as_array()
            .unwrap()
            .iter()
            .any(|i| i["name"].as_str().unwrap().contains("invdb2"))
    );
    // edges: the probability of the best link of each pair
    assert_edges_are_the_best_links(&out, &links);
    assert!(check_bundle(&out).ok, "{:?}", check_bundle(&out).findings);
    // links.csv carries the column too
    let csv = std::fs::read_to_string(out.join("links.csv")).unwrap();
    assert!(csv.lines().next().unwrap().ends_with(",gate,probability"));
}

/// The edges are one per (enzyme, site): the link with the highest probability, ties to the higher log2 score, then to
/// the smaller matrix name, and the edge score is that probability. Written here, not taken from the code under test.
fn assert_edges_are_the_best_links(out: &Path, links: &[Link]) -> usize {
    let mut best: BTreeMap<(String, String), (f64, f64, String)> = BTreeMap::new();
    for l in links {
        let k = (l.enzyme.clone(), l.site.clone());
        let cand = (l.prob.unwrap(), l.log2.unwrap(), l.matrix.clone());
        let better = best.get(&k).is_none_or(|b| {
            cand.0 > b.0 || (cand.0 == b.0 && (cand.1 > b.1 || (cand.1 == b.1 && cand.2 < b.2)))
        });
        if better {
            best.insert(k, cand);
        }
    }
    let edges = read_edges(out);
    assert_eq!(edges.len(), best.len());
    for (s, t, score, kind) in &edges {
        assert_eq!(kind, "probability");
        assert_eq!(*score, Some(best[&(s.clone(), t.clone())].0));
    }
    links.len() - edges.len()
}

fn sha256(b: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(b);
    h.finalize().iter().map(|x| format!("{x:02x}")).collect()
}

#[test]
fn an_accession_with_two_matrices_gives_one_edge_per_pair_by_probability() {
    let sh = shared();
    // FAKB gets FAKA's accession (invented), so the 50 Ser/Thr sites have two links for Q0FAK1
    let lib = library(&sh.dir.join("lib-shared"), "9.9.9", SHA);
    let tsv = lib
        .parent()
        .unwrap()
        .join("databases/kinase_data/kinome_information.tsv");
    let text = std::fs::read_to_string(&tsv)
        .unwrap()
        .replace("Q0FAK2\tFAKB_HUMAN", "Q0FAK1\tFAKB_HUMAN");
    std::fs::write(&tsv, text).unwrap();
    let run = Run {
        library: Some(lib),
        ..Run::full()
    };
    let links = fresh("shared-links");
    score(sh, &links, &run).unwrap();
    let cal = fresh("shared-cal");
    calibrate(std::slice::from_ref(&links), &cal, settings()).unwrap();
    let out = fresh("shared-scored");
    let done = score(
        sh,
        &out,
        &Run {
            calibration: Some(cal.join("calibration.json")),
            ..run
        },
    )
    .unwrap();
    let collapsed = assert_edges_are_the_best_links(&out, &read_links(&out));
    assert_eq!(collapsed, 50);
    assert_eq!(done.summary.edges_collapsed, 50);
    assert!(check_bundle(&out).ok, "{:?}", check_bundle(&out).findings);
    let m = manifest_of(&out);
    assert!(
        m["edges"]["dedup_rule"]
            .as_str()
            .unwrap()
            .contains("highest probability")
    );
}

#[test]
fn the_same_seed_gives_the_same_bytes_except_the_date() {
    let sh = shared();
    let (a, b) = (fresh("det-a"), fresh("det-b"));
    calibrate(std::slice::from_ref(&sh.links), &a, settings()).unwrap();
    calibrate(std::slice::from_ref(&sh.links), &b, settings()).unwrap();
    let strip = |p: PathBuf| {
        let mut v = json_of(&p);
        let created = v["created"].as_str().unwrap().to_string();
        v["created"] = json!("");
        let _ = created;
        serde_json::to_string_pretty(&v).unwrap()
    };
    assert_eq!(
        strip(a.join("calibration.json")),
        strip(b.join("calibration.json"))
    );
    assert_eq!(
        strip(a.join("calibration.json")),
        strip(sh.cal.join("calibration.json"))
    );
    let rep = |p: PathBuf| {
        std::fs::read_to_string(p)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with("Format `"))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(rep(a.join("report.md")), rep(b.join("report.md")));
    // another seed changes the folds
    let c = fresh("det-c");
    calibrate(
        std::slice::from_ref(&sh.links),
        &c,
        Settings {
            seed: 2,
            ..settings()
        },
    )
    .unwrap();
    assert_ne!(
        strip(c.join("calibration.json")),
        strip(a.join("calibration.json"))
    );
}

#[test]
fn a_calibration_that_does_not_match_the_run_is_refused_and_every_difference_is_listed() {
    let sh = shared();
    let cal = sh.cal.join("calibration.json");
    let refused = |name: &str, run: Run| -> String {
        let e = score(
            sh,
            &fresh(name),
            &Run {
                calibration: Some(cal.clone()),
                ..run
            },
        )
        .unwrap_err();
        assert_eq!(e.kind, ErrorKind::Input, "{name}");
        assert!(!fresh(name).exists(), "{name}: nothing is written");
        e.message
    };
    // the sdist sha256
    let other = shared().dir.join("lib-sha");
    let lib = library(&other, "9.9.9", &"cd".repeat(32));
    let m = refused(
        "r-sha",
        Run {
            library: Some(lib),
            ..Run::full()
        },
    );
    assert!(
        m.contains("Kinase Library sdist sha256") && m.contains(SHA),
        "{m}"
    );
    // the version
    let lib = library(&shared().dir.join("lib-ver"), "9.9.8", SHA);
    let m = refused(
        "r-ver",
        Run {
            library: Some(lib),
            ..Run::full()
        },
    );
    assert!(
        m.contains(
            "Kinase Library version: the calibration was fitted on 9.9.9, this run has 9.9.8"
        ),
        "{m}"
    );
    // a network file
    let net = shared().dir.join("omni-changed");
    let _ = std::fs::remove_dir_all(&net);
    copy_dir(&fx("omnipath"), &net);
    let edges = std::fs::read_to_string(net.join("edges.csv")).unwrap();
    std::fs::write(net.join("edges.csv"), edges.replacen("0.5", "0.6", 1)).unwrap();
    let m = refused(
        "r-net",
        Run {
            omnipath_dir: net,
            ..Run::full()
        },
    );
    assert!(m.contains("network omnipath edges file sha256"), "{m}");
    // the feature set: no gate, no STRING, no network at all
    let m = refused(
        "r-gate",
        Run {
            gate: false,
            ..Run::full()
        },
    );
    assert!(m.contains("feature set (networks and gate): the calibration was fitted on [omnipath, string, gate], this run has [omnipath, string]"), "{m}");
    let m = refused(
        "r-str",
        Run {
            string: false,
            ..Run::full()
        },
    );
    assert!(
        m.contains("[omnipath, string, gate], this run has [omnipath, gate]"),
        "{m}"
    );
    // the walk parameters and the STRING threshold
    let m = refused(
        "r-rwr",
        Run {
            restart: 0.5,
            ..Run::full()
        },
    );
    assert!(
        m.contains("random walk parameters: the calibration was fitted on restart 0.3"),
        "{m}"
    );
    let m = refused(
        "r-thr",
        Run {
            threshold: 500,
            ..Run::full()
        },
    );
    assert!(
        m.contains("network string threshold: the calibration was fitted on 400, this run has 500"),
        "{m}"
    );
    // the scoring mode
    let m = refused(
        "r-parity",
        Run {
            parity: false,
            ..Run::full()
        },
    );
    assert!(m.contains("parity mode"), "{m}");
    // several differences are all listed, one per line
    let m = refused(
        "r-many",
        Run {
            gate: false,
            restart: 0.5,
            threshold: 500,
            ..Run::full()
        },
    );
    for needle in [
        "feature set",
        "random walk parameters",
        "network string threshold",
    ] {
        assert!(m.contains(needle), "{needle} missing from: {m}");
    }
    assert!(m.lines().count() >= 4);
}

#[test]
fn another_format_or_a_broken_file_is_refused() {
    let sh = shared();
    let tamper = |name: &str, f: &dyn Fn(&mut Value)| -> PipelineError {
        let mut doc = json_of(&sh.cal.join("calibration.json"));
        f(&mut doc);
        let p = sh.dir.join(format!("{name}.json"));
        std::fs::write(&p, serde_json::to_string(&doc).unwrap()).unwrap();
        score(
            sh,
            &fresh(name),
            &Run {
                calibration: Some(p),
                ..Run::full()
            },
        )
        .unwrap_err()
    };
    let e = tamper("t-format", &|d| {
        d["format"] = json!("ptmlink-calibration/2")
    });
    assert!(
        e.message.contains("ptmlink-calibration/2") && e.message.contains("is not supported"),
        "{}",
        e.message
    );
    // the links format the calibration was fitted on
    let e = tamper("t-links", &|d| {
        d["requires"]["links_format"] = json!("ptmlink-links/2")
    });
    assert!(e.message.contains("links format"), "{}", e.message);
    let e = tamper("t-feat", &|d| {
        d["model"]["features"].as_array_mut().unwrap().truncate(3)
    });
    assert!(e.message.contains("model.features"), "{}", e.message);
    let e = tamper("t-sd", &|d| d["model"]["features"][0]["sd"] = json!(0.0));
    assert!(e.message.contains("sd is not positive"), "{}", e.message);
    let p = sh.dir.join("not-json.json");
    std::fs::write(&p, "{").unwrap();
    let e = score(
        sh,
        &fresh("t-nj"),
        &Run {
            calibration: Some(p),
            ..Run::full()
        },
    )
    .unwrap_err();
    assert!(e.message.contains("not JSON"), "{}", e.message);
    let e = score(
        sh,
        &fresh("t-missing"),
        &Run {
            calibration: Some(sh.dir.join("nope.json")),
            ..Run::full()
        },
    )
    .unwrap_err();
    assert_eq!(e.kind, ErrorKind::Input);
}

#[test]
fn calibrate_refuses_bundles_that_were_made_differently_and_says_how() {
    let sh = shared();
    let other = fresh("links-omni-only");
    score(
        sh,
        &other,
        &Run {
            string: false,
            gate: false,
            ..Run::full()
        },
    )
    .unwrap();
    let e = calibrate(&[sh.links.clone(), other], &fresh("c-bad"), settings()).unwrap_err();
    assert!(
        e.message.contains("were not made the same way") && e.message.contains("feature set"),
        "{}",
        e.message
    );
    // a bundle that fails `check` is refused
    let broken = fresh("links-broken");
    copy_dir(&sh.links, &broken);
    std::fs::write(broken.join("links.csv"), "x").unwrap();
    let e = calibrate(&[broken], &fresh("c-broken"), settings()).unwrap_err();
    assert!(
        e.message.contains("does not pass `ptmlink check`"),
        "{}",
        e.message
    );
}

#[test]
fn calibrate_counts_sites_without_a_positive_and_refuses_no_positive_at_all() {
    let sh = shared();
    // only the pairs of the first twenty Ser/Thr sites are curated
    let text = std::fs::read_to_string(fx("curated.csv")).unwrap();
    let head: Vec<&str> = text.lines().take(21).collect();
    let p = sh.dir.join("curated-part.csv");
    std::fs::write(&p, head.join("\n") + "\n").unwrap();
    let out = fresh("c-part");
    let done = calibrate_with(std::slice::from_ref(&sh.links), &p, &out, settings()).unwrap();
    assert_eq!((done.sites_used, done.sites_without_positive), (20, 42));
    let doc = json_of(&out.join("calibration.json"));
    assert_eq!(doc["data"]["sites_without_positive"], 42);
    assert_eq!(doc["data"]["links_in_sites_without_positive"], 174 - 60);
    assert_eq!(doc["data"]["curated_pairs"]["in_file"], 20);
    // no link is curated
    let q = sh.dir.join("curated-none.csv");
    std::fs::write(&q, "source_id,target_id,evidence_class,source_db,reference\nQ0ZZZ1,Q0ZZZ1-S-1-phospho,curated,invdb,r\n").unwrap();
    let e = calibrate_with(
        std::slice::from_ref(&sh.links),
        &q,
        &fresh("c-none"),
        settings(),
    )
    .unwrap_err();
    assert!(
        e.message
            .contains("no link of the bundles is a curated pair"),
        "{}",
        e.message
    );
    // an output folder that is not empty
    let busy = fresh("c-busy");
    std::fs::create_dir_all(&busy).unwrap();
    std::fs::write(busy.join("x"), "1").unwrap();
    let e = calibrate(std::slice::from_ref(&sh.links), &busy, settings()).unwrap_err();
    assert!(e.message.contains("is not empty"), "{}", e.message);
    // too few kinases for the folds
    let e = run_calibrate(
        &CalibrateRequest {
            links: vec![sh.links.clone()],
            curated: fx("curated.csv"),
            out: fresh("c-folds"),
            folds: 9,
            inner_folds: 3,
            seed: 1,
            lambda: (0.01, 100.0, 5),
            percentile_clip: 0.001,
            weighting: ClassWeighting::None,
            isotonic: IsotonicMode::Auto,
            overwrite: false,
            mask: None,
            allow_truncated: false,
        },
        &NoProgress,
    )
    .unwrap_err();
    assert!(e.message.contains("cannot fill 9 folds"), "{}", e.message);
}

#[test]
fn an_isotonic_step_in_the_file_is_applied_as_recorded() {
    let sh = shared();
    let mut doc = json_of(&sh.cal.join("calibration.json"));
    // blocks by hand: flat, then a gap that is interpolated, then flat (the values are not a fit)
    doc["model"]["isotonic"] =
        json!({"used": true, "decision": {}, "blocks": [[0.0, 0.2, 0.1], [0.6, 1.0, 0.7]]});
    let p = sh.dir.join("with-isotonic.json");
    std::fs::write(&p, serde_json::to_string(&doc).unwrap()).unwrap();
    let out = fresh("scored-iso");
    score(
        sh,
        &out,
        &Run {
            calibration: Some(p),
            ..Run::full()
        },
    )
    .unwrap();
    let links = read_links(&out);
    let mut interpolated = 0;
    for l in &links {
        let got = l.prob.unwrap();
        assert!((got - recompute(&doc, l).unwrap()).abs() < 1e-12);
        assert!((0.1..=0.7).contains(&got));
        if got > 0.1 && got < 0.7 {
            interpolated += 1;
        }
    }
    assert!(interpolated > 0, "some link falls between the blocks");
    assert!(check_bundle(&out).ok);
}

// ---- check -------------------------------------------------------------------------------------------------------

fn calibrated_bundle(name: &str) -> PathBuf {
    let sh = shared();
    let out = fresh(name);
    score(
        sh,
        &out,
        &Run {
            calibration: Some(sh.cal.join("calibration.json")),
            ..Run::full()
        },
    )
    .unwrap();
    out
}

fn manifest_of(dir: &Path) -> Value {
    json_of(&dir.join("manifest.json"))
}

fn save_manifest(dir: &Path, m: &Value) {
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_string_pretty(m).unwrap(),
    )
    .unwrap();
}

fn refresh(dir: &Path, file: &str) {
    let bytes = std::fs::read(dir.join(file)).unwrap();
    let mut m = manifest_of(dir);
    for o in m["outputs"].as_array_mut().unwrap() {
        if o["file"] == file {
            o["bytes"] = json!(bytes.len());
            o["sha256"] = json!(sha256(&bytes));
        }
    }
    save_manifest(dir, &m);
}

fn edit_column(dir: &Path, file: &str, name: &str, f: impl Fn(&ArrayRef) -> ArrayRef) {
    let p = dir.join(file);
    let reader = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap())
        .unwrap()
        .build()
        .unwrap();
    let batches: Vec<RecordBatch> = reader.map(Result::unwrap).collect();
    let schema = batches[0].schema();
    let mut w =
        ArrowWriter::try_new(std::fs::File::create(&p).unwrap(), schema.clone(), None).unwrap();
    for b in &batches {
        let mut cols = b.columns().to_vec();
        let i = schema.index_of(name).unwrap();
        cols[i] = f(&cols[i]);
        w.write(&RecordBatch::try_new(schema.clone(), cols).unwrap())
            .unwrap();
    }
    w.close().unwrap();
    refresh(dir, file);
}

fn set_f64(i: usize, v: Option<f64>) -> impl Fn(&ArrayRef) -> ArrayRef {
    move |c| {
        let a = c.as_any().downcast_ref::<Float64Array>().unwrap();
        let all: Vec<Option<f64>> = (0..a.len())
            .map(|k| {
                if k == i {
                    v
                } else {
                    (!a.is_null(k)).then(|| a.value(k))
                }
            })
            .collect();
        Arc::new(Float64Array::from(all))
    }
}

fn codes(dir: &Path) -> Vec<&'static str> {
    check_bundle(dir)
        .findings
        .iter()
        .filter(|f| f.severity == ptmlink::io::Severity::Error)
        .map(|f| f.code)
        .collect()
}

type Change = (&'static str, Box<dyn Fn(&mut Value)>);

#[test]
fn check_accepts_a_calibrated_bundle_and_the_manifest_shape_agrees_with_the_schema() {
    let d = calibrated_bundle("chk-ok");
    let r = check_bundle(&d);
    assert!(r.ok, "{:?}", r.findings);
    let schema = json_of(&root().join("schema/manifest.schema.json"));
    let v = jsonschema::validator_for(&schema).unwrap();
    let good = manifest_of(&d);
    assert!(v.is_valid(&good) && ptmlink::io::check::manifest_errors(&good).is_empty());
    let changes: Vec<Change> = vec![
        (
            "extra key",
            Box::new(|m| m["calibration"]["surprise"] = json!(1)),
        ),
        (
            "missing licence",
            Box::new(|m| {
                m["calibration"].as_object_mut().unwrap().remove("licence");
            }),
        ),
        (
            "score_kind",
            Box::new(|m| m["calibration"]["score_kind"] = json!("percentile")),
        ),
        (
            "format",
            Box::new(|m| m["calibration"]["format"] = json!("x")),
        ),
        (
            "sha",
            Box::new(|m| m["calibration"]["sha256"] = json!("abc")),
        ),
        (
            "count",
            Box::new(|m| m["calibration"]["counts"]["null"] = json!(-1)),
        ),
        (
            "features",
            Box::new(|m| m["calibration"]["features"] = json!([1])),
        ),
    ];
    for (name, f) in changes {
        let mut m = good.clone();
        f(&mut m);
        assert_eq!(
            v.is_valid(&m),
            ptmlink::io::check::manifest_errors(&m).is_empty(),
            "{name}"
        );
        assert!(!v.is_valid(&m), "{name} must be refused");
    }
}

#[test]
fn check_refuses_a_calibrated_bundle_that_was_edited_and_rehashed() {
    // a probability outside 0 to 1
    let d = calibrated_bundle("chk-range");
    edit_column(&d, "links.parquet", "probability", set_f64(0, Some(1.5)));
    assert!(
        codes(&d).contains(&"links.values"),
        "{:?}",
        check_bundle(&d).findings
    );
    // a null probability where there is a percentile and a log2 score
    let d = calibrated_bundle("chk-null");
    edit_column(&d, "links.parquet", "probability", set_f64(0, None));
    assert!(
        codes(&d).contains(&"links.values"),
        "{:?}",
        check_bundle(&d).findings
    );
    // an edge score that is not the probability of the winning link
    let d = calibrated_bundle("chk-edge");
    edit_column(&d, "edges.parquet", "score", set_f64(0, Some(0.123456)));
    assert!(
        codes(&d).contains(&"edges.derivation"),
        "{:?}",
        check_bundle(&d).findings
    );
    // an edge score above 1
    let d = calibrated_bundle("chk-edge1");
    edit_column(&d, "edges.parquet", "score", set_f64(0, Some(7.0)));
    assert!(
        codes(&d).contains(&"edges.values"),
        "{:?}",
        check_bundle(&d).findings
    );
    // the score_kind of the edges
    let d = calibrated_bundle("chk-kind");
    edit_column(&d, "edges.parquet", "score_kind", |c| {
        Arc::new(StringArray::from(vec!["percentile"; c.len()]))
    });
    assert!(
        codes(&d).contains(&"edges.values"),
        "{:?}",
        check_bundle(&d).findings
    );
    // the manifest's score_kind and dedup rule
    let d = calibrated_bundle("chk-mkind");
    let mut m = manifest_of(&d);
    m["edges"]["score_kind"] = json!("percentile");
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"manifest.constants"),
        "{:?}",
        check_bundle(&d).findings
    );
    // counts of the calibration block
    let d = calibrated_bundle("chk-counts");
    let mut m = manifest_of(&d);
    m["calibration"]["counts"]["links"] = json!(1);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"counts.identity"),
        "{:?}",
        check_bundle(&d).findings
    );
    let d = calibrated_bundle("chk-nullcount");
    let mut m = manifest_of(&d);
    m["calibration"]["counts"]["null"] = json!(2);
    m["calibration"]["counts"]["with_probability"] = json!(172);
    m["calibration"]["counts"]["null_by_reason"] = json!({"no_percentile": 2});
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"counts.identity"),
        "{:?}",
        check_bundle(&d).findings
    );
    // the block removed while the column is still there
    let d = calibrated_bundle("chk-noblock");
    let mut m = manifest_of(&d);
    m.as_object_mut().unwrap().remove("calibration");
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"parquet.columns"),
        "{:?}",
        check_bundle(&d).findings
    );
}

#[test]
fn context_refuses_a_bundle_that_has_a_calibration() {
    let d = calibrated_bundle("ctx-parent");
    let e = ptmlink::pipeline::run_context(
        &ptmlink::pipeline::ContextRequest {
            bundle: d,
            out: fresh("ctx-out"),
            overwrite: false,
            context: ContextOptions {
                omnipath: Some(fx("omnipath")),
                rwr: Some(RwrParams::new(R, TOL, MAX_ITER).unwrap()),
                ..Default::default()
            },
        },
        &NoProgress,
    )
    .unwrap_err();
    assert!(e.message.contains("has a calibration"), "{}", e.message);
}

// ---- the model file read back ------------------------------------------------------------------------------------

#[test]
fn a_link_with_no_percentile_or_log2_has_no_probability_and_is_counted() {
    use ptmlink::calibrate::model::{Calibration, CalibrationCounts, LinkInput};
    let mut doc = json_of(&shared().cal.join("calibration.json"));
    // an isotonic step by hand: two blocks, 0 to 0.5 then 0.5 to 1 mapped to 0.2 and 0.8
    doc["model"]["isotonic"] =
        json!({"used": true, "decision": {}, "blocks": [[0.0, 0.5, 0.2], [0.6, 1.0, 0.8]]});
    let cal = Calibration::from_value(doc.clone(), "x.json".into(), "0".repeat(64)).unwrap();
    let mut counts = CalibrationCounts::default();
    let inp = |p: Option<f64>, l: Option<f64>| LinkInput {
        percentile: p,
        log2_score: l,
        context: [Some(0.1); 4],
        gate: Some(true),
    };
    assert_eq!(cal.probability(&inp(None, Some(1.0)), &mut counts), None);
    assert_eq!(cal.probability(&inp(Some(50.0), None), &mut counts), None);
    let p = cal
        .probability(&inp(Some(50.0), Some(1.0)), &mut counts)
        .unwrap();
    assert!((0.2..=0.8).contains(&p));
    assert_eq!(
        (
            counts.links,
            counts.with_probability,
            counts.null_by_reason["no_percentile"],
            counts.null_by_reason["no_log2_score"]
        ),
        (3, 1, 1, 1)
    );
    // the isotonic blocks must be valid
    doc["model"]["isotonic"]["blocks"] = json!([[0.0, 0.5, 0.9], [0.6, 1.0, 0.1]]);
    assert!(Calibration::from_value(doc, "x.json".into(), "0".repeat(64)).is_err());
}

// ---- the command line ----------------------------------------------------------------------------------------------

fn ptmlink() -> Command {
    Command::cargo_bin("ptmlink").unwrap()
}

#[test]
fn the_cli_calibrates_and_scores_with_the_calibration() {
    let sh = shared();
    let out = fresh("cli-cal");
    let o = ptmlink()
        .args(["calibrate", "--links"])
        .arg(&sh.links)
        .arg("--curated")
        .arg(fx("curated.csv"))
        .arg("--out")
        .arg(&out)
        .args([
            "--folds",
            "3",
            "--lambda-min",
            "0.01",
            "--lambda-max",
            "100",
            "--lambda-n",
            "5",
            "--percentile-clip",
            "0.001",
        ])
        .args(["--progress", "none"])
        .assert()
        .success();
    let text = String::from_utf8_lossy(&o.get_output().stdout).to_string();
    for needle in [
        "rows: 174 (62 positive, 112 negative)",
        "held out by kinase (3 folds): AUROC",
        "held out by protein (3 folds)",
        "CC BY-NC-SA 3.0",
        "closed-world",
    ] {
        assert!(text.contains(needle), "{needle:?} missing from:\n{text}");
    }
    // the same inputs and seed as the library run: the same model
    let (a, b) = (
        json_of(&out.join("calibration.json")),
        json_of(&sh.cal.join("calibration.json")),
    );
    assert_eq!(a["model"], b["model"]);
    assert_eq!(a["metrics"], b["metrics"]);
    // score with it
    let scored = fresh("cli-score");
    let s = ptmlink()
        .env("PTMLINK_CACHE", &sh.cache)
        .args(["score", "--sites"])
        .arg(fx("sites.csv"))
        .arg("--sequences")
        .arg(fx("sequences.fasta"))
        .arg("--library")
        .arg(&sh.lib)
        .arg("--out")
        .arg(&scored)
        .arg("--omnipath")
        .arg(fx("omnipath"))
        .arg("--string-links")
        .arg(fx("string/9606.protein.links.v12.0.txt"))
        .arg("--string-aliases")
        .arg(fx("string/9606.protein.aliases.v12.0.txt"))
        .args([
            "--string-threshold",
            "400",
            "--rwr-restart",
            "0.3",
            "--rwr-tol",
            "1e-12",
            "--rwr-max-iter",
            "100000",
        ])
        .arg("--expressed")
        .arg(fx("expressed.csv"))
        .arg("--calibration")
        .arg(out.join("calibration.json"))
        .args(["--progress", "none"])
        .assert()
        .success();
    let text = String::from_utf8_lossy(&s.get_output().stdout).to_string();
    assert!(
        text.contains("probability for 174 of 174 links")
            && text.contains("imputed context_string"),
        "{text}"
    );
    ptmlink().arg("check").arg(&scored).assert().success();
    // a mismatch is exit code 1 with the list on stderr
    let e = ptmlink()
        .env("PTMLINK_CACHE", &sh.cache)
        .args(["score", "--sites"])
        .arg(fx("sites.csv"))
        .arg("--sequences")
        .arg(fx("sequences.fasta"))
        .arg("--library")
        .arg(&sh.lib)
        .arg("--out")
        .arg(fresh("cli-refused"))
        .arg("--calibration")
        .arg(out.join("calibration.json"))
        .assert()
        .failure()
        .code(1);
    let err = String::from_utf8_lossy(&e.get_output().stderr).to_string();
    assert!(
        err.contains("does not match this run") && err.contains("feature set"),
        "{err}"
    );
}

#[test]
fn the_cli_has_no_defaults_for_the_grid_or_the_clip_and_reads_the_curated_file_strictly() {
    let sh = shared();
    let base = |out: &str| {
        let mut c = ptmlink();
        c.args(["calibrate", "--links"])
            .arg(&sh.links)
            .arg("--curated")
            .arg(fx("curated.csv"))
            .arg("--out")
            .arg(fresh(out));
        c
    };
    for missing in [
        "--lambda-min",
        "--lambda-max",
        "--lambda-n",
        "--percentile-clip",
    ] {
        let all = [
            ("--lambda-min", "0.01"),
            ("--lambda-max", "100"),
            ("--lambda-n", "5"),
            ("--percentile-clip", "0.001"),
        ];
        let mut c = base("cli-usage");
        for (k, v) in all {
            if k != missing {
                c.args([k, v]);
            }
        }
        let e = c.assert().failure().code(2);
        assert!(
            String::from_utf8_lossy(&e.get_output().stderr)
                .contains(missing.trim_start_matches("--")),
            "{missing}"
        );
    }
    let bad = sh.dir.join("curated-extra.csv");
    std::fs::write(&bad, "source_id,target_id,evidence_class,source_db,reference,score\nQ0FAK1,Q0P001-S-10-phospho,curated,invdb,r,0.5\n").unwrap();
    let e = ptmlink()
        .args(["calibrate", "--links"])
        .arg(&sh.links)
        .arg("--curated")
        .arg(&bad)
        .arg("--out")
        .arg(fresh("cli-extra"))
        .args([
            "--lambda-min",
            "0.01",
            "--lambda-max",
            "100",
            "--lambda-n",
            "5",
            "--percentile-clip",
            "0.001",
        ])
        .assert()
        .failure()
        .code(1);
    assert!(
        String::from_utf8_lossy(&e.get_output().stderr).contains("unknown column(s) [\"score\"]")
    );
}

// ---- --mask-curated: planted label leakage --------------------------------------------------------------------

/// An INVENTED ptmweave network in which the curated kinase-protein edges are planted (weight 1) and nothing else but
/// a ring over the proteins, so that `context(kinase, protein)` is high exactly for the curated pairs.
fn leaky_network(dir: &Path) {
    std::fs::create_dir_all(dir).unwrap();
    std::fs::copy(fx("omnipath/manifest.json"), dir.join("manifest.json")).unwrap();
    let curated = std::fs::read_to_string(fx("curated.csv")).unwrap();
    let mut edges: Vec<(String, String)> = Vec::new();
    let mut nodes: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
    for line in curated.lines().skip(1) {
        let cells: Vec<&str> = line.split(',').collect();
        if !cells[0].starts_with("Q0FAK") {
            continue;
        }
        let protein = cells[1].split('-').next().unwrap().to_string();
        let e = (cells[0].to_string(), protein);
        if !edges.contains(&e) {
            edges.push(e);
        }
    }
    for (a, b) in &edges {
        nodes.insert(a.clone());
        nodes.insert(b.clone());
    }
    let mut e = String::from(
        "source_id,target_id,edge_type,sign,score,evidence_class,source_db,db_version,reference,licence\n",
    );
    for (a, b) in &edges {
        e.push_str(&format!(
            "{a},{b},protein-protein,0,1.0,curated,invented,invented-1,,invented\n"
        ));
    }
    std::fs::write(dir.join("edges.csv"), e).unwrap();
    let mut n = String::from("id,kind,uniprot,gene,residue,position,ptm,in_input\n");
    for id in &nodes {
        n.push_str(&format!("{id},protein,{id},G{id},,,,True\n"));
    }
    std::fs::write(dir.join("nodes.csv"), n).unwrap();
}

fn mask_run(
    links: &Path,
    out: &Path,
    net: &Path,
    mode: Option<ptmlink::calibrate::mask::MaskMode>,
) -> Result<ptmlink::calibrate::run::CalibrateOutcome, PipelineError> {
    run_calibrate(
        &CalibrateRequest {
            links: vec![links.to_path_buf()],
            curated: fx("curated.csv"),
            out: out.to_path_buf(),
            folds: 3,
            inner_folds: 3,
            seed: 1,
            lambda: (0.01, 100.0, 5),
            percentile_clip: 0.001,
            weighting: ClassWeighting::None,
            isotonic: IsotonicMode::Off,
            overwrite: false,
            allow_truncated: false,
            mask: mode.map(|mode| ptmlink::calibrate::mask::MaskRequest {
                mode,
                context: ContextOptions {
                    omnipath: Some(net.to_path_buf()),
                    string_links: None,
                    string_aliases: None,
                    string_threshold: None,
                    string_known: None,
                    rwr: Some(RwrParams::new(R, TOL, MAX_ITER).unwrap()),
                },
            }),
        },
        &NoProgress,
    )
}

#[test]
fn masking_the_curated_edges_removes_the_planted_leakage() {
    use ptmlink::calibrate::mask::MaskMode;
    let sh = shared();
    let net = sh.dir.join("leaky-net");
    leaky_network(&net);
    let mut run = Run::full();
    run.string = false;
    run.gate = false;
    run.omnipath_dir = net.clone();
    let links = fresh("mask-links");
    score(sh, &links, &run).unwrap();
    // motif only: a bundle with no context at all
    let mut bare = Run::full();
    bare.omnipath = false;
    bare.string = false;
    bare.gate = false;
    let bare_links = fresh("mask-bare-links");
    // `rwr` is only allowed with a network: the bare run has none
    let mut req_bare = run_request(sh, &bare_links, &bare);
    req_bare.context = ContextOptions::default();
    run_score(&req_bare, &NoProgress).unwrap();

    let auprc =
        |o: &ptmlink::calibrate::run::CalibrateOutcome| o.kinase_split.pooled.auprc.unwrap();
    let base = auprc(&mask_run(&bare_links, &fresh("mask-cal-bare"), &net, None).unwrap());
    let leaky = auprc(&mask_run(&links, &fresh("mask-cal-off"), &net, None).unwrap());
    let held_dir = fresh("mask-cal-held");
    let held = mask_run(&links, &held_dir, &net, Some(MaskMode::HeldOut)).unwrap();
    let all = mask_run(&links, &fresh("mask-cal-all"), &net, Some(MaskMode::All)).unwrap();
    let (held, all) = (auprc(&held), auprc(&all));
    eprintln!(
        "AUPRC motif-only {base:.3}, leaky context {leaky:.3}, held-out mask {held:.3}, all mask {all:.3}"
    );
    assert!(
        leaky > base + 0.2,
        "the planted edges must make the context informative: {leaky} vs motif only {base}"
    );
    // the gain over the motif-only model disappears (at most a third of it is left) when the edges are masked
    for (name, v) in [("held-out", held), ("all", all)] {
        assert!(
            v - base < (leaky - base) / 3.0,
            "{name}: AUPRC {v} keeps too much of the planted gain ({leaky} vs motif only {base})"
        );
    }
    // the mask is recorded, with what it did
    let doc = json_of(&held_dir.join("calibration.json"));
    assert_eq!(doc["mask"]["mode"], "held-out");
    let folds = doc["mask"]["folds"]["kinase"].as_array().unwrap();
    assert_eq!(folds.len(), 3);
    assert!(
        folds
            .iter()
            .all(|f| f["edges_removed"].as_u64().unwrap() > 0)
    );
    let off = json_of(&sh.cal.join("calibration.json"));
    assert_eq!(off["mask"]["mode"], "off");
    assert!(
        off["mask"]["label_leakage"]
            .as_str()
            .unwrap()
            .contains("not clean estimates")
    );
}

#[test]
fn masking_with_other_network_files_than_the_bundles_is_refused() {
    use ptmlink::calibrate::mask::MaskMode;
    let sh = shared();
    let net = sh.dir.join("leaky-net-2");
    leaky_network(&net);
    let mut run = Run::full();
    run.string = false;
    run.gate = false;
    run.omnipath_dir = net;
    let links = fresh("mask2-links");
    score(sh, &links, &run).unwrap();
    // the fixture network is not the one that made the bundle
    let e = mask_run(
        &links,
        &fresh("mask2-cal"),
        &fx("omnipath"),
        Some(MaskMode::All),
    )
    .unwrap_err();
    assert!(
        e.to_string()
            .contains("not the one the bundles were made with"),
        "{e}"
    );
    // no network given for a bundle that has context
    let mut req_net = fx("omnipath");
    req_net.push("missing");
    let e = mask_run(&links, &fresh("mask2-cal-b"), &req_net, Some(MaskMode::All)).unwrap_err();
    assert!(!e.to_string().is_empty());
}

// ---- truncated bundles (review F89, I2) ------------------------------------------------------------------------

#[test]
fn calibrate_refuses_bundles_scored_with_a_percentile_cut_or_top_k_unless_allowed_and_records_it() {
    let sh = shared();
    for (name, cut) in [
        ("topk", (None, Some(2usize))),
        ("minpct", (Some(40.0), None)),
    ] {
        let links = fresh(&format!("trunc-{name}"));
        let mut req = run_request(sh, &links, &Run::full());
        req.options.min_percentile = cut.0;
        req.options.top_k = cut.1;
        run_score(&req, &NoProgress).unwrap();
        let m = json_of(&links.join("manifest.json"));
        assert!(
            m["counts"]["links"]["dropped"]["total"].as_u64().unwrap() > 0,
            "{name}: the cut must drop links for this test"
        );
        let e = calibrate(
            std::slice::from_ref(&links),
            &fresh(&format!("trunc-cal-{name}")),
            settings(),
        )
        .unwrap_err();
        let text = e.to_string();
        assert!(text.contains("truncated"), "{name}: {text}");
        assert!(
            e.hint
                .as_deref()
                .unwrap_or("")
                .contains("--allow-truncated"),
            "{name}: {e:?}"
        );
        // allowed: it runs, and the calibration says so
        let out = fresh(&format!("trunc-ok-{name}"));
        let mut r = plain_request(std::slice::from_ref(&links), &out);
        r.allow_truncated = true;
        run_calibrate(&r, &NoProgress).unwrap();
        let doc = json_of(&out.join("calibration.json"));
        assert_eq!(doc["settings"]["allow_truncated"], true);
        let t = doc["data"]["truncated_bundles"].as_array().unwrap();
        assert_eq!(t.len(), 1);
        assert!(t[0]["dropped_total"].as_u64().unwrap() > 0);
        // not allowed (the default) and complete: nothing recorded as truncated
        let plain = json_of(&sh.cal.join("calibration.json"));
        assert_eq!(plain["settings"]["allow_truncated"], false);
        assert!(
            plain["data"]["truncated_bundles"]
                .as_array()
                .unwrap()
                .is_empty()
        );
    }
}

fn plain_request(links: &[PathBuf], out: &Path) -> CalibrateRequest {
    CalibrateRequest {
        links: links.to_vec(),
        curated: fx("curated.csv"),
        out: out.to_path_buf(),
        folds: 3,
        inner_folds: 3,
        seed: 1,
        lambda: (0.01, 100.0, 5),
        percentile_clip: 0.001,
        weighting: ClassWeighting::None,
        isotonic: IsotonicMode::Off,
        overwrite: false,
        mask: None,
        allow_truncated: false,
    }
}

// ---- an unknown curated licence forbids redistribution (review F89, I4) -----------------------------------------

#[test]
fn an_unknown_curated_licence_sets_no_redistribution_and_check_expects_it() {
    let sh = shared();
    // the fixture's `invdb2` rows give no licence
    let cal = json_of(&sh.cal.join("calibration.json"));
    assert_eq!(cal["licence"]["no_redistribution"], true);
    let bundle = calibrated_bundle("unknown-licence");
    let mut m = manifest_of(&bundle);
    assert_eq!(
        m["licences"]["no_redistribution"], true,
        "an unknown curated licence must set the flag"
    );
    assert!(check_bundle(&bundle).ok);
    // re-hashed tamper: the flag set back to false must be caught
    m["licences"]["no_redistribution"] = json!(false);
    save_manifest(&bundle, &m);
    assert!(!check_bundle(&bundle).ok);

    // every resource with a licence: the flag is false and the bundle is consistent
    let curated = std::fs::read_to_string(fx("curated.csv"))
        .unwrap()
        .replace(",invdb2,,", ",invdb2,CC0-invented,");
    let curated_path = sh.dir.join("curated-all-licensed.csv");
    std::fs::write(&curated_path, curated).unwrap();
    let out = fresh("licensed-cal");
    calibrate_with(
        std::slice::from_ref(&sh.links),
        &curated_path,
        &out,
        settings(),
    )
    .unwrap();
    let doc = json_of(&out.join("calibration.json"));
    assert_eq!(
        doc["licence"]["no_redistribution"], false,
        "{}",
        doc["licence"]["curated_resources"]
    );
    let scored = fresh("licensed-scored");
    score(
        sh,
        &scored,
        &Run {
            calibration: Some(out.join("calibration.json")),
            ..Run::full()
        },
    )
    .unwrap();
    assert_eq!(manifest_of(&scored)["licences"]["no_redistribution"], false);
    assert!(check_bundle(&scored).ok);
}

// ---- the tampering that `check` used to miss (review F89, M2) ----------------------------------------------------

#[test]
fn check_catches_a_tampered_imputed_count_feature_list_walk_parameter_and_calibration_hash() {
    let sh = shared();
    let cal_file = sh.cal.join("calibration.json");
    // the untouched bundle is fine, with and without the calibration file
    let d = calibrated_bundle("chk-m2-ok");
    assert!(check_bundle(&d).ok, "{:?}", check_bundle(&d).findings);
    assert!(
        ptmlink::io::check_bundle_against(&d, Some(&cal_file)).ok,
        "{:?}",
        ptmlink::io::check_bundle_against(&d, Some(&cal_file)).findings
    );
    let n_imputed = manifest_of(&d)["calibration"]["counts"]["imputed"]["context_string"]
        .as_u64()
        .expect("the fixture imputes the STRING context of some links");

    // calibration.counts.imputed: one more link than the links.parquet shows
    let d = calibrated_bundle("chk-m2-imputed");
    let mut m = manifest_of(&d);
    m["calibration"]["counts"]["imputed"]["context_string"] = json!(n_imputed + 1);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"counts.identity"),
        "{:?}",
        check_bundle(&d).findings
    );
    // links_with_imputation
    let d = calibrated_bundle("chk-m2-withimp");
    let mut m = manifest_of(&d);
    let w = m["calibration"]["counts"]["links_with_imputation"]
        .as_u64()
        .unwrap();
    m["calibration"]["counts"]["links_with_imputation"] = json!(w + 1);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"counts.identity"),
        "{:?}",
        check_bundle(&d).findings
    );

    // calibration.features: reversed, or one dropped
    let d = calibrated_bundle("chk-m2-features");
    let mut m = manifest_of(&d);
    let mut f: Vec<Value> = m["calibration"]["features"].as_array().unwrap().clone();
    f.reverse();
    m["calibration"]["features"] = json!(f);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"calibration.features"),
        "{:?}",
        check_bundle(&d).findings
    );

    // context.rwr.restart: the calibration was applied, and it records the walk it was fitted with
    let d = calibrated_bundle("chk-m2-restart");
    let mut m = manifest_of(&d);
    m["context"]["rwr"]["restart"] = json!(0.4);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"calibration.context"),
        "{:?}",
        check_bundle(&d).findings
    );
    // ... and the STRING threshold and a network file hash too
    let d = calibrated_bundle("chk-m2-threshold");
    let mut m = manifest_of(&d);
    m["context"]["networks"]["string"]["threshold"] = json!(401);
    save_manifest(&d, &m);
    assert!(
        codes(&d).contains(&"calibration.context"),
        "{:?}",
        check_bundle(&d).findings
    );

    // calibration.sha256: only checkable against the file, which `check --calibration FILE` reads
    let d = calibrated_bundle("chk-m2-sha");
    let mut m = manifest_of(&d);
    m["calibration"]["sha256"] = json!("0".repeat(64));
    save_manifest(&d, &m);
    assert!(
        check_bundle(&d).ok,
        "without the file the hash cannot be compared (that is what --calibration is for)"
    );
    let r = ptmlink::io::check_bundle_against(&d, Some(&cal_file));
    assert!(
        !r.ok && r.findings.iter().any(|f| f.code == "calibration.file"),
        "{:?}",
        r.findings
    );
    // the features of the manifest against the file's
    let d = calibrated_bundle("chk-m2-file-features");
    let mut m = manifest_of(&d);
    m["calibration"]["features"] = json!(["logit_percentile", "log2_score"]);
    save_manifest(&d, &m);
    let r = ptmlink::io::check_bundle_against(&d, Some(&cal_file));
    assert!(
        r.findings.iter().any(|f| f.code == "calibration.file"),
        "{:?}",
        r.findings
    );
}

// ---- deterministic parallelism (review F89, M6) ------------------------------------------------------------------

fn without_created(p: &Path) -> String {
    let mut v = json_of(p);
    v["created"] = json!("-");
    serde_json::to_string_pretty(&v).unwrap()
}

#[test]
fn calibration_json_is_byte_identical_for_one_and_four_threads() {
    let sh = shared();
    let run = |threads: usize, name: &str| {
        let out = fresh(name);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| calibrate(std::slice::from_ref(&sh.links), &out, settings()).unwrap());
        without_created(&out.join("calibration.json"))
    };
    let one = run(1, "par-1");
    let four = run(4, "par-4");
    assert_eq!(
        one, four,
        "the calibration must not depend on the number of threads"
    );
    // and it is the one the shared (default-pool) run wrote
    assert_eq!(one, without_created(&sh.cal.join("calibration.json")));
}

// ---- minor fixes (review F89) ------------------------------------------------------------------------------------

#[test]
fn a_different_tolerance_or_iteration_limit_is_not_a_mismatch_but_a_different_restart_is() {
    use ptmlink::calibrate::facts::{RunFacts, mismatches};
    let sh = shared();
    let m = manifest_of(&sh.links);
    let base = RunFacts::from_manifest(&m);
    let mut other = base.clone();
    let mut r = other.rwr.unwrap();
    r.tol *= 10.0;
    r.max_iter += 1;
    other.rwr = Some(r);
    assert_eq!(mismatches(&base, &other), Vec::<String>::new());
    r.restart += 0.1;
    other.rwr = Some(r);
    let d = mismatches(&base, &other);
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(
        d[0].contains("random walk parameters") && d[0].contains("restart"),
        "{d:?}"
    );
}

#[test]
fn the_isotonic_step_never_gives_exactly_zero_or_one_and_says_so() {
    use ptmlink::calibrate::Isotonic;
    // separable data: pure PAV has blocks 0 and 1
    let x: Vec<f64> = (0..10).map(f64::from).collect();
    let y: Vec<bool> = (0..10).map(|i| i >= 5).collect();
    let pure = Isotonic::fit(&x, &y).unwrap();
    assert_eq!((pure.predict(0.0), pure.predict(9.0)), (0.0, 1.0));
    let b = Isotonic::fit_bounded(&x, &y).unwrap();
    let (lo, hi) = Isotonic::bounds(10);
    assert_eq!((lo, hi), (1.0 / 12.0, 11.0 / 12.0));
    assert_eq!((b.predict(0.0), b.predict(9.0)), (lo, hi));
    assert!(
        b.blocks().windows(2).all(|w| w[0].2 <= w[1].2),
        "still monotone"
    );
    // a calibration that used the step records its bounds
    let sh = shared();
    let out = fresh("iso-bounds");
    let mut r = plain_request(std::slice::from_ref(&sh.links), &out);
    r.isotonic = IsotonicMode::Auto;
    run_calibrate(&r, &NoProgress).unwrap();
    let doc = json_of(&out.join("calibration.json"));
    if doc["model"]["isotonic"]["used"] == true {
        let (lo, hi) = (
            doc["model"]["isotonic"]["value_bounds"]["lo"]
                .as_f64()
                .unwrap(),
            doc["model"]["isotonic"]["value_bounds"]["hi"]
                .as_f64()
                .unwrap(),
        );
        assert!(
            doc["model"]["isotonic"]["blocks"]
                .as_array()
                .unwrap()
                .iter()
                .all(|b| {
                    let v = b[2].as_f64().unwrap();
                    v >= lo && v <= hi
                })
        );
    }
}
