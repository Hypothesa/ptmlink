//! The harness from a real links bundle, end to end, on the INVENTED fixtures of the repository (the fake Kinase
//! Library `tests/fixtures/fake_kl`, invented sequences, networks, expressed list and curated pairs in
//! `tests/fixtures/calibration`). No Kinase Library value is involved; nothing uses the network.

mod common;
use assert_cmd::Command;
use common::repo;
use ptmlink::calibrate::bundles::Collector;
use ptmlink::calibrate::curated::read_curated;
use ptmlink::context::{ContextOptions, ContextTable, KinaseSet, RwrParams, read_ptmweave_network};
use ptmlink::ids::Accession;
use ptmlink::pipeline::{ScoreRequest, run_score};
use ptmlink::progress::NoProgress;
use ptmlink_bench::context::row_context;
use ptmlink_bench::invented::pynetworkin_file;
use ptmlink_bench::results::check_aggregates_only;
use ptmlink_bench::table::Table;
use serde_json::Value;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

fn fx(rel: &str) -> PathBuf {
    repo().join("tests/fixtures/calibration").join(rel)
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

const SHA: &str = "abababababababababababababababababababababababababababababababab";

/// A links bundle (no context, no gate) made by `run_score` from the invented fixtures.
fn bundle() -> &'static (PathBuf, PathBuf) {
    static B: OnceLock<(PathBuf, PathBuf)> = OnceLock::new();
    B.get_or_init(|| {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("bench-e2e");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let lib = dir.join("lib");
        copy_dir(&repo().join("tests/fixtures/fake_kl"), &lib.join("databases"));
        std::fs::write(
            lib.join("provenance.json"),
            format!(
                r#"{{"source":"pypi-sdist","package":"kinase-library","version":"9.9.9","url":"https://example.invalid/invented.tar.gz","sha256":"{SHA}","path":null,"retrieved":"2026-12-22"}}"#
            ),
        )
        .unwrap();
        let links = dir.join("links");
        let mut options = ptmlink::score::Options::default();
        options.parity = true;
        run_score(
            &ScoreRequest {
                sites: fx("sites.csv"),
                sites_label: None,
                sequences: Some(fx("sequences.fasta")),
                sequences_label: None,
                library: Some(lib.join("databases")),
                library_version: "1.8.0".into(),
                cache: Some(dir.join("cache")),
                out: links.clone(),
                options,
                csv: false,
                overwrite: false,
                verify: false,
                context: ContextOptions::default(),
                expressed: None,
                expressed_label: None,
                calibration: None,
            },
            &NoProgress,
        )
        .unwrap();
        (dir, links)
    })
}

#[test]
fn the_rows_are_those_of_ptmlink_calibrate() {
    let (_, links) = bundle();
    let curated = read_curated(&fx("curated.csv")).unwrap();
    let (t, infos) = Table::from_bundles(&[links.as_path()], &curated).unwrap();
    assert_eq!(infos.len(), 1);
    let mut c = Collector::new();
    c.add_bundle(links, false, false, &curated).unwrap();
    let c = c.finish();
    assert_eq!(t.n(), c.rows.len());
    assert_eq!(t.stats.positives, c.stats.positives);
    assert_eq!(t.stats.negatives, c.stats.negatives);
    assert_eq!(t.stats.sites_used, c.stats.sites_used);
    assert_eq!(
        t.stats.sites_without_positive,
        c.stats.sites_without_positive
    );
    assert_eq!(t.stats.curated_pairs_used as usize, c.curated_used.len());
    assert_eq!(t.kinases, c.kinases);
    assert_eq!(t.proteins, c.proteins);
    for i in 0..t.n() {
        assert_eq!(t.label[i], c.rows[i].label);
        assert_eq!(t.kinase[i], c.rows[i].kinase);
        assert_eq!(t.protein[i], c.rows[i].protein);
        assert_eq!(t.percentile[i], c.rows[i].percentile);
    }
    // the genes of the fake kinome are kept for the pynetworkin mapping
    assert!(t.kinase_gene.iter().all(Option::is_some));
    assert!(t.stats.positives > 0 && t.stats.negatives > 0);
}

#[test]
fn context_of_a_row_is_what_ptmlink_score_computes() {
    let (_, links) = bundle();
    let curated = read_curated(&fx("curated.csv")).unwrap();
    let (t, _) = Table::from_bundles(&[links.as_path()], &curated).unwrap();
    let graph = read_ptmweave_network(&fx("omnipath")).unwrap();
    let params = RwrParams::new(0.3, 1e-12, 100_000).unwrap();
    let mine = row_context(&graph, &t, &params);
    let kinases = KinaseSet::new(t.kinases.iter().map(|k| Some(k.as_str())));
    let table = ContextTable::build(
        &ContextOptions {
            omnipath: Some(fx("omnipath")),
            string_links: None,
            string_aliases: None,
            string_threshold: None,
            string_known: None,
            rwr: Some(params),
        },
        &kinases,
        &BTreeSet::new(),
        &NoProgress,
    )
    .unwrap();
    let mut counts = table.counts();
    let mut with = 0;
    for i in 0..t.n() {
        let sub = Accession::parse(&t.proteins[t.protein[i] as usize]).ok();
        let got = table.link(
            &mut counts,
            Some(&t.kinases[t.kinase[i] as usize]),
            sub.as_ref(),
        );
        let (raw, dc) = (mine.raw[i], mine.dc[i]);
        assert_eq!(
            got[0].unwrap_or(f64::NAN).to_bits(),
            raw.to_bits(),
            "row {i} raw"
        );
        assert_eq!(
            got[1].unwrap_or(f64::NAN).to_bits(),
            dc.to_bits(),
            "row {i} dc"
        );
        with += usize::from(got[0].is_some());
    }
    assert!(with > 0, "the invented network must reach some rows");
    assert_eq!(with as u64, mine.counts.rows_with_context);
}

fn bench(out: &Path) -> Command {
    let (_, links) = bundle();
    let mut c = Command::cargo_bin("ptmlink-bench").unwrap();
    c.arg("--links").arg(links);
    c.arg("--curated").arg(fx("curated.csv"));
    c.arg("--omnipath").arg(fx("omnipath"));
    c.arg("--string-links")
        .arg(fx("string/9606.protein.links.v12.0.txt"));
    c.arg("--string-aliases")
        .arg(fx("string/9606.protein.aliases.v12.0.txt"));
    c.arg("--expression").arg(fx("expressed.csv"));
    c.args([
        "--r-grid",
        "0.2,0.5",
        "--tol",
        "1e-10",
        "--max-iter",
        "10000",
    ]);
    c.args(["--string-threshold-grid", "300,600"]);
    c.args([
        "--lambda-min",
        "0.01",
        "--lambda-max",
        "10",
        "--lambda-n",
        "4",
    ]);
    c.args(["--percentile-clip", "0.001", "--coverage-threshold", "0.3"]);
    c.args(["--folds", "2", "--inner-folds", "2", "--seed", "1"]);
    c.arg("--out").arg(out);
    c.arg("--report").arg(out.join("report.md"));
    c
}

#[test]
fn cli_runs_every_arm_end_to_end_with_pynetworkin() {
    let (dir, links) = bundle();
    let out = dir.join("run-all");
    let _ = std::fs::remove_dir_all(&out);
    let local = dir.join("local-all");
    let _ = std::fs::remove_dir_all(&local);
    // an INVENTED pynetworkin file of the verified shape, for the genes of the fake kinome
    let curated = read_curated(&fx("curated.csv")).unwrap();
    let (t, _) = Table::from_bundles(&[links.as_path()], &curated).unwrap();
    let pyn = dir.join("pyn.tsv");
    std::fs::write(&pyn, pynetworkin_file(&t, 5, true)).unwrap();
    let mut c = bench(&out);
    c.arg("--pynetworkin").arg(&pyn);
    c.args(["--pynetworkin-threshold", "0.1", "--pairs-arm", "A4"]);
    c.arg("--local-dir").arg(&local);
    c.arg("--kinome-dir")
        .arg(repo().join("tests/fixtures/fake_kl"));
    c.assert().success();

    let doc: Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("results.json")).unwrap()).unwrap();
    check_aggregates_only(&doc).unwrap();
    assert_eq!(doc["format"], "ptmlink-bench-results/1");
    let ids: Vec<&str> = doc["arms"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| a["id"].as_str().unwrap())
        .collect();
    assert_eq!(ids, ["A1", "A2", "A3", "A4", "A5"]);
    assert!(doc["arms_not_run"].as_array().unwrap().is_empty());
    assert_eq!(doc["a6"]["id"], "A6");
    // every input has a sha256, and the versions and thread count are recorded
    for f in doc["inputs"]["files"].as_array().unwrap() {
        if f["role"] != "links bundle" {
            assert_eq!(f["sha256"].as_str().unwrap().len(), 64, "{f}");
        }
    }
    assert!(doc["inputs"]["software"]["ptmlink"].is_string());
    assert!(doc["threads"].as_u64().unwrap() >= 1);
    assert!(doc["timings"]["total_seconds"].is_number());
    // families from the kinome table (the invented FAKFAMS)
    assert!(
        doc["data"]["family"]["source"]
            .as_str()
            .unwrap()
            .contains("kinome")
    );
    // pynetworkin: counts, and the local list is outside the results
    let p = &doc["pynetworkin"];
    assert!(
        p["format_verified_against"]
            .as_str()
            .unwrap()
            .contains("39f012f")
    );
    assert!(p["pairs_mapped"].as_u64().unwrap() > 0);
    let pairs = p["pair_comparison"]["pairs"].as_object().unwrap();
    let total: u64 = pairs.values().map(|v| v["pairs"].as_u64().unwrap()).sum();
    assert!(total > 0);
    let list = local.join("pynetworkin_only_pairs_run-all.tsv");
    let text = std::fs::read_to_string(&list).unwrap();
    assert!(text.starts_with("kinase_uniprot\tsite_id\t"));
    let n_only = pairs
        .get("only_pynetworkin")
        .map_or(0, |v| v["pairs"].as_u64().unwrap()) as usize;
    assert_eq!(text.lines().count() - 1, n_only);
    assert!(!out.join("pynetworkin_only_pairs_run-all.tsv").exists());
    assert!(
        !std::fs::read_to_string(out.join("results.json"))
            .unwrap()
            .contains("-S-"),
        "a site id is in the results"
    );
    // the report was generated and says what it is
    let report = std::fs::read_to_string(out.join("report.md")).unwrap();
    assert!(report.contains("Closed-world caveat") && report.contains("pynetworkin (A6)"));
    assert!(out.join("run.log").exists());
}

/// The arguments of a complete run, without the option `drop` and its value.
fn args_without(out: &Path, drop: &str) -> Command {
    let all: Vec<String> = bench(out)
        .get_args()
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    let mut cmd = Command::cargo_bin("ptmlink-bench").unwrap();
    let mut skip = false;
    for a in &all {
        if skip {
            skip = false;
        } else if a == drop {
            skip = true;
        } else {
            cmd.arg(a);
        }
    }
    cmd
}

#[test]
fn cli_refuses_to_guess_a_modelling_choice() {
    let (dir, _) = bundle();
    let out = dir.join("run-refused");
    let _ = std::fs::remove_dir_all(&out);
    args_without(&out, "--r-grid")
        .assert()
        .failure()
        .stderr(predicates::str::contains("--r-grid is required"));
    args_without(&out, "--string-threshold-grid")
        .assert()
        .failure()
        .stderr(predicates::str::contains(
            "--string-threshold-grid is required",
        ));
    args_without(&out, "--tol")
        .assert()
        .failure()
        .stderr(predicates::str::contains(
            "--tol and --max-iter are required",
        ));
    for opt in [
        "--lambda-min",
        "--lambda-max",
        "--lambda-n",
        "--percentile-clip",
        "--coverage-threshold",
    ] {
        args_without(&out, opt).assert().failure();
    }
    assert!(
        !out.join("results.json").exists(),
        "nothing is written on a refusal"
    );
}

#[test]
fn help_documents_the_arms_and_the_required_choices() {
    let o = Command::cargo_bin("ptmlink-bench")
        .unwrap()
        .arg("--help")
        .output()
        .unwrap();
    let t = String::from_utf8_lossy(&o.stdout);
    for needle in [
        "A1 motif only",
        "--r-grid",
        "--string-threshold-grid",
        "--lambda-min",
        "--percentile-clip",
        "--coverage-threshold",
        "--pynetworkin",
        "--local-dir",
        "no default grid",
        "aggregates only",
    ] {
        assert!(t.contains(needle), "--help does not mention {needle}:\n{t}");
    }
}
