//! The harness on INVENTED data: leakage, determinism, the planted-signal discrimination, the aggregates-only
//! document, and the agreement with the library's own `cross_validate_select`. No Kinase Library, STRING, OmniPath,
//! curated-pair or pynetworkin value is involved; the data come from `ptmlink_bench::invented` (seeded).

mod common;
use common::*;
use ptmlink::calibrate::metrics::equal_width_edges;
use ptmlink::calibrate::{
    CvConfig, FitOptions, Grouping, LambdaGrid, build_dataset, cross_validate_select,
};
use ptmlink_bench::arms::{ArmId, Variant, candidates, dataset};
use ptmlink_bench::context::row_context;
use ptmlink_bench::invented::{Signal, generate};
use ptmlink_bench::results::{check_aggregates_only, render_report};
use ptmlink_bench::run::execute;
use serde_json::{Value, json};
use std::collections::BTreeSet;

// ---- the planted signal ----------------------------------------------------------------------------------------

#[test]
fn planted_signal_context_beats_motif_only_and_noise_does_not() {
    // The motif columns of the invented rows carry no information about the label. With a signal in the networks the
    // context arms must beat A1 by a wide margin; with the same amount of network but no signal they must not.
    let (planted, _) = run_doc(Signal::Planted, 7, true);
    let (noise, _) = run_doc(Signal::Noise, 7, true);
    for split in ["kinase", "protein"] {
        let a1 = pooled(&planted, "A1", split, "auprc");
        for arm in ["A2", "A3", "A4"] {
            let d = pooled(&planted, arm, split, "auprc") - a1;
            assert!(d > 0.15, "planted, {split}: {arm} gained only {d}");
        }
        let a1n = pooled(&noise, "A1", split, "auprc");
        for arm in ["A2", "A3", "A4"] {
            let d = pooled(&noise, arm, split, "auprc") - a1n;
            assert!(
                d < 0.05,
                "noise, {split}: {arm} gained {d}, expected about nothing"
            );
        }
    }
    // and it is reported as it is, fold by fold: every fold of the planted run gains more than any fold of the noise run
    let folds = |d: &Value| -> Vec<f64> {
        d["paired_vs_a1"]["kinase"]["A2"]["delta_auprc_by_fold"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect()
    };
    let (p, n) = (folds(&planted), folds(&noise));
    assert_eq!(p.len(), 4);
    let min_planted = p.iter().copied().fold(f64::INFINITY, f64::min);
    let max_noise = n.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        min_planted > max_noise + 0.1,
        "planted folds {p:?}, noise folds {n:?}"
    );
}

#[test]
fn masking_the_curated_edges_removes_the_planted_gain_of_the_context_arms() {
    // In the invented networks the planted signal IS the curated kinase-protein edge, that is, label leakage. With
    // --mask-curated held-out (evaluated pairs) or all (every pair) the gain over motif only must disappear.
    use ptmlink::calibrate::mask::MaskMode;
    let (open, _) = run_doc(Signal::Planted, 7, true);
    let (held, _) = run_doc_masked(Signal::Planted, 7, true, Some(MaskMode::HeldOut));
    let (all, _) = run_doc_masked(Signal::Planted, 7, true, Some(MaskMode::All));
    assert_eq!(open["mask_curated"]["mode"], "off");
    assert_eq!(held["mask_curated"]["mode"], "held-out");
    assert_eq!(all["mask_curated"]["mode"], "all");
    assert!(
        open["label_leakage"]
            .as_str()
            .unwrap()
            .contains("not clean estimates")
    );
    for split in ["kinase", "protein"] {
        let gain =
            |d: &Value, arm: &str| pooled(d, arm, split, "auprc") - pooled(d, "A1", split, "auprc");
        for arm in ["A2", "A3", "A4"] {
            let g_open = gain(&open, arm);
            assert!(g_open > 0.15, "{split} {arm}: unmasked gain {g_open}");
            for (name, d) in [("held-out", &held), ("all", &all)] {
                let g = gain(d, arm);
                assert!(
                    g < 0.05,
                    "{split} {arm} {name}: gain {g} survives the mask (unmasked {g_open})"
                );
            }
        }
    }
    // what the mask did is recorded
    let c = &held["context_configurations"][0];
    assert!(
        c["edges_of_curated_pairs_in_network"].as_u64().unwrap() > 0,
        "{c}"
    );
}

// ---- leakage ---------------------------------------------------------------------------------------------------

#[test]
fn held_out_groups_never_appear_in_the_training_rows_of_their_fold() {
    let d = tempfile::tempdir().unwrap();
    let inv = generate(24, 120, Signal::Planted, 3);
    let nets = networks(&inv, d.path(), true);
    let (g, c) = (grids(), cv(4));
    let splits = [Grouping::Kinase, Grouping::Protein];
    let (runs, _) = experiment(&inv.table, &nets, &g, &c, &splits)
        .run(&ArmId::ALL[..4], &|_| {})
        .unwrap();
    assert_eq!(runs.len(), 4);
    for run in &runs {
        for sr in &run.splits {
            for f in 0..sr.assignment.k {
                let (tr, te) = (sr.assignment.train_rows(f), sr.assignment.test_rows(f));
                let key = |i: usize| match sr.grouping {
                    Grouping::Kinase => inv.table.kinase[i],
                    Grouping::Protein => inv.table.protein[i],
                };
                let train: BTreeSet<u32> = tr.iter().map(|i| key(*i)).collect();
                let test: BTreeSet<u32> = te.iter().map(|i| key(*i)).collect();
                assert!(train.is_disjoint(&test), "{} fold {f}", run.arm.code());
                assert_eq!(tr.len() + te.len(), inv.table.n());
                assert_eq!(sr.folds[f].n_test, te.len());
            }
            // every row has exactly one held-out prediction, a probability
            assert_eq!(sr.oof.len(), inv.table.n());
            assert!(sr.oof.iter().all(|p| (0.0..=1.0).contains(p)));
        }
    }
}

#[test]
fn the_choice_of_a_fold_comes_from_its_training_rows_only() {
    // Shuffle the labels of the rows held out in fold 0 (kinase split): fold 0's choice (candidate, lambda, isotonic)
    // and the inner score of every candidate must be bit for bit the same. Other folds see those rows in training,
    // so theirs may change; fold 0's may not.
    let d = tempfile::tempdir().unwrap();
    let inv = generate(24, 120, Signal::Planted, 5);
    let nets = networks(&inv, d.path(), true);
    let (g, c) = (grids(), cv(4));
    let splits = [Grouping::Kinase];
    let arms = [ArmId::A2, ArmId::A4];
    let (before, _) = experiment(&inv.table, &nets, &g, &c, &splits)
        .run(&arms, &|_| {})
        .unwrap();
    let mut table = inv.table.clone();
    let asg = &before[0].splits[0].assignment;
    let test = asg.test_rows(0);
    // a deterministic permutation of the labels inside the held-out rows
    let labels: Vec<bool> = test.iter().map(|i| table.label[*i]).collect();
    let shifted: Vec<bool> = (0..labels.len())
        .map(|k| labels[(k * 7 + 3) % labels.len()])
        .collect();
    assert_ne!(labels, shifted, "the shuffle must change something");
    for (k, i) in test.iter().enumerate() {
        table.label[*i] = shifted[k];
    }
    let (after, _) = experiment(&table, &nets, &g, &c, &splits)
        .run(&arms, &|_| {})
        .unwrap();
    for (b, a) in before.iter().zip(&after) {
        assert_eq!(
            b.splits[0].assignment, a.splits[0].assignment,
            "the folds depend on the groups only"
        );
        assert_eq!(
            b.splits[0].folds[0],
            a.splits[0].folds[0],
            "{}",
            b.arm.code()
        );
    }
}

// ---- determinism -----------------------------------------------------------------------------------------------

fn strip(mut v: Value) -> Value {
    v["timings"] = Value::Null;
    v["threads"] = Value::Null;
    v["inputs"]["software"]["created"] = Value::Null;
    v
}

#[test]
fn results_do_not_depend_on_the_thread_count_or_the_run() {
    let go = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let d = tempfile::tempdir().unwrap();
            let inv = generate(20, 80, Signal::Planted, 11);
            let nets = networks(&inv, d.path(), true);
            strip(execute(&run_input(inv, nets, 4, "det")).unwrap().results)
        })
    };
    let (one, four, again) = (go(1), go(4), go(4));
    assert_eq!(one, four, "1 thread against 4");
    assert_eq!(four, again, "two runs");
}

// ---- the library's own selection -------------------------------------------------------------------------------

#[test]
fn streaming_selection_equals_cross_validate_select() {
    // `ptmlink::calibrate::cross_validate_select` takes all candidates at once; the harness evaluates them one at a
    // time to bound memory. They must agree on every fold's choice and on every held-out prediction.
    let d = tempfile::tempdir().unwrap();
    let inv = generate(16, 60, Signal::Planted, 13);
    let nets = networks(&inv, d.path(), false);
    let g = grids();
    let c = cv(3);
    let (runs, _) = experiment(&inv.table, &nets, &g, &c, &[Grouping::Kinase])
        .run(&[ArmId::A2], &|_| {})
        .unwrap();
    let run = &runs[0];
    // the same candidates, as datasets, in the harness's order
    let table = &inv.table;
    let omni = nets.omnipath.as_ref().unwrap();
    let ctxs: Vec<_> =
        g.r.iter()
            .map(|r| {
                row_context(
                    omni,
                    table,
                    &ptmlink::context::RwrParams::new(*r, g.tol, g.max_iter).unwrap(),
                )
            })
            .collect();
    let mut sets = Vec::new();
    for cand in candidates(ArmId::A2, &g) {
        let ri = g.r.iter().position(|r| Some(*r) == cand.r).unwrap();
        let col = if cand.omnipath == Some(Variant::Raw) {
            &ctxs[ri].raw
        } else {
            &ctxs[ri].dc
        };
        sets.push(dataset(table, ArmId::A2, &[col], g.percentile_clip).unwrap());
    }
    let cfg = CvConfig {
        grouping: Grouping::Kinase,
        outer_k: c.folds,
        inner_k: c.inner_folds,
        seed: c.seed,
        lambda_grid: LambdaGrid::log_spaced(g.lambda.0, g.lambda.1, g.lambda.2).unwrap(),
        fit: FitOptions::default(),
        weighting: c.weighting,
        isotonic: c.isotonic,
        reliability_edges: equal_width_edges(10),
    };
    let lib = cross_validate_select(&sets, &cfg, &mut |_| true).unwrap();
    let ours = &run.splits[0];
    assert_eq!(lib.assignment, ours.assignment);
    for (l, o) in lib.folds.iter().zip(&ours.folds) {
        assert_eq!(l.chosen, o.candidate, "fold {}", l.fold);
        assert_eq!(l.candidate_scores, o.candidate_scores);
        assert_eq!(l.calibrator.lambda, o.lambda);
    }
    assert_eq!(lib.oof, ours.oof);
    // sanity: the datasets are what `build_dataset` makes of the rows (the same columns as `ptmlink calibrate`)
    assert_eq!(
        sets[0].names[..2],
        ["logit_percentile".to_string(), "log2_score".to_string()]
    );
    let _ = build_dataset;
}

// ---- the document ----------------------------------------------------------------------------------------------

#[test]
fn results_are_aggregates_only_and_the_report_is_made_from_them() {
    let (doc, out) = run_doc(Signal::Planted, 7, true);
    check_aggregates_only(&doc).unwrap();
    // an injected per-row structure is refused
    let mut bad = doc.clone();
    bad["data"]["percentile"] = json!([1.0]);
    assert!(check_aggregates_only(&bad).is_err());
    let mut bad = doc.clone();
    bad["data"]["x"] = json!((0..1000).collect::<Vec<_>>());
    assert!(check_aggregates_only(&bad).is_err());
    let mut bad = doc.clone();
    bad["data"]["x"] = json!("Q0P001-S-10-phospho");
    assert!(check_aggregates_only(&bad).is_err());
    // the text of the file holds no site id or kinase id of the invented rows
    let text = serde_json::to_string(&doc).unwrap();
    assert!(
        !text.contains("Q0P0") && !text.contains("Q0K0"),
        "an invented id leaked"
    );
    // chosen values per fold are there, for every arm with context
    for a in doc["arms"].as_array().unwrap() {
        let folds = a["splits"]["kinase"]["fold_choices"].as_array().unwrap();
        assert_eq!(folds.len(), 4);
        for f in folds {
            assert!(f["lambda"].as_f64().unwrap() > 0.0);
            if a["id"] != "A1" {
                assert!(f["chosen"]["r"].as_f64().is_some(), "{a}");
            }
        }
    }
    // arms that cannot run say so
    let skipped: Vec<&str> = doc["arms_not_run"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x["arm"].as_str().unwrap())
        .collect();
    assert_eq!(skipped, ["A5"]);
    let report = render_report(&doc);
    assert!(report.contains("Closed-world caveat"));
    assert!(report.contains("held-out kinases"), "{report}");
    assert!(report.contains("arm A5: no expression list was given"));
    // the pooled A2 AUPRC of the report is the number of the document
    let v = format!("{:.4}", pooled(&doc, "A2", "kinase", "auprc"));
    assert!(report.contains(&v), "{v}");
    assert!(!out.log.is_empty());
}

// ---- follow-ups of issue #17: the log context and the group bootstrap -------------------------------------------

fn run_with(
    signal: Signal,
    log_eps: Option<f64>,
    bootstrap: Option<ptmlink_bench::bootstrap::BootstrapSettings>,
) -> Value {
    let d = tempfile::tempdir().unwrap();
    let inv = generate(24, 120, signal, 7);
    let nets = networks(&inv, d.path(), true);
    let mut input = run_input(inv, nets, 4, "t");
    input.cv.log_eps = log_eps;
    input.bootstrap = bootstrap;
    execute(&input).unwrap().results
}

#[test]
fn the_log_context_changes_the_arms_with_context_and_leaves_motif_only_alone() {
    let plain = run_with(Signal::Planted, None, None);
    let logged = run_with(Signal::Planted, Some(1e-9), None);
    for split in ["kinase", "protein"] {
        assert_eq!(
            pooled(&plain, "A1", split, "auprc"),
            pooled(&logged, "A1", split, "auprc"),
            "A1 has no context: the transform must not touch it"
        );
        for arm in ["A2", "A3", "A4"] {
            assert_ne!(
                pooled(&plain, arm, split, "auprc"),
                pooled(&logged, arm, split, "auprc"),
                "{arm} {split}: the transform changed nothing"
            );
        }
    }
    assert!(plain["bootstrap"].is_null());
    // a planted signal is still found after the transform: it is a monotone map of the same context
    let d = pooled(&logged, "A2", "kinase", "auprc") - pooled(&logged, "A1", "kinase", "auprc");
    assert!(d > 0.1, "A2 gained only {d} with the log context");
}

#[test]
fn the_log_context_is_deterministic() {
    // the same eps twice gives the same numbers
    let a = run_with(Signal::Planted, Some(1e-6), None);
    let b = run_with(Signal::Planted, Some(1e-6), None);
    for arm in ["A2", "A3", "A4"] {
        assert_eq!(
            pooled(&a, arm, "kinase", "auprc"),
            pooled(&b, arm, "kinase", "auprc")
        );
    }
}

#[test]
fn the_bootstrap_is_in_the_document_aggregates_only_and_paired_with_a1() {
    let bs = ptmlink_bench::bootstrap::BootstrapSettings {
        replicates: 60,
        seed: 3,
        lower: 0.025,
        upper: 0.975,
    };
    let doc = run_with(Signal::Planted, None, Some(bs));
    check_aggregates_only(&doc).unwrap();
    let b = &doc["bootstrap"];
    assert_eq!(b["replicates"], 60);
    assert_eq!(b["primary_split"], "kinase");
    for split in ["kinase", "protein"] {
        let arms = &b["splits"][split]["arms"];
        for arm in ["A1", "A2", "A3", "A4"] {
            let i = &arms[arm]["auprc"];
            let (p, lo, hi) = (
                i["point"].as_f64().unwrap(),
                i["lo"].as_f64().unwrap(),
                i["hi"].as_f64().unwrap(),
            );
            assert!(lo <= hi);
            // the point estimate is the pooled value of the run itself
            assert_eq!(p, pooled(&doc, arm, split, "auprc"));
        }
        assert!(arms["A1"]["delta_auprc_vs_base"].is_null());
        let d = &arms["A2"]["delta_auprc_vs_base"];
        let p = d["point"].as_f64().unwrap();
        assert!(
            (p - (pooled(&doc, "A2", split, "auprc") - pooled(&doc, "A1", split, "auprc"))).abs()
                < 1e-12
        );
    }
    // kinases are the unit of the primary split, proteins of the second
    assert!(
        b["splits"]["kinase"]["unit"]
            .as_str()
            .unwrap()
            .starts_with("kinases")
    );
    assert!(
        b["splits"]["protein"]["unit"]
            .as_str()
            .unwrap()
            .starts_with("substrate proteins")
    );
    assert_eq!(b["splits"]["kinase"]["groups"], 24);
}
