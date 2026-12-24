//! One benchmark run: the arms, the metrics, the pynetworkin comparison, and the results document.
//!
//! The document is built here as a [`serde_json::Value`] of **aggregates only** (counts, metrics, the settings that
//! were chosen). No Kinase Library value of a row or a site, and no id of a site or a kinase, enters it; the check
//! [`crate::results::check_aggregates_only`] is run on it before it is written and refuses a document that has a
//! per-row structure.

use crate::arms::{
    ArmId, Candidate, ConfigRecord, CvSettings, Experiment, FoldChoice, Grids, SplitRun, plan,
};
use crate::bootstrap::{BootstrapSettings, arms_json as bootstrap_arms_json, group_bootstrap};
use crate::context::Networks;
use crate::eval::{Evaluation, View, evaluate, summary};
use crate::pynetworkin::{self, Mapped, PynFile, ranking_scores};
use crate::table::Table;
use ptmlink::calibrate::mask::MaskMode;
use ptmlink::calibrate::{ClassWeighting, FoldAssignment, Grouping, IsotonicMode};
use ptmlink::data::KinomeEntry;
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;
use std::time::Instant;

/// The format name of `results.json`.
pub const RESULTS_FORMAT: &str = "ptmlink-bench-results/1";

/// The statement every report carries (spec 5.4, 5.5).
pub const CLOSED_WORLD: &str = ptmlink::calibrate::run::CLOSED_WORLD;

/// The label-leakage statement every report carries (docs/method.md, docs/limitations.md).
pub const LABEL_LEAKAGE: &str = ptmlink::calibrate::mask::LEAKAGE_NOTE;

/// How the kinase family of each kinase was decided.
#[derive(Debug, Clone, PartialEq)]
pub struct FamilyInfo {
    /// Family names; an index is a family.
    pub names: Vec<String>,
    /// The family index of each kinase of the table.
    pub per_kinase: Vec<u32>,
    /// Where the names come from, in words.
    pub source: String,
    /// Kinases with no family in the source (put in the family `unknown`, counted).
    pub unknown: usize,
}

impl FamilyInfo {
    /// The family is the bundle's `kin_type` (`ser_thr` or `tyrosine`): the only family information a links bundle
    /// carries.
    pub fn from_kin_type(table: &Table) -> FamilyInfo {
        let mut names: Vec<String> = table.kinase_type.clone();
        names.sort();
        names.dedup();
        let per_kinase = table
            .kinase_type
            .iter()
            .map(|t| names.iter().position(|n| n == t).unwrap_or(0) as u32)
            .collect();
        FamilyInfo {
            names,
            per_kinase,
            source: "the kin_type column of the links bundle (ser_thr or tyrosine)".into(),
            unknown: 0,
        }
    }

    /// The `FAMILY` column of the user's own `kinome_information.tsv` (matched on `UNIPROT_ID`).
    pub fn from_kinome(table: &Table, kinome: &[KinomeEntry], origin: &str) -> FamilyInfo {
        let map: BTreeMap<&str, &str> = kinome
            .iter()
            .filter(|e| !e.uniprot_id.is_empty())
            .map(|e| (e.uniprot_id.as_str(), e.family.as_str()))
            .collect();
        let mut unknown = 0;
        let fam: Vec<String> = table
            .kinases
            .iter()
            .map(|k| {
                map.get(k.as_str()).map_or_else(
                    || {
                        unknown += 1;
                        "unknown".to_string()
                    },
                    |f| (*f).to_string(),
                )
            })
            .collect();
        let mut names = fam.clone();
        names.sort();
        names.dedup();
        let per_kinase = fam
            .iter()
            .map(|f| names.iter().position(|n| n == f).unwrap_or(0) as u32)
            .collect();
        FamilyInfo {
            names,
            per_kinase,
            source: format!("the FAMILY column of the kinome table {origin}"),
            unknown,
        }
    }
}

/// The pynetworkin arm's inputs.
pub struct PynInput {
    /// The file.
    pub file: PynFile,
    /// pynetworkin finds a pair when its score is at least this.
    pub threshold: f64,
    /// The ptmlink arm that is compared with it in the pair lists.
    pub pairs_arm: ArmId,
}

/// Everything a run needs.
pub struct RunInput {
    /// The rows (with the gate set when an expression list was given).
    pub table: Table,
    /// The networks.
    pub networks: Networks,
    /// The grids.
    pub grids: Grids,
    /// The cross-validation settings.
    pub cv: CvSettings,
    /// Coverage threshold for probabilities.
    pub coverage_threshold: f64,
    /// The families.
    pub family: FamilyInfo,
    /// pynetworkin, when supplied.
    pub pynetworkin: Option<PynInput>,
    /// The inputs with their sha256, as built by the caller (files are not read here).
    pub inputs: Value,
    /// A run id.
    pub run_id: String,
    /// Settings as the caller gave them, copied into the document.
    pub settings: Value,
    /// What was not run, in words (copied into the document and the report).
    pub not_run: Vec<String>,
    /// A group bootstrap of the pooled held-out metrics of the fitted arms (`None`: not computed).
    pub bootstrap: Option<BootstrapSettings>,
}

/// What a run returns.
pub struct RunOutput {
    /// `results.json`.
    pub results: Value,
    /// The pairs only pynetworkin finds, as TSV text (stays local), when pynetworkin was given.
    pub only_pynetworkin_pairs: Option<String>,
    /// Log lines.
    pub log: Vec<String>,
}

const KS: [usize; 3] = [1, 3, 10];

fn num(v: Option<f64>) -> Value {
    v.map_or(Value::Null, |x| json!(x))
}

fn metrics_json(m: &ptmlink::calibrate::Metrics) -> Value {
    json!({
        "n": m.n,
        "positives": m.n_pos,
        "negatives": m.n - m.n_pos,
        "auprc": num(m.auprc),
        "auroc": num(m.auroc),
        "brier": m.brier,
        "log_loss": m.log_loss,
    })
}

fn rank_metrics_json(m: &ptmlink::calibrate::Metrics) -> Value {
    json!({
        "n": m.n,
        "positives": m.n_pos,
        "negatives": m.n - m.n_pos,
        "auprc": num(m.auprc),
        "auroc": num(m.auroc),
    })
}

fn summary_json(s: &crate::eval::Summary) -> Value {
    json!({"n": s.n, "n_null": s.n_null, "mean": num(s.mean), "sd": num(s.sd), "min": num(s.min), "max": num(s.max)})
}

fn candidate_json(c: &Candidate) -> Value {
    json!({
        "r": num(c.r),
        "string_threshold": c.string_threshold,
        "omnipath_variant": c.omnipath.map(|v| v.name()),
        "string_variant": c.string.map(|v| v.name()),
    })
}

fn evaluation_json(e: &Evaluation, probability: bool, families: &[String]) -> Value {
    let metrics = if probability {
        metrics_json(&e.pooled)
    } else {
        rank_metrics_json(&e.pooled)
    };
    let fold_metrics: Vec<Value> = e
        .folds
        .iter()
        .enumerate()
        .map(|(f, m)| match m {
            Some(m) => {
                let mut v = if probability {
                    metrics_json(m)
                } else {
                    rank_metrics_json(m)
                };
                v["fold"] = json!(f);
                v
            }
            None => json!({"fold": f, "n": 0}),
        })
        .collect();
    let _ = families;
    let mut out = json!({
        "pooled": metrics,
        "folds": fold_metrics,
        "fold_summary": {"auprc": summary_json(&e.auprc_folds), "auroc": summary_json(&e.auroc_folds)},
        "precision_at": e.precision.iter().map(|p| json!({
            "k": p.k, "mean": num(p.mean), "units_used": p.units_used, "units": p.units,
        })).collect::<Vec<_>>(),
        "coverage": {
            "threshold": e.coverage.threshold,
            "sites": e.coverage.sites,
            "covered": e.coverage.covered,
            "fraction": num(e.coverage.fraction),
        },
        "per_family": e.families.iter().map(|f| {
            let mut v = rank_metrics_json(&f.metrics);
            v["family"] = json!(f.family);
            v
        }).collect::<Vec<_>>(),
    });
    if let Some(rel) = &e.reliability {
        out["reliability"] = Value::Array(
            rel.iter()
                .map(|b| {
                    json!({"lo": b.lo, "hi": b.hi, "n": b.n,
                        "mean_predicted": num(b.mean_predicted), "observed": num(b.observed)})
                })
                .collect(),
        );
    }
    out
}

fn view(table: &Table, score: &[f64], assignment: &FoldAssignment, fam: &FamilyInfo) -> View {
    View {
        score: score.to_vec(),
        label: table.label.clone(),
        site: table.site.clone(),
        fold: assignment.row_fold.clone(),
        family: (0..table.n())
            .map(|i| fam.per_kinase[table.kinase[i] as usize])
            .collect(),
    }
}

fn fold_choice_json(
    f: &FoldChoice,
    cands: &[Candidate],
    assignment: &FoldAssignment,
    table: &Table,
    grouping: Grouping,
) -> Value {
    let test = assignment.test_rows(f.fold);
    let n_pos = test.iter().filter(|i| table.label[**i]).count();
    let groups: std::collections::BTreeSet<u32> = test
        .iter()
        .map(|i| match grouping {
            Grouping::Kinase => table.kinase[*i],
            Grouping::Protein => table.protein[*i],
        })
        .collect();
    let mut v = json!({
        "fold": f.fold,
        "n_train": f.n_train,
        "n_test": f.n_test,
        "n_test_positives": n_pos,
        "n_test_groups": groups.len(),
        "chosen": candidate_json(&cands[f.candidate]),
        "lambda": f.lambda,
        "isotonic": f.isotonic,
        "inner_score": f.inner_score,
        "nonconverged_fits": f.nonconverged_fits,
    });
    if f.candidate_scores.len() <= 200 {
        v["candidate_inner_scores"] = json!(f.candidate_scores);
    }
    v
}

/// How often each setting was chosen across the outer folds, and the most frequent one (ties to the earlier
/// candidate). The defaults of a later run come from here (and from the all-rows choice), never from the held-out
/// metrics.
fn choice_summary(run: &SplitRun, cands: &[Candidate]) -> Value {
    let mut counts = vec![0usize; cands.len()];
    for f in &run.folds {
        counts[f.candidate] += 1;
    }
    let mut best = 0;
    for (i, c) in counts.iter().enumerate() {
        if *c > counts[best] {
            best = i;
        }
    }
    let tally: Vec<Value> = counts
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(i, c)| {
            let mut v = candidate_json(&cands[i]);
            v["folds"] = json!(c);
            v
        })
        .collect();
    json!({
        "folds_per_choice": tally,
        "most_frequent": candidate_json(&cands[best]),
        "most_frequent_in_folds": counts[best],
    })
}

/// Run everything.
///
/// # Errors
/// An arm that fails (named), a table that is unusable, or a metric on an empty view.
pub fn execute(inp: &RunInput) -> Result<RunOutput, String> {
    let t0 = Instant::now();
    let mut log: Vec<String> = Vec::new();
    let logger = std::sync::Mutex::new(Vec::<String>::new());
    let say = |s: &str| {
        if let Ok(mut l) = logger.lock() {
            l.push(s.to_owned());
        }
    };
    inp.table.validate().map_err(|e| e.to_string())?;
    let table = &inp.table;
    let splits = [Grouping::Kinase, Grouping::Protein];
    let plan = plan(&inp.networks, table.kinase_gate.is_some());
    say(&format!(
        "rows {} (positives {}, negatives {}), sites {}, kinases {}, proteins {}",
        table.n(),
        table.stats.positives,
        table.stats.negatives,
        table.sites.len(),
        table.kinases.len(),
        table.proteins.len()
    ));
    for (a, why) in &plan.skipped {
        say(&format!("arm {} not run: {why}", a.code()));
    }
    let exp = Experiment {
        table,
        networks: &inp.networks,
        grids: &inp.grids,
        cv: &inp.cv,
        splits: &splits,
    };
    let started = Instant::now();
    let (runs, records) = exp.run(&plan.run, &say).map_err(|e| e.to_string())?;
    let fit_seconds = started.elapsed().as_secs_f64();

    // pynetworkin
    let mapped: Option<(Mapped, &PynInput)> = inp
        .pynetworkin
        .as_ref()
        .map(|p| (pynetworkin::map_to_table(&p.file, table), p));

    let mut arms_json: Vec<Value> = Vec::new();
    let mut eval_primary: BTreeMap<ArmId, Evaluation> = BTreeMap::new();
    let mut eval_all: BTreeMap<(ArmId, usize), Evaluation> = BTreeMap::new();
    for run in &runs {
        let mut split_json = Map::new();
        for (si, sr) in run.splits.iter().enumerate() {
            let v = view(table, &sr.oof, &sr.assignment, &inp.family);
            let e = evaluate(
                &v,
                sr.assignment.k,
                &inp.family.names,
                &KS,
                inp.coverage_threshold,
                true,
            )?;
            let mut sj = evaluation_json(&e, true, &inp.family.names);
            sj["grouping"] = json!(sr.grouping.name());
            sj["primary"] = json!(si == 0);
            sj["outer_folds"] = json!(sr.assignment.k);
            sj["assignment"] =
                json!({"seed": sr.assignment.seed, "rows_per_fold": sr.assignment.fold_rows});
            sj["fold_choices"] = Value::Array(
                sr.folds
                    .iter()
                    .map(|f| {
                        fold_choice_json(f, &run.candidates, &sr.assignment, table, sr.grouping)
                    })
                    .collect(),
            );
            sj["choice_summary"] = choice_summary(sr, &run.candidates);
            if si == 0 {
                eval_primary.insert(run.arm, e.clone());
            }
            eval_all.insert((run.arm, si), e);
            split_json.insert(sr.grouping.name().to_string(), sj);
        }
        arms_json.push(json!({
            "id": run.arm.code(),
            "name": run.arm.name(),
            "uses": {"omnipath": run.arm.omnipath(), "string": run.arm.string(), "gate": run.arm.gate()},
            "candidates": run.candidates.len(),
            "chosen_on_all_rows": {
                "candidate": candidate_json(&run.candidates[run.full.candidate]),
                "lambda": run.full.lambda,
                "inner_score": run.full.inner_score,
                "note": "chosen by the inner folds on all rows (no held-out data); its performance is the nested estimate above",
            },
            "splits": Value::Object(split_json),
        }));
    }

    // A6
    let mut a6_json = Value::Null;
    let mut local_pairs: Option<String> = None;
    let mut pyn_json = Value::Null;
    if let Some((m, p)) = &mapped {
        let (rank, missing) = ranking_scores(&m.score);
        let reported: Vec<usize> = (0..table.n()).filter(|i| m.score[*i].is_some()).collect();
        let mut split_json = Map::new();
        let mut subset_json = Map::new();
        for (si, g) in splits.iter().enumerate() {
            // The fold of a row in this split comes from the fitted arms of the same split (the assignment depends on
            // the groups and the seed alone).
            let assignment = runs
                .first()
                .map(|r| r.splits[si].assignment.clone())
                .ok_or("pynetworkin needs the fitted arms for the same folds")?;
            let v = view(table, &rank, &assignment, &inp.family);
            let e = evaluate(&v, assignment.k, &inp.family.names, &KS, p.threshold, false)?;
            let mut sj = evaluation_json(&e, false, &inp.family.names);
            sj["grouping"] = json!(g.name());
            sj["primary"] = json!(si == 0);
            split_json.insert(g.name().to_string(), sj);
            // the same rows for every arm: those pynetworkin reported
            if reported.len() >= 2 {
                let mut per_arm = Map::new();
                let vr = v.select(&reported);
                if let Ok(er) = evaluate(
                    &vr,
                    assignment.k,
                    &inp.family.names,
                    &KS,
                    p.threshold,
                    false,
                ) {
                    per_arm.insert("A6".into(), evaluation_json(&er, false, &inp.family.names));
                }
                for run in &runs {
                    let v = view(
                        table,
                        &run.splits[si].oof,
                        &run.splits[si].assignment,
                        &inp.family,
                    );
                    let vr = v.select(&reported);
                    if let Ok(er) = evaluate(
                        &vr,
                        assignment.k,
                        &inp.family.names,
                        &KS,
                        inp.coverage_threshold,
                        true,
                    ) {
                        per_arm.insert(
                            run.arm.code().into(),
                            evaluation_json(&er, true, &inp.family.names),
                        );
                    }
                }
                subset_json.insert(g.name().to_string(), Value::Object(per_arm));
            }
        }
        a6_json = json!({
            "id": "A6",
            "name": "pynetworkin (NetworKIN score used directly as a ranking score; not fitted)",
            "score_is_probability": false,
            "rows_without_a_score": missing,
            "missing_rule": "a row pynetworkin did not report is ranked below every reported row (it was scored below pynetworkin's 0.02 floor or not at all); it is not a score of 0",
            "coverage_threshold_is_pynetworkin_score": p.threshold,
            "splits": Value::Object(split_json),
            "on_rows_pynetworkin_reported": Value::Object(subset_json),
        });
        // Pairs
        let arm_run = runs.iter().find(|r| r.arm == p.pairs_arm);
        let mut cat: BTreeMap<&str, (usize, usize)> = BTreeMap::new(); // (pairs, curated)
        let mut local = String::from(
            "kinase_uniprot\tsite_id\tpynetworkin_score\tptmlink_probability\tcurated\n",
        );
        let mut note = Value::Null;
        if let Some(ar) = arm_run {
            let oof = &ar.splits[0].oof; // primary split
            let mut ptm: BTreeMap<(u32, u32), (f64, bool)> = BTreeMap::new();
            for i in 0..table.n() {
                let e = ptm
                    .entry((table.kinase[i], table.site[i]))
                    .or_insert((f64::NEG_INFINITY, false));
                e.0 = e.0.max(oof[i]);
                e.1 |= table.label[i];
            }
            let pyn: BTreeMap<(u32, u32), f64> = {
                let mut by: BTreeMap<(u32, u32), f64> = BTreeMap::new();
                for i in 0..table.n() {
                    if let Some(s) = m.score[i] {
                        by.insert((table.kinase[i], table.site[i]), s);
                    }
                }
                by
            };
            let mut rows: Vec<(f64, String)> = Vec::new();
            for ((k, s), (pp, curated)) in &ptm {
                let py = pyn.get(&(*k, *s)).copied();
                let py_finds = py.is_some_and(|v| v >= p.threshold);
                let pt_finds = *pp >= inp.coverage_threshold;
                let c = match (py_finds, pt_finds) {
                    (true, true) => "both",
                    (true, false) => "only_pynetworkin",
                    (false, true) => "only_ptmlink",
                    (false, false) => "neither",
                };
                let e = cat.entry(c).or_default();
                e.0 += 1;
                e.1 += usize::from(*curated);
                if c == "only_pynetworkin" {
                    rows.push((
                        py.unwrap_or(0.0),
                        format!(
                            "{}\t{}\t{}\t{:.6}\t{}\n",
                            table.kinases[*k as usize],
                            table.sites[*s as usize],
                            py.unwrap_or(0.0),
                            pp,
                            curated
                        ),
                    ));
                }
            }
            rows.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            for (_, l) in rows {
                local.push_str(&l);
            }
            local_pairs = Some(local);
        } else {
            note = json!("the compared ptmlink arm was not run");
        }
        let pyn_unmapped_total: usize = m.counts.unmapped.values().sum();
        pyn_json = json!({
            "file": p.file.path,
            "sha256": p.file.sha256,
            "format_verified_against": pynetworkin::VERIFIED_AT,
            "columns": p.file.columns,
            "rows_read": m.counts.rows_read,
            "bad_rows": p.file.bad_rows,
            "unmapped_by_reason": m.counts.unmapped.iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<Map<_, _>>(),
            "unmapped_total": pyn_unmapped_total,
            "duplicate_pairs_merged": m.counts.duplicate_pairs_merged,
            "pairs_mapped": m.counts.pairs_mapped,
            "benchmark_rows_scored": m.counts.rows_scored,
            "benchmark_rows_not_reported": m.counts.rows_not_reported,
            "pair_comparison": {
                "universe": "the (kinase, site) pairs of the benchmark rows: sites with at least one curated kinase (the rows of the other sites are not scored by the calibrated arms, so pairs outside this universe cannot be compared; they are the unmapped rows above, site_not_in_rows)",
                "ptmlink_arm": p.pairs_arm.code(),
                "ptmlink_finds": format!("out-of-fold probability (primary, kinase split) >= {}", inp.coverage_threshold),
                "pynetworkin_finds": format!("NetworKIN score >= {}", p.threshold),
                "pairs": cat.iter().map(|(k, (n, c))| (k.to_string(), json!({"pairs": n, "curated": c}))).collect::<Map<_, _>>(),
                "note": note,
                "list_of_pairs_only_pynetworkin_finds": "written to a local, git-ignored file; never part of the results",
            },
        });
    }

    // group bootstrap (issue #17, item 3): kinases are the unit of the primary split, substrate proteins of the second
    let mut bootstrap_json = Value::Null;
    if let Some(bs) = &inp.bootstrap {
        let mut per_split = Map::new();
        for (si, g) in splits.iter().enumerate() {
            let arms: Vec<(String, &[f64])> = runs
                .iter()
                .map(|r| (r.arm.code().to_string(), r.splits[si].oof.as_slice()))
                .collect();
            if arms.is_empty() {
                continue;
            }
            let base = arms.iter().position(|(n, _)| n == "A1");
            let groups: &[u32] = match g {
                Grouping::Kinase => &table.kinase,
                Grouping::Protein => &table.protein,
            };
            let b = group_bootstrap(&arms, &table.label, groups, base, bs)?;
            per_split.insert(
                g.name().to_string(),
                json!({
                    "unit": match g { Grouping::Kinase => "kinases (whole kinases, the groups held out)", Grouping::Protein => "substrate proteins (whole proteins, the groups held out)" },
                    "groups": groups.iter().collect::<std::collections::BTreeSet<_>>().len(),
                    "arms": bootstrap_arms_json(&b),
                }),
            );
        }
        bootstrap_json = json!({
            "method": "percentile group bootstrap of the pooled out-of-fold predictions: groups drawn with replacement, all rows of a draw taken, the same draws for every arm (changes against A1 are paired); the interval is the value at fractions lower and upper of the sorted replicates, linearly interpolated",
            "replicates": bs.replicates,
            "seed": bs.seed,
            "lower": bs.lower,
            "upper": bs.upper,
            "covers": "the sampling of the test groups only; nothing is refitted, so the variance of the fit and of the fold assignment is not in it (see the repeated seeds)",
            "primary_split": "kinase",
            "splits": Value::Object(per_split),
        });
    }

    // paired comparison with A1
    let mut paired = Map::new();
    if let Some(a1) = runs.iter().find(|r| r.arm == ArmId::A1) {
        let _ = a1;
        for (si, g) in splits.iter().enumerate() {
            let mut per = Map::new();
            let base = &eval_all[&(ArmId::A1, si)];
            for run in &runs {
                if run.arm == ArmId::A1 {
                    continue;
                }
                let e = &eval_all[&(run.arm, si)];
                let deltas: Vec<Option<f64>> = base
                    .folds
                    .iter()
                    .zip(&e.folds)
                    .map(|(a, b)| {
                        match (
                            a.as_ref().and_then(|m| m.auprc),
                            b.as_ref().and_then(|m| m.auprc),
                        ) {
                            (Some(a), Some(b)) => Some(b - a),
                            _ => None,
                        }
                    })
                    .collect();
                let improved = deltas.iter().flatten().filter(|d| **d > 0.0).count();
                per.insert(
                    run.arm.code().into(),
                    json!({
                        "delta_auprc_pooled": match (base.pooled.auprc, e.pooled.auprc) { (Some(a), Some(b)) => json!(b - a), _ => Value::Null },
                        "delta_auroc_pooled": match (base.pooled.auroc, e.pooled.auroc) { (Some(a), Some(b)) => json!(b - a), _ => Value::Null },
                        "delta_auprc_by_fold": deltas.iter().map(|d| num(*d)).collect::<Vec<_>>(),
                        "delta_auprc_fold_summary": summary_json(&summary(&deltas)),
                        "folds_where_auprc_improved": improved,
                        "folds_compared": deltas.iter().flatten().count(),
                    }),
                );
            }
            paired.insert(g.name().to_string(), Value::Object(per));
        }
    }

    let configs: Vec<Value> = records.iter().map(config_json).collect();
    let s = &table.stats;
    let data = json!({
        "rows": table.n(),
        "positives": s.positives,
        "negatives": s.negatives,
        "sites": table.sites.len(),
        "kinases": table.kinases.len(),
        "substrate_proteins": table.proteins.len(),
        "links_read": s.links_read,
        "sites_seen": s.sites_seen,
        "sites_used": s.sites_used,
        "sites_without_positive": s.sites_without_positive,
        "links_in_sites_without_positive": s.links_in_sites_without_positive,
        "duplicate_sites": s.duplicate_sites,
        "links_in_duplicate_sites": s.links_in_duplicate_sites,
        "links_skipped_by_reason": s.skipped.iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<Map<_, _>>(),
        "links_of_another_kin_type": s.other_kin_type,
        "curated_pairs": s.curated_pairs,
        "curated_pairs_used_as_positive": s.curated_pairs_used,
        "curated_pairs_seen_not_used": s.curated_pairs_seen_not_used,
        "curated_pairs_not_in_links": s.curated_pairs_not_in_links,
        "kinases_with_two_kin_types": s.kinases_mixed_type,
        "rows_repeating_a_kinase_site_pair": s.rows_repeating_a_pair,
        "family": {
            "source": inp.family.source,
            "families": inp.family.names.len(),
            "kinases_without_family": inp.family.unknown,
        },
        "expression_gate": table.kinase_gate.as_ref().map(|g| json!({
            "kinases_detected": g.iter().filter(|x| **x).count(),
            "kinases_not_detected": g.iter().filter(|x| !**x).count(),
        })),
    });

    let mask_json = match inp.cv.mask {
        None => {
            json!({"mode": "off", "note": "no curated edge was removed from the context networks (the default): AUROC and AUPRC of the arms with context are not clean estimates (label_leakage)"})
        }
        Some(m) => json!({
            "mode": m.name(),
            "note": match m {
                MaskMode::HeldOut => "in each outer fold the context of the held-out rows is computed on the network without the direct edge between the kinase and the protein of each held-out curated pair; training rows keep the unmasked context",
                MaskMode::All => "the direct edge between the kinase and the protein of every curated pair is removed from the networks for all rows, training and held-out",
            },
            "edges_by_configuration": "see context_configurations (curated_pairs_masked, edges_of_curated_pairs_in_network)",
        }),
    };
    let results = json!({
        "format": RESULTS_FORMAT,
        "run_id": inp.run_id,
        "aggregates_only": true,
        "closed_world": CLOSED_WORLD,
        "label_leakage": LABEL_LEAKAGE,
        "mask_curated": mask_json,
        "primary_split": "kinase",
        "primary_split_note": "The primary split is the one by kinase (spec 5.4 and 5.5); the split by substrate protein is reported as well.",
        "interval_note": "Fold-wise: mean, sample sd, min and max over the outer folds (k values); with so few folds this is a rough spread, not a confidence interval.",
        "inputs": inp.inputs,
        "settings": inp.settings,
        "data": data,
        "not_run": inp.not_run,
        "arms_not_run": plan.skipped.iter().map(|(a, w)| json!({"arm": a.code(), "reason": w})).collect::<Vec<_>>(),
        "arms": arms_json,
        "a6": a6_json,
        "pynetworkin": pyn_json,
        "paired_vs_a1": Value::Object(paired),
        "bootstrap": bootstrap_json,
        "context_configurations": configs,
        "timings": {"fit_seconds": fit_seconds, "total_seconds": t0.elapsed().as_secs_f64()},
        "threads": rayon::current_num_threads(),
    });
    if let Ok(l) = logger.lock() {
        log.extend(l.iter().cloned());
    }
    Ok(RunOutput {
        results,
        only_pynetworkin_pairs: local_pairs,
        log,
    })
}

fn config_json(r: &ConfigRecord) -> Value {
    let c = &r.counts;
    json!({
        "network": r.network,
        "r": r.r,
        "string_threshold": r.threshold,
        "kinases_in_network": c.kinases_present,
        "kinases_not_in_network": c.kinases_missing,
        "walks_not_converged": c.walks_not_converged,
        "rows_with_context": c.rows_with_context,
        "rows_null_kinase_not_in_network": c.rows_null_kinase_not_in_network,
        "rows_null_substrate_not_in_network": c.rows_null_substrate_not_in_network,
        "rows_null_dc_only": c.rows_null_dc_only,
        "curated_pairs_masked": r.masked.map(|m| m.0),
        "edges_of_curated_pairs_in_network": r.masked.map(|m| m.1),
    })
}

/// The settings block as text for tests and the CLI.
pub fn weighting_name(w: ClassWeighting) -> &'static str {
    match w {
        ClassWeighting::None => "none",
        ClassWeighting::Balanced => "balanced",
    }
}

/// The isotonic mode as text.
pub fn isotonic_name(m: IsotonicMode) -> &'static str {
    match m {
        IsotonicMode::Off => "off",
        IsotonicMode::Auto => "auto",
    }
}
