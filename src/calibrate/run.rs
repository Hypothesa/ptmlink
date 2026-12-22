//! `ptmlink calibrate`: fit a calibration from links bundles and curated pairs, and write `calibration.json` and
//! `report.md` (task 9.3, spec 5.4).
//!
//! # What is done
//!
//! 1. The curated pairs are read strictly ([`read_curated`]). Every links bundle must pass `ptmlink check`; all of
//!    them must agree on what the features mean (matrix version and sha256, scoring mode, networks and their file
//!    sha256s, walk parameters, gate present or not): [`mismatches`] lists every difference and the run stops.
//! 2. The rows are built ([`Collector`]): positives are the curated pairs, negatives the other links of the same
//!    site and `kin_type`; sites without a positive are not used and are counted.
//! 3. For each network with context columns the model sees the **raw** or the **degree-corrected** column. Every
//!    combination is a candidate; the choice is made by the inner grouped cross-validation on the **training** rows
//!    of each outer fold ([`cross_validate_select_with`]), and again on all rows for the stored model.
//! 4. Two outer splits run, both with whole groups held out: by kinase (the primary one, and the one the stored
//!    model's lambda and variants are chosen with) and by substrate protein (reported as well).
//! 5. The model is fitted on all rows with the settings chosen on the training rows, and written with everything
//!    that identifies the inputs.
//!
//! The lambda grid, the percentile clip, the number of folds and the seed are the caller's; the walk parameters and the
//! STRING threshold are those the bundles were made with (recorded with `source: "user"`: ptmlink does not tune them
//! here). Nothing is tuned on a held-out fold.

use super::bundles::{BundleInfo, Collected, Collector, open_bundle};
use super::curated::{CuratedPairs, read_curated};
use super::cv::{ClassWeighting, CvConfig, FittedCalibrator, IsotonicMode};
use super::facts::{LINKS_FORMAT, RunFacts, mismatches};
use super::features::{FeatureSpec, LinkRow, build_dataset};
use super::folds::{FoldAssignment, Grouping, LambdaGrid};
use super::logistic::FitOptions;
use super::mask::{
    HeldOutMask, LEAKAGE_NOTE, MaskMode, MaskNetworks, MaskRecord, MaskRequest, load_networks,
    mask_all,
};
use super::metrics::{self, Metrics, ReliabilityBin};
use super::model::{CALIBRATION_FORMAT, CALIBRATION_LICENCE, Variant, context_slot};
use super::select::{SelectedCv, cross_validate_select_with, fit_select};
use super::{CalibrateError, Dataset};
use crate::io::manifest::CITATIONS;
use crate::io::{GIT_COMMIT, utc_now};
use crate::pipeline::{ErrorKind, PipelineError, check_inputs_outside_out, check_out_dir};
use crate::progress::{Progress, ProgressUpdate, Stage};
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// The closed-world statement written to every calibration.
pub const CLOSED_WORLD: &str = "Negatives are the scored kinases of the same site and kinase type that are not curated for it (a closed-world assumption). Some of them are true substrates that nobody has curated, so the probabilities are lower bounds on the truth for a link and the metrics are pessimistic. The curated pairs are also study-biased (well-studied kinases and sites are over-represented), and hub proteins are over-represented in networks.";

/// The statement that this file must not be in the BSD crate.
pub const NOT_FOR_CRATE: &str = "This file is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from the curated pairs' own licences. It is not part of the BSD-3-Clause ptmlink crate, the Python wheels or the git repository, and must not be put into any of them; it is distributed separately.";

/// Everything `ptmlink calibrate` needs. There is no default for the lambda grid or the percentile clip.
#[derive(Debug, Clone)]
pub struct CalibrateRequest {
    /// Links bundle folders (at least one).
    pub links: Vec<PathBuf>,
    /// The curated pairs table.
    pub curated: PathBuf,
    /// Output folder: `calibration.json` and `report.md`.
    pub out: PathBuf,
    /// Outer folds of both splits.
    pub folds: usize,
    /// Inner folds (capped at the number of training groups).
    pub inner_folds: usize,
    /// Seed of every shuffle.
    pub seed: u64,
    /// `(min, max, n)` of the log-spaced lambda grid.
    pub lambda: (f64, f64, usize),
    /// Clip of the percentile before its logit, in (0, 0.5).
    pub percentile_clip: f64,
    /// Class weights in the fits.
    pub weighting: ClassWeighting,
    /// The isotonic step.
    pub isotonic: IsotonicMode,
    /// Replace `calibration.json` and `report.md` in a non-empty folder.
    pub overwrite: bool,
    /// Take the curated kinase-protein edges out of the context networks (opt-in; `None` is off). See
    /// [`super::mask`].
    pub mask: Option<MaskRequest>,
    /// Accept links bundles scored with `--min-percentile` or `--top-k` (or with any dropped link). Their negatives
    /// were truncated, so the base rate, the intercept and the metrics are biased; refused unless this is set, and
    /// recorded when it is.
    pub allow_truncated: bool,
}

/// What one split reported.
#[derive(Debug, Clone, PartialEq)]
pub struct SplitSummary {
    /// Outer folds.
    pub folds: usize,
    /// Pooled out-of-fold metrics.
    pub pooled: Metrics,
}

/// What a finished run returns.
#[derive(Debug, Clone)]
pub struct CalibrateOutcome {
    /// The output folder.
    pub out: PathBuf,
    /// `calibration.json`.
    pub calibration: PathBuf,
    /// `report.md`.
    pub report: PathBuf,
    /// Training rows.
    pub rows: u64,
    /// Positive rows.
    pub positives: u64,
    /// Negative rows.
    pub negatives: u64,
    /// Sites used and sites without a positive.
    pub sites_used: u64,
    /// Sites not used.
    pub sites_without_positive: u64,
    /// Distinct kinases and proteins.
    pub kinases: usize,
    /// Distinct substrate proteins.
    pub proteins: usize,
    /// `(network, raw|dc)` chosen for the stored model.
    pub variants: Vec<(String, String)>,
    /// Lambda of the stored model.
    pub lambda: f64,
    /// Isotonic step used by the stored model.
    pub isotonic: bool,
    /// The by-kinase split.
    pub kinase_split: SplitSummary,
    /// The by-protein split.
    pub protein_split: SplitSummary,
    /// Warnings.
    pub warnings: Vec<String>,
}

fn input(message: impl Into<String>) -> PipelineError {
    PipelineError::new(ErrorKind::Input, message)
}

fn cal_err(e: CalibrateError) -> PipelineError {
    match e {
        CalibrateError::Cancelled => PipelineError::new(ErrorKind::Cancelled, "the run was cancelled")
            .hint("nothing was written"),
        CalibrateError::TooFewGroups { groups, k } => input(format!(
            "{groups} groups cannot fill {k} folds"
        ))
        .hint("the folds hold whole kinases (and whole proteins): lower --folds, or give more links bundles or curated pairs"),
        CalibrateError::OneClass { .. } => input(e.to_string()).hint(
            "every training split needs positives and negatives: give more curated pairs that match the links, or lower --folds",
        ),
        e => input(e.to_string()),
    }
}

/// Run `ptmlink calibrate`; see the module documentation.
///
/// # Errors
/// Unusable inputs (reported with what to do), inconsistent bundles, too little data, or an output folder that is not
/// usable.
pub fn run_calibrate(
    req: &CalibrateRequest,
    progress: &dyn Progress,
) -> Result<CalibrateOutcome, PipelineError> {
    if req.links.is_empty() {
        return Err(
            input("no links bundle given").hint("give --links DIR (repeat it for several bundles)")
        );
    }
    if req.folds < 2 {
        return Err(input("--folds must be at least 2"));
    }
    if req.inner_folds < 2 {
        return Err(input("inner folds must be at least 2"));
    }
    if !(req.percentile_clip > 0.0 && req.percentile_clip < 0.5) {
        return Err(input(format!(
            "the percentile clip must be in (0, 0.5), got {}",
            req.percentile_clip
        )));
    }
    let grid = LambdaGrid::log_spaced(req.lambda.0, req.lambda.1, req.lambda.2).map_err(cal_err)?;
    check_out_dir(&req.out, req.overwrite)?;
    let mut inputs: Vec<(&str, &Path)> = vec![("curated pairs file", &req.curated)];
    for l in &req.links {
        inputs.push(("links bundle", l));
    }
    check_inputs_outside_out(&req.out, &inputs)?;

    let curated = read_curated(&req.curated).map_err(|e| {
        input(e.to_string()).hint("the curated pairs file has the columns source_id, target_id, evidence_class, source_db, reference and optionally licence")
    })?;

    // Bundles: intact, and all about the same features.
    let mut infos: Vec<BundleInfo> = Vec::new();
    for dir in &req.links {
        infos.push(open_bundle(dir)?);
    }
    let facts: Vec<RunFacts> = infos
        .iter()
        .map(|b| RunFacts::from_manifest(&b.manifest))
        .collect();
    for (b, f) in infos.iter().zip(&facts) {
        if f.library_version.is_none() {
            return Err(input(format!(
                "{}: the Kinase Library version of the bundle is unknown",
                b.path
            ))
            .hint("a calibration is tied to a library version; score with a fetched library (`ptmlink fetch kinase-library`) or an installed package whose version can be read"));
        }
        if f.links_format.as_deref() != Some(LINKS_FORMAT) {
            return Err(input(format!("{}: not a {LINKS_FORMAT} bundle", b.path)));
        }
    }
    for (b, f) in infos.iter().zip(&facts).skip(1) {
        let diff = mismatches(&facts[0], f);
        if !diff.is_empty() {
            return Err(input(format!(
                "{} and {} were not made the same way:\n  {}",
                infos[0].path,
                b.path,
                diff.join("\n  ")
            ))
            .hint("the bundles of one calibration must share the library, the scoring mode, the networks and walk parameters and the gate; re-run `ptmlink score` with the same options"));
        }
    }
    let requires = facts[0].clone();
    // A bundle scored with a percentile cut or top-k lacks exactly the low-percentile negatives (and any curated
    // positive below the cut): the base rate, the intercept and AUROC/AUPRC would be biased.
    let mut truncated: Vec<Value> = Vec::new();
    for b in &infos {
        let p = |k: &str| b.manifest.pointer(k).filter(|v| !v.is_null()).cloned();
        let (min_pct, top_k) = (p("/options/min_percentile"), p("/options/top_k"));
        let dropped = b
            .manifest
            .pointer("/counts/links/dropped/total")
            .and_then(Value::as_u64)
            .unwrap_or(0);
        if min_pct.is_some() || top_k.is_some() || dropped > 0 {
            truncated.push(json!({
                "path": b.path, "min_percentile": min_pct, "top_k": top_k, "dropped_total": dropped,
            }));
        }
    }
    if !truncated.is_empty() && !req.allow_truncated {
        let t = &truncated[0];
        return Err(input(format!(
            "{} was scored with a cut (min_percentile {}, top_k {}, {} links dropped): its negatives are truncated, so the base rate, the intercept and the metrics would be biased",
            t["path"].as_str().unwrap_or("?"),
            t["min_percentile"],
            t["top_k"],
            t["dropped_total"]
        ))
        .hint("score again without --min-percentile and --top-k; or pass --allow-truncated (Python: allow_truncated=True) to accept the bias, which calibration.json then records"));
    }

    // Rows.
    progress.update(&ProgressUpdate {
        stage: Stage::Read,
        done: 0,
        total: Some(infos.len() as u64),
    });
    let mut collector = Collector::new();
    for (i, b) in infos.iter().enumerate() {
        collector.add_bundle(Path::new(&b.path), b.has_context, b.has_gate, &curated)?;
        progress.update(&ProgressUpdate {
            stage: Stage::Read,
            done: i as u64 + 1,
            total: Some(infos.len() as u64),
        });
        if progress.cancelled() {
            return Err(cal_err(CalibrateError::Cancelled));
        }
    }
    let mut data = collector.finish();
    if data.stats.positives == 0 {
        return Err(input(format!(
            "no link of the bundles is a curated pair ({} curated pairs, {} sites with links, {} links)",
            curated.report.pairs,
            data.sites_in_links.len(),
            data.stats.links_read
        ))
        .hint("the curated pairs must name the kinases (UniProt accessions) and the sites (UNIPROT-RESIDUE-POSITION-PTM) of the links"));
    }

    // The curated edges of the context networks, when asked (`--mask-curated`).
    let mask_graphs = match &req.mask {
        Some(m) => Some(load_networks(m, &requires, &data, &infos[0].manifest)?),
        None => None,
    };
    let mut mask_records: Vec<MaskRecord> = Vec::new();
    if let (Some(m), Some((graphs, params))) = (&req.mask, &mask_graphs) {
        if m.mode == MaskMode::All {
            let nets = MaskNetworks {
                graphs,
                params: *params,
            };
            mask_records = mask_all(&mut data, &nets);
        }
    }

    // Candidate feature sets: one per combination of raw / degree-corrected per network.
    let nets: Vec<String> = requires.networks.keys().cloned().collect();
    let include_gate = requires.gate;
    let n_cand = 1usize << nets.len();
    let variants_of = |cand: usize| -> Vec<Variant> {
        (0..nets.len())
            .map(|j| {
                if cand >> j & 1 == 1 {
                    Variant::DegreeCorrected
                } else {
                    Variant::Raw
                }
            })
            .collect()
    };
    let spec = FeatureSpec {
        networks: nets.clone(),
        include_gate,
        percentile_clip: req.percentile_clip,
    };
    let mut cands: Vec<Dataset> = Vec::with_capacity(n_cand);
    for cand in 0..n_cand {
        let vs = variants_of(cand);
        let rows: Vec<LinkRow> = data
            .rows
            .iter()
            .map(|r| LinkRow {
                label: r.label,
                kinase: r.kinase,
                protein: r.protein,
                percentile: r.percentile,
                log2_score: r.log2_score,
                context: nets
                    .iter()
                    .zip(&vs)
                    .map(|(n, v)| context_slot(n, *v).and_then(|s| r.context[s]))
                    .collect(),
                gate: r.gate,
            })
            .collect();
        cands.push(build_dataset(&rows, &spec).map_err(cal_err)?);
    }
    let imputed: Vec<(String, u64)> = cands[0].imputed.clone();

    let cfg_for = |grouping| CvConfig {
        grouping,
        outer_k: req.folds,
        inner_k: req.inner_folds,
        seed: req.seed,
        lambda_grid: grid.clone(),
        fit: FitOptions::default(),
        weighting: req.weighting,
        isotonic: req.isotonic,
        reliability_edges: metrics::equal_width_edges(10),
    };
    let total_steps = (2 * req.folds + 1) as u64;
    let mut done_steps = 0u64;
    let mut tick = |progress: &dyn Progress| {
        done_steps += 1;
        progress.update(&ProgressUpdate {
            stage: Stage::Calibrate,
            done: done_steps,
            total: Some(total_steps),
        });
        !progress.cancelled()
    };
    progress.update(&ProgressUpdate {
        stage: Stage::Calibrate,
        done: 0,
        total: Some(total_steps),
    });
    let all_variants: Vec<Vec<Variant>> = (0..n_cand).map(variants_of).collect();
    let held_nets: Option<MaskNetworks<'_>> = match (&req.mask, &mask_graphs) {
        (Some(m), Some((graphs, params))) if m.mode == MaskMode::HeldOut => Some(MaskNetworks {
            graphs: graphs.as_slice(),
            params: *params,
        }),
        _ => None,
    };
    let mut fold_records: BTreeMap<&str, Vec<MaskRecord>> = BTreeMap::new();
    let mut cv_split =
        |grouping: Grouping, name: &'static str| -> Result<SelectedCv, PipelineError> {
            let eval = held_nets.as_ref().map(|n| HeldOutMask {
                data: &data,
                nets: n,
                spec: &spec,
                variants: &all_variants,
                records: std::sync::Mutex::new(Vec::new()),
            });
            let cv = cross_validate_select_with(
                &cands,
                &cfg_for(grouping),
                eval.as_ref().map(|e| e as &dyn super::cv::EvalFeatures),
                &mut |_| tick(progress),
            )
            .map_err(cal_err)?;
            if let Some(e) = eval {
                let mut recs = e.records.into_inner().expect("mask records");
                recs.sort_by(|a, b| (a.fold, &a.network).cmp(&(b.fold, &b.network)));
                fold_records.insert(name, recs);
            }
            Ok(cv)
        };
    let cv_kinase = cv_split(Grouping::Kinase, "kinase")?;
    let cv_protein = cv_split(Grouping::Protein, "protein")?;
    let fit = fit_select(&cands, &cfg_for(Grouping::Kinase)).map_err(cal_err)?;
    tick(progress);
    let chosen_variants: Vec<(String, Variant)> =
        nets.iter().cloned().zip(variants_of(fit.chosen)).collect();

    let mut warnings = Vec::new();
    if fit.calibrator.nonconverged_fits > 0 {
        warnings.push(format!(
            "{} logistic fits did not converge; see model.fit in calibration.json",
            fit.calibrator.nonconverged_fits
        ));
    }
    for (name, cv) in [("kinase", &cv_kinase), ("protein", &cv_protein)] {
        let n: usize = cv
            .folds
            .iter()
            .map(|f| f.calibrator.nonconverged_fits)
            .sum();
        if n > 0 {
            warnings.push(format!(
                "{n} logistic fits of the {name} split did not converge"
            ));
        }
    }

    let mask_json = mask_block(req, &mask_records, &fold_records);
    let doc = build_document(&Build {
        mask: &mask_json,
        truncated: &truncated,
        req,
        grid: &grid,
        infos: &infos,
        requires: &requires,
        curated: &curated,
        data: &data,
        nets: &nets,
        include_gate,
        variants_of: &variants_of,
        cands: &cands,
        imputed: &imputed,
        cv_kinase: &cv_kinase,
        cv_protein: &cv_protein,
        fit_chosen: fit.chosen,
        fit_scores: &fit.candidate_scores,
        fit_cal: &fit.calibrator,
        chosen_variants: &chosen_variants,
    });
    std::fs::create_dir_all(&req.out).map_err(|e| {
        PipelineError::new(ErrorKind::Bundle, format!("{}: {e}", req.out.display()))
    })?;
    let cal_path = req.out.join("calibration.json");
    let rep_path = req.out.join("report.md");
    let mut text = serde_json::to_string_pretty(&doc).unwrap_or_default();
    text.push('\n');
    std::fs::write(&cal_path, text).map_err(|e| {
        PipelineError::new(ErrorKind::Bundle, format!("{}: {e}", cal_path.display()))
    })?;
    std::fs::write(&rep_path, report_markdown(&doc)).map_err(|e| {
        PipelineError::new(ErrorKind::Bundle, format!("{}: {e}", rep_path.display()))
    })?;
    // The file must be readable by `score --calibration`: read it back, so a bad file is never left behind unnoticed.
    super::model::Calibration::read(&cal_path).map_err(|e| {
        PipelineError::new(
            ErrorKind::Bundle,
            format!("internal error: the calibration just written cannot be read back: {e}"),
        )
    })?;
    Ok(CalibrateOutcome {
        out: req.out.clone(),
        calibration: cal_path,
        report: rep_path,
        rows: data.rows.len() as u64,
        positives: data.stats.positives,
        negatives: data.stats.negatives,
        sites_used: data.stats.sites_used,
        sites_without_positive: data.stats.sites_without_positive,
        kinases: data.kinases.len(),
        proteins: data.proteins.len(),
        variants: chosen_variants
            .iter()
            .map(|(n, v)| (n.clone(), v.name().to_owned()))
            .collect(),
        lambda: fit.calibrator.lambda,
        isotonic: fit.calibrator.isotonic.is_some(),
        kinase_split: SplitSummary {
            folds: cv_kinase.folds.len(),
            pooled: cv_kinase.pooled.clone(),
        },
        protein_split: SplitSummary {
            folds: cv_protein.folds.len(),
            pooled: cv_protein.pooled.clone(),
        },
        warnings,
    })
}

struct Build<'a> {
    truncated: &'a [Value],
    mask: &'a Value,
    req: &'a CalibrateRequest,
    grid: &'a LambdaGrid,
    infos: &'a [BundleInfo],
    requires: &'a RunFacts,
    curated: &'a CuratedPairs,
    data: &'a Collected,
    nets: &'a [String],
    include_gate: bool,
    variants_of: &'a dyn Fn(usize) -> Vec<Variant>,
    cands: &'a [Dataset],
    imputed: &'a [(String, u64)],
    cv_kinase: &'a SelectedCv,
    cv_protein: &'a SelectedCv,
    fit_chosen: usize,
    fit_scores: &'a [f64],
    fit_cal: &'a FittedCalibrator,
    chosen_variants: &'a [(String, Variant)],
}

/// The `mask` block of `calibration.json`: always present, so a file says whether its metrics are masked.
fn mask_block(
    req: &CalibrateRequest,
    all: &[MaskRecord],
    folds: &BTreeMap<&str, Vec<MaskRecord>>,
) -> Value {
    let Some(m) = &req.mask else {
        return json!({
            "mode": "off",
            "label_leakage": LEAKAGE_NOTE,
            "note": "no curated edge was removed from the context networks (--mask-curated off, the default): the metrics of a model with context are not clean estimates",
        });
    };
    let (applies, stored) = match m.mode {
        MaskMode::HeldOut => (
            "the context of the held-out rows of each outer fold is computed on the network without the direct edge between the kinase and the protein of each held-out curated pair; training rows are not masked",
            "the stored model is fitted on the unmasked context of all rows",
        ),
        MaskMode::All => (
            "the direct edge between the kinase and the protein of every curated pair of the rows is removed from the network that gives the context of all rows, training and held-out",
            "the stored model is fitted on the masked context of all rows",
        ),
    };
    json!({
        "mode": m.mode.name(),
        "label_leakage": LEAKAGE_NOTE,
        "applies_to": applies,
        "stored_model": stored,
        "all_rows": all.iter().map(MaskRecord::to_json).collect::<Vec<_>>(),
        "folds": {
            "kinase": folds.get("kinase").map(|v| v.iter().map(MaskRecord::to_json).collect::<Vec<_>>()),
            "protein": folds.get("protein").map(|v| v.iter().map(MaskRecord::to_json).collect::<Vec<_>>()),
        },
        "edge": "the network edge between the curated kinase and the protein of its site (networks have proteins, not sites); weights of the remaining edges are re-normalised by the walk",
    })
}

fn metrics_json(m: &Metrics) -> Value {
    json!({
        "n": m.n, "n_positive": m.n_pos, "auroc": m.auroc, "auprc": m.auprc,
        "brier": m.brier, "log_loss": m.log_loss,
    })
}

fn reliability_json(r: &[ReliabilityBin]) -> Value {
    Value::Array(
        r.iter()
            .map(|b| json!({"lo": b.lo, "hi": b.hi, "n": b.n, "mean_predicted": b.mean_predicted, "observed": b.observed}))
            .collect(),
    )
}

fn assignment_json(a: &FoldAssignment, names: &[String]) -> Value {
    json!({
        "k": a.k,
        "seed": a.seed,
        "algorithm": FoldAssignment::ALGORITHM,
        "rows_per_fold": a.fold_rows,
        "groups": a.groups.iter()
            .map(|(g, f)| json!({"group": names[*g as usize], "fold": f}))
            .collect::<Vec<_>>(),
    })
}

fn variant_map(nets: &[String], vs: &[Variant]) -> Value {
    Value::Object(
        nets.iter()
            .zip(vs)
            .map(|(n, v)| (n.clone(), json!(v.name())))
            .collect::<Map<_, _>>(),
    )
}

fn split_json(b: &Build<'_>, cv: &SelectedCv, names: &[String]) -> (Value, Value, Value) {
    let metrics = json!({
        "folds": cv.folds.iter().map(|f| {
            let mut m = metrics_json(&f.metrics);
            m["fold"] = json!(f.fold);
            m["n_train"] = json!(f.n_train);
            m
        }).collect::<Vec<_>>(),
        "pooled": metrics_json(&cv.pooled),
        "reliability": reliability_json(&cv.reliability),
        "reliability_of": "pooled out-of-fold predictions, equal-width bins",
    });
    let folds = assignment_json(&cv.assignment, names);
    let chosen = json!(cv.folds.iter().map(|f| json!({
        "fold": f.fold,
        "lambda": f.calibrator.lambda,
        "lambda_scores": f.calibrator.lambda_scores.iter().map(|s| json!([s.0, s.1])).collect::<Vec<_>>(),
        "context_candidate": f.chosen,
        "context_variants": variant_map(b.nets, &(b.variants_of)(f.chosen)),
        "context_candidate_scores": f.candidate_scores,
        "isotonic_used": f.calibrator.isotonic.is_some(),
        "isotonic_decision": isotonic_decision_json(&f.calibrator),
        "nonconverged_fits": f.calibrator.nonconverged_fits,
    })).collect::<Vec<_>>());
    (metrics, folds, chosen)
}

fn isotonic_decision_json(c: &FittedCalibrator) -> Value {
    let d = &c.isotonic_decision;
    json!({
        "evaluated": d.evaluated, "used": d.used,
        "brier_raw": d.brier_raw, "brier_isotonic": d.brier_isotonic,
        "log_loss_raw": d.log_loss_raw, "log_loss_isotonic": d.log_loss_isotonic,
        "rule": "used if and only if the pooled inner held-out Brier score of the isotonic predictions is strictly smaller than that of the raw predictions",
    })
}

fn build_document(b: &Build<'_>) -> Value {
    let cal = b.fit_cal;
    let s = &b.data.stats;
    let (kin_metrics, kin_folds, kin_chosen) = split_json(b, b.cv_kinase, &b.data.kinases);
    let (prot_metrics, prot_folds, prot_chosen) = split_json(b, b.cv_protein, &b.data.proteins);
    let features: Vec<Value> = cal
        .names
        .iter()
        .enumerate()
        .map(|(k, name)| {
            json!({
                "name": name,
                "mean": cal.standardiser.mean[k],
                "sd": cal.standardiser.sd[k],
                "coefficient": cal.model.coef[k],
                "constant_in_training": cal.standardiser.constant[k],
            })
        })
        .collect();
    let context: Vec<Value> = b
        .chosen_variants
        .iter()
        .map(|(n, v)| {
            let col = match v {
                Variant::Raw => format!("context_{n}"),
                Variant::DegreeCorrected => format!("context_{n}_dc"),
            };
            json!({"network": n, "variant": v.name(), "column": col})
        })
        .collect();
    let candidates: Vec<Value> = (0..b.cands.len())
        .map(|c| {
            json!({
                "id": c,
                "variants": variant_map(b.nets, &(b.variants_of)(c)),
                "score_all_rows": b.fit_scores[c],
            })
        })
        .collect();
    let fit_report = &cal.model.report;
    let iso = cal.isotonic.as_ref().map(|i| {
        i.blocks()
            .iter()
            .map(|x| json!([x.0, x.1, x.2]))
            .collect::<Vec<_>>()
    });
    let mut licence_resources = Vec::new();
    for (name, r) in &b.curated.resources {
        licence_resources.push(json!({
            "source_db": name,
            "rows": r.rows,
            "licences": r.licences,
            "rows_without_licence": r.rows_without_licence,
            "licence_unknown": r.rows_without_licence > 0 || r.licences.is_empty(),
        }));
    }
    // STRING credit and OmniPath licences come from the bundles' manifests, as they recorded them.
    let first = &b.infos[0].manifest;
    let string_credit = first
        .pointer("/context/networks/string")
        .filter(|v| !v.is_null())
        .map(|n| {
            json!({
                "licence": n.get("licence"),
                "licence_url": n.get("licence_url"),
                "credit": n.get("credit"),
                "changes": n.get("changes"),
                "source_version": n.get("source_version"),
            })
        });
    let omnipath_licences = first
        .pointer("/context/networks/omnipath")
        .filter(|v| !v.is_null())
        .map(|n| json!({"licences_block": n.get("licences_block"), "source_version": n.get("source_version")}));
    let attribution: Vec<Value> = CITATIONS
        .iter()
        .map(|c| {
            json!({
                "authors": c.authors, "title": c.title, "journal": c.journal, "year": c.year,
                "volume": c.volume, "pages": c.pages, "doi": c.doi,
            })
        })
        .collect();
    let mut by_reason: BTreeMap<&str, u64> = BTreeMap::new();
    let mut not_used = 0u64;
    for pair in b.curated.pairs.keys() {
        if b.data.curated_used.contains(pair) {
            continue;
        }
        not_used += 1;
        let reason = if b.data.curated_seen.contains(pair) {
            "link_not_usable_or_site_duplicate_or_no_positive_type"
        } else if b.data.sites_in_links.contains(&pair.1) {
            "kinase_not_scored_for_site"
        } else {
            "site_not_in_links"
        };
        *by_reason.entry(reason).or_default() += 1;
    }
    let mut warnings: Vec<String> = Vec::new();
    if b.curated
        .resources
        .values()
        .any(|r| r.licences.is_empty() || r.rows_without_licence > 0)
    {
        warnings.push("at least one curated resource has no licence recorded in the curated file; its terms are unknown and must be checked before this calibration is shared".into());
    }
    let created = utc_now();
    let bundle_records: Vec<Value> = b
        .infos
        .iter()
        .map(|i| {
            json!({
                "path": i.path,
                "manifest_sha256": i.manifest_sha256,
                "created": i.manifest.get("created"),
                "generator": i.manifest.get("generator"),
                "links": i.manifest.pointer("/counts/links/written"),
                "sites": i.manifest.pointer("/counts/sites/read"),
                "outputs": i.manifest.get("outputs"),
                "expressed_sha256": i.manifest.pointer("/gate/expressed/sha256"),
            })
        })
        .collect();
    json!({
        "format": CALIBRATION_FORMAT,
        "generator": {"name": "ptmlink", "version": crate::VERSION, "git_commit": GIT_COMMIT},
        "created": created,
        "requires": b.requires.to_value(),
        "settings": {
            "folds": b.req.folds,
            "inner_folds": b.req.inner_folds,
            "seed": b.req.seed,
            "lambda_grid": {
                "min": b.req.lambda.0, "max": b.req.lambda.1, "n": b.req.lambda.2,
                "values": b.grid.values(), "spacing": "log", "source": "user",
            },
            "percentile_clip": {"value": b.req.percentile_clip, "source": "user"},
            "class_weighting": match b.req.weighting { ClassWeighting::None => "none", ClassWeighting::Balanced => "balanced" },
            "isotonic_mode": match b.req.isotonic { IsotonicMode::Off => "off", IsotonicMode::Auto => "auto" },
            "newton": {"max_iter": FitOptions::default().max_iter, "grad_tol": FitOptions::default().grad_tol},
            "reliability_bins": 10,
            "primary_split": "kinase",
            "allow_truncated": b.req.allow_truncated,
        },
        "parameters": {
            "rwr": b.requires.rwr.map(|r| json!({
                "restart": r.restart, "tol": r.tol, "max_iter": r.max_iter,
                "source": "user",
                "record": "context.rwr of the manifests of the links bundles in inputs.links_bundles (given explicitly when they were made; not tuned by ptmlink calibrate)",
            })),
            "string_threshold": b.requires.networks.get("string").and_then(|n| n.threshold).map(|t| json!({
                "value": t, "source": "user",
                "record": "context.networks.string.threshold of the manifests of the links bundles (given explicitly; not tuned by ptmlink calibrate)",
            })),
        },
        "model": {
            "kind": "l2-regularised logistic regression on standardised features (Newton / IRLS), optional isotonic step",
            "features": features,
            "intercept": cal.model.intercept,
            "percentile_clip": b.req.percentile_clip,
            "context": context,
            "gate": b.include_gate,
            "imputation": "a null context is imputed 0 on the raw scale and missing_<network> is 1; a null gate is 0 and gate_missing is 1; the mean and sd used for standardising include the imputed rows",
            "lambda": {
                "value": cal.lambda,
                "chosen_on": "inner grouped cross-validation (by kinase) on all training rows; pooled out-of-fold log-loss, ties to the larger lambda",
                "scores": cal.lambda_scores.iter().map(|s| json!([s.0, s.1])).collect::<Vec<_>>(),
                "outer_folds": {"kinase": kin_chosen_lambdas(&kin_chosen), "protein": kin_chosen_lambdas(&prot_chosen)},
            },
            "isotonic": {
                "used": cal.isotonic.is_some(),
                "decision": isotonic_decision_json(cal),
                "value_bounds": cal.isotonic.as_ref().map(|_| {
                    let (lo, hi) = super::isotonic::Isotonic::bounds(b.data.rows.len());
                    json!({"rule": "block values are clamped to [1/(n+2), 1-1/(n+2)], n = the rows the step was fitted on", "n": b.data.rows.len(), "lo": lo, "hi": hi})
                }),
                "blocks": iso,
            },
            "fit": {
                "converged": fit_report.converged, "iterations": fit_report.iterations,
                "grad_norm": fit_report.grad_norm, "separated": fit_report.separated,
                "objective": fit_report.objective, "step_halvings": fit_report.step_halvings,
                "nonconverged_fits": cal.nonconverged_fits,
            },
        },
        "context_selection": {
            "rule": "per network, the raw or the degree-corrected context column; every combination is a candidate, scored by the best pooled inner out-of-fold log-loss over the lambda grid on the TRAINING rows of each outer fold; the smallest wins, ties go to the earlier candidate (raw before degree-corrected, omnipath before string)",
            "candidates": candidates,
            "chosen_candidate": b.fit_chosen,
            "chosen": variant_map(b.nets, &b.chosen_variants.iter().map(|c| c.1).collect::<Vec<_>>()),
            "chosen_on": "all rows (the stored model); see folds_chosen for the choice inside each outer fold",
            "folds_chosen": {"kinase": kin_chosen, "protein": prot_chosen},
        },
        "mask": b.mask,
        "folds": {"kinase": kin_folds, "protein": prot_folds},
        "metrics": {"kinase": kin_metrics, "protein": prot_metrics},
        "data": {
            "rows": b.data.rows.len(),
            "positives": s.positives,
            "negatives": s.negatives,
            "kinases": b.data.kinases.len(),
            "proteins": b.data.proteins.len(),
            "sites_used": s.sites_used,
            "sites_without_positive": s.sites_without_positive,
            "links_in_sites_without_positive": s.links_in_sites_without_positive,
            "duplicate_sites": s.duplicate_sites,
            "links_in_duplicate_sites": s.links_in_duplicate_sites,
            "links_read": s.links_read,
            "links_skipped": s.skipped.iter().map(|(k, v)| ((*k).to_owned(), json!(v))).collect::<Map<_, _>>(),
            "links_of_other_kin_type": s.other_kin_type,
            "rows_with_imputed_feature": b.imputed.iter().map(|(k, v)| (k.clone(), json!(v))).collect::<Map<_, _>>(),
            "curated_pairs": {
                "in_file": b.curated.report.pairs,
                "used_as_positive": b.data.curated_used.len(),
                "not_used": not_used,
                "not_used_by_reason": by_reason.iter().map(|(k, v)| ((*k).to_owned(), json!(v))).collect::<Map<_, _>>(),
            },
            "closed_world": CLOSED_WORLD,
            "truncated_bundles": b.truncated,
        },
        "inputs": {
            "links_bundles": bundle_records,
            "curated": {
                "file": b.curated.path,
                "sha256": b.curated.sha256,
                "rows_read": b.curated.report.rows_read,
                "pairs": b.curated.report.pairs,
                "duplicates_merged": b.curated.report.duplicates_merged,
                "skipped": b.curated.report.skipped.iter().map(|(k, v)| (k.clone(), json!(v))).collect::<Map<_, _>>(),
            },
        },
        "licence": {
            "licence": CALIBRATION_LICENCE,
            "attribution": {
                "text": "Derived from scores of the Kinase Library (CC BY-NC-SA 3.0): Johnson et al. 2023, Nature 613:759-766, doi:10.1038/s41586-022-05575-3, and Yaron-Barir et al. 2024, Nature 629:1174-1181, doi:10.1038/s41586-024-07407-y. Attribution, non-commercial use and share-alike apply to this file.",
                "citations": attribution,
            },
            "string": string_credit,
            "omnipath": omnipath_licences,
            "curated_resources": licence_resources,
            "no_redistribution": licence_resources.iter().any(|r| r["licence_unknown"] == json!(true)),
            "not_for_redistribution_inside_crate": NOT_FOR_CRATE,
            "warnings": warnings,
        },
    })
}

fn kin_chosen_lambdas(chosen: &Value) -> Value {
    Value::Array(
        chosen
            .as_array()
            .map(|a| {
                a.iter()
                    .map(|f| json!({"fold": f["fold"], "lambda": f["lambda"]}))
                    .collect()
            })
            .unwrap_or_default(),
    )
}

fn num(v: &Value) -> String {
    v.as_f64().map_or("n/a".to_string(), |x| format!("{x:.4}"))
}

/// `report.md`: aggregate numbers only (no per-link Kinase Library value).
fn report_markdown(doc: &Value) -> String {
    let mut s = String::new();
    let g = |p: &str| doc.pointer(p).cloned().unwrap_or(Value::Null);
    let _ = writeln!(s, "# ptmlink calibration report\n");
    let _ = writeln!(
        s,
        "Format `{}`, written by ptmlink {} on {}.\n",
        CALIBRATION_FORMAT,
        g("/generator/version").as_str().unwrap_or("?"),
        g("/created").as_str().unwrap_or("?")
    );
    let _ = writeln!(s, "## Data\n");
    for (label, p) in [
        ("training rows", "/data/rows"),
        ("positives", "/data/positives"),
        ("negatives", "/data/negatives"),
        ("kinases", "/data/kinases"),
        ("substrate proteins", "/data/proteins"),
        ("sites used", "/data/sites_used"),
        (
            "sites with links and no curated pair (not used)",
            "/data/sites_without_positive",
        ),
        ("curated pairs in the file", "/data/curated_pairs/in_file"),
        (
            "curated pairs used as positives",
            "/data/curated_pairs/used_as_positive",
        ),
        ("curated pairs not used", "/data/curated_pairs/not_used"),
    ] {
        let _ = writeln!(s, "- {label}: {}", g(p));
    }
    if let Some(m) = g("/data/curated_pairs/not_used_by_reason").as_object() {
        for (k, v) in m {
            let _ = writeln!(s, "  - not used, {k}: {v}");
        }
    }
    if let Some(m) = g("/data/links_skipped").as_object() {
        for (k, v) in m {
            let _ = writeln!(s, "- links skipped, {k}: {v}");
        }
    }
    if let Some(m) = g("/data/rows_with_imputed_feature").as_object() {
        for (k, v) in m {
            let _ = writeln!(s, "- rows with `{k}` imputed (missing indicator set): {v}");
        }
    }
    let _ = writeln!(s, "\n{}\n", g("/data/closed_world").as_str().unwrap_or(""));
    let _ = writeln!(s, "## Label leakage and the mask\n");
    let _ = writeln!(s, "- mask (`--mask-curated`): {}", g("/mask/mode"));
    let _ = writeln!(s, "- {}", g("/mask/label_leakage").as_str().unwrap_or(""));
    if let Some(t) = g("/mask/applies_to").as_str() {
        let _ = writeln!(s, "- {t}");
    }
    if let Some(t) = g("/mask/stored_model").as_str() {
        let _ = writeln!(s, "- {t}");
    }
    let _ = writeln!(s);
    let _ = writeln!(s, "## Model\n");
    let _ = writeln!(
        s,
        "- lambda: {} (grid {} to {}, {} values, log-spaced; the grid is the user's)",
        g("/model/lambda/value"),
        g("/settings/lambda_grid/min"),
        g("/settings/lambda_grid/max"),
        g("/settings/lambda_grid/n")
    );
    let _ = writeln!(
        s,
        "- percentile clip: {} (the user's)",
        g("/settings/percentile_clip/value")
    );
    let _ = writeln!(s, "- isotonic step used: {}", g("/model/isotonic/used"));
    if let Some(m) = g("/context_selection/chosen").as_object() {
        for (k, v) in m {
            let _ = writeln!(s, "- context of {k}: {v}");
        }
    }
    let _ = writeln!(
        s,
        "- features: {}",
        g("/model/features")
            .as_array()
            .map(|a| a
                .iter()
                .filter_map(|f| f["name"].as_str())
                .collect::<Vec<_>>()
                .join(", "))
            .unwrap_or_default()
    );
    let _ = writeln!(
        s,
        "- walk parameters and STRING threshold: as the links bundles were made (source: user), not tuned here\n"
    );
    for (split, title) in [
        ("kinase", "by kinase (primary)"),
        ("protein", "by substrate protein"),
    ] {
        let _ = writeln!(s, "## Held-out groups, {title}\n");
        let _ = writeln!(
            s,
            "| fold | n | positives | AUROC | AUPRC | Brier | log-loss |\n|---|---|---|---|---|---|---|"
        );
        if let Some(a) = g(&format!("/metrics/{split}/folds")).as_array() {
            for f in a {
                let _ = writeln!(
                    s,
                    "| {} | {} | {} | {} | {} | {} | {} |",
                    f["fold"],
                    f["n"],
                    f["n_positive"],
                    num(&f["auroc"]),
                    num(&f["auprc"]),
                    num(&f["brier"]),
                    num(&f["log_loss"])
                );
            }
        }
        let p = g(&format!("/metrics/{split}/pooled"));
        let _ = writeln!(
            s,
            "| pooled | {} | {} | {} | {} | {} | {} |\n",
            p["n"],
            p["n_positive"],
            num(&p["auroc"]),
            num(&p["auprc"]),
            num(&p["brier"]),
            num(&p["log_loss"])
        );
        let _ = writeln!(
            s,
            "Reliability (pooled out-of-fold):\n\n| bin | n | mean predicted | observed |\n|---|---|---|---|"
        );
        if let Some(a) = g(&format!("/metrics/{split}/reliability")).as_array() {
            for b in a {
                let _ = writeln!(
                    s,
                    "| {:.1}-{:.1} | {} | {} | {} |",
                    b["lo"].as_f64().unwrap_or(0.0),
                    b["hi"].as_f64().unwrap_or(0.0),
                    b["n"],
                    num(&b["mean_predicted"]),
                    num(&b["observed"])
                );
            }
        }
        let _ = writeln!(s);
    }
    let _ = writeln!(
        s,
        "AUPRC of a random scorer is the share of positives, not 0.5. The metrics are pessimistic (closed world).\n"
    );
    let _ = writeln!(s, "## Licence\n");
    let _ = writeln!(
        s,
        "{}\n",
        g("/licence/attribution/text").as_str().unwrap_or("")
    );
    let _ = writeln!(s, "{}\n", NOT_FOR_CRATE);
    if let Some(a) = g("/licence/curated_resources").as_array() {
        for r in a {
            let _ = writeln!(
                s,
                "- curated resource `{}`: licences {}{}",
                r["source_db"].as_str().unwrap_or(""),
                r["licences"],
                if r["licence_unknown"] == json!(true) {
                    " (licence unknown for some rows)"
                } else {
                    ""
                }
            );
        }
    }
    s
}

/// The set of files `ptmlink calibrate` writes (for the `--overwrite` check).
pub const OUTPUT_FILES: [&str; 2] = ["calibration.json", "report.md"];
