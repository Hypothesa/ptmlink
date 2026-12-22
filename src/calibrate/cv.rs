//! Nested grouped cross-validation: the only place where hyperparameters are chosen.
//!
//! For each **outer** fold (whole groups held out, [`GroupKFold`]) the training rows alone are used to
//!
//! 1. split themselves again into `inner_k` **inner** folds, grouped the same way (so inner held-out groups are unseen
//!    in the inner fit too);
//! 2. score every lambda of the caller's grid by the **pooled inner out-of-fold log-loss** (weighted by the class
//!    weights when [`ClassWeighting::Balanced`]); the smallest wins and **ties go to the larger lambda** (more
//!    shrinkage);
//! 3. decide the isotonic step ([`IsotonicMode::Auto`]): with the chosen lambda the inner out-of-fold predictions of
//!    all training rows exist; for each inner fold `j`, an isotonic map is fitted on the out-of-fold predictions of
//!    the *other* inner folds and applied to fold `j`'s. **Rule: the isotonic step is used if and only if its pooled
//!    Brier score over the held-out inner folds is strictly smaller than the raw predictions' Brier score.** (Brier,
//!    not log-loss: a step function reaches 0 and 1, where log-loss is unbounded.) The log-losses of both are recorded
//!    for information. Small caveat, stated: the out-of-fold predictions of the other inner folds came from models
//!    that saw fold `j`'s rows, so the decision is slightly optimistic for the isotonic step; the outer test fold is
//!    never involved.
//! 4. fit the final model on all training rows with the chosen lambda (standardisation from these rows only) and, if
//!    chosen, the isotonic map on the inner out-of-fold predictions.
//!
//! The outer test fold is then predicted and scored. Nothing about the test fold's labels reaches steps 1 to 4.
//! [`fit_calibrator`] runs the same steps on all rows (what `ptmlink calibrate` stores).

use rayon::prelude::*;

use super::{
    CalibrateError,
    features::{Dataset, Standardiser},
    folds::{FoldAssignment, GroupKFold, Grouping, LambdaGrid, SplitMix64},
    isotonic::Isotonic,
    logistic::{FitOptions, LogisticModel, balanced_weights, fit_logistic},
    metrics::{self, Metrics, ReliabilityBin},
};

/// Class weights in the fits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassWeighting {
    /// Every row weight 1 (default choice of the caller; probabilities stay on the base rate).
    None,
    /// Both classes get the same total weight. Shifts probabilities; combine with the isotonic step.
    Balanced,
}

/// The isotonic step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IsotonicMode {
    /// Never.
    Off,
    /// Chosen by the inner folds (rule in the module documentation).
    Auto,
}

/// Settings of the cross-validation. No field has a hidden default: the caller states them all.
#[derive(Debug, Clone, PartialEq)]
pub struct CvConfig {
    /// Grouping of the folds.
    pub grouping: Grouping,
    /// Outer folds.
    pub outer_k: usize,
    /// Inner folds (capped at the number of training groups).
    pub inner_k: usize,
    /// Seed of every shuffle.
    pub seed: u64,
    /// Lambdas to choose from.
    pub lambda_grid: LambdaGrid,
    /// Newton options.
    pub fit: FitOptions,
    /// Class weights.
    pub weighting: ClassWeighting,
    /// Isotonic step.
    pub isotonic: IsotonicMode,
    /// Reliability bin edges (from 0 to 1).
    pub reliability_edges: Vec<f64>,
}

/// What the inner folds said about the isotonic step.
#[derive(Debug, Clone, PartialEq)]
pub struct IsotonicDecision {
    /// Whether the rule was evaluated (mode `Auto`).
    pub evaluated: bool,
    /// The step is used.
    pub used: bool,
    /// Pooled inner held-out Brier of the raw predictions (when evaluated).
    pub brier_raw: Option<f64>,
    /// Pooled inner held-out Brier of the isotonic predictions (when evaluated).
    pub brier_isotonic: Option<f64>,
    /// Log-loss of the raw predictions, for information.
    pub log_loss_raw: Option<f64>,
    /// Log-loss of the isotonic predictions, for information.
    pub log_loss_isotonic: Option<f64>,
}

/// A fitted calibrator: everything needed to predict, and how it was chosen.
#[derive(Debug, Clone, PartialEq)]
pub struct FittedCalibrator {
    /// Column names.
    pub names: Vec<String>,
    /// Training-only standardisation.
    pub standardiser: Standardiser,
    /// The final model (on standardised columns).
    pub model: LogisticModel,
    /// Chosen lambda.
    pub lambda: f64,
    /// `(lambda, pooled inner out-of-fold log-loss)` for the whole grid.
    pub lambda_scores: Vec<(f64, f64)>,
    /// The isotonic map when used.
    pub isotonic: Option<Isotonic>,
    /// The decision and its numbers.
    pub isotonic_decision: IsotonicDecision,
    /// The inner fold assignment (on the training rows, in their order).
    pub inner_assignment: FoldAssignment,
    /// Fits (inner and final) that did not converge; zero is expected.
    pub nonconverged_fits: usize,
}

impl FittedCalibrator {
    /// Probabilities for raw (unstandardised) rows, row-major with `names.len()` columns.
    pub fn predict(&self, x: &[f64]) -> Vec<f64> {
        let raw = self.model.predict_proba(&self.standardiser.apply(x));
        match &self.isotonic {
            Some(iso) => iso.predict_many(&raw),
            None => raw,
        }
    }
}

/// One outer fold.
#[derive(Debug, Clone, PartialEq)]
pub struct FoldReport {
    /// Outer fold index.
    pub fold: usize,
    /// Training rows.
    pub n_train: usize,
    /// Test rows.
    pub n_test: usize,
    /// What was chosen on the training groups and the fitted model.
    pub calibrator: FittedCalibrator,
    /// Metrics on the held-out groups.
    pub metrics: Metrics,
}

/// Result of [`cross_validate`].
#[derive(Debug, Clone, PartialEq)]
pub struct CvReport {
    /// Grouping used.
    pub grouping: Grouping,
    /// Outer assignment (store it).
    pub assignment: FoldAssignment,
    /// One report per outer fold.
    pub folds: Vec<FoldReport>,
    /// Out-of-fold probability of every row, in input order.
    pub oof: Vec<f64>,
    /// Metrics of all out-of-fold predictions pooled.
    pub pooled: Metrics,
    /// Reliability curve of the pooled out-of-fold predictions.
    pub reliability: Vec<ReliabilityBin>,
}

/// The most logistic fits that run at the same time inside one inner cross-validation.
const MAX_CONCURRENT_FITS: usize = 16;

pub(crate) fn gather(x: &[f64], p: usize, rows: &[usize]) -> Vec<f64> {
    let mut out = Vec::with_capacity(rows.len() * p);
    for r in rows {
        out.extend_from_slice(&x[r * p..(r + 1) * p]);
    }
    out
}

fn weighted_log_loss(pred: &[f64], y: &[bool], w: Option<&[f64]>) -> f64 {
    let c = metrics::LOG_LOSS_CLIP;
    let (mut s, mut t) = (0.0, 0.0);
    for i in 0..pred.len() {
        let q = pred[i].clamp(c, 1.0 - c);
        let wi = w.map_or(1.0, |w| w[i]);
        s += wi * -(if y[i] { q.ln() } else { (1.0 - q).ln() });
        t += wi;
    }
    s / t
}

/// Fit on `(x, y)` rows (standardise on them, weights from their labels), return the fitted pieces.
fn fit_rows(
    x: &[f64],
    n: usize,
    p: usize,
    y: &[bool],
    lambda: f64,
    cfg: &CvConfig,
) -> Result<(Standardiser, LogisticModel), CalibrateError> {
    let st = Standardiser::fit(x, n, p);
    let xs = st.apply(x);
    let w = match cfg.weighting {
        ClassWeighting::None => None,
        ClassWeighting::Balanced => Some(balanced_weights(y)),
    };
    let m = fit_logistic(&xs, n, p, y, w.as_deref(), lambda, &cfg.fit)?;
    Ok((st, m))
}

/// Choose lambda and the isotonic step on `rows` (training rows only) and fit the final calibrator on them.
pub(crate) fn fit_training(
    data: &Dataset,
    rows: &[usize],
    cfg: &CvConfig,
    inner_seed: u64,
) -> Result<FittedCalibrator, CalibrateError> {
    let p = data.p();
    let n = rows.len();
    let x = data.x_rows(rows);
    let y = data.y_rows(rows);
    let groups: Vec<u32> = rows.iter().map(|r| data.groups(cfg.grouping)[*r]).collect();
    let distinct = groups
        .iter()
        .collect::<std::collections::BTreeSet<_>>()
        .len();
    let inner = GroupKFold::assign(&groups, cfg.inner_k.min(distinct), inner_seed)?;
    let w_eval = match cfg.weighting {
        ClassWeighting::None => None,
        ClassWeighting::Balanced => Some(balanced_weights(&y)),
    };
    let mut nonconverged = 0usize;
    let mut best: Option<(f64, f64, Vec<f64>)> = None; // (lambda, score, oof)
    let mut scores = Vec::new();
    // Every (lambda, inner fold) fit is a pure function of its inputs, so they run in parallel and are put back **by
    // index**: the out-of-fold predictions, the scores and the counter are the same for any number of threads.
    let tasks: Vec<(usize, usize)> = (0..cfg.lambda_grid.values().len())
        .flat_map(|l| (0..inner.k).map(move |f| (l, f)))
        .collect();
    // At most `MAX_CONCURRENT_FITS` run at once: each gathers its training rows (about 50 MB at a million rows and eight
    // columns), so the memory stays bounded whatever the number of threads.
    let fit_one = |&(l, f): &(usize, usize)| -> Result<(Vec<f64>, bool), CalibrateError> {
        let lambda = cfg.lambda_grid.values()[l];
        let (tr, te) = (inner.train_rows(f), inner.test_rows(f));
        let (xtr, ytr) = (
            gather(&x, p, &tr),
            tr.iter().map(|i| y[*i]).collect::<Vec<_>>(),
        );
        let (st, m) = fit_rows(&xtr, tr.len(), p, &ytr, lambda, cfg)?;
        let pred = m.predict_proba(&st.apply(&gather(&x, p, &te)));
        Ok((pred, m.report.converged))
    };
    let mut fits: Vec<Result<(Vec<f64>, bool), CalibrateError>> = Vec::with_capacity(tasks.len());
    for wave in tasks.chunks(MAX_CONCURRENT_FITS) {
        fits.par_extend(wave.par_iter().map(fit_one));
    }
    let mut fits = fits.into_iter();
    for &lambda in cfg.lambda_grid.values() {
        let mut oof = vec![0.0; n];
        for f in 0..inner.k {
            let (pred, converged) = fits.next().expect("one fit per task")?;
            if !converged {
                nonconverged += 1;
            }
            for (k, i) in inner.test_rows(f).iter().enumerate() {
                oof[*i] = pred[k];
            }
        }
        let score = weighted_log_loss(&oof, &y, w_eval.as_deref());
        scores.push((lambda, score));
        // ascending grid: `<=` lets a later (larger) lambda win ties
        if best.as_ref().is_none_or(|b| score <= b.1) {
            best = Some((lambda, score, oof));
        }
    }
    let (lambda, _, oof) = best.ok_or(CalibrateError::BadGrid("empty lambda grid".into()))?;

    let mut decision = IsotonicDecision {
        evaluated: false,
        used: false,
        brier_raw: None,
        brier_isotonic: None,
        log_loss_raw: None,
        log_loss_isotonic: None,
    };
    if cfg.isotonic == IsotonicMode::Auto {
        decision.evaluated = true;
        let mut iso_pred = vec![0.0; n];
        for f in 0..inner.k {
            let (tr, te) = (inner.train_rows(f), inner.test_rows(f));
            let iso = Isotonic::fit_bounded(
                &tr.iter().map(|i| oof[*i]).collect::<Vec<_>>(),
                &tr.iter().map(|i| y[*i]).collect::<Vec<_>>(),
            )?;
            for i in te {
                iso_pred[i] = iso.predict(oof[i]);
            }
        }
        let (br, bi) = (metrics::brier(&oof, &y), metrics::brier(&iso_pred, &y));
        decision.brier_raw = Some(br);
        decision.brier_isotonic = Some(bi);
        decision.log_loss_raw = Some(metrics::log_loss(&oof, &y));
        decision.log_loss_isotonic = Some(metrics::log_loss(&iso_pred, &y));
        decision.used = bi < br;
    }
    let iso = if decision.used {
        Some(Isotonic::fit_bounded(&oof, &y)?)
    } else {
        None
    };
    let (standardiser, model) = fit_rows(&x, n, p, &y, lambda, cfg)?;
    if !model.report.converged {
        nonconverged += 1;
    }
    Ok(FittedCalibrator {
        names: data.names.clone(),
        standardiser,
        model,
        lambda,
        lambda_scores: scores,
        isotonic: iso,
        isotonic_decision: decision,
        inner_assignment: inner,
        nonconverged_fits: nonconverged,
    })
}

/// Fit the calibrator on **all** rows of `data`: lambda and the isotonic step chosen by inner grouped folds, then the
/// final fit. This is the model that `calibration.json` stores.
///
/// # Errors
/// As [`cross_validate`].
pub fn fit_calibrator(data: &Dataset, cfg: &CvConfig) -> Result<FittedCalibrator, CalibrateError> {
    let rows: Vec<usize> = (0..data.n()).collect();
    fit_training(
        data,
        &rows,
        cfg,
        SplitMix64(cfg.seed ^ 0xA5A5_A5A5_A5A5_A5A5).next(),
    )
}

/// Features of the **held-out** rows of an outer fold made another way than the training rows' (the context of the
/// held-out curated pairs computed on a network without their own edges: `--mask-curated held-out`). The training
/// rows, the choices on them and the standardiser are not touched; only the matrix that the fitted calibrator
/// predicts for the held-out rows is replaced.
pub trait EvalFeatures: Sync {
    /// One dataset per candidate (a single one for [`cross_validate_with`]) with exactly the rows `test_rows`, in that
    /// order, and the same columns as the candidate's dataset.
    ///
    /// # Errors
    /// Whatever prevents the features from being built.
    fn test_datasets(
        &self,
        fold: usize,
        test_rows: &[usize],
    ) -> Result<Vec<Dataset>, CalibrateError>;
}

pub(crate) fn eval_matrix(
    eval: Option<&dyn EvalFeatures>,
    fold: usize,
    cand: usize,
    data: &Dataset,
    te: &[usize],
) -> Result<Vec<f64>, CalibrateError> {
    match eval {
        None => Ok(gather(&data.x, data.p(), te)),
        Some(e) => {
            let mut ds = e.test_datasets(fold, te)?;
            if cand >= ds.len() {
                return Err(CalibrateError::Shape(
                    "one evaluation dataset per candidate".into(),
                ));
            }
            let d = ds.swap_remove(cand);
            if d.n() != te.len() || d.names != data.names {
                return Err(CalibrateError::Shape(
                    "the evaluation dataset must have the held-out rows and the candidate's columns".into(),
                ));
            }
            Ok(d.x)
        }
    }
}

/// Nested grouped cross-validation (module documentation). Deterministic for a given `data` and `cfg`.
///
/// # Errors
/// Fewer groups than folds, a training set with one class, an invalid grid, edges or data.
pub fn cross_validate(data: &Dataset, cfg: &CvConfig) -> Result<CvReport, CalibrateError> {
    cross_validate_with(data, cfg, None)
}

/// As [`cross_validate`], with the features of the held-out rows of each fold given by `eval` when it is `Some`.
///
/// # Errors
/// As [`cross_validate`], and the errors of `eval`.
pub fn cross_validate_with(
    data: &Dataset,
    cfg: &CvConfig,
    eval: Option<&dyn EvalFeatures>,
) -> Result<CvReport, CalibrateError> {
    let assignment = GroupKFold::assign(data.groups(cfg.grouping), cfg.outer_k, cfg.seed)?;
    let mut oof = vec![0.0; data.n()];
    let mut folds = Vec::with_capacity(assignment.k);
    for f in 0..assignment.k {
        let (tr, te) = (assignment.train_rows(f), assignment.test_rows(f));
        let inner_seed =
            SplitMix64(cfg.seed ^ (f as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)).next();
        let cal = fit_training(data, &tr, cfg, inner_seed)?;
        let pred = cal.predict(&eval_matrix(eval, f, 0, data, &te)?);
        for (k, i) in te.iter().enumerate() {
            oof[*i] = pred[k];
        }
        let m = metrics::compute(&pred, &data.y_rows(&te))?;
        folds.push(FoldReport {
            fold: f,
            n_train: tr.len(),
            n_test: te.len(),
            calibrator: cal,
            metrics: m,
        });
    }
    let pooled = metrics::compute(&oof, &data.y)?;
    let reliability = metrics::reliability_curve(&oof, &data.y, &cfg.reliability_edges)?;
    Ok(CvReport {
        grouping: cfg.grouping,
        assignment,
        folds,
        oof,
        pooled,
        reliability,
    })
}
