//! Choosing between candidate feature sets on the training groups only (task 9.3).
//!
//! The spec (5.2 and 5.4) says the context of a network enters the model either raw or degree-corrected, and that
//! which one is chosen on training folds and recorded. Each candidate is a [`Dataset`] with the same rows, labels and
//! groups and different columns (one per combination of variants). For every **outer** fold:
//!
//! 1. every candidate is run through the same inner grouped cross-validation as [`cross_validate`](super::cross_validate)
//!    uses to choose lambda, **on the training rows only**, with the same inner folds;
//! 2. the candidate's score is its best pooled inner out-of-fold log-loss over the lambda grid (weighted when
//!    [`ClassWeighting::Balanced`](super::ClassWeighting::Balanced)); the smallest wins and **ties go to the earlier
//!    candidate** (the caller lists the raw variants first);
//! 3. the winner's fitted calibrator predicts the held-out groups.
//!
//! The held-out groups of the outer fold never reach steps 1 and 2. [`fit_select`] makes the same choice on all rows
//! for the model that `calibration.json` stores.

use super::{
    CalibrateError,
    cv::{CvConfig, EvalFeatures, FittedCalibrator, eval_matrix, fit_training},
    features::Dataset,
    folds::{FoldAssignment, GroupKFold, SplitMix64},
    metrics::{self, Metrics, ReliabilityBin},
};

/// One outer fold of [`cross_validate_select`].
#[derive(Debug, Clone, PartialEq)]
pub struct SelectedFold {
    /// Outer fold index.
    pub fold: usize,
    /// Training rows.
    pub n_train: usize,
    /// Test rows.
    pub n_test: usize,
    /// Index of the candidate chosen on the training rows.
    pub chosen: usize,
    /// The inner-CV score (pooled out-of-fold log-loss at the best lambda) of every candidate, on the training rows.
    pub candidate_scores: Vec<f64>,
    /// The chosen candidate's calibrator (its lambda was chosen on the same training rows).
    pub calibrator: FittedCalibrator,
    /// Metrics on the held-out groups.
    pub metrics: Metrics,
}

/// Result of [`cross_validate_select`].
#[derive(Debug, Clone, PartialEq)]
pub struct SelectedCv {
    /// Outer assignment (store it).
    pub assignment: FoldAssignment,
    /// One entry per outer fold.
    pub folds: Vec<SelectedFold>,
    /// Out-of-fold probability of every row.
    pub oof: Vec<f64>,
    /// Pooled metrics of the out-of-fold predictions.
    pub pooled: Metrics,
    /// Reliability curve of the pooled out-of-fold predictions.
    pub reliability: Vec<ReliabilityBin>,
}

/// The model fitted on all rows with the candidate chosen on all rows.
#[derive(Debug, Clone, PartialEq)]
pub struct SelectedFit {
    /// Index of the chosen candidate.
    pub chosen: usize,
    /// The inner-CV score of every candidate.
    pub candidate_scores: Vec<f64>,
    /// The fitted calibrator of the chosen candidate.
    pub calibrator: FittedCalibrator,
}

fn check_candidates(cands: &[Dataset]) -> Result<(), CalibrateError> {
    let first = cands
        .first()
        .ok_or_else(|| CalibrateError::Shape("no candidate feature set".into()))?;
    for c in &cands[1..] {
        if c.y != first.y || c.kinase != first.kinase || c.protein != first.protein {
            return Err(CalibrateError::Shape(
                "candidate feature sets must have the same rows, labels and groups".into(),
            ));
        }
    }
    Ok(())
}

/// Best (smallest) inner score of a fitted calibrator: the minimum of its lambda scores.
fn best_score(c: &FittedCalibrator) -> f64 {
    c.lambda_scores
        .iter()
        .map(|s| s.1)
        .fold(f64::INFINITY, f64::min)
}

fn pick(
    cands: &[Dataset],
    rows: &[usize],
    cfg: &CvConfig,
    inner_seed: u64,
) -> Result<(usize, Vec<f64>, FittedCalibrator), CalibrateError> {
    let mut fits = Vec::with_capacity(cands.len());
    for d in cands {
        fits.push(fit_training(d, rows, cfg, inner_seed)?);
    }
    let scores: Vec<f64> = fits.iter().map(best_score).collect();
    let mut best = 0;
    for (i, s) in scores.iter().enumerate() {
        // strictly smaller: a tie stays with the earlier candidate
        if *s < scores[best] {
            best = i;
        }
    }
    let chosen = fits.swap_remove(best);
    Ok((best, scores, chosen))
}

/// Nested grouped cross-validation with the candidate chosen inside each outer fold (module documentation).
///
/// # Errors
/// As [`cross_validate`](super::cross_validate), candidates that do not share rows, labels and groups, and
/// [`CalibrateError::Cancelled`] when `on_fold` (called with the index of each finished outer fold) returns false.
pub fn cross_validate_select(
    cands: &[Dataset],
    cfg: &CvConfig,
    on_fold: &mut dyn FnMut(usize) -> bool,
) -> Result<SelectedCv, CalibrateError> {
    cross_validate_select_with(cands, cfg, None, on_fold)
}

/// As [`cross_validate_select`], with the features of the held-out rows of each outer fold given by `eval` when it is
/// `Some` (one dataset per candidate; see [`EvalFeatures`]). Training rows and every choice made on them are unchanged.
///
/// # Errors
/// As [`cross_validate_select`], and the errors of `eval`.
pub fn cross_validate_select_with(
    cands: &[Dataset],
    cfg: &CvConfig,
    eval: Option<&dyn EvalFeatures>,
    on_fold: &mut dyn FnMut(usize) -> bool,
) -> Result<SelectedCv, CalibrateError> {
    check_candidates(cands)?;
    let base = &cands[0];
    let assignment = GroupKFold::assign(base.groups(cfg.grouping), cfg.outer_k, cfg.seed)?;
    let mut oof = vec![0.0; base.n()];
    let mut folds = Vec::with_capacity(assignment.k);
    for f in 0..assignment.k {
        let (tr, te) = (assignment.train_rows(f), assignment.test_rows(f));
        let inner_seed =
            SplitMix64(cfg.seed ^ (f as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)).next();
        let (chosen, candidate_scores, cal) = pick(cands, &tr, cfg, inner_seed)?;
        let d = &cands[chosen];
        let pred = cal.predict(&eval_matrix(eval, f, chosen, d, &te)?);
        for (k, i) in te.iter().enumerate() {
            oof[*i] = pred[k];
        }
        let m = metrics::compute(&pred, &base.y_rows(&te))?;
        folds.push(SelectedFold {
            fold: f,
            n_train: tr.len(),
            n_test: te.len(),
            chosen,
            candidate_scores,
            calibrator: cal,
            metrics: m,
        });
        if !on_fold(f) {
            return Err(CalibrateError::Cancelled);
        }
    }
    let pooled = metrics::compute(&oof, &base.y)?;
    let reliability = metrics::reliability_curve(&oof, &base.y, &cfg.reliability_edges)?;
    Ok(SelectedCv {
        assignment,
        folds,
        oof,
        pooled,
        reliability,
    })
}

/// Choose the candidate and fit on **all** rows (what `calibration.json` stores).
///
/// # Errors
/// As [`cross_validate_select`].
pub fn fit_select(cands: &[Dataset], cfg: &CvConfig) -> Result<SelectedFit, CalibrateError> {
    check_candidates(cands)?;
    let rows: Vec<usize> = (0..cands[0].n()).collect();
    let (chosen, candidate_scores, calibrator) = pick(
        cands,
        &rows,
        cfg,
        SplitMix64(cfg.seed ^ 0xA5A5_A5A5_A5A5_A5A5).next(),
    )?;
    Ok(SelectedFit {
        chosen,
        candidate_scores,
        calibrator,
    })
}
