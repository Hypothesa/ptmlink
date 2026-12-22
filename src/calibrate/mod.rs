//! Calibration (v0.2, task 9.2): a probability for each (site, kinase) link, from an L2-regularised logistic
//! regression fitted with whole groups held out.
//!
//! Spec section 5.4. This module is the numerical core; reading curated pairs, building the rows and writing
//! `calibration.json` belong to task 9.3.
//!
//! * [`features`]: the rows and the named feature columns. A missing context is **never zero**: it is imputed 0 on the
//!   raw scale **and** an explicit indicator column says it was missing, one per network; a null gate is 0 plus an
//!   indicator. Standardisation (mean, sd) is computed on training rows only and stored.
//! * [`logistic`]: Newton / IRLS with the exact Hessian, an L2 penalty on the coefficients (not the intercept),
//!   step halving and a convergence report that is never hidden.
//! * [`folds`]: deterministic grouped k-fold (by kinase or by substrate protein) and the lambda grid helper.
//! * [`isotonic`]: pool-adjacent-violators regression and its monotone interpolation.
//! * [`metrics`]: AUROC, AUPRC, Brier, log-loss, reliability curve, per-group breakdown. Pure functions.
//! * [`cv`]: nested grouped cross-validation: [`cross_validate`] and [`fit_calibrator`].
//!
//! No test data is used to choose anything: lambda and the isotonic step are chosen by an inner grouped
//! cross-validation on the **training** groups of each outer fold, and the choice is recorded with the fold.
//!
//! Limitation (spec 5.4): negatives are the scored kinases not curated for a site, a closed-world assumption. Some of
//! them are unknown true substrates, so probabilities are lower bounds on the truth for a link and metrics are
//! pessimistic.

#[cfg(feature = "parquet")]
pub mod bundles;
#[cfg(feature = "parquet")]
pub mod curated;
pub mod cv;
#[cfg(feature = "parquet")]
pub mod facts;
pub mod features;
pub mod folds;
pub mod isotonic;
pub mod logistic;
#[cfg(feature = "parquet")]
pub mod mask;
pub mod metrics;
#[cfg(feature = "parquet")]
pub mod model;
#[cfg(feature = "parquet")]
pub mod run;
pub mod select;

pub use cv::{
    ClassWeighting, CvConfig, CvReport, EvalFeatures, FittedCalibrator, FoldReport,
    IsotonicDecision, IsotonicMode, cross_validate, cross_validate_with, fit_calibrator,
};
pub use features::{Dataset, FeatureSpec, LinkRow, Standardiser, build_dataset};
pub use folds::{FoldAssignment, GroupKFold, Grouping, LambdaGrid};
pub use isotonic::Isotonic;
pub use logistic::{FitOptions, FitReport, LogisticModel, fit_logistic};
pub use metrics::{Metrics, ReliabilityBin};
pub use select::{
    SelectedCv, SelectedFit, SelectedFold, cross_validate_select, cross_validate_select_with,
    fit_select,
};

/// Errors of the calibration code. Every refusal says what was wrong.
#[derive(Debug, thiserror::Error, PartialEq)]
pub enum CalibrateError {
    /// Lengths or counts that must agree do not.
    #[error("shape mismatch: {0}")]
    Shape(String),
    /// A value that must be finite is NaN or infinite.
    #[error("non-finite value in {0}")]
    NonFinite(String),
    /// A fit needs both classes.
    #[error("training data has one class only ({positives} positives of {n} rows)")]
    OneClass {
        /// Positive rows.
        positives: usize,
        /// All rows.
        n: usize,
    },
    /// No rows.
    #[error("no rows")]
    Empty,
    /// A penalty that is negative or not finite.
    #[error("lambda must be finite and >= 0, got {0}")]
    BadLambda(f64),
    /// A row weight that is negative, not finite, or all zero.
    #[error("row weights must be finite, >= 0 and not all zero")]
    BadWeights,
    /// The Newton system could not be solved (an unpenalised, rank-deficient or degenerate design).
    #[error(
        "the Hessian is not positive definite (unpenalised and rank-deficient or degenerate data); use lambda > 0"
    )]
    Singular,
    /// Fewer groups than folds.
    #[error("{groups} groups cannot fill {k} folds (need k >= 2 and at least k groups)")]
    TooFewGroups {
        /// Distinct groups.
        groups: usize,
        /// Folds asked for.
        k: usize,
    },
    /// The caller asked the run to stop.
    #[error("cancelled")]
    Cancelled,
    /// A lambda grid or reliability bin edges that are unusable.
    #[error("bad grid or bins: {0}")]
    BadGrid(String),
}
