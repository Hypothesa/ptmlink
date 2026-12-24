//! The arms of spec 5.5 and the selection of their settings on training folds.
//!
//! | arm | features |
//! |---|---|
//! | A1 | motif only (logit percentile, log2 score) |
//! | A2 | A1 + OmniPath context |
//! | A3 | A1 + STRING context |
//! | A4 | A1 + both |
//! | A5 | A4 + the expression gate |
//!
//! **What is chosen, and where.** For an arm with context, a *candidate* is one setting of the restart probability
//! `r`, the STRING threshold (STRING arms only) and the variant (raw or degree-corrected) of each network. Every
//! candidate is run through [`ptmlink::calibrate::cross_validate`] on the same rows; inside **each outer fold** the
//! candidate with the smallest inner score wins, where the inner score of a candidate is the pooled inner out-of-fold
//! log-loss of its best lambda, computed on the **training groups of that outer fold only** (the inner folds hold out
//! whole groups again). Ties go to the earlier candidate in [`candidates`] order. The winner's calibrator (which has
//! chosen its own lambda and isotonic step on the same training rows) predicts the held-out groups. The choice of each
//! outer fold is recorded. This is exactly the procedure of `ptmlink::calibrate::cross_validate_select` (a test shows
//! the two agree), run one candidate at a time so that only one candidate's features are in memory at once.
//!
//! The walk parameters and the threshold do not depend on any label: the context of a row is a function of the two
//! proteins and the network. Only the *choice* between settings uses labels, and only training labels.

use crate::context::{
    ContextCounts, MaskCache, Networks, RowContext, curated_drop, log_context, masked_values,
    row_context,
};
use crate::table::Table;
use ptmlink::calibrate::mask::MaskMode;
use ptmlink::calibrate::metrics::equal_width_edges;
use ptmlink::calibrate::{
    CalibrateError, ClassWeighting, CvConfig, CvReport, Dataset, EvalFeatures, FeatureSpec,
    FitOptions, FoldAssignment, Grouping, IsotonicMode, LambdaGrid, LinkRow, build_dataset,
    cross_validate_with, fit_calibrator,
};
use ptmlink::context::{Graph, RwrParams};
use rayon::prelude::*;

/// The arms that are fitted. A6 (pynetworkin) is not fitted and lives in [`crate::pynetworkin`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ArmId {
    /// Motif only.
    A1,
    /// Motif + OmniPath.
    A2,
    /// Motif + STRING.
    A3,
    /// Motif + both.
    A4,
    /// Motif + both + gate.
    A5,
}

impl ArmId {
    /// All fitted arms, in report order.
    pub const ALL: [ArmId; 5] = [ArmId::A1, ArmId::A2, ArmId::A3, ArmId::A4, ArmId::A5];

    /// `A1`..`A5`.
    pub fn code(self) -> &'static str {
        match self {
            ArmId::A1 => "A1",
            ArmId::A2 => "A2",
            ArmId::A3 => "A3",
            ArmId::A4 => "A4",
            ArmId::A5 => "A5",
        }
    }

    /// Parse `A1`..`A5`.
    pub fn parse(s: &str) -> Option<ArmId> {
        ArmId::ALL.into_iter().find(|a| a.code() == s)
    }

    /// What the arm is, in words.
    pub fn name(self) -> &'static str {
        match self {
            ArmId::A1 => "motif only",
            ArmId::A2 => "motif + OmniPath",
            ArmId::A3 => "motif + STRING",
            ArmId::A4 => "motif + OmniPath + STRING",
            ArmId::A5 => "motif + OmniPath + STRING + expression gate",
        }
    }

    /// Uses the OmniPath context.
    pub fn omnipath(self) -> bool {
        matches!(self, ArmId::A2 | ArmId::A4 | ArmId::A5)
    }

    /// Uses the STRING context.
    pub fn string(self) -> bool {
        matches!(self, ArmId::A3 | ArmId::A4 | ArmId::A5)
    }

    /// Uses the expression gate.
    pub fn gate(self) -> bool {
        self == ArmId::A5
    }
}

/// Raw or degree-corrected context.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Variant {
    /// `c(kinase, substrate)`.
    Raw,
    /// `c / pi(substrate)`.
    Dc,
}

impl Variant {
    /// `raw` or `dc`.
    pub fn name(self) -> &'static str {
        match self {
            Variant::Raw => "raw",
            Variant::Dc => "dc",
        }
    }
}

/// One setting of an arm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Candidate {
    /// Restart probability (arms with context).
    pub r: Option<f64>,
    /// STRING `combined_score` threshold (arms with STRING).
    pub string_threshold: Option<u32>,
    /// Variant of the OmniPath context.
    pub omnipath: Option<Variant>,
    /// Variant of the STRING context.
    pub string: Option<Variant>,
}

/// The grids the caller gives. No default for any of them.
#[derive(Debug, Clone, PartialEq)]
pub struct Grids {
    /// Restart probabilities.
    pub r: Vec<f64>,
    /// Tolerance of the walk (one value: a convergence criterion, not a modelling choice).
    pub tol: f64,
    /// Iteration limit of the walk.
    pub max_iter: usize,
    /// STRING thresholds.
    pub string_threshold: Vec<u32>,
    /// `(min, max, n)` of the log-spaced lambda grid.
    pub lambda: (f64, f64, usize),
    /// Clip of the percentile before its logit.
    pub percentile_clip: f64,
}

/// The cross-validation settings.
#[derive(Debug, Clone, PartialEq)]
pub struct CvSettings {
    /// Outer folds of both splits.
    pub folds: usize,
    /// Inner folds.
    pub inner_folds: usize,
    /// Seed of every shuffle.
    pub seed: u64,
    /// Class weights in the fits.
    pub weighting: ClassWeighting,
    /// The isotonic step.
    pub isotonic: IsotonicMode,
    /// Take the curated kinase-protein edges out of the context networks (`--mask-curated`; off when `None`).
    pub mask: Option<MaskMode>,
    /// `Some(eps)`: every context column that enters the model is `ln(c + eps)` (issue #17, item 5; `None` = the
    /// context as it is, the benchmark of 2026-12-22).
    pub log_eps: Option<f64>,
}

/// The candidates of an arm, in the order that breaks ties (earlier wins): STRING threshold ascending, then `r`
/// ascending, then the OmniPath variant (raw first), then the STRING variant (raw first). An arm without context has
/// one candidate.
pub fn candidates(arm: ArmId, grids: &Grids) -> Vec<Candidate> {
    let variants = [Variant::Raw, Variant::Dc];
    let mut out = Vec::new();
    if !arm.omnipath() && !arm.string() {
        out.push(Candidate {
            r: None,
            string_threshold: None,
            omnipath: None,
            string: None,
        });
        return out;
    }
    let thresholds: Vec<Option<u32>> = if arm.string() {
        grids.string_threshold.iter().map(|t| Some(*t)).collect()
    } else {
        vec![None]
    };
    for t in &thresholds {
        for r in &grids.r {
            for vo in if arm.omnipath() {
                variants.map(Some).to_vec()
            } else {
                vec![None]
            } {
                for vs in if arm.string() {
                    variants.map(Some).to_vec()
                } else {
                    vec![None]
                } {
                    out.push(Candidate {
                        r: Some(*r),
                        string_threshold: *t,
                        omnipath: vo,
                        string: vs,
                    });
                }
            }
        }
    }
    out
}

/// What went wrong.
#[derive(Debug, thiserror::Error)]
pub enum ArmError {
    /// A calibration step failed (one class in a training split, too few groups, ...).
    #[error("{arm}, {what}: {source}")]
    Calibrate {
        /// The arm.
        arm: &'static str,
        /// Which candidate or split.
        what: String,
        /// The error.
        #[source]
        source: CalibrateError,
    },
    /// A network could not be read or a walk parameter is invalid.
    #[error("{0}")]
    Context(String),
    /// A grid is empty or unusable.
    #[error("{0}")]
    Grid(String),
}

/// What an outer fold chose.
#[derive(Debug, Clone, PartialEq)]
pub struct FoldChoice {
    /// Outer fold.
    pub fold: usize,
    /// Rows used for training.
    pub n_train: usize,
    /// Held-out rows.
    pub n_test: usize,
    /// Index into the arm's candidate list.
    pub candidate: usize,
    /// The lambda chosen on the training rows of the winning candidate.
    pub lambda: f64,
    /// The isotonic step was used.
    pub isotonic: bool,
    /// The winning inner score (pooled inner out-of-fold log-loss).
    pub inner_score: f64,
    /// The inner score of every candidate, in candidate order.
    pub candidate_scores: Vec<f64>,
    /// Fits of the winner that did not converge (zero expected).
    pub nonconverged_fits: usize,
}

/// One split of one arm: the outer folds, what each chose, and the held-out prediction of every row.
#[derive(Debug, Clone, PartialEq)]
pub struct SplitRun {
    /// The grouping of the split.
    pub grouping: Grouping,
    /// The outer assignment.
    pub assignment: FoldAssignment,
    /// One per outer fold.
    pub folds: Vec<FoldChoice>,
    /// The out-of-fold probability of every row (the winner of its fold, never a model that saw the row's group).
    pub oof: Vec<f64>,
}

/// The settings chosen on **all** rows (no held-out data): what the defaults of a later run are derived from. Its
/// performance is the nested estimate above, not a number of its own.
#[derive(Debug, Clone, PartialEq)]
pub struct FullChoice {
    /// Index into the candidate list.
    pub candidate: usize,
    /// Its lambda.
    pub lambda: f64,
    /// Its inner score.
    pub inner_score: f64,
}

/// An arm after the run.
#[derive(Debug, Clone, PartialEq)]
pub struct ArmRun {
    /// The arm.
    pub arm: ArmId,
    /// Its candidates, in order.
    pub candidates: Vec<Candidate>,
    /// One per split asked for.
    pub splits: Vec<SplitRun>,
    /// The choice on all rows (inner folds grouped by kinase).
    pub full: FullChoice,
}

/// Counts of one context configuration, for the record.
#[derive(Debug, Clone, PartialEq)]
pub struct ConfigRecord {
    /// `omnipath` or `string`.
    pub network: &'static str,
    /// Restart probability.
    pub r: f64,
    /// STRING threshold.
    pub threshold: Option<u32>,
    /// The counts.
    pub counts: ContextCounts,
    /// With `--mask-curated`: distinct curated `(kinase, protein)` pairs of all rows and the edges of this network
    /// that they have (`all` removes them all; `held-out` removes each fold's share).
    pub masked: Option<(usize, usize)>,
}

/// Which arms can run, and which cannot and why.
#[derive(Debug, Clone, PartialEq)]
pub struct ArmPlan {
    /// To run.
    pub run: Vec<ArmId>,
    /// Not run, with the reason.
    pub skipped: Vec<(ArmId, String)>,
}

/// Decide which arms can run with the given inputs. Nothing is skipped without a reason.
pub fn plan(networks: &Networks, has_gate: bool) -> ArmPlan {
    let mut run = Vec::new();
    let mut skipped = Vec::new();
    for a in ArmId::ALL {
        let why = if a.omnipath() && networks.omnipath.is_none() {
            Some("no OmniPath network was given")
        } else if a.string() && networks.string.is_none() {
            Some("no STRING network was given")
        } else if a.gate() && !has_gate {
            Some("no expression list was given")
        } else {
            None
        };
        match why {
            Some(w) => skipped.push((a, w.to_string())),
            None => run.push(a),
        }
    }
    ArmPlan { run, skipped }
}

/// Everything the selection needs.
pub struct Experiment<'a> {
    /// The rows.
    pub table: &'a Table,
    /// The networks.
    pub networks: &'a Networks,
    /// The grids.
    pub grids: &'a Grids,
    /// The cross-validation settings.
    pub cv: &'a CvSettings,
    /// The splits to run (the first is the primary one).
    pub splits: &'a [Grouping],
}

struct Selector {
    n_folds: usize,
    best: Vec<f64>,
    choice: Vec<Option<(usize, f64, bool, usize)>>,
    scores: Vec<Vec<f64>>,
    pred: Vec<Vec<f64>>,
    assignment: Option<FoldAssignment>,
    n_train: Vec<usize>,
    n_test: Vec<usize>,
}

impl Selector {
    fn new(k: usize) -> Selector {
        Selector {
            n_folds: k,
            best: vec![f64::INFINITY; k],
            choice: vec![None; k],
            scores: vec![Vec::new(); k],
            pred: vec![Vec::new(); k],
            assignment: None,
            n_train: vec![0; k],
            n_test: vec![0; k],
        }
    }

    fn update(&mut self, cand: usize, rep: &CvReport) {
        if self.assignment.is_none() {
            self.assignment = Some(rep.assignment.clone());
        }
        for f in 0..self.n_folds {
            let fr = &rep.folds[f];
            let score = fr
                .calibrator
                .lambda_scores
                .iter()
                .map(|s| s.1)
                .fold(f64::INFINITY, f64::min);
            self.scores[f].push(score);
            // strictly smaller: a tie stays with the earlier candidate
            if score < self.best[f] {
                self.best[f] = score;
                self.choice[f] = Some((
                    cand,
                    fr.calibrator.lambda,
                    fr.calibrator.isotonic.is_some(),
                    fr.calibrator.nonconverged_fits,
                ));
                self.pred[f] = rep
                    .assignment
                    .test_rows(f)
                    .iter()
                    .map(|i| rep.oof[*i])
                    .collect();
                self.n_train[f] = fr.n_train;
                self.n_test[f] = fr.n_test;
            }
        }
    }

    fn finish(self, grouping: Grouping, n_rows: usize) -> Result<SplitRun, String> {
        let assignment = self.assignment.ok_or("no candidate was evaluated")?;
        let mut oof = vec![0.0; n_rows];
        let mut folds = Vec::new();
        for f in 0..self.n_folds {
            let (cand, lambda, iso, nc) = self.choice[f]
                .ok_or_else(|| format!("outer fold {f}: no candidate had a finite inner score"))?;
            for (k, i) in assignment.test_rows(f).iter().enumerate() {
                oof[*i] = self.pred[f][k];
            }
            folds.push(FoldChoice {
                fold: f,
                n_train: self.n_train[f],
                n_test: self.n_test[f],
                candidate: cand,
                lambda,
                isotonic: iso,
                inner_score: self.best[f],
                candidate_scores: self.scores[f].clone(),
                nonconverged_fits: nc,
            });
        }
        Ok(SplitRun {
            grouping,
            assignment,
            folds,
            oof,
        })
    }
}

fn cv_config(grids: &Grids, cv: &CvSettings, grouping: Grouping) -> Result<CvConfig, ArmError> {
    let lambda_grid = LambdaGrid::log_spaced(grids.lambda.0, grids.lambda.1, grids.lambda.2)
        .map_err(|e| ArmError::Grid(e.to_string()))?;
    Ok(CvConfig {
        grouping,
        outer_k: cv.folds,
        inner_k: cv.inner_folds,
        seed: cv.seed,
        lambda_grid,
        fit: FitOptions::default(),
        weighting: cv.weighting,
        isotonic: cv.isotonic,
        reliability_edges: equal_width_edges(10),
    })
}

/// Build the dataset of an arm for given context columns (`NaN` is null), one per network of the arm in the order
/// OmniPath, STRING.
///
/// # Errors
/// As `build_dataset`.
pub fn dataset(
    table: &Table,
    arm: ArmId,
    ctx: &[&[f64]],
    clip: f64,
) -> Result<Dataset, CalibrateError> {
    let mut networks = Vec::new();
    if arm.omnipath() {
        networks.push("omnipath".to_string());
    }
    if arm.string() {
        networks.push("string".to_string());
    }
    let rows: Vec<LinkRow> = (0..table.n())
        .map(|i| LinkRow {
            label: table.label[i],
            kinase: table.kinase[i],
            protein: table.protein[i],
            percentile: table.percentile[i],
            log2_score: table.log2_score[i],
            context: ctx.iter().map(|c| crate::context::opt(c[i])).collect(),
            gate: if arm.gate() { table.gate(i) } else { None },
        })
        .collect();
    build_dataset(
        &rows,
        &FeatureSpec {
            networks,
            include_gate: arm.gate(),
            percentile_clip: clip,
        },
    )
}

/// Features of the held-out rows of each outer fold with their context computed on the network without the held-out
/// curated edges (`--mask-curated held-out`).
struct HeldOutEval<'e> {
    table: &'e Table,
    arm: ArmId,
    clip: f64,
    nets: &'e [NetMask<'e>],
    grouping: Grouping,
    cache: &'e MaskCache,
    log_eps: Option<f64>,
}

impl EvalFeatures for HeldOutEval<'_> {
    fn test_datasets(
        &self,
        fold: usize,
        test_rows: &[usize],
    ) -> Result<Vec<Dataset>, CalibrateError> {
        let mut networks = Vec::new();
        if self.arm.omnipath() {
            networks.push("omnipath".to_string());
        }
        if self.arm.string() {
            networks.push("string".to_string());
        }
        let mut cols: Vec<Vec<f64>> = Vec::new();
        for nm in self.nets {
            let key = (nm.key, self.grouping as u8, fold);
            let m = self.cache.get(key, || {
                masked_values(nm.graph, self.table, &nm.params, test_rows)
            });
            let col: Vec<f64> = m
                .iter()
                .map(|v| match nm.variant {
                    Variant::Raw => v.0,
                    Variant::Dc => v.1,
                })
                .collect();
            cols.push(match self.log_eps {
                Some(eps) => log_context(&col, eps),
                None => col,
            });
        }
        let rows: Vec<LinkRow> = test_rows
            .iter()
            .enumerate()
            .map(|(k, &i)| LinkRow {
                label: self.table.label[i],
                kinase: self.table.kinase[i],
                protein: self.table.protein[i],
                percentile: self.table.percentile[i],
                log2_score: self.table.log2_score[i],
                context: cols.iter().map(|c| crate::context::opt(c[k])).collect(),
                gate: if self.arm.gate() {
                    self.table.gate(i)
                } else {
                    None
                },
            })
            .collect();
        Ok(vec![build_dataset(
            &rows,
            &FeatureSpec {
                networks,
                include_gate: self.arm.gate(),
                percentile_clip: self.clip,
            },
        )?])
    }
}

/// One evaluation: a candidate of an arm, for every split, and the all-rows score.
struct Task<'t> {
    arm_pos: usize,
    cand: usize,
    arm: ArmId,
    ctx: Vec<&'t [f64]>,
    /// `held-out` masking: the graph, walk parameters and variant of each network of the arm, in the order of `ctx`.
    held_out: Vec<NetMask<'t>>,
    cache: &'t MaskCache,
}

/// One network of a task under `held-out` masking.
struct NetMask<'t> {
    graph: &'t Graph,
    params: RwrParams,
    variant: Variant,
    /// Cache key: network (0 omnipath, 1 string), STRING threshold, index of r.
    key: (u8, Option<u32>, usize),
}

type TaskResult = (
    usize,
    usize,
    Vec<Result<CvReport, CalibrateError>>,
    Result<(f64, f64), CalibrateError>,
);

impl Experiment<'_> {
    fn eval_task(&self, t: &Task<'_>) -> TaskResult {
        let logged: Vec<Vec<f64>> = match self.cv.log_eps {
            Some(eps) => t.ctx.iter().map(|c| log_context(c, eps)).collect(),
            None => Vec::new(),
        };
        let ctx: Vec<&[f64]> = if self.cv.log_eps.is_some() {
            logged.iter().map(Vec::as_slice).collect()
        } else {
            t.ctx.clone()
        };
        let ds = match dataset(self.table, t.arm, &ctx, self.grids.percentile_clip) {
            Ok(d) => d,
            Err(e) => {
                let n = self.splits.len();
                return (
                    t.arm_pos,
                    t.cand,
                    (0..n).map(|_| Err(e.clone_err())).collect(),
                    Err(e.clone_err()),
                );
            }
        };
        let mut reports = Vec::new();
        for g in self.splits {
            let cfg = match cv_config(self.grids, self.cv, *g) {
                Ok(c) => c,
                Err(_) => {
                    reports.push(Err(CalibrateError::BadGrid("lambda grid".into())));
                    continue;
                }
            };
            let eval = (!t.held_out.is_empty()).then(|| HeldOutEval {
                table: self.table,
                arm: t.arm,
                clip: self.grids.percentile_clip,
                nets: &t.held_out,
                grouping: *g,
                cache: t.cache,
                log_eps: self.cv.log_eps,
            });
            reports.push(cross_validate_with(
                &ds,
                &cfg,
                eval.as_ref().map(|e| e as &dyn EvalFeatures),
            ));
        }
        // The choice on all rows uses inner folds grouped by kinase.
        let full = cv_config(self.grids, self.cv, Grouping::Kinase)
            .map_err(|_| CalibrateError::BadGrid("lambda grid".into()))
            .and_then(|cfg| fit_calibrator(&ds, &cfg))
            .map(|c| {
                (
                    c.lambda_scores
                        .iter()
                        .map(|s| s.1)
                        .fold(f64::INFINITY, f64::min),
                    c.lambda,
                )
            });
        (t.arm_pos, t.cand, reports, full)
    }

    /// Run the arms. `log` gets one line per configuration.
    ///
    /// # Errors
    /// A grid that is empty, a network that cannot be read, or a calibration step that fails (named with the arm and
    /// candidate).
    pub fn run(
        &self,
        arms: &[ArmId],
        log: &(dyn Fn(&str) + Sync),
    ) -> Result<(Vec<ArmRun>, Vec<ConfigRecord>), ArmError> {
        let g = self.grids;
        let need_ctx = arms.iter().any(|a| a.omnipath() || a.string());
        if need_ctx && g.r.is_empty() {
            return Err(ArmError::Grid("the restart grid is empty".into()));
        }
        if arms.iter().any(|a| a.string()) && g.string_threshold.is_empty() {
            return Err(ArmError::Grid("the STRING threshold grid is empty".into()));
        }
        let params: Vec<RwrParams> = g
            .r
            .iter()
            .map(|r| {
                RwrParams::new(*r, g.tol, g.max_iter).map_err(|e| ArmError::Context(e.to_string()))
            })
            .collect::<Result<_, _>>()?;
        let cands: Vec<Vec<Candidate>> = arms.iter().map(|a| candidates(*a, g)).collect();
        let mut selectors: Vec<Vec<Selector>> = arms
            .iter()
            .map(|_| {
                self.splits
                    .iter()
                    .map(|_| Selector::new(self.cv.folds))
                    .collect()
            })
            .collect();
        // (best inner score, lambda, candidate) on all rows, per arm
        let mut full_best: Vec<Option<(f64, f64, usize)>> = vec![None; arms.len()];
        let mut records: Vec<ConfigRecord> = Vec::new();
        let cache = MaskCache::default();
        let mask = self.cv.mask;
        let all_rows = || 0..self.table.n();

        let absorb = |results: Vec<TaskResult>,
                      selectors: &mut Vec<Vec<Selector>>,
                      full_best: &mut Vec<Option<(f64, f64, usize)>>|
         -> Result<(), ArmError> {
            for (arm_pos, cand, reps, full) in results {
                let arm = arms[arm_pos];
                for (si, rep) in reps.into_iter().enumerate() {
                    let rep = rep.map_err(|source| ArmError::Calibrate {
                        arm: arm.code(),
                        what: format!("candidate {cand}, {} split", self.splits[si].name()),
                        source,
                    })?;
                    selectors[arm_pos][si].update(cand, &rep);
                }
                let (score, lambda) = full.map_err(|source| ArmError::Calibrate {
                    arm: arm.code(),
                    what: format!("candidate {cand}, fit on all rows"),
                    source,
                })?;
                if score.is_finite() && full_best[arm_pos].is_none_or(|b| score < b.0) {
                    full_best[arm_pos] = Some((score, lambda, cand));
                }
            }
            Ok(())
        };

        // Arms without context: one candidate, no walk.
        {
            let tasks: Vec<Task<'_>> = arms
                .iter()
                .enumerate()
                .filter(|(_, a)| !a.omnipath() && !a.string())
                .map(|(i, a)| Task {
                    arm_pos: i,
                    cand: 0,
                    arm: *a,
                    ctx: Vec::new(),
                    held_out: Vec::new(),
                    cache: &cache,
                })
                .collect();
            let results: Vec<TaskResult> = tasks.par_iter().map(|t| self.eval_task(t)).collect();
            absorb(results, &mut selectors, &mut full_best)?;
        }

        // OmniPath context for each r, computed once (it does not depend on the STRING threshold).
        let omni: Vec<RowContext> = if arms.iter().any(|a| a.omnipath()) {
            let graph = self
                .networks
                .omnipath
                .as_ref()
                .ok_or_else(|| ArmError::Context("no OmniPath network".into()))?;
            let mut v = Vec::new();
            let (drop, pairs) = curated_drop(graph, self.table, all_rows());
            let masked_graph = (mask == Some(MaskMode::All)).then(|| graph.without_edges(&drop).0);
            for (ri, p) in params.iter().enumerate() {
                let c = row_context(masked_graph.as_ref().unwrap_or(graph), self.table, p);
                records.push(ConfigRecord {
                    network: "omnipath",
                    r: g.r[ri],
                    threshold: None,
                    counts: c.counts.clone(),
                    masked: mask.map(|_| (pairs, drop.len())),
                });
                log(&format!(
                    "omnipath r={}: {} rows with context",
                    g.r[ri], c.counts.rows_with_context
                ));
                v.push(c);
            }
            v
        } else {
            Vec::new()
        };

        let thresholds: Vec<Option<u32>> = if arms.iter().any(|a| a.string()) {
            g.string_threshold.iter().map(|t| Some(*t)).collect()
        } else {
            vec![None]
        };
        for (ti, thr) in thresholds.iter().enumerate() {
            let graph = match (thr, &self.networks.string) {
                (Some(t), Some(src)) => Some(
                    src.graph(*t, self.table)
                        .map_err(|e| ArmError::Context(format!("STRING, threshold {t}: {e}")))?,
                ),
                _ => None,
            };
            let string_mask = graph.as_ref().map(|gr| {
                let (drop, pairs) = curated_drop(gr, self.table, all_rows());
                let masked = (mask == Some(MaskMode::All)).then(|| gr.without_edges(&drop).0);
                (masked, pairs, drop.len())
            });
            for (ri, p) in params.iter().enumerate() {
                let sctx = match (&graph, thr) {
                    (Some(gr), Some(t)) => {
                        let sm = string_mask.as_ref().expect("a graph has its mask");
                        let c = row_context(sm.0.as_ref().unwrap_or(gr), self.table, p);
                        records.push(ConfigRecord {
                            network: "string",
                            r: g.r[ri],
                            threshold: Some(*t),
                            counts: c.counts.clone(),
                            masked: mask.map(|_| (sm.1, sm.2)),
                        });
                        log(&format!(
                            "string threshold={t} r={}: {} rows with context",
                            g.r[ri], c.counts.rows_with_context
                        ));
                        Some(c)
                    }
                    _ => None,
                };
                let mut tasks: Vec<Task<'_>> = Vec::new();
                for (ai, arm) in arms.iter().enumerate() {
                    if !arm.omnipath() && !arm.string() {
                        continue;
                    }
                    // An arm without STRING is evaluated once per r, in the first threshold pass.
                    if !arm.string() && ti > 0 {
                        continue;
                    }
                    for (ci, c) in cands[ai].iter().enumerate() {
                        let thr_ok = !arm.string() || c.string_threshold == *thr;
                        if c.r != Some(g.r[ri]) || !thr_ok {
                            continue;
                        }
                        let mut ctx: Vec<&[f64]> = Vec::new();
                        let mut held_out: Vec<NetMask<'_>> = Vec::new();
                        let held = mask == Some(MaskMode::HeldOut);
                        if let Some(v) = c.omnipath {
                            let oc = &omni[ri];
                            ctx.push(if v == Variant::Raw { &oc.raw } else { &oc.dc });
                            if held {
                                held_out.push(NetMask {
                                    graph: self.networks.omnipath.as_ref().ok_or_else(|| {
                                        ArmError::Context("no OmniPath network".into())
                                    })?,
                                    params: params[ri],
                                    variant: v,
                                    key: (0, None, ri),
                                });
                            }
                        }
                        if let Some(v) = c.string {
                            let sc = sctx
                                .as_ref()
                                .ok_or_else(|| ArmError::Context("no STRING context".into()))?;
                            ctx.push(if v == Variant::Raw { &sc.raw } else { &sc.dc });
                            if held {
                                held_out.push(NetMask {
                                    graph: graph.as_ref().ok_or_else(|| {
                                        ArmError::Context("no STRING graph".into())
                                    })?,
                                    params: params[ri],
                                    variant: v,
                                    key: (1, *thr, ri),
                                });
                            }
                        }
                        tasks.push(Task {
                            arm_pos: ai,
                            cand: ci,
                            arm: *arm,
                            ctx,
                            held_out,
                            cache: &cache,
                        });
                    }
                }
                let results: Vec<TaskResult> =
                    tasks.par_iter().map(|t| self.eval_task(t)).collect();
                absorb(results, &mut selectors, &mut full_best)?;
                log(&format!(
                    "evaluated {} candidates (threshold {:?}, r {})",
                    tasks.len(),
                    thr,
                    g.r[ri]
                ));
            }
        }

        let mut out = Vec::new();
        for (ai, arm) in arms.iter().enumerate() {
            let mut splits = Vec::new();
            for (si, sel) in std::mem::take(&mut selectors[ai]).into_iter().enumerate() {
                splits.push(
                    sel.finish(self.splits[si], self.table.n())
                        .map_err(|m| ArmError::Context(format!("{}: {m}", arm.code())))?,
                );
            }
            let (inner_score, lambda, candidate) = full_best[ai].ok_or_else(|| {
                ArmError::Context(format!(
                    "{}: no candidate had a finite score on all rows",
                    arm.code()
                ))
            })?;
            out.push(ArmRun {
                arm: *arm,
                candidates: cands[ai].clone(),
                splits,
                full: FullChoice {
                    candidate,
                    lambda,
                    inner_score,
                },
            });
        }
        Ok((out, records))
    }
}

/// `CalibrateError` is not `Clone`; make an equal one for the arms that share one failed dataset build.
trait CloneErr {
    fn clone_err(&self) -> CalibrateError;
}

impl CloneErr for CalibrateError {
    fn clone_err(&self) -> CalibrateError {
        match self {
            CalibrateError::Shape(s) => CalibrateError::Shape(s.clone()),
            CalibrateError::NonFinite(s) => CalibrateError::NonFinite(s.clone()),
            CalibrateError::BadGrid(s) => CalibrateError::BadGrid(s.clone()),
            CalibrateError::Empty => CalibrateError::Empty,
            CalibrateError::Singular => CalibrateError::Singular,
            CalibrateError::BadWeights => CalibrateError::BadWeights,
            CalibrateError::Cancelled => CalibrateError::Cancelled,
            CalibrateError::BadLambda(v) => CalibrateError::BadLambda(*v),
            CalibrateError::OneClass { positives, n } => CalibrateError::OneClass {
                positives: *positives,
                n: *n,
            },
            CalibrateError::TooFewGroups { groups, k } => CalibrateError::TooFewGroups {
                groups: *groups,
                k: *k,
            },
        }
    }
}
