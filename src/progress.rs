//! Progress reporting without dependencies (spec section 8).
//!
//! Long operations call a [`Progress`] with a [`ProgressUpdate`]: the stage, units done, and the total when it is
//! known. [`crate::links::score_stream`] reports the [`Stage::Score`] stage: one update before the first chunk and one
//! after every chunk, with `done` counting used sites and `total` the used sites of the run, so `done` never decreases
//! and ends at `total`. [`crate::data::cache::load_or_build_with_progress`] reports [`Stage::BuildCache`] when it has to
//! build the cache. Reports are called on the thread that runs the operation (for `score_stream`, the thread that
//! calls it, never a rayon worker), but a reporter is `Sync`, so one reporter may be shared by threads that run
//! several operations.
//!
//! The library never draws anything. Rendering (bars, JSON lines, quiet) is the caller's choice; the optional
//! `cli` feature provides the terminal and JSON renderers in `crate::render`.
//!
//! Stage names are the names of the per-stage timings in the manifest (`encode`, `score`, `percentile_rank`,
//! `select`, `write`) and `read`, so a progress line and a manifest timing can be matched by name.

/// What is running. The names ([`Stage::name`]) are snake_case and equal the manifest timing keys where one exists.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Stage {
    /// Reading the input sites table (a caller's stage; the manifest timing `read`).
    Read,
    /// Building the compact cache from the Kinase Library files (not a manifest timing; the build is reported once).
    BuildCache,
    /// Encoding windows (manifest timing `encode`).
    Encode,
    /// Scoring the windows against the kinase matrices (manifest timing `score`).
    Score,
    /// Rounding and taking percentiles and ranks (manifest timing `percentile_rank`).
    PercentileRank,
    /// Selecting the kept links (manifest timing `select`).
    Select,
    /// Writing the result bundle (manifest timing `write`).
    Write,
    /// Random walks with restart from the kinases over a network (v0.2 context; `done` counts kinases).
    Context,
    /// Fitting a calibration (v0.2; `done` counts outer cross-validation folds and the final fit).
    Calibrate,
}

impl Stage {
    /// The stable name of the stage: `read`, `build_cache`, `encode`, `score`, `percentile_rank`, `select`, `write`.
    /// It is the `stage` value of a JSON progress line.
    pub fn name(self) -> &'static str {
        match self {
            Stage::Read => "read",
            Stage::BuildCache => "build_cache",
            Stage::Encode => "encode",
            Stage::Score => "score",
            Stage::PercentileRank => "percentile_rank",
            Stage::Select => "select",
            Stage::Write => "write",
            Stage::Context => "context",
            Stage::Calibrate => "calibrate",
        }
    }
}

/// One progress report.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProgressUpdate {
    /// The stage that reports.
    pub stage: Stage,
    /// Units finished in this stage (sites for [`Stage::Score`]).
    pub done: u64,
    /// Units in this stage when known; `None` for a stage with no known size (a spinner).
    pub total: Option<u64>,
}

/// Receives progress reports. Implementations should be cheap: the library calls [`Progress::update`] once per chunk,
/// not per site.
pub trait Progress: Sync {
    /// Called with every report of the operation given the reporter.
    fn update(&self, update: &ProgressUpdate);

    /// True when the caller wants the run to stop (a callback raised an exception, say). `crate::pipeline::run_score` (feature `parquet`)
    /// asks after every chunk and before it finishes the bundle, and stops with
    /// `crate::pipeline::ErrorKind::Cancelled`. The default never cancels.
    fn cancelled(&self) -> bool {
        false
    }
}

impl<F: Fn(&ProgressUpdate) + Sync> Progress for F {
    fn update(&self, update: &ProgressUpdate) {
        self(update)
    }
}

/// Ignores every report. The default of [`crate::links::ScoreControl::progress`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct NoProgress;

impl Progress for NoProgress {
    fn update(&self, _: &ProgressUpdate) {}
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicU64, Ordering};

    fn upd(done: u64) -> ProgressUpdate {
        ProgressUpdate {
            stage: Stage::Score,
            done,
            total: Some(10),
        }
    }

    #[test]
    fn a_closure_is_a_progress() {
        let seen = Mutex::new(Vec::new());
        let p = |u: &ProgressUpdate| seen.lock().unwrap().push(u.done);
        p.update(&upd(3));
        p.update(&upd(7));
        assert_eq!(*seen.lock().unwrap(), vec![3, 7]);
    }

    #[test]
    fn no_progress_ignores_everything() {
        let p: &dyn Progress = &NoProgress;
        p.update(&upd(1));
        p.update(&ProgressUpdate {
            stage: Stage::BuildCache,
            done: 0,
            total: None,
        });
    }

    #[test]
    fn stage_names_are_snake_case_and_match_the_manifest_keys() {
        let names: Vec<&str> = [
            Stage::Read,
            Stage::BuildCache,
            Stage::Encode,
            Stage::Score,
            Stage::PercentileRank,
            Stage::Select,
            Stage::Write,
        ]
        .into_iter()
        .map(Stage::name)
        .collect();
        assert_eq!(
            names,
            [
                "read",
                "build_cache",
                "encode",
                "score",
                "percentile_rank",
                "select",
                "write"
            ]
        );
    }

    #[test]
    fn updates_from_many_threads_all_arrive() {
        use rayon::prelude::*;
        let sum = AtomicU64::new(0);
        let count = AtomicU64::new(0);
        let p = |u: &ProgressUpdate| {
            sum.fetch_add(u.done, Ordering::Relaxed);
            count.fetch_add(1, Ordering::Relaxed);
        };
        let reporter: &dyn Progress = &p;
        (0..10_000u64).into_par_iter().for_each(|i| {
            reporter.update(&upd(i));
        });
        assert_eq!(count.load(Ordering::Relaxed), 10_000);
        assert_eq!(sum.load(Ordering::Relaxed), 10_000 * 9_999 / 2);
    }
}
