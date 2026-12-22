//! Renderers for [`crate::progress::Progress`], for the command line (feature `cli`).
//!
//! * [`TerminalProgress`]: an indicatif bar with an ETA when the stage has a total, a spinner when it does not, on
//!   stderr. Nothing is drawn when stderr is not a terminal (indicatif's hidden target), so piped output stays clean.
//! * [`JsonProgress`]: one JSON object per line on a writer, `{"stage": ..., "done": ..., "total": ...}` with `total`
//!   null when unknown. Every line is written whole, also from several threads.
//! * [`Quiet`]: nothing (the same as [`crate::progress::NoProgress`]), for `--quiet`.
//!
//! The `ptmlink` binary chooses one of them from `--progress` and `--quiet` (task 5.1).

use crate::progress::{Progress, ProgressUpdate, Stage};
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};
use std::io::{IsTerminal, Write};
use std::sync::{Mutex, PoisonError};
use std::time::Duration;

/// Nothing is shown: the renderer for `--quiet`. It is [`crate::progress::NoProgress`] under the name of the flag.
pub use crate::progress::NoProgress as Quiet;

/// Human label of a stage in the terminal bar.
fn label(stage: Stage) -> &'static str {
    match stage {
        Stage::Read => "reading sites",
        Stage::BuildCache => "building the cache",
        Stage::Encode => "encoding windows",
        Stage::Score => "scoring sites",
        Stage::PercentileRank => "percentiles and ranks",
        Stage::Select => "selecting links",
        Stage::Write => "writing the bundle",
        Stage::Context => "network context",
        Stage::Calibrate => "calibration",
    }
}

fn bar_style() -> ProgressStyle {
    ProgressStyle::with_template(
        "{msg} {wide_bar} {human_pos}/{human_len} [{elapsed_precise} < {eta_precise}]",
    )
    .expect("static template is valid")
}

fn spinner_style() -> ProgressStyle {
    ProgressStyle::with_template("{spinner} {msg} [{elapsed_precise}]")
        .expect("static template is valid")
}

/// Bars and spinners on stderr, one stage at a time. A new stage finishes the previous bar and clears it.
pub struct TerminalProgress {
    terminal: bool,
    current: Mutex<Option<(Stage, ProgressBar)>>,
}

impl TerminalProgress {
    /// Draws when stderr is a terminal, and nothing otherwise.
    pub fn new() -> Self {
        Self::with_terminal(std::io::stderr().is_terminal())
    }

    /// As [`TerminalProgress::new`], with the terminal decision given by the caller (`false` hides every bar).
    pub fn with_terminal(terminal: bool) -> Self {
        TerminalProgress {
            terminal,
            current: Mutex::new(None),
        }
    }

    /// True when bars are drawn (stderr is a terminal).
    pub fn is_drawing(&self) -> bool {
        self.terminal
    }

    /// Clears the bar that is showing, if any. Call it when the run ends, before printing the result.
    pub fn finish(&self) {
        let mut cur = self.current.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, pb)) = cur.take() {
            pb.finish_and_clear();
        }
    }

    fn target(&self) -> ProgressDrawTarget {
        if self.terminal {
            ProgressDrawTarget::stderr()
        } else {
            ProgressDrawTarget::hidden()
        }
    }
}

impl Default for TerminalProgress {
    fn default() -> Self {
        Self::new()
    }
}

impl Progress for TerminalProgress {
    fn update(&self, u: &ProgressUpdate) {
        let mut cur = self.current.lock().unwrap_or_else(PoisonError::into_inner);
        if cur.as_ref().is_none_or(|(s, _)| *s != u.stage) {
            if let Some((_, old)) = cur.take() {
                old.finish_and_clear();
            }
            let pb = match u.total {
                Some(n) => {
                    let pb = ProgressBar::with_draw_target(Some(n), self.target());
                    pb.set_style(bar_style());
                    pb
                }
                None => {
                    let pb = ProgressBar::with_draw_target(None, self.target());
                    pb.set_style(spinner_style());
                    pb.enable_steady_tick(Duration::from_millis(120));
                    pb
                }
            };
            pb.set_message(label(u.stage));
            *cur = Some((u.stage, pb));
        }
        if let Some((_, pb)) = cur.as_ref() {
            pb.set_position(u.done);
        }
    }
}

/// One JSON object per update, one per line, on `W` (stderr in the CLI).
///
/// Lines are `{"stage":"score","done":4096,"total":10000}`. A write error is ignored: progress output must not fail
/// the run it reports on.
pub struct JsonProgress<W: Write + Send> {
    out: Mutex<W>,
}

impl<W: Write + Send> JsonProgress<W> {
    /// Writes to `out`.
    pub fn new(out: W) -> Self {
        JsonProgress {
            out: Mutex::new(out),
        }
    }

    /// The writer, back.
    pub fn into_inner(self) -> W {
        self.out
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner)
    }
}

impl JsonProgress<std::io::Stderr> {
    /// Writes to stderr.
    pub fn stderr() -> Self {
        Self::new(std::io::stderr())
    }
}

impl<W: Write + Send> Progress for JsonProgress<W> {
    fn update(&self, u: &ProgressUpdate) {
        let line = serde_json::json!({
            "stage": u.stage.name(),
            "done": u.done,
            "total": u.total,
        });
        let mut out = self.out.lock().unwrap_or_else(PoisonError::into_inner);
        let _ = writeln!(out, "{line}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::prelude::*;

    fn upd(stage: Stage, done: u64, total: Option<u64>) -> ProgressUpdate {
        ProgressUpdate { stage, done, total }
    }

    fn lines(p: JsonProgress<Vec<u8>>) -> Vec<serde_json::Value> {
        String::from_utf8(p.into_inner())
            .expect("utf-8")
            .lines()
            .map(|l| serde_json::from_str(l).expect("each line is one JSON object"))
            .collect()
    }

    #[test]
    fn json_lines_have_the_documented_schema() {
        let p = JsonProgress::new(Vec::new());
        p.update(&upd(Stage::Score, 0, Some(3)));
        p.update(&upd(Stage::BuildCache, 0, None));
        p.update(&upd(Stage::PercentileRank, 1, Some(1)));
        let got = lines(p);
        assert_eq!(
            got,
            vec![
                serde_json::json!({"stage": "score", "done": 0, "total": 3}),
                serde_json::json!({"stage": "build_cache", "done": 0, "total": null}),
                serde_json::json!({"stage": "percentile_rank", "done": 1, "total": 1}),
            ]
        );
        for v in &got {
            let o = v.as_object().expect("object");
            assert_eq!(o.len(), 3, "exactly stage, done, total: {v}");
        }
    }

    #[test]
    fn json_lines_stay_whole_under_threads() {
        let p = JsonProgress::new(Vec::new());
        (0..2_000u64)
            .into_par_iter()
            .for_each(|i| p.update(&upd(Stage::Score, i, Some(2_000))));
        let got = lines(p);
        assert_eq!(got.len(), 2_000);
        let mut done: Vec<u64> = got
            .iter()
            .map(|v| v["done"].as_u64().expect("number"))
            .collect();
        done.sort_unstable();
        assert_eq!(done, (0..2_000).collect::<Vec<u64>>());
    }

    #[test]
    fn terminal_progress_is_silent_when_stderr_is_not_a_terminal() {
        let tp = TerminalProgress::with_terminal(false);
        assert!(!tp.is_drawing());
        tp.update(&upd(Stage::Score, 0, Some(10)));
        tp.update(&upd(Stage::Score, 5, Some(10)));
        tp.update(&upd(Stage::BuildCache, 0, None));
        let cur = tp.current.lock().unwrap();
        let (stage, pb) = cur.as_ref().expect("a bar for the last stage");
        assert_eq!(*stage, Stage::BuildCache);
        assert!(pb.is_hidden(), "no bar is drawn without a terminal");
    }

    #[test]
    fn terminal_progress_switches_stage_and_finishes_the_old_bar() {
        let tp = TerminalProgress::with_terminal(false);
        tp.update(&upd(Stage::Score, 2, Some(4)));
        tp.finish();
        assert!(tp.current.lock().unwrap().is_none());
        tp.finish();
    }

    #[test]
    fn quiet_is_no_progress() {
        let q: &dyn Progress = &Quiet;
        q.update(&upd(Stage::Score, 1, Some(1)));
    }
}
