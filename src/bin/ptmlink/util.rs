//! Shared pieces of the commands: the error type, the progress reporter, and path helpers.

use crate::args::ProgressMode;
use ptmlink::progress::{Progress, ProgressUpdate};
use ptmlink::render::{JsonProgress, Quiet, TerminalProgress};
use std::path::{Path, PathBuf};

/// A failure the user can act on: what went wrong, and what to do about it. Exit code 1.
#[derive(Debug, PartialEq, Eq)]
pub struct Fail {
    pub message: String,
    pub hint: Option<String>,
}

impl Fail {
    pub fn new(message: impl Into<String>) -> Self {
        Fail {
            message: message.into(),
            hint: None,
        }
    }

    pub fn hint(mut self, hint: impl Into<String>) -> Self {
        self.hint = Some(hint.into());
        self
    }
}

/// Make a library error into a [`Fail`] with the hint a user needs, when there is one.
pub fn fail<E: std::error::Error>(e: E) -> Fail {
    Fail::new(e.to_string())
}

/// What `--progress` and `--quiet` come to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Display {
    Terminal,
    Json,
    Off,
}

/// `--quiet` silences bars; an explicit `--progress json` still prints its lines (a program asked for them).
pub fn choose_display(mode: ProgressMode, quiet: bool) -> Display {
    match (mode, quiet) {
        (ProgressMode::None, _) | (ProgressMode::Terminal, true) => Display::Off,
        (ProgressMode::Terminal, false) => Display::Terminal,
        (ProgressMode::Json, _) => Display::Json,
    }
}

/// The renderer for a run, as one value that is a [`Progress`].
pub enum Reporter {
    Off(Quiet),
    Terminal(TerminalProgress),
    Json(JsonProgress<std::io::Stderr>),
}

impl Reporter {
    pub fn new(mode: ProgressMode, quiet: bool) -> Self {
        match choose_display(mode, quiet) {
            Display::Off => Reporter::Off(Quiet),
            Display::Terminal => Reporter::Terminal(TerminalProgress::new()),
            Display::Json => Reporter::Json(JsonProgress::stderr()),
        }
    }

    /// Clear a bar that is still showing.
    pub fn finish(&self) {
        if let Reporter::Terminal(t) = self {
            t.finish();
        }
    }
}

impl Progress for Reporter {
    fn update(&self, u: &ProgressUpdate) {
        match self {
            Reporter::Off(p) => p.update(u),
            Reporter::Terminal(p) => p.update(u),
            Reporter::Json(p) => p.update(u),
        }
    }
}

impl From<ptmlink::pipeline::PipelineError> for Fail {
    fn from(e: ptmlink::pipeline::PipelineError) -> Self {
        Fail {
            message: e.message,
            hint: e.hint,
        }
    }
}

/// The cache folder: `--cache` if given, else `PTMLINK_CACHE`, else the platform folder.
pub fn cache_dir(arg: Option<&Path>) -> Result<PathBuf, Fail> {
    Ok(ptmlink::pipeline::cache_dir(arg)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn display_choice() {
        use ProgressMode as M;
        assert_eq!(choose_display(M::Terminal, false), Display::Terminal);
        assert_eq!(choose_display(M::Terminal, true), Display::Off);
        assert_eq!(choose_display(M::None, false), Display::Off);
        assert_eq!(choose_display(M::Json, false), Display::Json);
        assert_eq!(choose_display(M::Json, true), Display::Json);
        assert_eq!(choose_display(M::None, true), Display::Off);
    }
}
