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

/// Write `text` to `w` and flush. A reader that has gone away (`BrokenPipe`, for example `ptmlink inspect f | head`)
/// is a clean stop, not an error: `Ok`, and the caller's exit code is unchanged. Any other failure (a full disk, a
/// closed descriptor) is a [`Fail`]. Never panics, unlike `print!`.
pub fn out_to<W: std::io::Write>(w: &mut W, text: &str) -> Result<(), Fail> {
    match w.write_all(text.as_bytes()).and_then(|()| w.flush()) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
        Err(e) => Err(Fail::new(format!("cannot write to standard output: {e}"))
            .hint("the answer is printed on standard output; send it to a file or a pipe that can take it")),
    }
}

/// Print `text` on standard output through [`out_to`].
pub fn out(text: &str) -> Result<(), Fail> {
    out_to(&mut std::io::stdout().lock(), text)
}

/// Print a failure on standard error, ignoring a stderr that cannot be written (nowhere left to say it).
pub fn report(f: &Fail) {
    use std::io::Write as _;
    let mut e = std::io::stderr().lock();
    let _ = writeln!(e, "error: {}", f.message);
    if let Some(h) = &f.hint {
        let _ = writeln!(e, "hint: {h}");
    }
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

    struct Failing(std::io::ErrorKind);
    impl std::io::Write for Failing {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::from(self.0))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn a_closed_reader_is_a_clean_stop_and_other_errors_are_failures() {
        assert_eq!(
            out_to(&mut Failing(std::io::ErrorKind::BrokenPipe), "x"),
            Ok(())
        );
        let e = out_to(&mut Failing(std::io::ErrorKind::StorageFull), "x").unwrap_err();
        assert!(
            e.message.contains("cannot write to standard output"),
            "{e:?}"
        );
        let mut ok = Vec::new();
        out_to(&mut ok, "hello\n").unwrap();
        assert_eq!(ok, b"hello\n");
    }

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
