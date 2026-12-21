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

/// The cache folder: `--cache` if given, else `PTMLINK_CACHE`, else the platform folder.
pub fn cache_dir(arg: Option<&Path>) -> Result<PathBuf, Fail> {
    match arg {
        Some(p) => Ok(p.to_path_buf()),
        None => ptmlink::data::cache::cache_dir().ok_or_else(|| {
            Fail::new("no cache folder could be determined")
                .hint("pass --cache DIR, or set PTMLINK_CACHE (or HOME)")
        }),
    }
}

/// The `databases/` folder to score with: `--library` as given, else the copy `fetch` put in the cache.
pub fn resolve_library(
    library: Option<&Path>,
    cache: &Path,
    version: &str,
) -> Result<PathBuf, Fail> {
    match library {
        Some(p) if p.is_dir() => Ok(p.to_path_buf()),
        Some(p) => Err(Fail::new(format!("{}: not a folder", p.display()))
            .hint("--library takes the Kinase Library `databases/` folder; or run `ptmlink fetch kinase-library` and omit --library")),
        None => {
            let p = cache
                .join(ptmlink::fetch::PACKAGE)
                .join(version)
                .join("databases");
            if p.is_dir() {
                Ok(p)
            } else {
                Err(Fail::new(format!(
                    "no Kinase Library found at {}",
                    p.display()
                ))
                .hint("run `ptmlink fetch kinase-library` first (or point --library at a databases/ folder, or set --cache)"))
            }
        }
    }
}

/// Refuse a non-empty output folder before any work is done, unless `--overwrite`.
pub fn check_out_dir(out: &Path, overwrite: bool) -> Result<(), Fail> {
    if overwrite {
        return Ok(());
    }
    let busy = match std::fs::read_dir(out) {
        Ok(mut it) => it.next().is_some(),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
        Err(e) => return Err(Fail::new(format!("{}: {e}", out.display()))),
    };
    if busy {
        Err(Fail::new(format!("{} is not empty", out.display()))
            .hint("choose another --out folder, or pass --overwrite to replace the files of an earlier bundle"))
    } else {
        Ok(())
    }
}

/// True when the first non-blank byte is `>` (a FASTA file).
pub fn looks_like_fasta(head: &[u8]) -> bool {
    head.iter()
        .find(|b| !b.is_ascii_whitespace())
        .is_some_and(|&b| b == b'>')
}

/// A sequences file read as FASTA or as a table, by looking at its first bytes (not its name).
pub fn read_sequences(
    path: &Path,
) -> Result<(ptmlink::seq::SequenceStore, ptmlink::seq::ReadReport), Fail> {
    use std::io::Read;
    let mut head = [0u8; 4096];
    let n = std::fs::File::open(path)
        .and_then(|mut f| f.read(&mut head))
        .map_err(|e| Fail::new(format!("{}: {e}", path.display())))?;
    let r = if looks_like_fasta(&head[..n]) {
        ptmlink::seq::SequenceStore::read_fasta(path)
    } else {
        ptmlink::seq::SequenceStore::read_table(path)
    };
    r.map_err(|e| {
        Fail::new(e.to_string())
            .hint("--sequences takes a UniProt FASTA (>sp|ACC|NAME) or a table with uniprot and sequence columns")
    })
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

    #[test]
    fn a_missing_library_says_what_to_run() {
        let d = tempfile::tempdir().unwrap();
        let e = resolve_library(None, d.path(), "1.8.0").unwrap_err();
        assert!(e.message.contains("no Kinase Library found"));
        assert!(e.hint.unwrap().contains("ptmlink fetch kinase-library"));
        let e = resolve_library(Some(&d.path().join("nope")), d.path(), "1.8.0").unwrap_err();
        assert!(e.message.contains("not a folder"));
    }

    #[test]
    fn the_fetched_library_is_found_in_the_cache() {
        let d = tempfile::tempdir().unwrap();
        let db = d.path().join("kinase-library/1.8.0/databases");
        std::fs::create_dir_all(&db).unwrap();
        assert_eq!(resolve_library(None, d.path(), "1.8.0").unwrap(), db);
        assert!(resolve_library(None, d.path(), "9.9.9").is_err());
        let other = d.path().join("elsewhere");
        std::fs::create_dir(&other).unwrap();
        assert_eq!(
            resolve_library(Some(&other), d.path(), "1.8.0").unwrap(),
            other
        );
    }

    #[test]
    fn output_folder_checks() {
        let d = tempfile::tempdir().unwrap();
        assert!(check_out_dir(&d.path().join("new"), false).is_ok());
        assert!(check_out_dir(d.path(), false).is_ok());
        std::fs::write(d.path().join("x"), "1").unwrap();
        let e = check_out_dir(d.path(), false).unwrap_err();
        assert!(e.hint.unwrap().contains("--overwrite"));
        assert!(check_out_dir(d.path(), true).is_ok());
    }

    #[test]
    fn fasta_is_recognised_by_content() {
        assert!(looks_like_fasta(b"\n  >sp|P1|X\nAAA"));
        assert!(!looks_like_fasta(b"uniprot,sequence\n"));
        assert!(!looks_like_fasta(b""));
    }
}
