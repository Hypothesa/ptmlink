//! Reader for a user's own copy of the Kinase Library data (CC BY-NC-SA 3.0, never bundled with ptmlink).
//!
//! # Layout read
//!
//! [`KinaseLibrary::open`] takes the `databases/` folder of the `kinase-library` source distribution (or an
//! installed `kinase_library` package, or the sdist root; it finds `databases/` under them). Layout checked on
//! the `kinase-library==1.8.0` sdist on 2026-12-21 (formats only):
//!
//! * `matrices/{ser_thr,tyrosine}/log2/<MATRIX_NAME>.tsv`: one log2 matrix per kinase. Header is an empty cell
//!   then the 23 residue columns (20 amino acids and `s`, `t`, `y`) in any order; the first column holds the
//!   integer positions. These per-kinase files are read rather than the concatenated `*_all_log2_matrices.tsv`:
//!   they hold the same numbers (that file is derived by joining these) and the file name is the matrix name the
//!   kinome table uses.
//! * `matrices/ser_thr/st_favorability.tsv`: columns `s`, `t`, index = matrix name.
//! * `kinase_data/kinome_information.tsv`: kinase metadata.
//! * `substrates/ochoa/scored_phosprots/{ser_thr,tyrosine}_phosphoproteome_scored.parquet` (feature `parquet`).
//!
//! Positions and residues come from the headers, never from fixed order. Nothing here touches the network and
//! nothing panics on file content: every failure is a [`DataError`] naming file, line and column.

pub mod cache;
mod error;
mod matrix;
#[cfg(feature = "parquet")]
mod reference;
mod tables;
mod tsv;

pub use error::DataError;
pub use matrix::{Matrix, RESIDUES};
#[cfg(feature = "parquet")]
pub use reference::ReferenceScores;
pub use tables::{Favorability, KinomeEntry};

use std::path::{Path, PathBuf};

/// The two kinase families of the Kinase Library.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// Serine/threonine kinases (`ser_thr`).
    SerThr,
    /// Tyrosine kinases (`tyrosine`).
    Tyrosine,
}

impl Kind {
    /// The folder and `TYPE` value used by the Kinase Library: `ser_thr` or `tyrosine`.
    pub fn dir_name(self) -> &'static str {
        match self {
            Kind::SerThr => "ser_thr",
            Kind::Tyrosine => "tyrosine",
        }
    }

    pub(crate) fn from_dir(s: &str) -> Option<Kind> {
        match s {
            "ser_thr" => Some(Kind::SerThr),
            "tyrosine" => Some(Kind::Tyrosine),
            _ => None,
        }
    }
}

/// A Kinase Library copy on disk. Opening checks the layout only; files are read on demand.
#[derive(Debug, Clone)]
pub struct KinaseLibrary {
    root: PathBuf,
}

fn is_databases(p: &Path) -> bool {
    p.join("matrices").is_dir() && p.join("kinase_data").is_dir()
}

fn find_databases(p: &Path, depth: usize) -> Option<PathBuf> {
    if is_databases(p) {
        return Some(p.to_path_buf());
    }
    if depth == 0 {
        return None;
    }
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(p)
        .ok()?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|d| d.is_dir())
        .collect();
    // `databases` first, then the rest, sorted for a deterministic result.
    dirs.sort_by_key(|d| (d.file_name().is_none_or(|n| n != "databases"), d.clone()));
    dirs.iter().find_map(|d| find_databases(d, depth - 1))
}

impl KinaseLibrary {
    /// Open a copy at `path`: the `databases/` folder itself, an installed `kinase_library` package folder, or
    /// the sdist root. Looks up to three folders deep for a `databases/` that holds `matrices/` and
    /// `kinase_data/`.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, DataError> {
        let path = path.as_ref();
        if !path.is_dir() {
            return Err(DataError::NotFound {
                path: path.to_path_buf(),
                what: "Kinase Library folder".into(),
            });
        }
        let root = find_databases(path, 3).ok_or_else(|| DataError::NotFound {
            path: path.to_path_buf(),
            what: "databases/ folder with matrices/ and kinase_data/".into(),
        })?;
        Ok(Self { root })
    }

    /// The `databases/` folder that was found.
    pub fn root(&self) -> &Path {
        &self.root
    }

    fn matrix_dir(&self, kind: Kind) -> PathBuf {
        self.root
            .join("matrices")
            .join(kind.dir_name())
            .join("log2")
    }

    /// Names of the per-kinase log2 matrices of `kind`, sorted.
    pub fn matrix_names(&self, kind: Kind) -> Result<Vec<String>, DataError> {
        let dir = self.matrix_dir(kind);
        let entries = std::fs::read_dir(&dir).map_err(|source| match source.kind() {
            std::io::ErrorKind::NotFound => DataError::NotFound {
                path: dir.clone(),
                what: "matrix folder".into(),
            },
            _ => DataError::Io {
                path: dir.clone(),
                source,
            },
        })?;
        let mut names = Vec::new();
        for e in entries {
            let p = e
                .map_err(|source| DataError::Io {
                    path: dir.clone(),
                    source,
                })?
                .path();
            if p.extension().is_some_and(|x| x == "tsv") && p.is_file() {
                let stem = p.file_stem().and_then(|s| s.to_str()).ok_or_else(|| {
                    DataError::InvalidName {
                        name: p.display().to_string(),
                    }
                })?;
                names.push(stem.to_owned());
            }
        }
        names.sort();
        Ok(names)
    }

    /// Read one log2 matrix by name (`MATRIX_NAME`).
    pub fn read_matrix(&self, kind: Kind, name: &str) -> Result<Matrix, DataError> {
        if name.is_empty() || name == "." || name == ".." || name.contains(['/', '\\', '\0']) {
            return Err(DataError::InvalidName {
                name: name.to_owned(),
            });
        }
        matrix::parse(
            &self.matrix_dir(kind).join(format!("{name}.tsv")),
            name,
            kind,
        )
    }

    /// Read every log2 matrix of `kind`, in name order.
    pub fn read_matrices(&self, kind: Kind) -> Result<Vec<Matrix>, DataError> {
        self.matrix_names(kind)?
            .iter()
            .map(|n| self.read_matrix(kind, n))
            .collect()
    }

    /// Read `st_favorability.tsv` (Ser/Thr kinases only).
    pub fn read_favorability(&self) -> Result<Vec<Favorability>, DataError> {
        tables::favorability(&self.root.join("matrices/ser_thr/st_favorability.tsv"))
    }

    /// Read `kinome_information.tsv`.
    pub fn read_kinome(&self) -> Result<Vec<KinomeEntry>, DataError> {
        tables::kinome(&self.root.join("kinase_data/kinome_information.tsv"))
    }

    /// Read the scored reference phosphoproteome of `kind`. With `only = Some(names)` just those kinase
    /// columns (plus the sequences) are decoded, so a 63 MB file is not expanded for one matrix.
    #[cfg(feature = "parquet")]
    pub fn read_reference_scores(
        &self,
        kind: Kind,
        only: Option<&[&str]>,
    ) -> Result<ReferenceScores, DataError> {
        let file = format!("{}_phosphoproteome_scored.parquet", kind.dir_name());
        reference::read(
            &self
                .root
                .join("substrates/ochoa/scored_phosprots")
                .join(file),
            only,
        )
    }
}
