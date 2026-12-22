//! Network context (v0.2): network readers and the sparse graph that the random walk with restart of task 8.2 runs on.
//!
//! ptmlink **never downloads** a network (hard rule 6: network calls are only in `src/fetch.rs`, and that file fetches
//! the Kinase Library only). The user brings the files:
//!
//! * `read_ptmweave_network` (needs `parquet`): a ptmweave network directory (format `ptmweave-network/1`: `manifest.json`,
//!   `nodes.parquet`, `edges.parquet`; `nodes.csv` / `edges.csv` when there is no parquet, as ptmweave itself reads).
//!   This is the OmniPath network of the spec. The `protein-protein` edges are read, UniProt ids as given, undirected.
//! * [`read_string`]: the STRING v12 human files as downloaded from string-db.org, links and aliases.
//! * [`read_edge_list`]: any edge list `a, b[, weight]` (CSV, TSV or parquet).
//!
//! All three give a [`Graph`] and a [`GraphReport`] that counts every row not used with its reason.
//!
//! ## Weights
//!
//! A weight is in (0, 1]. The rule, the same for all three readers: a score or weight in (0, 1] is used as it is; no
//! score (empty, missing column, NaN) gives weight 1, counted as `weight_1_no_score`; a score above 1 gives weight 1,
//! counted as `weight_1_score_above_1` (ptmweave scores are "on the source's own scale", so a value above 1 is not a
//! probability); a score that is not a number, infinite, zero or negative skips the row as `bad_weight`. STRING
//! `combined_score / 1000` is in (0, 1] by construction (a score of 0 is `zero_score`, 1001 and more `bad_score`).
//!
//! A pair given several times (also in both directions, which is how STRING lists every link) is **merged with the
//! largest weight**; each repeat is counted in [`GraphReport::duplicates_merged`].

#[cfg(feature = "parquet")]
mod apply;
mod edgelist;
mod graph;
#[doc(hidden)]
pub mod invented;
mod masked;
#[cfg(feature = "parquet")]
mod ptmweave;
mod rwr;
mod string;

#[cfg(feature = "parquet")]
pub use apply::{
    CONTEXT_COLUMNS, ContextCounts, ContextError, ContextOptions, ContextTable, DEGREE_CORRECTION,
    KinaseSet, NetworkCounts, NetworkLicence, WEIGHTS_RULE,
};
pub use edgelist::{EdgeListOptions, read_edge_list};
pub use graph::{
    ColumnStochastic, Graph, GraphBuilder, GraphReport, KnownSetRecord, MappingReport,
};
pub use masked::{MaskedContext, masked_context};
#[cfg(feature = "parquet")]
pub use ptmweave::{PTMWEAVE_NETWORK_FORMAT, read_ptmweave_network};
pub use rwr::{
    RwrError, RwrParams, RwrResult, RwrTable, components, degree_corrected, rwr_from,
    rwr_from_matrix, rwr_many, rwr_many_by_accession, stationary_no_restart,
};
pub use string::{STRING_THRESHOLD_UNSET, StringOptions, read_string};

use crate::ids::IdError;
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};

/// Which reader made a graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NetworkKind {
    /// A ptmweave network directory (the OmniPath network).
    PtmweaveNetwork,
    /// STRING v12 native files.
    String,
    /// A generic edge list.
    EdgeList,
}

/// One input file, as read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputFile {
    /// What the file is: `links`, `aliases`, `manifest`, `nodes`, `edges`.
    pub role: &'static str,
    /// The path as given.
    pub file: String,
    /// SHA-256 of the file's bytes as given (a `.gz` file is hashed compressed), lower-case hex.
    pub sha256: String,
}

/// Where a graph came from, for the manifest of a run (spec sections 2, 3 and 5.2).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Provenance {
    /// The reader.
    pub kind: NetworkKind,
    /// Input files with their hashes.
    pub files: Vec<InputFile>,
    /// A ptmweave directory: the manifest's `format` string.
    pub format: Option<String>,
    /// The source's version: STRING `v12.0`, from the file name or the options; null when not known.
    pub source_version: Option<String>,
    /// The licence of the data, when the reader knows it (STRING: `CC BY 4.0`).
    pub licence: Option<String>,
    /// Where that licence was read.
    pub licence_url: Option<String>,
    /// A ptmweave directory: the manifest's `licences` block, compact JSON with sorted keys, copied as it is.
    pub licences_json: Option<String>,
    /// The changes ptmlink made to the data, in words (STRING asks for changes to be indicated).
    pub changes: Vec<String>,
    /// Reader parameters as `(name, value)`, for example `combined_score_min`.
    pub parameters: Vec<(String, String)>,
}

impl Provenance {
    /// Empty provenance of a reader.
    pub fn new(kind: NetworkKind) -> Provenance {
        Provenance {
            kind,
            files: Vec::new(),
            format: None,
            source_version: None,
            licence: None,
            licence_url: None,
            licences_json: None,
            changes: Vec::new(),
            parameters: Vec::new(),
        }
    }
}

/// A network file could not be read or has the wrong layout. Rows that cannot be used are not errors: they are counted
/// in the [`GraphReport`].
#[derive(Debug, thiserror::Error)]
pub enum NetworkError {
    /// A file could not be read.
    #[error("{path}: {source}")]
    Io {
        /// The file.
        path: PathBuf,
        /// The error.
        #[source]
        source: std::io::Error,
    },
    /// A text file is not UTF-8.
    #[error("{path}: not UTF-8 text")]
    NotText {
        /// The file.
        path: PathBuf,
    },
    /// A file has no header line.
    #[error("{path}: empty file")]
    Empty {
        /// The file.
        path: PathBuf,
    },
    /// A required column is missing.
    #[error("{path}: no column `{column}`")]
    MissingColumn {
        /// The file.
        path: PathBuf,
        /// The column.
        column: String,
    },
    /// A table (CSV, TSV or parquet) could not be read.
    #[error("{message}")]
    Table {
        /// What went wrong (names the file).
        message: String,
    },
    /// A ptmweave directory has a `format` this reader does not know (it refuses rather than guess).
    #[error("{path}: format `{found}`, this reader knows `{expected}`")]
    UnknownFormat {
        /// The manifest.
        path: PathBuf,
        /// The format string found (empty when the key is missing).
        found: String,
        /// The format string read.
        expected: &'static str,
    },
    /// A ptmweave `manifest.json` is not valid JSON or not an object.
    #[error("{path}: manifest: {message}")]
    Manifest {
        /// The manifest.
        path: PathBuf,
        /// What went wrong.
        message: String,
    },
    /// STRING: no `combined_score` threshold was given. There is no default until the calibration phase has chosen one
    /// on training folds (spec 5.2); see [`STRING_THRESHOLD_UNSET`].
    #[error(
        "STRING: no combined_score threshold given; there is no default (it is chosen on training folds in the \
         calibration phase)"
    )]
    StringThresholdUnset,
    /// STRING: the threshold is not a STRING `combined_score` (0 to 1000).
    #[error("STRING: combined_score threshold {value} is outside 0..=1000")]
    StringThresholdRange {
        /// The value.
        value: u32,
    },
    /// STRING: the links file name has a version other than 12.x.
    #[error("{path}: STRING version `{found}`; only v12 files were checked (spec 5.2)")]
    StringVersion {
        /// The links file.
        path: PathBuf,
        /// The version found in the file name.
        found: String,
    },
    /// STRING: the links file header is not `protein1 protein2 combined_score`.
    #[error(
        "{path}: STRING links header is `{found}`, expected `protein1 protein2 combined_score`"
    )]
    StringHeader {
        /// The links file.
        path: PathBuf,
        /// The header line.
        found: String,
    },
    /// A `.gz` file in a build without the `gzip` feature.
    #[error("{path} is gzip but ptmlink was built without the `gzip` feature")]
    GzipDisabled {
        /// The file.
        path: PathBuf,
    },
    /// A parquet file in a build without the `parquet` feature.
    #[error("{path} is parquet but ptmlink was built without the `parquet` feature")]
    ParquetDisabled {
        /// The file.
        path: PathBuf,
    },
}

impl NetworkError {
    pub(crate) fn io(path: &Path, source: std::io::Error) -> NetworkError {
        NetworkError::Io {
            path: path.to_path_buf(),
            source,
        }
    }
}

impl From<crate::sites::SitesError> for NetworkError {
    fn from(e: crate::sites::SitesError) -> NetworkError {
        use crate::sites::SitesError as S;
        match e {
            S::Io { path, source } => NetworkError::Io { path, source },
            S::NotText { path } => NetworkError::NotText { path },
            S::Empty { path } => NetworkError::Empty { path },
            S::ParquetDisabled { path } => NetworkError::ParquetDisabled { path },
            other => NetworkError::Table {
                message: other.to_string(),
            },
        }
    }
}

/// SHA-256 of a file, streamed, lower-case hex.
pub(crate) fn sha256_file(path: &Path) -> Result<String, NetworkError> {
    use std::io::Read;
    let mut file = std::fs::File::open(path).map_err(|e| NetworkError::io(path, e))?;
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = file.read(&mut buf).map_err(|e| NetworkError::io(path, e))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect())
}

/// An [`InputFile`] record of `path`.
pub(crate) fn input_file(role: &'static str, path: &Path) -> Result<InputFile, NetworkError> {
    Ok(InputFile {
        role,
        file: path.display().to_string(),
        sha256: sha256_file(path)?,
    })
}

/// The reason code of an endpoint that is not a usable accession: `endpoint_` + [`IdError::reason_code`].
pub(crate) fn endpoint_reason(e: &IdError) -> String {
    format!("endpoint_{}", e.reason_code())
}

/// The outcome of the weight rule of the module documentation.
pub(crate) enum Weight {
    /// Use this weight.
    Use(f64),
    /// Use weight 1 and count this adjustment.
    One(&'static str),
    /// Skip the row as `bad_weight`.
    Bad,
}

/// Apply the weight rule to a cell: empty is no score.
pub(crate) fn weight_of(cell: Option<&str>) -> Weight {
    let Some(text) = cell.map(str::trim).filter(|t| !t.is_empty()) else {
        return Weight::One("weight_1_no_score");
    };
    match text.parse::<f64>() {
        Ok(v) if v.is_nan() => Weight::One("weight_1_no_score"),
        Ok(v) if v.is_finite() && v > 0.0 && v <= 1.0 => Weight::Use(v),
        Ok(v) if v.is_finite() && v > 1.0 => Weight::One("weight_1_score_above_1"),
        _ => Weight::Bad,
    }
}

/// Read a CSV, TSV or parquet table; `wanted` limits a parquet read to those columns.
pub(crate) fn read_table(
    path: &Path,
    wanted: &[&str],
    delimiter: Option<crate::sites::Delimiter>,
) -> Result<crate::sites::RawTable, NetworkError> {
    if crate::sites::is_parquet(path) {
        return Ok(crate::sites::read_parquet_columns(path, wanted)?);
    }
    let bytes = std::fs::read(path).map_err(|e| NetworkError::io(path, e))?;
    let options = crate::sites::SiteOptions { delimiter };
    Ok(crate::sites::read_text(path, bytes, &options)?)
}

/// Index of column `name` in `header`.
pub(crate) fn column(header: &[String], path: &Path, name: &str) -> Result<usize, NetworkError> {
    header
        .iter()
        .position(|h| h == name)
        .ok_or_else(|| NetworkError::MissingColumn {
            path: path.to_path_buf(),
            column: name.to_string(),
        })
}
