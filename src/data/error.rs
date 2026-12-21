use std::path::PathBuf;

/// Why a Kinase Library file could not be read.
///
/// Every variant names the file; text-file errors also name the 1-based line and, where one cell is at fault,
/// the 1-based column. Nothing in this module panics on file content.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum DataError {
    /// A file or folder that must exist does not.
    #[error("{}: not found ({what})", path.display())]
    NotFound {
        /// The missing path.
        path: PathBuf,
        /// What was being looked for.
        what: String,
    },
    /// The operating system refused to read the file.
    #[error("{}: {source}", path.display())]
    Io {
        /// The file.
        path: PathBuf,
        /// The underlying error.
        #[source]
        source: std::io::Error,
    },
    /// The file has no header or no data rows.
    #[error("{}: file is empty or has no data rows", path.display())]
    Empty {
        /// The file.
        path: PathBuf,
    },
    /// A cell or row could not be parsed.
    #[error("{}:{line}:{column}: {reason}", path.display())]
    Parse {
        /// The file.
        path: PathBuf,
        /// 1-based line.
        line: usize,
        /// 1-based column (cell) in that line.
        column: usize,
        /// What is wrong.
        reason: String,
    },
    /// A required column is absent.
    #[error("{}: required column {column} is missing", path.display())]
    MissingColumn {
        /// The file.
        path: PathBuf,
        /// The column (or, for matrices, the residues) that is missing.
        column: String,
    },
    /// A residue column header is not one of the 20 amino acids or `s`, `t`, `y`, or repeats an earlier one.
    #[error("{}:{line}:{column}: bad residue header {found:?} (expected each of the 20 amino acids and s, t, y once)", path.display())]
    BadResidueHeader {
        /// The file.
        path: PathBuf,
        /// 1-based line (the header line).
        line: usize,
        /// 1-based column.
        column: usize,
        /// The header cell as found.
        found: String,
    },
    /// A position appears in two rows of a matrix.
    #[error("{}:{line}: position {position} appears twice", path.display())]
    DuplicatePosition {
        /// The file.
        path: PathBuf,
        /// 1-based line of the second occurrence.
        line: usize,
        /// The position.
        position: i32,
    },
    /// A matrix name that is empty or would leave its folder.
    #[error("invalid matrix name {name:?}")]
    InvalidName {
        /// The name as given.
        name: String,
    },
    /// A Parquet file could not be read or has an unexpected schema or null.
    #[error("{}: {message}", path.display())]
    Parquet {
        /// The file.
        path: PathBuf,
        /// What went wrong.
        message: String,
    },
}
