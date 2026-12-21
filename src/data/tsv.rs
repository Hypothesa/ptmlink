//! Minimal tab-separated reader that keeps line numbers for error messages.

use super::DataError;
use std::path::Path;

pub(crate) struct Row {
    /// 1-based line number in the file.
    pub line: usize,
    pub cells: Vec<String>,
}

pub(crate) struct Tsv {
    pub header: Vec<String>,
    pub rows: Vec<Row>,
}

pub(crate) fn read_text(path: &Path) -> Result<String, DataError> {
    std::fs::read_to_string(path).map_err(|source| {
        if source.kind() == std::io::ErrorKind::NotFound {
            DataError::NotFound {
                path: path.to_path_buf(),
                what: "file".into(),
            }
        } else {
            DataError::Io {
                path: path.to_path_buf(),
                source,
            }
        }
    })
}

/// Read a TSV (LF or CRLF). Blank lines are skipped; every row must have as many cells as the header.
pub(crate) fn read(path: &Path) -> Result<Tsv, DataError> {
    let text = read_text(path)?;
    let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
    let mut lines = text
        .split('\n')
        .enumerate()
        .map(|(i, l)| (i + 1, l.strip_suffix('\r').unwrap_or(l)))
        .filter(|(_, l)| !l.trim().is_empty());
    let Some((_, h)) = lines.next() else {
        return Err(DataError::Empty {
            path: path.to_path_buf(),
        });
    };
    let header: Vec<String> = h.split('\t').map(str::to_owned).collect();
    let mut rows = Vec::new();
    for (line, l) in lines {
        let cells: Vec<String> = l.split('\t').map(str::to_owned).collect();
        if cells.len() != header.len() {
            return Err(DataError::Parse {
                path: path.to_path_buf(),
                line,
                column: cells.len().min(header.len()) + 1,
                reason: format!("row has {} cells, header has {}", cells.len(), header.len()),
            });
        }
        rows.push(Row { line, cells });
    }
    Ok(Tsv { header, rows })
}

impl Tsv {
    /// Index of the header cell `name`, or `MissingColumn`.
    pub fn col(&self, path: &Path, name: &str) -> Result<usize, DataError> {
        self.header
            .iter()
            .position(|h| h == name)
            .ok_or_else(|| DataError::MissingColumn {
                path: path.to_path_buf(),
                column: name.to_owned(),
            })
    }
}

/// Parse a finite float cell.
pub(crate) fn finite(
    path: &Path,
    line: usize,
    column: usize,
    cell: &str,
) -> Result<f64, DataError> {
    match cell.trim().parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(DataError::Parse {
            path: path.to_path_buf(),
            line,
            column,
            reason: format!("{cell:?} is not a finite number"),
        }),
    }
}
