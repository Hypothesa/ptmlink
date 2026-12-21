use super::{DataError, Kind, tsv};
use std::path::Path;

/// The 23 residue columns of a Kinase Library matrix: the 20 amino acids and phosphorylated `s`, `t`, `y`.
pub const RESIDUES: &str = "ACDEFGHIKLMNPQRSTVWYsty";

/// One kinase's log2 position-specific matrix.
///
/// Positions and residue columns are exactly those in the file's headers, in file order; look values up with
/// [`Matrix::get`] rather than by index.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    name: String,
    kind: Kind,
    positions: Vec<i32>,
    residues: Vec<char>,
    /// Row-major, `positions.len() * residues.len()`.
    values: Vec<f64>,
}

impl Matrix {
    /// The matrix (file) name, as in the kinome table's `MATRIX_NAME`.
    pub fn name(&self) -> &str {
        &self.name
    }
    /// Ser/Thr or Tyr matrix.
    pub fn kind(&self) -> Kind {
        self.kind
    }
    /// Positions relative to the phosphosite, in file order.
    pub fn positions(&self) -> &[i32] {
        &self.positions
    }
    /// Residue columns, in file order.
    pub fn residues(&self) -> &[char] {
        &self.residues
    }
    /// The value at `position` for `residue`, `None` if either is not in the matrix.
    pub fn get(&self, position: i32, residue: char) -> Option<f64> {
        let r = self.positions.iter().position(|&p| p == position)?;
        let c = self.residues.iter().position(|&x| x == residue)?;
        Some(self.values[r * self.residues.len() + c])
    }
}

pub(crate) fn parse(path: &Path, name: &str, kind: Kind) -> Result<Matrix, DataError> {
    let t = tsv::read(path)?;
    let bad_header = |column: usize, found: &str| DataError::BadResidueHeader {
        path: path.to_path_buf(),
        line: 1,
        column,
        found: found.to_owned(),
    };
    if !t.header[0].trim().is_empty() {
        return Err(DataError::Parse {
            path: path.to_path_buf(),
            line: 1,
            column: 1,
            reason: format!("first header cell must be empty, found {:?}", t.header[0]),
        });
    }
    let mut residues: Vec<char> = Vec::with_capacity(t.header.len() - 1);
    for (i, h) in t.header.iter().enumerate().skip(1) {
        let mut chars = h.chars();
        match (chars.next(), chars.next()) {
            (Some(c), None) if RESIDUES.contains(c) && !residues.contains(&c) => residues.push(c),
            _ => return Err(bad_header(i + 1, h)),
        }
    }
    let missing: String = RESIDUES.chars().filter(|c| !residues.contains(c)).collect();
    if !missing.is_empty() {
        return Err(DataError::MissingColumn {
            path: path.to_path_buf(),
            column: format!("residue(s) {missing}"),
        });
    }
    if t.rows.is_empty() {
        return Err(DataError::Empty {
            path: path.to_path_buf(),
        });
    }
    let mut positions = Vec::with_capacity(t.rows.len());
    let mut values = Vec::with_capacity(t.rows.len() * residues.len());
    for row in &t.rows {
        let p: i32 = row.cells[0].trim().parse().map_err(|_| DataError::Parse {
            path: path.to_path_buf(),
            line: row.line,
            column: 1,
            reason: format!("{:?} is not an integer position", row.cells[0]),
        })?;
        if positions.contains(&p) {
            return Err(DataError::DuplicatePosition {
                path: path.to_path_buf(),
                line: row.line,
                position: p,
            });
        }
        positions.push(p);
        for (i, cell) in row.cells.iter().enumerate().skip(1) {
            values.push(tsv::finite(path, row.line, i + 1, cell)?);
        }
    }
    Ok(Matrix {
        name: name.to_owned(),
        kind,
        positions,
        residues,
        values,
    })
}
