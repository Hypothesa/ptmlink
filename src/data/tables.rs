use super::{DataError, Kind, tsv};
use std::path::Path;

/// One row of `st_favorability.tsv`: the relative preference of a Ser/Thr kinase for S versus T.
#[derive(Debug, Clone, PartialEq)]
pub struct Favorability {
    /// Matrix name (the file's index column).
    pub name: String,
    /// Favorability of Ser at the centre.
    pub s: f64,
    /// Favorability of Thr at the centre.
    pub t: f64,
}

/// One row of `kinome_information.tsv`.
#[derive(Debug, Clone, PartialEq)]
pub struct KinomeEntry {
    /// `MATRIX_NAME`: names the matrix files.
    pub matrix_name: String,
    /// `KINASE`.
    pub kinase: String,
    /// `GENE_NAME`.
    pub gene_name: String,
    /// `TYPE`: which matrix family the kinase belongs to.
    pub kind: Kind,
    /// `SUBTYPE`, for example STK or RTK.
    pub subtype: String,
    /// `FAMILY`.
    pub family: String,
    /// `UNIPROT_ID`.
    pub uniprot_id: String,
    /// `UNIPROT_ENTRY_NAME`.
    pub uniprot_entry_name: String,
    /// `PDB_ID`; `None` when the cell is empty.
    pub pdb_id: Option<String>,
    /// `KL_LIBRARY` as written.
    pub kl_library: String,
    /// `DUAL_SPECIFICITY` (`TRUE` or `FALSE` in the file).
    pub dual_specificity: bool,
    /// `DISPLAY_NAME`.
    pub display_name: String,
}

pub(crate) fn favorability(path: &Path) -> Result<Vec<Favorability>, DataError> {
    let t = tsv::read(path)?;
    let (s, tt) = (t.col(path, "s")?, t.col(path, "t")?);
    if t.rows.is_empty() {
        return Err(DataError::Empty {
            path: path.to_path_buf(),
        });
    }
    t.rows
        .iter()
        .map(|r| {
            Ok(Favorability {
                name: r.cells[0].clone(),
                s: tsv::finite(path, r.line, s + 1, &r.cells[s])?,
                t: tsv::finite(path, r.line, tt + 1, &r.cells[tt])?,
            })
        })
        .collect()
}

pub(crate) fn kinome(path: &Path) -> Result<Vec<KinomeEntry>, DataError> {
    let t = tsv::read(path)?;
    let c = |n: &str| t.col(path, n);
    let (mn, ki, ge, ty, su, fa, ui, ue, pd, kl, du, di) = (
        c("MATRIX_NAME")?,
        c("KINASE")?,
        c("GENE_NAME")?,
        c("TYPE")?,
        c("SUBTYPE")?,
        c("FAMILY")?,
        c("UNIPROT_ID")?,
        c("UNIPROT_ENTRY_NAME")?,
        c("PDB_ID")?,
        c("KL_LIBRARY")?,
        c("DUAL_SPECIFICITY")?,
        c("DISPLAY_NAME")?,
    );
    if t.rows.is_empty() {
        return Err(DataError::Empty {
            path: path.to_path_buf(),
        });
    }
    let perr = |line, column: usize, reason: String| DataError::Parse {
        path: path.to_path_buf(),
        line,
        column: column + 1,
        reason,
    };
    t.rows
        .iter()
        .map(|r| {
            let x = &r.cells;
            let kind = Kind::from_dir(x[ty].trim()).ok_or_else(|| {
                perr(
                    r.line,
                    ty,
                    format!("TYPE {:?} is not ser_thr or tyrosine", x[ty]),
                )
            })?;
            let dual = match x[du].trim() {
                "TRUE" => true,
                "FALSE" => false,
                other => {
                    return Err(perr(
                        r.line,
                        du,
                        format!("DUAL_SPECIFICITY {other:?} is not TRUE or FALSE"),
                    ));
                }
            };
            if x[mn].trim().is_empty() {
                return Err(perr(r.line, mn, "MATRIX_NAME is empty".into()));
            }
            Ok(KinomeEntry {
                matrix_name: x[mn].clone(),
                kinase: x[ki].clone(),
                gene_name: x[ge].clone(),
                kind,
                subtype: x[su].clone(),
                family: x[fa].clone(),
                uniprot_id: x[ui].clone(),
                uniprot_entry_name: x[ue].clone(),
                pdb_id: Some(x[pd].trim().to_owned()).filter(|s| !s.is_empty()),
                kl_library: x[kl].clone(),
                dual_specificity: dual,
                display_name: x[di].clone(),
            })
        })
        .collect()
}
