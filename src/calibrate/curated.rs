//! The curated pairs that label the training rows (spec 5.4): a table of known (kinase, site) pairs in the shape of
//! ptmweave's format-v1 edges, **restricted to the columns needed**.
//!
//! | column | |
//! |---|---|
//! | `source_id` | the kinase's canonical UniProt accession |
//! | `target_id` | the site id (`UNIPROT-RESIDUE-POSITION-PTM`) |
//! | `evidence_class` | must be `curated`; any other row is counted and skipped |
//! | `source_db` | the resource the pair comes from (needed for the licence block) |
//! | `reference` | the citation or identifier ptmweave gives; may be empty in a row, the column is required |
//! | `licence` | optional: the resource's licence; empty or absent is recorded as unknown, not guessed |
//!
//! The reader is **strict about columns**: any other column (`edge_type`, `sign`, `score`, `db_version`, ...) is an
//! error that names it, so a file with columns of a different meaning is never half-read. Rows are never dropped
//! silently: `rows_read = pairs + duplicates_merged + sum(skipped)`, and every skipped row has its reason:
//! `bad_row` (wrong number of cells), `not_curated`, `no_source_db`, `source_id_<code>`, `target_id_<code>` (the
//! [`IdError::reason_code`](crate::ids::IdError::reason_code) of the id). A pair given again is **merged** (each
//! (kinase, site) is one pair) and counted as a duplicate; the resources of every row of a pair are kept.

use crate::ids::{Accession, SiteId};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

/// The required columns.
pub const REQUIRED_COLUMNS: [&str; 5] = [
    "source_id",
    "target_id",
    "evidence_class",
    "source_db",
    "reference",
];
/// The optional column.
pub const OPTIONAL_COLUMNS: [&str; 1] = ["licence"];

/// Why a curated file could not be read.
#[derive(Debug, thiserror::Error)]
pub enum CuratedError {
    /// The file could not be read.
    #[error("{path}: {message}")]
    Read {
        /// The file.
        path: PathBuf,
        /// What happened.
        message: String,
    },
    /// A column that is not one of the allowed ones.
    #[error(
        "{path}: unknown column(s) {unknown:?}; the curated pairs file has exactly the columns source_id, target_id, evidence_class, source_db, reference and optionally licence (select them from a ptmweave edges table first)"
    )]
    UnknownColumns {
        /// The file.
        path: PathBuf,
        /// The columns that are not allowed.
        unknown: Vec<String>,
    },
    /// A required column is missing.
    #[error(
        "{path}: missing column(s) {missing:?}; the required columns are source_id, target_id, evidence_class, source_db, reference"
    )]
    MissingColumns {
        /// The file.
        path: PathBuf,
        /// The missing columns.
        missing: Vec<String>,
    },
    /// A column appears twice.
    #[error("{path}: column {column} appears more than once")]
    DuplicateColumn {
        /// The file.
        path: PathBuf,
        /// The column.
        column: String,
    },
    /// No usable pair.
    #[error("{path}: no usable curated pair ({rows} rows read; skipped by reason: {reasons})")]
    NoPairs {
        /// The file.
        path: PathBuf,
        /// Rows read.
        rows: usize,
        /// The skip reasons, as text.
        reasons: String,
    },
}

/// One resource of the curated file.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Resource {
    /// Rows (before merging) that name this resource.
    pub rows: usize,
    /// Distinct non-empty licences given for it.
    pub licences: BTreeSet<String>,
    /// Rows with an empty or absent licence (the licence is then unknown).
    pub rows_without_licence: usize,
}

/// What reading did.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct CuratedReport {
    /// Data rows read.
    pub rows_read: usize,
    /// Distinct (kinase, site) pairs kept.
    pub pairs: usize,
    /// Rows that repeat a pair already read (merged into it).
    pub duplicates_merged: usize,
    /// Rows not used, by reason code, ascending.
    pub skipped: Vec<(String, usize)>,
}

/// The curated pairs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CuratedPairs {
    /// The file as given.
    pub path: String,
    /// sha256 of the file.
    pub sha256: String,
    /// `(kinase accession, canonical site id)` to the resources that give it.
    pub pairs: BTreeMap<(String, String), BTreeSet<String>>,
    /// Resources, by `source_db`.
    pub resources: BTreeMap<String, Resource>,
    /// Counts.
    pub report: CuratedReport,
}

impl CuratedPairs {
    /// True when `(kinase, site)` is a curated pair.
    pub fn contains(&self, kinase: &str, site: &str) -> bool {
        self.pairs
            .contains_key(&(kinase.to_owned(), site.to_owned()))
    }
}

fn read_err(path: &Path, message: impl ToString) -> CuratedError {
    CuratedError::Read {
        path: path.to_path_buf(),
        message: message.to_string(),
    }
}

/// The header of a table, without reading its rows (text or parquet).
fn parquet_header(path: &Path) -> Result<Vec<String>, CuratedError> {
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    let f = std::fs::File::open(path).map_err(|e| read_err(path, e))?;
    let b = ParquetRecordBatchReaderBuilder::try_new(f).map_err(|e| read_err(path, e))?;
    Ok(b.schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect())
}

/// Read a curated pairs table (`.csv`, `.tsv` or `.parquet`); see the module documentation.
///
/// # Errors
/// An unreadable file, an unknown, missing or repeated column, or no usable pair.
pub fn read_curated(path: &Path) -> Result<CuratedPairs, CuratedError> {
    let bytes_sha = {
        let bytes = std::fs::read(path).map_err(|e| read_err(path, e))?;
        let mut h = Sha256::new();
        h.update(&bytes);
        crate::data::cache::hex(&h.finalize())
    };
    let allowed: Vec<&str> = REQUIRED_COLUMNS
        .iter()
        .chain(OPTIONAL_COLUMNS.iter())
        .copied()
        .collect();
    let table = if crate::sites::is_parquet(path) {
        let header = parquet_header(path)?;
        check_header(path, &header, &allowed)?;
        crate::context::read_table(path, &allowed, None).map_err(|e| read_err(path, e))?
    } else {
        let t = crate::context::read_table(path, &[], None).map_err(|e| read_err(path, e))?;
        check_header(path, &t.header, &allowed)?;
        t
    };
    let at = |name: &str| table.header.iter().position(|h| h == name);
    let (Some(i_src), Some(i_tgt), Some(i_cls), Some(i_db), Some(i_ref)) = (
        at("source_id"),
        at("target_id"),
        at("evidence_class"),
        at("source_db"),
        at("reference"),
    ) else {
        unreachable!("check_header guarantees the required columns")
    };
    let _ = i_ref; // required to exist; its values are not used by the model
    let i_lic = at("licence");
    let mut pairs: BTreeMap<(String, String), BTreeSet<String>> = BTreeMap::new();
    let mut resources: BTreeMap<String, Resource> = BTreeMap::new();
    let mut skipped: BTreeMap<String, usize> = BTreeMap::new();
    let mut duplicates = 0usize;
    for row in &table.rows {
        let Some(row) = row else {
            *skipped.entry("bad_row".into()).or_default() += 1;
            continue;
        };
        if row[i_cls].trim() != "curated" {
            *skipped.entry("not_curated".into()).or_default() += 1;
            continue;
        }
        let db = row[i_db].trim();
        if db.is_empty() {
            *skipped.entry("no_source_db".into()).or_default() += 1;
            continue;
        }
        let kinase = match Accession::parse_protein(&row[i_src]) {
            Ok(a) => a.to_string(),
            Err(e) => {
                *skipped
                    .entry(format!("source_id_{}", e.reason_code()))
                    .or_default() += 1;
                continue;
            }
        };
        let site = match SiteId::parse(row[i_tgt].trim()) {
            Ok(s) => s.to_string(),
            Err(e) => {
                *skipped
                    .entry(format!("target_id_{}", e.reason_code()))
                    .or_default() += 1;
                continue;
            }
        };
        let res = resources.entry(db.to_owned()).or_default();
        res.rows += 1;
        match i_lic.map(|i| row[i].trim()).filter(|l| !l.is_empty()) {
            Some(l) => {
                res.licences.insert(l.to_owned());
            }
            None => res.rows_without_licence += 1,
        }
        let e = pairs.entry((kinase, site)).or_default();
        if !e.is_empty() {
            duplicates += 1;
        }
        e.insert(db.to_owned());
    }
    let report = CuratedReport {
        rows_read: table.rows.len(),
        pairs: pairs.len(),
        duplicates_merged: duplicates,
        skipped: skipped.into_iter().collect(),
    };
    if pairs.is_empty() {
        return Err(CuratedError::NoPairs {
            path: path.to_path_buf(),
            rows: report.rows_read,
            reasons: report
                .skipped
                .iter()
                .map(|(k, n)| format!("{k} {n}"))
                .collect::<Vec<_>>()
                .join(", "),
        });
    }
    Ok(CuratedPairs {
        path: path.display().to_string(),
        sha256: bytes_sha,
        pairs,
        resources,
        report,
    })
}

fn check_header(path: &Path, header: &[String], allowed: &[&str]) -> Result<(), CuratedError> {
    let mut seen = BTreeSet::new();
    for h in header {
        if !seen.insert(h.as_str()) {
            return Err(CuratedError::DuplicateColumn {
                path: path.to_path_buf(),
                column: h.clone(),
            });
        }
    }
    let unknown: Vec<String> = header
        .iter()
        .filter(|h| !allowed.contains(&h.as_str()))
        .cloned()
        .collect();
    if !unknown.is_empty() {
        return Err(CuratedError::UnknownColumns {
            path: path.to_path_buf(),
            unknown,
        });
    }
    let missing: Vec<String> = REQUIRED_COLUMNS
        .iter()
        .filter(|c| !header.iter().any(|h| h == *c))
        .map(|c| (*c).to_owned())
        .collect();
    if !missing.is_empty() {
        return Err(CuratedError::MissingColumns {
            path: path.to_path_buf(),
            missing,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        p
    }

    const HEAD: &str = "source_id,target_id,evidence_class,source_db,licence,reference\n";

    #[test]
    fn every_row_is_counted_with_its_reason() {
        let d = tempfile::tempdir().unwrap();
        let text = format!(
            "{HEAD}\
Q0FAK1,Q0SEQ1-S-13-phospho,curated,invdb,CC0,r1\n\
Q0FAK1,Q0SEQ1-S-13-phospho,curated,otherdb,,r2\n\
Q0FAK2,Q0SEQ1-S-13-phospho,predicted,invdb,CC0,r3\n\
Q0FAK2,Q0SEQ1-S-14-phospho,curated,,CC0,r4\n\
not an id,Q0SEQ1-S-14-phospho,curated,invdb,CC0,r5\n\
Q0FAK2,bad,curated,invdb,CC0,r6\n\
Q0FAK2,Q0SEQ1-S-14-phospho,curated\n"
        );
        let p = write(d.path(), "c.csv", &text);
        let c = read_curated(&p).unwrap();
        let r = &c.report;
        assert_eq!((r.rows_read, r.pairs, r.duplicates_merged), (7, 1, 1));
        let skipped: BTreeMap<_, _> = r.skipped.iter().cloned().collect();
        assert_eq!(skipped["not_curated"], 1);
        assert_eq!(skipped["no_source_db"], 1);
        assert_eq!(skipped["bad_row"], 1);
        assert_eq!(skipped["source_id_not_accession"], 1);
        assert_eq!(skipped["target_id_site_format"], 1);
        let total: usize = r.skipped.iter().map(|s| s.1).sum();
        assert_eq!(r.rows_read, r.pairs + r.duplicates_merged + total);
        // both resources of the merged pair are kept; the licence of the second is unknown
        let both: Vec<_> = c.pairs[&("Q0FAK1".into(), "Q0SEQ1-S-13-phospho".into())]
            .iter()
            .cloned()
            .collect();
        assert_eq!(both, ["invdb", "otherdb"]);
        assert_eq!(c.resources["otherdb"].rows_without_licence, 1);
        assert!(c.resources["invdb"].licences.contains("CC0"));
    }

    #[test]
    fn unknown_missing_and_repeated_columns_are_errors() {
        let d = tempfile::tempdir().unwrap();
        let e = read_curated(&write(
            d.path(),
            "a.csv",
            "source_id,target_id,evidence_class,source_db,reference,score\nQ0FAK1,Q0SEQ1-S-13-phospho,curated,x,r,1\n",
        ))
        .unwrap_err();
        assert!(
            matches!(&e, CuratedError::UnknownColumns { unknown, .. } if unknown == &["score"])
        );
        let e = read_curated(&write(
            d.path(),
            "b.csv",
            "source_id,target_id,evidence_class\nQ0FAK1,Q0SEQ1-S-13-phospho,curated\n",
        ))
        .unwrap_err();
        assert!(
            matches!(&e, CuratedError::MissingColumns { missing, .. } if missing == &["source_db", "reference"])
        );
        let e = read_curated(&write(
            d.path(),
            "c.csv",
            "source_id,source_id,target_id,evidence_class,source_db,reference\n",
        ))
        .unwrap_err();
        assert!(matches!(e, CuratedError::DuplicateColumn { .. }));
        let e = read_curated(&write(d.path(), "d.csv", HEAD)).unwrap_err();
        assert!(matches!(e, CuratedError::NoPairs { .. }));
    }
}
