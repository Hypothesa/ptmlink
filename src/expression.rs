//! The expression gate (v0.2, spec section 5.3): which kinases a study detected.
//!
//! The input is **one column of UniProt accessions**: "the proteins in this study" (a ptmweave network, a phoskintime
//! study or a proteome table supplies it). The reader is strict (hard rule: an unknown column or key is an error, never
//! ignored):
//!
//! * text (`.csv`, `.tsv`, `.txt` or any other name): the first non-blank line is the header and is exactly `uniprot`
//!   (case-sensitive, the column name of ptmlink's `sites.csv` and of ptmweave's node tables); then one accession per
//!   line. A header or a row with a second cell (a comma or a tab) is refused, as is a header with another name;
//!   blank lines are not rows; a UTF-8 byte-order mark and Windows line ends are accepted;
//! * parquet: exactly one column, `uniprot`, of strings.
//!
//! An accession is read by the protein rule of ptmweave's id rules
//! ([`Accession::parse_protein`](crate::ids::Accession::parse_protein)): `ACC-n`, whatever `n`, is the protein `ACC`
//! (owner decision 2026-12-24; ptmlink 0.3.0 stripped `-1` and refused any other isoform); unlike a site, where every isoform is
//! refused, see [`Accession::parse_site`](crate::ids::Accession::parse_site). **A file with an invalid accession is refused** and the error
//! lists the lines (strict input: a typo would otherwise turn a detected kinase into "not detected"). Duplicates are
//! merged and counted. A file with no accession is refused too: an empty list would flag every kinase as not detected.
//!
//! **Detected phosphosites are not evidence of expression of the kinase.** A phosphosite seen on a substrate says
//! nothing about the kinase that may modify it being expressed. The list must be proteins detected in the study (for
//! example a total proteome), not the proteins whose sites were detected.
//!
//! The gate is a flag, not a filter: a link whose kinase is not in the list keeps its row with `gate = false`; the
//! models that use the links see the flag as a feature (spec 5.3). A kinase without a usable accession has `gate` null,
//! never false: it is unknown, not "not detected".

use crate::ids::Accession;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// The one column of the input.
pub const EXPRESSION_COLUMN: &str = "uniprot";

/// The gate rule, as written to the manifest.
pub const GATE_RULE: &str = "gate = true when the link's enzyme_id is in the expressed list, false when it is not, null when the link has no enzyme accession (enzyme_id null or not a canonical UniProt accession); the gate is a flag, never a filter: no link is removed";

/// The caveat, as written to the manifest.
pub const GATE_NOTE: &str = "Detected phosphosites are not evidence that the kinase is expressed: the list must be proteins detected in the study (for example a total proteome), not the proteins whose sites were detected.";

/// How many invalid rows an error lists (the count is always complete).
pub const LISTED_INVALID: usize = 20;

/// A row of the input that is not a canonical accession.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BadRow {
    /// Line of the file (text) or data row (parquet), 1-based; for a text file the header is line 1 or later.
    pub line: usize,
    /// The cell as given (trimmed).
    pub text: String,
    /// Stable reason code ([`IdError::reason_code`](crate::ids::IdError::reason_code)).
    pub reason: &'static str,
}

/// Why the expression input was refused.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum ExpressionError {
    /// The file could not be read.
    #[error("{path}: {source}")]
    Io {
        /// The file (or its label).
        path: String,
        /// The cause.
        source: std::io::Error,
    },
    /// A text file is not UTF-8.
    #[error("{path}: not UTF-8 text")]
    NotText {
        /// The file.
        path: String,
    },
    /// No header line.
    #[error("{path}: empty file; expected a header line `uniprot` and one accession per line")]
    Empty {
        /// The file.
        path: String,
    },
    /// The header is not `uniprot`.
    #[error(
        "{path}: the header is `{found}`, it must be exactly `uniprot` (one column of UniProt accessions)"
    )]
    Header {
        /// The file.
        path: String,
        /// The header as given.
        found: String,
    },
    /// A header or a row has more than one cell.
    #[error("{path}: line {line} has more than one column; the input is a single column `uniprot`")]
    ExtraColumn {
        /// The file.
        path: String,
        /// The line.
        line: usize,
    },
    /// A parquet file's columns are not exactly `uniprot`.
    #[error(
        "{path}: parquet columns are {found:?}; the input is a single column `uniprot` of strings"
    )]
    Columns {
        /// The file.
        path: String,
        /// The columns found, or the type problem.
        found: Vec<String>,
    },
    /// Rows that are not canonical UniProt accessions.
    #[error("{}", invalid_message(.path, *.total, .listed))]
    Invalid {
        /// The file.
        path: String,
        /// How many rows are invalid.
        total: usize,
        /// The first rows (at most [`LISTED_INVALID`]).
        listed: Vec<BadRow>,
    },
    /// The file has a header and no accession.
    #[error("{path}: no accession; an empty list would mark every kinase as not detected")]
    NoAccessions {
        /// The file.
        path: String,
    },
    /// A parquet file could not be read.
    #[error("{path}: {message}")]
    Parquet {
        /// The file.
        path: String,
        /// The message.
        message: String,
    },
    /// A parquet file in a build without the `parquet` feature.
    #[error("{path} is parquet but ptmlink was built without the `parquet` feature")]
    ParquetDisabled {
        /// The file.
        path: String,
    },
}

fn invalid_message(path: &str, total: usize, listed: &[BadRow]) -> String {
    let mut s = format!(
        "{path}: {total} row{} that {} not a canonical UniProt accession:",
        if total == 1 { "" } else { "s" },
        if total == 1 { "is" } else { "are" }
    );
    for b in listed {
        s.push_str(&format!(" line {} `{}` ({});", b.line, b.text, b.reason));
    }
    if total > listed.len() {
        s.push_str(&format!(" and {} more", total - listed.len()));
    }
    s
}

/// The accessions of the proteins detected in the study.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExpressionTable {
    file: String,
    sha256: String,
    accessions: BTreeSet<String>,
    rows_read: usize,
    duplicates: usize,
}

impl ExpressionTable {
    /// Read the input at `path` (see the module documentation for the layout).
    pub fn read(path: &Path) -> Result<ExpressionTable, ExpressionError> {
        Self::read_labeled(path, &path.display().to_string())
    }

    /// As [`read`](Self::read), naming the input `label` in errors and in the manifest (for an input that was given in
    /// memory and written to a temporary file).
    pub fn read_labeled(path: &Path, label: &str) -> Result<ExpressionTable, ExpressionError> {
        let label = label.to_string();
        let bytes = std::fs::read(path).map_err(|source| ExpressionError::Io {
            path: label.clone(),
            source,
        })?;
        let sha256 = crate::data::cache::hex(&Sha256::digest(&bytes));
        let cells = if crate::sites::is_parquet(path) {
            read_parquet(path, &label)?
        } else {
            read_text(bytes, &label)?
        };
        let mut accessions = BTreeSet::new();
        let mut invalid = Vec::new();
        let mut total_invalid = 0usize;
        let mut duplicates = 0usize;
        let rows_read = cells.len();
        for (line, cell) in cells {
            match Accession::parse_protein(&cell) {
                Ok(a) => {
                    if !accessions.insert(a.as_str().to_string()) {
                        duplicates += 1;
                    }
                }
                Err(e) => {
                    total_invalid += 1;
                    if invalid.len() < LISTED_INVALID {
                        invalid.push(BadRow {
                            line,
                            text: cell.trim().to_string(),
                            reason: e.reason_code(),
                        });
                    }
                }
            }
        }
        if total_invalid > 0 {
            return Err(ExpressionError::Invalid {
                path: label,
                total: total_invalid,
                listed: invalid,
            });
        }
        if accessions.is_empty() {
            return Err(ExpressionError::NoAccessions { path: label });
        }
        Ok(ExpressionTable {
            file: label,
            sha256,
            accessions,
            rows_read,
            duplicates,
        })
    }

    /// The file as named in the manifest.
    pub fn file(&self) -> &str {
        &self.file
    }

    /// Lower-case hex sha256 of the file's bytes.
    pub fn sha256(&self) -> &str {
        &self.sha256
    }

    /// Distinct accessions.
    pub fn len(&self) -> usize {
        self.accessions.len()
    }

    /// Whether the table holds no accession (never true for a table that was read: an empty list is refused).
    pub fn is_empty(&self) -> bool {
        self.accessions.is_empty()
    }

    /// Data rows read (accessions, duplicates included).
    pub fn rows_read(&self) -> usize {
        self.rows_read
    }

    /// Rows that repeat an accession already seen (merged).
    pub fn duplicates(&self) -> usize {
        self.duplicates
    }

    /// Whether the (canonical) accession is in the list.
    pub fn contains(&self, accession: &str) -> bool {
        self.accessions.contains(accession)
    }

    /// The accessions, sorted.
    pub fn iter(&self) -> impl Iterator<Item = &str> {
        self.accessions.iter().map(String::as_str)
    }

    /// The gate of a link whose kinase has the UniProt id `enzyme` (`None`: no id).
    ///
    /// `Ok(bool)` is the gate; `Err(reason)` is null, with its reason: `no_enzyme_id` or `enzyme_id_not_accession`.
    pub fn gate(&self, enzyme: Option<&str>) -> Result<bool, &'static str> {
        let Some(e) = enzyme else {
            return Err("no_enzyme_id");
        };
        match Accession::parse(e) {
            Ok(a) if a.as_str() == e => Ok(self.accessions.contains(e)),
            _ => Err("enzyme_id_not_accession"),
        }
    }
}

/// The counts a run records about the gate: links by value, null links by reason, and the kinases.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GateCounts {
    /// Links with `gate = true`.
    pub links_true: u64,
    /// Links with `gate = false`.
    pub links_false: u64,
    /// Links with a null gate, by reason.
    pub links_null: BTreeMap<&'static str, u64>,
    /// Distinct kinase accessions of the kinome that was scored.
    pub kinases_in_kinome: u64,
    /// Of those, in the list.
    pub kinases_detected: u64,
    /// Of those, not in the list.
    pub kinases_not_detected: u64,
    /// Kinases (matrices) of the kinome with no accession.
    pub kinases_without_accession: u64,
    /// Distinct kinase ids that are not canonical accessions.
    pub kinases_invalid_accession: u64,
}

impl GateCounts {
    /// The kinome side of the counts, from the enzyme id of each kinase scored (`None` or empty: no accession).
    pub fn for_kinome<'a>(
        table: &ExpressionTable,
        ids: impl IntoIterator<Item = Option<&'a str>>,
    ) -> GateCounts {
        let mut c = GateCounts::default();
        let mut valid: BTreeSet<&str> = BTreeSet::new();
        let mut invalid: BTreeSet<&str> = BTreeSet::new();
        for id in ids {
            match id.map(str::trim).filter(|s| !s.is_empty()) {
                None => c.kinases_without_accession += 1,
                Some(s) => match table.gate(Some(s)) {
                    Ok(_) => {
                        valid.insert(s);
                    }
                    Err(_) => {
                        invalid.insert(s);
                    }
                },
            }
        }
        c.kinases_in_kinome = valid.len() as u64;
        c.kinases_detected = valid.iter().filter(|s| table.contains(s)).count() as u64;
        c.kinases_not_detected = c.kinases_in_kinome - c.kinases_detected;
        c.kinases_invalid_accession = invalid.len() as u64;
        c
    }

    /// Count one link's gate.
    pub fn count_link(&mut self, gate: Result<bool, &'static str>) {
        match gate {
            Ok(true) => self.links_true += 1,
            Ok(false) => self.links_false += 1,
            Err(reason) => *self.links_null.entry(reason).or_insert(0) += 1,
        }
    }

    /// Links with a null gate.
    pub fn links_null_total(&self) -> u64 {
        self.links_null.values().sum()
    }
}

/// The `gate` block of a manifest (additive; the format stays `ptmlink-links/1`). Only the bundle writer
/// (`parquet`) uses it, and `serde_json` is an optional dependency that the `parquet` and `fetch` features enable.
#[cfg(feature = "parquet")]
pub fn manifest_block(table: &ExpressionTable, counts: &GateCounts) -> serde_json::Value {
    use serde_json::{Map, Value, json};
    let mut by_reason = Map::new();
    for (k, n) in &counts.links_null {
        if *n > 0 {
            by_reason.insert((*k).to_string(), json!(n));
        }
    }
    json!({
        "rule": GATE_RULE,
        "note": GATE_NOTE,
        "expressed": {
            "file": table.file(),
            "sha256": table.sha256(),
            "rows_read": table.rows_read(),
            "accessions": table.len(),
            "duplicates": table.duplicates(),
            "invalid": 0,
        },
        "links": {
            "true": counts.links_true,
            "false": counts.links_false,
            "null": counts.links_null_total(),
            "null_by_reason": Value::Object(by_reason),
        },
        "kinases": {
            "in_kinome": counts.kinases_in_kinome,
            "detected": counts.kinases_detected,
            "not_detected": counts.kinases_not_detected,
            "without_accession": counts.kinases_without_accession,
            "invalid_accession": counts.kinases_invalid_accession,
        },
    })
}

/// A single-cell-per-line text input: `(line, cell)` of every data row.
fn read_text(bytes: Vec<u8>, label: &str) -> Result<Vec<(usize, String)>, ExpressionError> {
    let text = String::from_utf8(bytes).map_err(|_| ExpressionError::NotText {
        path: label.to_string(),
    })?;
    let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
    let mut lines = text
        .lines()
        .enumerate()
        .map(|(i, l)| (i + 1, l))
        .filter(|(_, l)| !l.trim().is_empty());
    let Some((hline, header)) = lines.next() else {
        return Err(ExpressionError::Empty {
            path: label.to_string(),
        });
    };
    let multi = |l: &str| l.contains(',') || l.contains('\t');
    if multi(header) {
        return Err(ExpressionError::ExtraColumn {
            path: label.to_string(),
            line: hline,
        });
    }
    if header.trim() != EXPRESSION_COLUMN {
        return Err(ExpressionError::Header {
            path: label.to_string(),
            found: header.trim().to_string(),
        });
    }
    let mut cells = Vec::new();
    for (n, l) in lines {
        if multi(l) {
            return Err(ExpressionError::ExtraColumn {
                path: label.to_string(),
                line: n,
            });
        }
        cells.push((n, l.to_string()));
    }
    Ok(cells)
}

#[cfg(feature = "parquet")]
fn read_parquet(path: &Path, label: &str) -> Result<Vec<(usize, String)>, ExpressionError> {
    use arrow_array::Array;
    use arrow_array::cast::AsArray;
    use arrow_schema::DataType;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let perr = |message: String| ExpressionError::Parquet {
        path: label.to_string(),
        message,
    };
    let file = std::fs::File::open(path).map_err(|source| ExpressionError::Io {
        path: label.to_string(),
        source,
    })?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|e| perr(e.to_string()))?;
    let names: Vec<String> = builder
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    if names != [EXPRESSION_COLUMN] {
        return Err(ExpressionError::Columns {
            path: label.to_string(),
            found: names,
        });
    }
    let ty = builder.schema().field(0).data_type().clone();
    if !matches!(
        ty,
        DataType::Utf8 | DataType::LargeUtf8 | DataType::Utf8View
    ) {
        return Err(ExpressionError::Columns {
            path: label.to_string(),
            found: vec![format!("{EXPRESSION_COLUMN}: {ty}")],
        });
    }
    let reader = builder.build().map_err(|e| perr(e.to_string()))?;
    let mut cells = Vec::new();
    for batch in reader {
        let batch = batch.map_err(|e| perr(e.to_string()))?;
        let col = batch.column(0);
        for i in 0..col.len() {
            let text = if col.is_null(i) {
                String::new()
            } else {
                match col.data_type() {
                    DataType::Utf8 => col.as_string::<i32>().value(i).to_string(),
                    DataType::LargeUtf8 => col.as_string::<i64>().value(i).to_string(),
                    _ => col.as_string_view().value(i).to_string(),
                }
            };
            cells.push((cells.len() + 1, text));
        }
    }
    Ok(cells)
}

#[cfg(not(feature = "parquet"))]
fn read_parquet(_path: &Path, label: &str) -> Result<Vec<(usize, String)>, ExpressionError> {
    Err(ExpressionError::ParquetDisabled {
        path: label.to_string(),
    })
}
