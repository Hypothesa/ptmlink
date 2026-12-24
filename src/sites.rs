//! The sites table: which PTM sites to link, read from CSV, TSV or parquet.
//!
//! Three shapes are accepted (spec section 6, checked 2026-12-21 against ptmweave `docs/format.md`):
//!
//! 1. **columns**: `uniprot, residue, position` and optionally `ptm`;
//! 2. **site id**: a `site_id` column holding ptmweave ids (`P04637-S-15-phospho`);
//! 3. **window**: a `window` column holding 15-mers (centre = the modified residue), with an optional `site_id`.
//!
//! A ptmweave *entities* table (`nodes.csv` / `nodes.parquet`: `id, kind, uniprot, gene, residue, position, ptm,
//! in_input`) is accepted as is: only its `kind == site` rows are read (their `uniprot, residue, position, ptm`
//! columns); the other rows are counted as `not_site_entity`.
//!
//! **Isoforms.** A site on a numbered isoform, `ACC-1` included, is unused with reason `isoform_not_canonical`, in
//! every shape (a `uniprot` cell `ACC-1`, a site id `ACC-1-S-15-phospho`, a `site_id` or entities `id`): `-1` is not
//! assumed canonical, because UniProt's canonical isoform can carry another number, so its position is not confirmed
//! on the canonical sequence (owner decision 2026-12-22, v0.2.0; v0.1.0 stripped `-1`). Only sites: see
//! [`Accession::parse_site`] and, for protein accessions, [`Accession::parse`].
//!
//! Every input row yields exactly one [`SiteRecord`], used or not. A row that cannot be used is never dropped, moved
//! or guessed: it carries a stable reason code (and a human sentence in ptmweave's wording where ptmweave has the same
//! case, see `ptmweave/ids.py`), and [`SiteReport`] counts them so that `used + sum(unused) == input_rows`.
//!
//! ptmlink scores phosphorylation of Ser, Thr and Tyr only. Other PTMs are `not_phospho`, other residues
//! `residue_not_STY`. When the table has no `ptm` column the rows are taken as phosphorylation and
//! [`SiteReport::ptm_assumed`] says so; an empty cell in a `ptm` column is `ptm_missing`, not an assumption.
//!
//! A given `window` is validated by [`crate::window::encode`] (the one alphabet: `_ X - *` score 0, `U B Z J O` are
//! `window_invalid_char`), so a used row always encodes. Rows with a window and no id have no identity and are never
//! de-duplicated.
//!
//! The 15-mer is cut here with `_` padding by [`window_from_sequence`]; encoding and validation for scoring belong to
//! the `window` module (task 2.4).

use crate::ids::{Accession, IdError, PtmKind, SiteId, is_residue};
use crate::seq::{SequenceStore, split_fields};
use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};

pub use crate::window::{FLANK, WINDOW_LEN, window_from_sequence};

/// Why a sites table could not be read at all (row problems are never errors, they are counted).
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SitesError {
    /// The file could not be read.
    #[error("cannot read {path}: {source}")]
    Io {
        /// The file.
        path: PathBuf,
        /// The cause.
        source: std::io::Error,
    },
    /// A text table that is not UTF-8.
    #[error("{path} is not UTF-8 text")]
    NotText {
        /// The file.
        path: PathBuf,
    },
    /// No header line.
    #[error("{path} is empty")]
    Empty {
        /// The file.
        path: PathBuf,
    },
    /// A header but no data row.
    #[error("{path} has a header but no rows")]
    NoRows {
        /// The file.
        path: PathBuf,
    },
    /// The columns match none of the accepted shapes.
    #[error(
        "{path}: no accepted shape; need `uniprot, residue, position`, or `site_id`, or `window` (header: {header})"
    )]
    NoShape {
        /// The file.
        path: PathBuf,
        /// The header cells.
        header: String,
    },
    /// A column of a parquet file has a type that is not read.
    #[error("{path}: column '{column}' has unsupported type {data_type}")]
    ColumnType {
        /// The file.
        path: PathBuf,
        /// The column.
        column: String,
        /// The arrow type.
        data_type: String,
    },
    /// A parquet file, in a build without the `parquet` feature.
    #[error("{path} is parquet but ptmlink was built without the `parquet` feature")]
    ParquetDisabled {
        /// The file.
        path: PathBuf,
    },
    /// The parquet reader failed.
    #[error("{path}: parquet: {message}")]
    Parquet {
        /// The file.
        path: PathBuf,
        /// The reader's message.
        message: String,
    },
}

/// How the columns of the table were read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shape {
    /// `uniprot, residue, position[, ptm]`.
    Columns,
    /// A `site_id` column.
    SiteId,
    /// A `window` column (with an optional `site_id`).
    Window,
    /// A ptmweave entities table (`id, kind, uniprot, ...`).
    Entities,
}

/// What became of one input row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SiteStatus {
    /// The row is scored.
    Used,
    /// The row is not scored, with a stable code and a sentence.
    Unused {
        /// Stable machine-readable code (never changes once released), e.g. `residue_mismatch`.
        reason: &'static str,
        /// A sentence for people; ptmweave's wording where ptmweave has the same case.
        detail: String,
    },
}

impl SiteStatus {
    /// True for [`SiteStatus::Used`].
    pub fn is_used(&self) -> bool {
        matches!(self, SiteStatus::Used)
    }
}

/// One input row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteRecord {
    /// 1-based number of the data row (blank lines are not rows; the header is not a row).
    pub input_row: usize,
    /// The canonical site id, where the row has an identity that parsed.
    pub site_id: Option<SiteId>,
    /// The protein, where known.
    pub uniprot: Option<Accession>,
    /// The residue, where known.
    pub residue: Option<char>,
    /// The 1-based position, where known.
    pub position: Option<u32>,
    /// The modification, where known.
    pub ptm: Option<PtmKind>,
    /// The 15-mer centred on the site (`_` pads past either end), for a used row.
    pub window: Option<String>,
    /// Used, or unused with its reason.
    pub status: SiteStatus,
}

/// Counts for the manifest. Invariant: `used + sum(unused) == input_rows`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteReport {
    /// Data rows read.
    pub input_rows: usize,
    /// Rows that will be scored.
    pub used: usize,
    /// Rows not scored, by reason code, in first-seen order.
    pub unused: Vec<(String, usize)>,
    /// How the columns were read.
    pub shape: Shape,
    /// True when the table has no `ptm` column and phosphorylation was assumed (ptmlink scores nothing else).
    pub ptm_assumed: bool,
}

impl SiteReport {
    /// Rows not scored, all reasons together.
    pub fn unused_total(&self) -> usize {
        self.unused.iter().map(|(_, n)| n).sum()
    }
    /// Rows refused for `reason`.
    pub fn count(&self, reason: &str) -> usize {
        self.unused
            .iter()
            .find(|(r, _)| r == reason)
            .map_or(0, |(_, n)| *n)
    }
}

/// The sites, one record per input row, with the counts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteTable {
    /// One record per data row, in file order.
    pub records: Vec<SiteRecord>,
    /// The counts.
    pub report: SiteReport,
    /// SHA-256 of the input file, lower-case hex, for the manifest.
    pub source_sha256: String,
}

/// Field delimiter of a text table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Delimiter {
    /// `,` (double quotes group a field; no embedded newlines).
    Comma,
    /// A tab.
    Tab,
}

/// Options for [`read`].
#[derive(Debug, Clone, Default)]
pub struct SiteOptions {
    /// Field delimiter of a text table. `None`: tab for `.tsv`/`.tab`, comma for `.csv`, else a tab if the header
    /// line has one, otherwise a comma.
    pub delimiter: Option<Delimiter>,
}

#[cfg(feature = "parquet")]
const WANTED: [&str; 8] = [
    "uniprot", "residue", "position", "ptm", "site_id", "window", "kind", "id",
];

/// A table as text cells; a row with the wrong number of cells is `None` (counted as `bad_row`).
pub(crate) struct RawTable {
    pub(crate) header: Vec<String>,
    pub(crate) rows: Vec<Option<Vec<String>>>,
}

fn io_err(path: &Path, source: std::io::Error) -> SitesError {
    SitesError::Io {
        path: path.to_path_buf(),
        source,
    }
}

fn sha256_hex(bytes: &[u8]) -> String {
    <sha2::Sha256 as sha2::Digest>::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

pub(crate) fn is_parquet(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("parquet"))
}

pub(crate) fn read_text(
    path: &Path,
    bytes: Vec<u8>,
    options: &SiteOptions,
) -> Result<RawTable, SitesError> {
    let text = String::from_utf8(bytes).map_err(|_| SitesError::NotText {
        path: path.to_path_buf(),
    })?;
    let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
    let mut lines = text.lines().skip_while(|l| l.trim().is_empty());
    let Some(header_line) = lines.next() else {
        return Err(SitesError::Empty {
            path: path.to_path_buf(),
        });
    };
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    let delim = match options.delimiter {
        Some(Delimiter::Tab) => '\t',
        Some(Delimiter::Comma) => ',',
        None => match ext.as_deref() {
            Some("tsv" | "tab") => '\t',
            Some("csv") => ',',
            _ if header_line.contains('\t') => '\t',
            _ => ',',
        },
    };
    let header = split_fields(header_line, delim);
    // A blank line is not a row; a line of only delimiters is an all-empty record (what pandas writes for an all-NaN
    // row) and is counted, never dropped (hard rule 4).
    let rows = lines
        .filter(|l| !l.chars().all(|c| c.is_whitespace() && c != delim))
        .map(|line| {
            let cells = split_fields(line, delim);
            (cells.len() == header.len()).then_some(cells)
        })
        .collect();
    Ok(RawTable { header, rows })
}

/// One parquet cell as text; `None` for a type that is not read. Null is the empty cell. Floats (pandas writes an
/// integer column with a missing value as float64) print as an integer when integral and as empty when NaN, so
/// `15.0` is position 15 and `15.5` is `position_not_integer` for that row only. Dictionary (categorical) columns
/// are read through their values.
#[cfg(feature = "parquet")]
fn parquet_cell(arr: &dyn arrow_array::Array, i: usize) -> Option<String> {
    use arrow_array::cast::AsArray;
    use arrow_array::types::{Float32Type, Float64Type};
    use arrow_schema::DataType;

    if arr.is_null(i) {
        return Some(String::new());
    }
    macro_rules! cell {
        ($t:ty) => {
            arr.as_any()
                .downcast_ref::<$t>()
                .map(|a| a.value(i).to_string())
        };
    }
    fn float(v: f64) -> String {
        if v.is_nan() {
            String::new()
        } else if v.fract() == 0.0 && v.abs() < 1e15 {
            format!("{}", v as i64)
        } else {
            v.to_string()
        }
    }
    match arr.data_type() {
        DataType::Utf8 => cell!(arrow_array::StringArray),
        DataType::LargeUtf8 => cell!(arrow_array::LargeStringArray),
        DataType::Utf8View => cell!(arrow_array::StringViewArray),
        DataType::Int8 => cell!(arrow_array::Int8Array),
        DataType::Int16 => cell!(arrow_array::Int16Array),
        DataType::Int32 => cell!(arrow_array::Int32Array),
        DataType::Int64 => cell!(arrow_array::Int64Array),
        DataType::UInt8 => cell!(arrow_array::UInt8Array),
        DataType::UInt16 => cell!(arrow_array::UInt16Array),
        DataType::UInt32 => cell!(arrow_array::UInt32Array),
        DataType::UInt64 => cell!(arrow_array::UInt64Array),
        DataType::Float32 => Some(float(f64::from(arr.as_primitive::<Float32Type>().value(i)))),
        DataType::Float64 => Some(float(arr.as_primitive::<Float64Type>().value(i))),
        DataType::Dictionary(_, _) => {
            let dict = arr.as_any_dictionary_opt()?;
            let key = *dict.normalized_keys().get(i)?;
            parquet_cell(dict.values().as_ref(), key)
        }
        _ => None,
    }
}

#[cfg(feature = "parquet")]
fn read_parquet(path: &Path) -> Result<RawTable, SitesError> {
    read_parquet_columns(path, &WANTED)
}

/// Read the named columns of a parquet file as text cells (see [`parquet_cell`]); columns the file lacks are absent
/// from the header.
#[cfg(feature = "parquet")]
pub(crate) fn read_parquet_columns(path: &Path, wanted: &[&str]) -> Result<RawTable, SitesError> {
    use arrow_array::{Array, RecordBatch};
    use parquet::arrow::ProjectionMask;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let perr = |message: String| SitesError::Parquet {
        path: path.to_path_buf(),
        message,
    };
    let file = std::fs::File::open(path).map_err(|e| io_err(path, e))?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|e| perr(e.to_string()))?;
    let schema = builder.schema().clone();
    let header: Vec<String> = schema
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .filter(|n| wanted.contains(&n.as_str()))
        .collect();
    let mask = ProjectionMask::columns(builder.parquet_schema(), header.iter().map(String::as_str));
    let reader = builder
        .with_projection(mask)
        .build()
        .map_err(|e| perr(e.to_string()))?;
    let mut rows: Vec<Option<Vec<String>>> = Vec::new();
    for batch in reader {
        let batch: RecordBatch = batch.map_err(|e| perr(e.to_string()))?;
        let mut columns: Vec<Vec<String>> = Vec::new();
        for name in &header {
            let idx = batch
                .schema()
                .index_of(name)
                .map_err(|e| perr(e.to_string()))?;
            let arr = batch.column(idx);
            let bad = || SitesError::ColumnType {
                path: path.to_path_buf(),
                column: name.clone(),
                data_type: arr.data_type().to_string(),
            };
            let cells: Vec<String> = (0..arr.len())
                .map(|i| parquet_cell(arr.as_ref(), i).ok_or_else(bad))
                .collect::<Result<_, _>>()?;
            columns.push(cells);
        }
        for i in 0..batch.num_rows() {
            rows.push(Some(columns.iter().map(|c| c[i].clone()).collect()));
        }
    }
    Ok(RawTable { header, rows })
}

#[cfg(not(feature = "parquet"))]
fn read_parquet(path: &Path) -> Result<RawTable, SitesError> {
    read_parquet_columns(path, &[])
}

#[cfg(not(feature = "parquet"))]
pub(crate) fn read_parquet_columns(path: &Path, _wanted: &[&str]) -> Result<RawTable, SitesError> {
    Err(SitesError::ParquetDisabled {
        path: path.to_path_buf(),
    })
}

/// Column indices by role.
struct Cols {
    uniprot: Option<usize>,
    residue: Option<usize>,
    position: Option<usize>,
    ptm: Option<usize>,
    site_id: Option<usize>,
    window: Option<usize>,
    kind: Option<usize>,
    id: Option<usize>,
}

impl Cols {
    fn of(header: &[String]) -> Cols {
        let at = |name: &str| header.iter().position(|h| h == name);
        Cols {
            uniprot: at("uniprot"),
            residue: at("residue"),
            position: at("position"),
            ptm: at("ptm"),
            site_id: at("site_id"),
            window: at("window"),
            kind: at("kind"),
            id: at("id"),
        }
    }

    fn has_identity_columns(&self) -> bool {
        self.uniprot.is_some() && self.residue.is_some() && self.position.is_some()
    }

    fn shape(&self) -> Option<Shape> {
        if self.kind.is_some() && self.id.is_some() && self.uniprot.is_some() {
            Some(Shape::Entities)
        } else if self.window.is_some() {
            Some(Shape::Window)
        } else if self.uniprot.is_some() && self.residue.is_some() && self.position.is_some() {
            Some(Shape::Columns)
        } else if self.site_id.is_some() {
            Some(Shape::SiteId)
        } else {
            None
        }
    }
}

/// A row that cannot be used: stable code and sentence.
type Refusal = (&'static str, String);

fn id_refusal(error: IdError) -> Refusal {
    (error.reason_code(), error.to_string())
}

/// The cell, or `None` when the column is absent or the cell is empty.
fn cell(cells: &[String], column: Option<usize>) -> Option<&str> {
    column
        .map(|i| cells[i].as_str())
        .filter(|c| !c.trim().is_empty())
}

/// A position cell: ASCII digits, at least 1, fits `u32` (same checks and reasons as `SiteId::parse`).
fn parse_position(text: &str) -> Result<u32, IdError> {
    let text = text.trim();
    // pandas writes an integer column with a missing value as `15.0`: an integral float is that integer.
    let text = match text.split_once('.') {
        Some((int, frac)) if !frac.is_empty() && frac.bytes().all(|c| c == b'0') => int,
        _ => text,
    };
    if text.is_empty() || !text.bytes().all(|c| c.is_ascii_digit()) {
        return Err(IdError::PositionNotInteger {
            text: text.to_string(),
        });
    }
    match text.parse::<u32>() {
        Ok(0) => Err(IdError::PositionNotPositive),
        Ok(n) => Ok(n),
        Err(_) => Err(IdError::PositionTooLarge {
            text: text.to_string(),
        }),
    }
}

fn blank_record(input_row: usize) -> SiteRecord {
    SiteRecord {
        input_row,
        site_id: None,
        uniprot: None,
        residue: None,
        position: None,
        ptm: None,
        window: None,
        status: SiteStatus::Used,
    }
}

/// The identity of a row that is given by columns (`uniprot, residue, position[, ptm]`).
fn identity_from_columns(
    cols: &Cols,
    cells: &[String],
    rec: &mut SiteRecord,
) -> Result<SiteId, Refusal> {
    let acc = Accession::parse_site(cell(cells, cols.uniprot).unwrap_or("")).map_err(id_refusal)?;
    rec.uniprot = Some(acc.clone());
    let residue_text = cell(cells, cols.residue).unwrap_or("").trim();
    let mut letters = residue_text.chars();
    let residue = match (letters.next(), letters.next()) {
        (Some(c), None) if is_residue(c.to_ascii_uppercase()) => c.to_ascii_uppercase(),
        _ => {
            return Err(id_refusal(IdError::Residue {
                text: residue_text.to_string(),
            }));
        }
    };
    rec.residue = Some(residue);
    let position = parse_position(cell(cells, cols.position).unwrap_or("")).map_err(id_refusal)?;
    rec.position = Some(position);
    let ptm = match cols.ptm {
        None => PtmKind::Phospho,
        Some(i) => {
            let text = cells[i].trim();
            if text.is_empty() {
                return Err((
                    "ptm_missing",
                    "the ptm cell is empty; the modification is not guessed".to_string(),
                ));
            }
            PtmKind::from_spelling(text).ok_or_else(|| {
                id_refusal(IdError::UnknownPtm {
                    text: text.to_string(),
                })
            })?
        }
    };
    rec.ptm = Some(ptm);
    SiteId::new(acc, residue, position, ptm).map_err(id_refusal)
}

/// An id cell next to identity columns must be the id of those columns.
fn check_given_id(column: Option<usize>, cells: &[String], id: &SiteId) -> Result<(), Refusal> {
    if let Some(text) = cell(cells, column) {
        let parsed = SiteId::parse(text.trim()).map_err(id_refusal)?;
        if &parsed != id {
            return Err((
                "id_columns_disagree",
                format!("id '{text}' is not the id of the row's own columns ({id})"),
            ));
        }
    }
    Ok(())
}

fn identity_from_id(text: &str, rec: &mut SiteRecord) -> Result<SiteId, Refusal> {
    let id = SiteId::parse(text.trim()).map_err(id_refusal)?;
    rec.uniprot = Some(id.accession().clone());
    rec.residue = Some(id.residue());
    rec.position = Some(id.position());
    rec.ptm = Some(id.ptm());
    Ok(id)
}

/// Window cell checks: trim, then the alphabet and length of [`crate::window::encode`], the single source of
/// truth (`Used` here means "will encode"): `_ X - *` are accepted and score 0, `U B Z J O` and other symbols are
/// `window_invalid_char`. The centre class is left to the caller (`window_centre_pad`, `window_site_mismatch`,
/// `residue_not_STY`), so it is probed as `S` here. The text is **not** case-folded: the batch route's alphabet is
/// case-sensitive (lower-case `s t y x` only; any other lower-case letter is `window_invalid_char`) and lower-case
/// `s t y` carry the priming meaning, so the window is kept as written and `window::encode` decides.
fn check_window(raw: &str) -> Result<String, Refusal> {
    let window = raw.trim().to_string();
    let mut probe: Vec<char> = window.chars().collect();
    if probe.len() == WINDOW_LEN {
        probe[FLANK] = 'S';
    }
    let probe: String = probe.into_iter().collect();
    crate::window::encode(&probe).map_err(|e| {
        let detail = match &e {
            crate::window::WindowError::Length { found } => {
                format!("window '{raw}' has {found} characters, not {WINDOW_LEN}")
            }
            crate::window::WindowError::InvalidResidue { found, .. } => format!(
                "window '{raw}' has '{found}', which is not a residue, the pad '_' or one of X - *"
            ),
            other => other.to_string(),
        };
        (e.reason_code(), detail)
    })?;
    Ok(window)
}

fn is_sty(c: char) -> bool {
    matches!(c, 'S' | 'T' | 'Y')
}

/// Fill `rec` from one row, or say why the row is unused.
fn fill(
    shape: Shape,
    cols: &Cols,
    cells: &[String],
    sequences: Option<&SequenceStore>,
    rec: &mut SiteRecord,
    assumed: &mut bool,
) -> Result<(), Refusal> {
    if shape == Shape::Entities {
        let kind = cell(cells, cols.kind).unwrap_or("");
        if kind != "site" {
            return Err((
                "not_site_entity",
                format!("entity kind '{kind}' is not a site"),
            ));
        }
    }
    // Identity.
    let id: Option<SiteId> = match shape {
        Shape::Columns | Shape::Entities => {
            let id = identity_from_columns(cols, cells, rec)?;
            let given = if shape == Shape::Entities {
                cols.id
            } else {
                cols.site_id
            };
            check_given_id(given, cells, &id)?;
            Some(id)
        }
        Shape::SiteId => Some(identity_from_id(
            cell(cells, cols.site_id).unwrap_or(""),
            rec,
        )?),
        // `window` with identity columns: the columns are the identity (and a `site_id` column is compared with
        // them), so the window is checked against the sequence like any other. Spec 6 names only `window` plus an
        // optional `site_id`; this is the stated precedence for the combination (phase 2 review I2).
        Shape::Window if cols.has_identity_columns() => {
            let id = identity_from_columns(cols, cells, rec)?;
            check_given_id(cols.site_id, cells, &id)?;
            Some(id)
        }
        Shape::Window => match cell(cells, cols.site_id) {
            Some(text) => Some(identity_from_id(text, rec)?),
            None => None,
        },
    };
    rec.site_id = id.clone();
    // The window given by the table.
    let given = if shape == Shape::Window {
        let window = check_window(cell(cells, cols.window).unwrap_or(""))?;
        // A lower-case centre is the acceptor (batch route); compare and report it upper-case.
        let centre = (window.as_bytes()[FLANK] as char).to_ascii_uppercase();
        match &id {
            Some(id) if id.residue() != centre => {
                return Err((
                    "window_site_mismatch",
                    format!(
                        "the centre of window '{window}' is {centre}, but the site id says {}",
                        id.residue()
                    ),
                ));
            }
            None => {
                if centre == '_' {
                    return Err((
                        "window_centre_pad",
                        format!("the centre of window '{window}' is a pad, not a residue"),
                    ));
                }
                rec.residue = Some(centre);
                rec.ptm = Some(PtmKind::Phospho);
                *assumed = true;
            }
            _ => {}
        }
        Some(window)
    } else {
        None
    };
    // Phosphorylation of S, T, Y only.
    if let Some(ptm) = rec.ptm {
        if ptm != PtmKind::Phospho {
            return Err((
                "not_phospho",
                format!("PTM '{ptm}' is not phosphorylation; ptmlink scores phosphorylation only"),
            ));
        }
    }
    if let Some(residue) = rec.residue {
        if !is_sty(residue) {
            return Err((
                "residue_not_STY",
                format!(
                    "residue {residue} is not Ser, Thr or Tyr; ptmlink scores Ser, Thr and Tyr only"
                ),
            ));
        }
    }
    // Against the sequence.
    let (Some(acc), Some(position), Some(residue)) = (&rec.uniprot, rec.position, rec.residue)
    else {
        // Window without a site id: nothing to check against a sequence.
        rec.window = given;
        return Ok(());
    };
    let Some(store) = sequences else {
        if given.is_some() {
            rec.window = given;
            return Ok(());
        }
        return Err((
            "no_sequence",
            "no sequences were given, so the window cannot be built".to_string(),
        ));
    };
    let Some(sequence) = store.get(acc) else {
        return Err((
            "unknown_protein",
            format!("{acc} is not in the sequence input"),
        ));
    };
    if position as usize > sequence.len() {
        return Err((
            "position_beyond_sequence",
            format!(
                "position {position} is beyond the canonical sequence of {acc} ({} residues)",
                sequence.len()
            ),
        ));
    }
    let actual = sequence.as_bytes()[position as usize - 1] as char;
    if actual != residue {
        return Err((
            "residue_mismatch",
            format!(
                "residue {residue}{position} does not match the canonical sequence of {acc} ({actual}{position})"
            ),
        ));
    }
    let window = window_from_sequence(sequence, position, FLANK);
    if let Some(given) = &given {
        // Case-insensitive: lower-case `s t y x` flanks are priming / any-residue marks of the same sequence.
        if !given.eq_ignore_ascii_case(&window) {
            return Err((
                "window_sequence_mismatch",
                format!(
                    "window '{given}' is not the sequence around {acc} {residue}{position} ('{window}')"
                ),
            ));
        }
    }
    // Keep the window as written (priming reads its lower-case flanks); without a given window, the cut one.
    rec.window = Some(given.unwrap_or(window));
    Ok(())
}

/// Read a sites table (`.csv`, `.tsv`, `.parquet`) and check each row against `sequences`.
///
/// Without `sequences`, rows of the `columns`, `site_id` and `entities` shapes cannot be given a window and are
/// unused with reason `no_sequence` (after the checks that need no sequence); `window` rows are used as given. A
/// row's position is never moved: a row whose residue is not at its position is `residue_mismatch`.
pub fn read(
    path: &Path,
    sequences: Option<&SequenceStore>,
    options: &SiteOptions,
) -> Result<SiteTable, SitesError> {
    let bytes = std::fs::read(path).map_err(|e| io_err(path, e))?;
    let source_sha256 = sha256_hex(&bytes);
    let table = if is_parquet(path) {
        drop(bytes);
        read_parquet(path)?
    } else {
        read_text(path, bytes, options)?
    };
    let cols = Cols::of(&table.header);
    let shape = cols.shape().ok_or_else(|| SitesError::NoShape {
        path: path.to_path_buf(),
        header: table.header.join(", "),
    })?;
    if table.rows.is_empty() {
        return Err(SitesError::NoRows {
            path: path.to_path_buf(),
        });
    }
    let mut records = Vec::with_capacity(table.rows.len());
    let mut row_assumed = false;
    for (index, row) in table.rows.iter().enumerate() {
        let mut rec = blank_record(index + 1);
        let refusal = match row {
            None => Some((
                "bad_row",
                format!(
                    "the row does not have the {} cells of the header",
                    table.header.len()
                ),
            )),
            Some(cells) => fill(shape, &cols, cells, sequences, &mut rec, &mut row_assumed).err(),
        };
        if let Some((reason, detail)) = refusal {
            rec.window = None;
            rec.status = SiteStatus::Unused { reason, detail };
        }
        records.push(rec);
    }
    // Duplicates: the first used row of a site id is kept.
    let mut first: BTreeMap<SiteId, usize> = BTreeMap::new();
    let mut seen: HashSet<SiteId> = HashSet::new();
    for rec in records.iter_mut().filter(|r| r.status.is_used()) {
        let Some(id) = rec.site_id.clone() else {
            continue;
        };
        if seen.insert(id.clone()) {
            first.insert(id, rec.input_row);
        } else {
            rec.window = None;
            rec.status = SiteStatus::Unused {
                reason: "duplicate_site_id",
                detail: format!("{id} was already used at input row {}", first[&id]),
            };
        }
    }
    let mut unused: Vec<(String, usize)> = Vec::new();
    let mut used = 0;
    for rec in &records {
        match &rec.status {
            SiteStatus::Used => used += 1,
            SiteStatus::Unused { reason, .. } => {
                match unused.iter_mut().find(|(r, _)| r == reason) {
                    Some((_, n)) => *n += 1,
                    None => unused.push(((*reason).to_owned(), 1)),
                }
            }
        }
    }
    let report = SiteReport {
        input_rows: records.len(),
        used,
        unused,
        shape,
        // Assumed when the table says nothing about the PTM: no `ptm` column next to identity columns, or a window
        // row without any id. A `site_id` or an entities `ptm` carries the PTM itself.
        ptm_assumed: row_assumed
            || (cols.ptm.is_none()
                && (shape == Shape::Columns
                    || (shape == Shape::Window && cols.has_identity_columns()))),
    };
    Ok(SiteTable {
        records,
        report,
        source_sha256,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::SequenceStore;

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures")
            .join(name)
    }

    fn store() -> SequenceStore {
        SequenceStore::read_fasta(&fixture("seq/invented.fasta"))
            .expect("invented fasta")
            .0
    }

    fn read_fixture(name: &str, with_store: bool) -> SiteTable {
        let s = store();
        read(
            &fixture(name),
            with_store.then_some(&s),
            &SiteOptions::default(),
        )
        .expect("fixture reads")
    }

    fn reason(table: &SiteTable, row: usize) -> Option<&'static str> {
        match &table.records[row - 1].status {
            SiteStatus::Used => None,
            SiteStatus::Unused { reason, .. } => Some(reason),
        }
    }

    fn assert_accounted(table: &SiteTable) {
        let r = &table.report;
        assert_eq!(r.input_rows, table.records.len());
        assert_eq!(r.used + r.unused_total(), r.input_rows);
        assert_eq!(
            r.used,
            table.records.iter().filter(|x| x.status.is_used()).count()
        );
        for (code, n) in &r.unused {
            let seen = table
                .records
                .iter()
                .filter(
                    |x| matches!(&x.status, SiteStatus::Unused { reason, .. } if reason == code),
                )
                .count();
            assert_eq!(seen, *n, "{code}");
        }
    }

    fn write_temp(name: &str, text: &str) -> (tempfile::TempDir, PathBuf) {
        let dir = tempfile::tempdir().expect("temp dir");
        let path = dir.path().join(name);
        std::fs::write(&path, text).expect("write");
        (dir, path)
    }

    #[test]
    fn window_is_cut_with_underscore_padding_at_both_ends() {
        // Q0SEQ1 = MKTAYIAKQRQISFVKSHFSRQ...; hand-worked.
        let seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT";
        assert_eq!(window_from_sequence(seq, 13, 7), "IAKQRQISFVKSHFS");
        assert_eq!(window_from_sequence(seq, 3, 7), "_____MKTAYIAKQR");
        assert_eq!(window_from_sequence(seq, 1, 7), "_______MKTAYIAK");
        assert_eq!(window_from_sequence("ACDEFG", 6, 2), "EFG__");
        assert_eq!(window_from_sequence("ACDEFG", 1, 0), "A");
    }

    #[test]
    fn columns_shape_every_row_has_its_reason() {
        let t = read_fixture("sites/shape1.csv", true);
        assert_eq!(t.report.shape, Shape::Columns);
        assert!(!t.report.ptm_assumed);
        assert_eq!(t.report.input_rows, 14);
        let expected = [
            None,
            None,
            None,
            Some("duplicate_site_id"),
            Some("not_phospho"),
            Some("residue_not_STY"),
            Some("residue_mismatch"),
            Some("position_beyond_sequence"),
            Some("unknown_protein"),
            Some("isoform_not_canonical"),
            Some("position_not_integer"),
            None,
            None,
            Some("ptm_unknown"),
        ];
        for (i, want) in expected.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *want, "row {}", i + 1);
        }
        assert_eq!(t.report.used, 5);
        assert_accounted(&t);
    }

    #[test]
    fn ptmweave_wording_for_mismatch_and_beyond() {
        let t = read_fixture("sites/shape1.csv", true);
        let detail = |row: usize| match &t.records[row - 1].status {
            SiteStatus::Unused { detail, .. } => detail.clone(),
            SiteStatus::Used => panic!("used"),
        };
        assert_eq!(
            detail(7),
            "residue S14 does not match the canonical sequence of Q0SEQ1 (F14)"
        );
        assert_eq!(
            detail(8),
            "position 99 is beyond the canonical sequence of Q0SEQ1 (44 residues)"
        );
        assert_eq!(
            detail(10),
            "site on isoform Q0SEQ1-2: its position is not on the canonical sequence"
        );
    }

    #[test]
    fn used_rows_get_the_window_and_the_position_is_never_moved() {
        let t = read_fixture("sites/shape1.csv", true);
        let r = &t.records[2];
        assert_eq!(r.window.as_deref(), Some("IAKQRQISFVKSHFS"));
        assert_eq!(r.position, Some(13));
        assert_eq!(
            r.site_id.as_ref().unwrap().to_string(),
            "Q0SEQ1-S-13-phospho"
        );
        assert_eq!(t.records[0].window.as_deref(), Some("_____MKTAYIAKQR"));
        // The mismatching row keeps its stated position and has no window.
        let bad = &t.records[6];
        assert_eq!(bad.position, Some(14));
        assert_eq!(bad.window, None);
    }

    #[test]
    fn site_id_shape_tsv() {
        let t = read_fixture("sites/shape2.tsv", true);
        assert_eq!(t.report.shape, Shape::SiteId);
        assert_eq!(t.report.input_rows, 7);
        let want = [
            None,
            None,
            Some("duplicate_site_id"),
            Some("not_phospho"),
            Some("residue_mismatch"),
            Some("position_beyond_sequence"),
            Some("site_format"),
        ];
        for (i, w) in want.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *w, "row {}", i + 1);
        }
        assert_accounted(&t);
    }

    #[test]
    fn window_shape_with_and_without_site_id() {
        let t = read_fixture("sites/shape3.csv", true);
        assert_eq!(t.report.shape, Shape::Window);
        let want = [
            Some("window_length"),
            None,
            None,
            Some("residue_not_STY"),
            None,
            Some("window_length"),
            Some("window_invalid_char"),
            Some("window_site_mismatch"),
            Some("window_sequence_mismatch"),
        ];
        for (i, w) in want.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *w, "row {}", i + 1);
        }
        // Without a site id the identity is only the window.
        let bare = &t.records[2];
        assert_eq!(bare.site_id, None);
        assert_eq!(bare.window.as_deref(), Some("IAKQRQISFVKSHFS"));
        assert_eq!(bare.residue, Some('S'));
        assert_eq!(bare.uniprot, None);
        assert_accounted(&t);
    }

    #[test]
    fn table_windows_are_not_case_folded() {
        // Batch-route alphabet: lower-case `s t y x` are allowed, any other lower-case letter is invalid, a
        // lower-case centre is the acceptor; the window stays as written so priming can read it (review I1).
        let (_d, p) = write_temp(
            "w.csv",
            "window\naaaaaaasaaaaaaa\nAAAAaAASAAAAAAA\nAAAAAAAsAAAAsAA\nAAAAAAASAAAAxAA\n",
        );
        let t = read(&p, None, &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), Some("window_invalid_char"));
        assert_eq!(reason(&t, 2), Some("window_invalid_char"));
        assert_eq!(reason(&t, 3), None);
        assert_eq!(t.records[2].window.as_deref(), Some("AAAAAAAsAAAAsAA"));
        assert_eq!(t.records[2].residue, Some('S'));
        assert_eq!(reason(&t, 4), None);
        assert_accounted(&t);
    }

    #[test]
    fn window_rows_need_no_sequences() {
        let t = read_fixture("sites/shape3.csv", false);
        assert_eq!(reason(&t, 3), None);
        assert_eq!(reason(&t, 5), None);
        // A window with a site id cannot be checked against a sequence without one: used as given...
        assert_eq!(reason(&t, 2), None);
        // (Row 9 has row 2's id: with nothing to tell them apart it is the duplicate.)
        assert_eq!(reason(&t, 9), Some("duplicate_site_id"));
        // ...but its centre is still checked against the site id.
        assert_eq!(reason(&t, 8), Some("window_site_mismatch"));
        assert_accounted(&t);
    }

    #[test]
    fn entities_table_reads_site_rows_and_counts_the_others() {
        let t = read_fixture("sites/entities.csv", true);
        assert_eq!(t.report.shape, Shape::Entities);
        assert_eq!(t.report.input_rows, 6);
        let want = [
            Some("not_site_entity"),
            None,
            None,
            Some("not_phospho"),
            Some("not_site_entity"),
            None,
        ];
        for (i, w) in want.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *w, "row {}", i + 1);
        }
        assert_accounted(&t);
    }

    #[test]
    fn without_sequences_sty_phospho_rows_are_no_sequence() {
        let t = read_fixture("sites/shape1.csv", false);
        assert_eq!(reason(&t, 1), Some("no_sequence"));
        // Checks that need no sequence still come first and keep their own reason.
        assert_eq!(reason(&t, 5), Some("not_phospho"));
        assert_eq!(reason(&t, 6), Some("residue_not_STY"));
        assert_eq!(reason(&t, 10), Some("isoform_not_canonical"));
        assert_eq!(t.report.used, 0);
        assert_accounted(&t);
    }

    #[test]
    fn missing_ptm_column_assumes_phospho_and_says_so() {
        let (_d, p) = write_temp("a.csv", "uniprot,residue,position\nQ0SEQ1,S,13\n");
        let s = store();
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert!(t.report.ptm_assumed);
        assert_eq!(t.records[0].ptm, Some(PtmKind::Phospho));
        assert_eq!(t.report.used, 1);
    }

    #[test]
    fn ptm_assumed_only_when_the_ptm_came_from_nowhere() {
        let s = store();
        let run = |name: &str, text: &str| {
            let (_d, p) = write_temp(name, text);
            read(&p, Some(&s), &SiteOptions::default()).unwrap().report
        };
        // The id carries its PTM: nothing is assumed.
        let r = run("a.csv", "site_id\nQ0SEQ1-S-13-phospho\n");
        assert_eq!(r.shape, Shape::SiteId);
        assert!(!r.ptm_assumed);
        // window + site_id: the id carries it.
        let r = run(
            "b.csv",
            "site_id,window\nQ0SEQ1-S-13-phospho,IAKQRQISFVKSHFS\n",
        );
        assert!(!r.ptm_assumed);
        // window alone: assumed.
        let r = run("c.csv", "window\nIAKQRQISFVKSHFS\n");
        assert!(r.ptm_assumed);
        // window with a site_id column but one row without an id: that row's PTM is assumed.
        let r = run(
            "d.csv",
            "site_id,window\nQ0SEQ1-S-13-phospho,IAKQRQISFVKSHFS\n,IAKQRQISFVKSHFS\n",
        );
        assert!(r.ptm_assumed);
        // entities table: the ptm column is there.
        let r = run(
            "e.csv",
            "id,kind,uniprot,residue,position,ptm\nQ0SEQ1-S-13-phospho,site,Q0SEQ1,S,13,phospho\n",
        );
        assert!(!r.ptm_assumed);
    }

    #[test]
    fn unused_reason_texts_name_no_version() {
        let t = read_fixture("sites/shape1.csv", true);
        let detail = |code: &str| {
            t.records
                .iter()
                .find_map(|r| match &r.status {
                    SiteStatus::Unused { reason, detail } if *reason == code => {
                        Some(detail.clone())
                    }
                    _ => None,
                })
                .unwrap_or_else(|| panic!("no {code} row"))
        };
        assert!(detail("not_phospho").ends_with("; ptmlink scores phosphorylation only"));
        assert!(detail("residue_not_STY").ends_with("; ptmlink scores Ser, Thr and Tyr only"));
    }

    #[test]
    fn isoform_two_site_ids_are_isoform_not_canonical_in_every_id_column() {
        let s = store();
        for text in [
            "site_id\nQ0SEQ1-2-S-13-phospho\n",
            "id,kind,uniprot,residue,position,ptm\nQ0SEQ1-2-S-13-phospho,site,Q0SEQ1-2,S,13,phospho\n",
            "site_id,window\nQ0SEQ1-2-S-13-phospho,IAKQRQISFVKSHFS\n",
        ] {
            let (_d, p) = write_temp("a.csv", text);
            let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
            assert_eq!(reason(&t, 1), Some("isoform_not_canonical"), "{text}");
            assert_accounted(&t);
        }
    }

    #[test]
    fn isoform_one_sites_are_refused_in_every_shape() {
        let s = store();
        let shapes = [
            // columns, with and without ptm
            "uniprot,residue,position,ptm\nQ0SEQ1-1,S,13,phospho\nQ0SEQ1,S,13,phospho\n",
            "uniprot,residue,position\nQ0SEQ1-1,S,13\nQ0SEQ1,S,13\n",
            // site id
            "site_id\nQ0SEQ1-1-S-13-phospho\nQ0SEQ1-S-13-phospho\n",
            // entities (ptmweave nodes)
            "id,kind,uniprot,residue,position,ptm\nQ0SEQ1-1-S-13-phospho,site,Q0SEQ1-1,S,13,phospho\nQ0SEQ1-S-13-phospho,site,Q0SEQ1,S,13,phospho\n",
            // window with a site id, and with identity columns
            "site_id,window\nQ0SEQ1-1-S-13-phospho,IAKQRQISFVKSHFS\nQ0SEQ1-S-13-phospho,IAKQRQISFVKSHFS\n",
            "uniprot,residue,position,window\nQ0SEQ1-1,S,13,IAKQRQISFVKSHFS\nQ0SEQ1,S,13,IAKQRQISFVKSHFS\n",
        ];
        for (i, text) in shapes.iter().enumerate() {
            let (_d, p) = write_temp("a.csv", text);
            let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
            assert_eq!(reason(&t, 1), Some("isoform_not_canonical"), "shape {i}");
            assert_eq!(reason(&t, 2), None, "shape {i}");
            assert_eq!(t.report.used, 1, "shape {i}");
            assert!(
                t.report
                    .unused
                    .contains(&("isoform_not_canonical".to_string(), 1)),
                "shape {i}"
            );
            assert_accounted(&t);
            if let SiteStatus::Unused { detail, .. } = &t.records[0].status {
                assert!(detail.contains("-1 is not assumed canonical"), "{detail}");
            }
        }
    }

    #[test]
    fn window_with_identity_columns_is_checked_against_the_sequence() {
        // Spec 6 lists window + optional site_id; a table with window AND uniprot,residue,position takes the columns
        // as the identity (they are what the user wrote) and the window is checked like any given window.
        let s = store();
        let text = "uniprot,residue,position,window\n\
            Q0SEQ1,S,13,IAKQRQISFVKSHFS\n\
            Q0SEQ1,S,13,XXXXXXXSXXXXXXX\n\
            Q0SEQ1,T,13,IAKQRQISFVKSHFS\n\
            Q0SEQ1,S,14,IAKQRQISFVKSHFS\n";
        let (_d, p) = write_temp("a.csv", text);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(t.report.shape, Shape::Window);
        assert_eq!(reason(&t, 1), None);
        assert_eq!(
            t.records[0].site_id.as_ref().unwrap().to_string(),
            "Q0SEQ1-S-13-phospho"
        );
        assert_eq!(reason(&t, 2), Some("window_sequence_mismatch"));
        assert_eq!(reason(&t, 3), Some("window_site_mismatch"));
        // Row 4: residue S at 14 is F in the sequence, whatever the window says.
        assert_eq!(reason(&t, 4), Some("residue_mismatch"));
        assert!(t.report.ptm_assumed);
        assert_accounted(&t);
        // A site_id column that disagrees with the columns is refused too.
        let text = "uniprot,residue,position,window,site_id\n\
            Q0SEQ1,S,13,IAKQRQISFVKSHFS,Q0SEQ1-S-14-phospho\n";
        let (_d, p) = write_temp("b.csv", text);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), Some("id_columns_disagree"));
        // Without sequences nothing can be compared, so the window is used as given.
        let (_d, p) = write_temp(
            "c.csv",
            "uniprot,residue,position,window\nQ0SEQ1,S,13,XXXXXXXSXXXXXXX\n",
        );
        let t = read(&p, None, &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), None);
    }

    #[test]
    fn windows_are_validated_by_window_encode() {
        let s = store();
        let text = "window\n\
            AAAAAAASAA-AAAA\n\
            AAAAAAASAA*AAAA\n\
            AAAAAAASAAXAAAA\n\
            UUUUUUUSUUUUUUU\n\
            AAAAAAAsAAAAAAA\n\
            aaaaaasSaaaaaaa\n\
            AAAAAAASAAJAAAA\n";
        let (_d, p) = write_temp("a.csv", text);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        let want = [
            None,
            None,
            None,
            Some("window_invalid_char"),
            None,
            // Lower-case `a` is outside the batch route's alphabet (it was upper-cased before review I1).
            Some("window_invalid_char"),
            Some("window_invalid_char"),
        ];
        for (i, w) in want.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *w, "row {}", i + 1);
        }
        // Whatever sites calls used must encode (one alphabet).
        for r in t.records.iter().filter(|r| r.status.is_used()) {
            assert!(crate::window::encode(r.window.as_deref().unwrap()).is_ok());
        }
        assert_accounted(&t);
    }

    #[test]
    fn windows_without_an_id_are_not_deduplicated() {
        // No id, no identity: two identical windows are two rows and both are used. Documented in the module docs.
        let (_d, p) = write_temp("a.csv", "window\nIAKQRQISFVKSHFS\nIAKQRQISFVKSHFS\n");
        let t = read(&p, None, &SiteOptions::default()).unwrap();
        assert_eq!(t.report.used, 2);
        assert_eq!(t.report.count("duplicate_site_id"), 0);
    }

    #[test]
    fn integral_float_text_positions_from_pandas_are_accepted() {
        let s = store();
        let (_d, p) = write_temp(
            "a.csv",
            "uniprot,residue,position\nQ0SEQ1,S,13.0\nQ0SEQ1,T,3.50\nQ0SEQ1,T,3.\nQ0SEQ1,T,.0\n",
        );
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), None);
        assert_eq!(reason(&t, 2), Some("position_not_integer"));
        assert_eq!(reason(&t, 3), Some("position_not_integer"));
        assert_eq!(reason(&t, 4), Some("position_not_integer"));
    }

    #[test]
    fn positions_at_the_end_of_the_sequence_and_one_past_it() {
        // Q0SEQ1 has 44 residues and ends in T.
        let s = store();
        let len = s.get(&Accession::parse("Q0SEQ1").unwrap()).unwrap().len();
        assert_eq!(len, 44);
        let text = format!(
            "uniprot,residue,position\nQ0SEQ1,T,{len}\nQ0SEQ1,T,{}\nQ0SEQ1,T,{}\n",
            len + 1,
            len + 2
        );
        let (_d, p) = write_temp("a.csv", &text);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), None);
        assert_eq!(t.records[0].window.as_deref(), Some("LSRVGDGT_______"));
        assert_eq!(reason(&t, 2), Some("position_beyond_sequence"));
        assert_eq!(reason(&t, 3), Some("position_beyond_sequence"));
        assert_accounted(&t);
    }

    #[test]
    fn id_column_that_disagrees_with_the_row_columns_is_refused() {
        let s = store();
        let (_d, p) = write_temp(
            "a.csv",
            "uniprot,residue,position,site_id\n\
             Q0SEQ1,S,13,Q0SEQ1-S-13-phospho\n\
             Q0SEQ1,S,13,Q0SEQ1-S-14-phospho\n\
             Q0SEQ1,S,13,Q0SEQ1-T-13-phospho\n",
        );
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), None);
        assert_eq!(reason(&t, 2), Some("id_columns_disagree"));
        assert_eq!(reason(&t, 3), Some("id_columns_disagree"));
        // Entities: the `id` must be the id of the row's own columns.
        let (_d, p) = write_temp(
            "n.csv",
            "id,kind,uniprot,residue,position,ptm\n\
             Q0SEQ1-S-13-phospho,site,Q0SEQ1,S,13,phospho\n\
             Q0SEQ1-S-14-phospho,site,Q0SEQ1,S,13,phospho\n",
        );
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), None);
        assert_eq!(reason(&t, 2), Some("id_columns_disagree"));
    }

    #[test]
    fn empty_ptm_cell_is_not_guessed() {
        let (_d, p) = write_temp("a.csv", "uniprot,residue,position,ptm\nQ0SEQ1,S,13,\n");
        let s = store();
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(reason(&t, 1), Some("ptm_missing"));
    }

    #[test]
    fn bad_numbers_and_residues_are_counted() {
        let text = "uniprot,residue,position,ptm\nQ0SEQ1,S,0,phospho\nQ0SEQ1,S,-3,phospho\nQ0SEQ1,S,99999999999,phospho\nQ0SEQ1,SS,13,phospho\nQ0SEQ1,s,13,phospho\nnotacc,S,13,phospho\n,S,13,phospho\nQ0SEQ1,S\n";
        let (_d, p) = write_temp("a.csv", text);
        let s = store();
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        let want = [
            Some("position_not_positive"),
            Some("position_not_integer"),
            Some("position_too_large"),
            Some("residue"),
            None,
            Some("not_accession"),
            Some("empty"),
            Some("bad_row"),
        ];
        for (i, w) in want.iter().enumerate() {
            assert_eq!(reason(&t, i + 1), *w, "row {}", i + 1);
        }
        assert_accounted(&t);
    }

    #[test]
    fn blank_lines_are_not_rows_and_input_row_counts_data_rows() {
        let (_d, p) = write_temp(
            "a.csv",
            "\u{feff}uniprot,residue,position\n\nQ0SEQ1,S,13\n\nQ0SEQ1,T,3\n",
        );
        let s = store();
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(
            t.records.iter().map(|r| r.input_row).collect::<Vec<_>>(),
            [1, 2]
        );
    }

    #[test]
    fn delimiter_only_rows_are_counted_with_a_reason_and_blank_lines_are_not() {
        let s = store();
        let tsv = "uniprot\tresidue\tposition\nQ0SEQ1\tS\t13\n\t\t\n   \n\t\t\nQ0SEQ1\tT\t3\r\n";
        let (_d, p) = write_temp("a.tsv", tsv);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(t.report.input_rows, 4, "two tab-only rows are rows");
        assert_eq!(reason(&t, 2), Some("empty"));
        assert_eq!(reason(&t, 3), Some("empty"));
        assert_eq!(t.report.used, 2);
        assert_accounted(&t);
        // The same in CSV.
        let (_d, p) = write_temp("a.csv", "uniprot,residue,position\nQ0SEQ1,S,13\n,,\n\n");
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(t.report.input_rows, 2);
        assert_eq!(reason(&t, 2), Some("empty"));
    }

    #[test]
    fn delimiter_by_extension_sniffing_and_override() {
        let tsv = "uniprot\tresidue\tposition\nQ0SEQ1\tS\t13\n";
        let s = store();
        let (_d, p) = write_temp("a.txt", tsv);
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(t.report.used, 1);
        // An explicit delimiter wins over the sniffed one: a tab file read as comma has one cell per line.
        let t2 = read(
            &p,
            Some(&s),
            &SiteOptions {
                delimiter: Some(Delimiter::Comma),
            },
        );
        assert!(matches!(t2, Err(SitesError::NoShape { .. })));
        let (_d3, p3) = write_temp("c.csv", tsv);
        assert!(matches!(
            read(&p3, Some(&s), &SiteOptions::default()),
            Err(SitesError::NoShape { .. })
        ));
        let t3 = read(
            &p3,
            Some(&s),
            &SiteOptions {
                delimiter: Some(Delimiter::Tab),
            },
        )
        .unwrap();
        assert_eq!(t3.report.used, 1);
    }

    #[test]
    fn errors_for_empty_no_rows_no_shape_and_missing_file() {
        let s = store();
        let o = SiteOptions::default();
        let (_d, p) = write_temp("a.csv", "\n\n");
        assert!(matches!(
            read(&p, Some(&s), &o),
            Err(SitesError::Empty { .. })
        ));
        let (_d, p) = write_temp("a.csv", "uniprot,residue,position\n");
        assert!(matches!(
            read(&p, Some(&s), &o),
            Err(SitesError::NoRows { .. })
        ));
        let (_d, p) = write_temp("a.csv", "gene,value\nTP53,1\n");
        assert!(matches!(
            read(&p, Some(&s), &o),
            Err(SitesError::NoShape { .. })
        ));
        let (_d, p) = write_temp("a.csv", "uniprot,residue\nQ0SEQ1,S\n");
        assert!(matches!(
            read(&p, Some(&s), &o),
            Err(SitesError::NoShape { .. })
        ));
        assert!(matches!(
            read(Path::new("/nonexistent/x.csv"), Some(&s), &o),
            Err(SitesError::Io { .. })
        ));
        let (_d, p) = write_temp("a.csv", "x");
        std::fs::write(&p, [0xff, 0xfe, 0x00]).unwrap();
        assert!(matches!(
            read(&p, Some(&s), &o),
            Err(SitesError::NotText { .. })
        ));
    }

    #[test]
    fn source_sha256_is_the_file_digest() {
        use sha2::{Digest, Sha256};
        let t = read_fixture("sites/shape1.csv", true);
        let bytes = std::fs::read(fixture("sites/shape1.csv")).unwrap();
        let want: String = Sha256::digest(&bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(t.source_sha256, want);
    }

    #[test]
    fn a_used_row_is_not_dropped_as_duplicate_of_an_unused_one() {
        // First row is unused (mismatch); the identical later row is the first *used* one only if it is valid; both
        // are unused here, neither is a duplicate.
        let (_d, p) = write_temp(
            "a.csv",
            "uniprot,residue,position\nQ0SEQ1,S,14\nQ0SEQ1,S,14\n",
        );
        let s = store();
        let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
        assert_eq!(t.report.count("residue_mismatch"), 2);
        assert_eq!(t.report.count("duplicate_site_id"), 0);
    }

    #[cfg(feature = "parquet")]
    mod parquet_tests {
        use super::*;
        use arrow_array::{ArrayRef, Int64Array, RecordBatch, StringArray};
        use parquet::arrow::ArrowWriter;
        use std::sync::Arc;

        fn write(path: &Path, cols: Vec<(&str, ArrayRef)>) {
            let batch = RecordBatch::try_from_iter(cols).unwrap();
            let file = std::fs::File::create(path).unwrap();
            let mut w = ArrowWriter::try_new(file, batch.schema(), None).unwrap();
            w.write(&batch).unwrap();
            w.close().unwrap();
        }

        #[test]
        fn parquet_columns_shape_with_integer_positions_and_nulls() {
            let dir = tempfile::tempdir().unwrap();
            let p = dir.path().join("s.parquet");
            write(
                &p,
                vec![
                    (
                        "uniprot",
                        Arc::new(StringArray::from(vec!["Q0SEQ1", "Q0SEQ1", "Q0SEQ1"])) as ArrayRef,
                    ),
                    (
                        "residue",
                        Arc::new(StringArray::from(vec!["S", "T", "S"])) as ArrayRef,
                    ),
                    (
                        "position",
                        Arc::new(Int64Array::from(vec![Some(13), Some(3), None])) as ArrayRef,
                    ),
                    (
                        "ptm",
                        Arc::new(StringArray::from(vec![
                            Some("phospho"),
                            Some("phospho"),
                            None,
                        ])) as ArrayRef,
                    ),
                ],
            );
            let s = store();
            let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
            assert_eq!(t.report.used, 2);
            assert_eq!(reason(&t, 3), Some("position_not_integer"));
            assert_accounted(&t);
        }

        #[test]
        fn parquet_float_positions_and_categorical_strings() {
            use arrow_array::types::Int8Type;
            use arrow_array::{DictionaryArray, Float64Array};
            let dir = tempfile::tempdir().unwrap();
            let p = dir.path().join("s.parquet");
            let dict: DictionaryArray<Int8Type> = vec!["Q0SEQ1", "Q0SEQ1", "Q0SEQ1", "Q0SEQ1"]
                .into_iter()
                .collect();
            let residue: DictionaryArray<Int8Type> = vec!["S", "T", "S", "S"].into_iter().collect();
            write(
                &p,
                vec![
                    ("uniprot", Arc::new(dict) as ArrayRef),
                    ("residue", Arc::new(residue) as ArrayRef),
                    (
                        "position",
                        Arc::new(Float64Array::from(vec![
                            Some(13.0),
                            Some(3.0),
                            Some(f64::NAN),
                            Some(13.5),
                        ])) as ArrayRef,
                    ),
                ],
            );
            let s = store();
            let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
            assert_eq!(t.report.used, 2, "{:?}", t.report);
            assert_eq!(reason(&t, 3), Some("position_not_integer"));
            assert_eq!(reason(&t, 4), Some("position_not_integer"));
            assert_accounted(&t);
        }

        #[test]
        fn parquet_entities_table() {
            let dir = tempfile::tempdir().unwrap();
            let p = dir.path().join("nodes.parquet");
            write(
                &p,
                vec![
                    (
                        "id",
                        Arc::new(StringArray::from(vec!["Q0SEQ1", "Q0SEQ1-S-13-phospho"]))
                            as ArrayRef,
                    ),
                    (
                        "kind",
                        Arc::new(StringArray::from(vec!["protein", "site"])) as ArrayRef,
                    ),
                    (
                        "uniprot",
                        Arc::new(StringArray::from(vec!["Q0SEQ1", "Q0SEQ1"])) as ArrayRef,
                    ),
                    (
                        "residue",
                        Arc::new(StringArray::from(vec![None, Some("S")])) as ArrayRef,
                    ),
                    (
                        "position",
                        Arc::new(Int64Array::from(vec![None, Some(13)])) as ArrayRef,
                    ),
                    (
                        "ptm",
                        Arc::new(StringArray::from(vec![None, Some("phospho")])) as ArrayRef,
                    ),
                ],
            );
            let s = store();
            let t = read(&p, Some(&s), &SiteOptions::default()).unwrap();
            assert_eq!(t.report.shape, Shape::Entities);
            assert_eq!(reason(&t, 1), Some("not_site_entity"));
            assert_eq!(reason(&t, 2), None);
        }

        #[test]
        fn parquet_with_an_unsupported_column_type_is_an_error() {
            let dir = tempfile::tempdir().unwrap();
            let p = dir.path().join("s.parquet");
            write(
                &p,
                vec![(
                    "site_id",
                    Arc::new(arrow_array::BooleanArray::from(vec![true])) as ArrayRef,
                )],
            );
            let r = read(&p, None, &SiteOptions::default());
            assert!(matches!(r, Err(SitesError::ColumnType { .. })), "{r:?}");
        }
    }
}
