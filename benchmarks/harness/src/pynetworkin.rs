//! The pynetworkin arm (A6): a strict reader for pynetworkin's own output and its mapping to the benchmark rows.
//!
//! # The format (VERIFIED, not invented)
//!
//! Read on 2026-12-22 from a shallow clone of <https://github.com/bibymaths/pynetworkin> at commit
//! `39f012fa5b4436c30d8d10ab5427565b55e2533b` (2026-05-02):
//!
//! * `src/pynetworkin/output.py`: `STANDARD_COLUMNS`, the 18 columns of the tab-separated result file, in this order:
//!   `Name`, `Position`, `Tree`, `Motif Group`, `Kinase/Phosphatase/Phospho-binding domain`, `NetworKIN score`,
//!   `Motif probability`, `STRING score`, `Target STRING ID`, `Kinase STRING ID`, `Target Name`, `Kinase Name`,
//!   `Target description`, `Kinase description`, `Peptide sequence window`, `Intermediate nodes`, `recovered`,
//!   `recovery_method`. The comment there says the first 16 "match the original NetworKIN output exactly" and
//!   `recovered`, `recovery_method` are new; the file is written by `pandas.DataFrame.to_csv(sep="\t")` (so a field
//!   with a quote or a tab is quoted with `"`, and `"` is doubled inside).
//! * `src/pynetworkin/networkin.py` (`build_prediction_row`, `compile_predictions`): `Name` is the **target protein
//!   id as it is written in the FASTA header** the user fed it (README: "Protein IDs are taken as everything between
//!   `>` and the first `_` on the header line"); `Position` is the residue letter and the number, for example `S17`
//!   (empty for the rows of the false-negative recovery step, which are written with `recovered` = `True`); `Tree` is
//!   the NetPhorest tree (`KIN` for kinases, others for SH2, PTP, ...); `Kinase/Phosphatase/Phospho-binding domain`
//!   is the enzyme's NetPhorest player name (a gene symbol such as `CDK2` in the repository's own tests);
//!   `NetworKIN score` is rounded to 4 decimals. Per the README only predictions with a score of at least 0.02 are
//!   reported: **a pair that is not in the file was not scored above that, it is not a score of 0**.
//!
//! What this means for mapping to ptmlink's sites (`UNIPROT-RESIDUE-POSITION-phospho`, spec 6):
//!
//! * `Name` must be a UniProt accession for the site to be mapped. If the FASTA fed to pynetworkin had gene names in
//!   its headers, the rows are counted as `name_not_uniprot_accession`: the harness does not guess a protein from a
//!   gene name. Feed pynetworkin a FASTA whose headers start with the accession followed by `_`.
//! * The enzyme is mapped through the `enzyme_gene` column of the links bundle (the Kinase Library's gene name of the
//!   kinase): an exact, case-sensitive match that is unique among the kinases of the benchmark rows. A name that is
//!   not found, or is shared by two accessions, is counted (`kinase_name_not_in_rows`, `kinase_name_ambiguous`).
//! * A pair given twice keeps the larger score (`duplicate_pairs_merged`).
//!
//! The reader is strict about the header: exactly those 18 columns, or exactly the first 16 (the original NetworKIN
//! layout). Any other header is an error that names what differs. Data rows with a different number of cells are
//! counted (`bad_row`), never half-read.

use crate::table::Table;
use ptmlink::ids::{Accession, SiteId};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

/// The 18 columns of pynetworkin's result file (`STANDARD_COLUMNS` in `src/pynetworkin/output.py`, commit
/// `39f012fa5b4436c30d8d10ab5427565b55e2533b`).
pub const COLUMNS: [&str; 18] = [
    "Name",
    "Position",
    "Tree",
    "Motif Group",
    "Kinase/Phosphatase/Phospho-binding domain",
    "NetworKIN score",
    "Motif probability",
    "STRING score",
    "Target STRING ID",
    "Kinase STRING ID",
    "Target Name",
    "Kinase Name",
    "Target description",
    "Kinase description",
    "Peptide sequence window",
    "Intermediate nodes",
    "recovered",
    "recovery_method",
];

/// The commit the format was read at.
pub const VERIFIED_AT: &str = "bibymaths/pynetworkin 39f012fa5b4436c30d8d10ab5427565b55e2533b (2026-05-02), read 2026-12-22, src/pynetworkin/output.py and networkin.py";

/// The minimum score pynetworkin reports (README: "NetworKIN score (>= 0.02 reported)").
pub const MIN_REPORTED: f64 = 0.02;

/// Why the file could not be read.
#[derive(Debug, thiserror::Error)]
pub enum PynError {
    /// The file could not be read.
    #[error("{path}: {message}")]
    Read {
        /// The file.
        path: PathBuf,
        /// What happened.
        message: String,
    },
    /// The header is not pynetworkin's.
    #[error(
        "{path}: not a pynetworkin result file: the header must be exactly the 18 columns (or the first 16) of STANDARD_COLUMNS in pynetworkin's output.py; {detail}"
    )]
    Header {
        /// The file.
        path: PathBuf,
        /// What differs.
        detail: String,
    },
    /// A quote that is never closed.
    #[error("{path}: a quoted field is not closed (line {line})")]
    Unterminated {
        /// The file.
        path: PathBuf,
        /// The line it began on.
        line: usize,
    },
}

/// One data row, the columns that the mapping uses.
#[derive(Debug, Clone, PartialEq)]
pub struct PynRow {
    /// `Name`.
    pub name: String,
    /// `Position`.
    pub position: String,
    /// `Tree`.
    pub tree: String,
    /// The enzyme.
    pub enzyme: String,
    /// `NetworKIN score` as text.
    pub score: String,
    /// `recovered`, when the column exists.
    pub recovered: Option<String>,
}

/// The file.
#[derive(Debug, Clone, PartialEq)]
pub struct PynFile {
    /// The file as given.
    pub path: String,
    /// sha256 of the bytes.
    pub sha256: String,
    /// 18 or 16.
    pub columns: usize,
    /// The rows.
    pub rows: Vec<PynRow>,
    /// Rows with the wrong number of cells.
    pub bad_rows: usize,
}

/// Split text into records of cells, tab separated, with `"` quoting as pandas writes it.
fn records(text: &str, path: &Path) -> Result<Vec<(usize, Vec<String>)>, PynError> {
    let mut out = Vec::new();
    let mut rec: Vec<String> = Vec::new();
    let mut cell = String::new();
    let (mut line, mut start_line) = (1usize, 1usize);
    let mut in_quote = false;
    let mut chars = text.chars().peekable();
    let mut at_start = true;
    while let Some(c) = chars.next() {
        if in_quote {
            match c {
                '"' if chars.peek() == Some(&'"') => {
                    chars.next();
                    cell.push('"');
                }
                '"' => in_quote = false,
                '\n' => {
                    line += 1;
                    cell.push('\n');
                }
                _ => cell.push(c),
            }
            continue;
        }
        match c {
            '"' if cell.is_empty() => {
                in_quote = true;
                at_start = false;
            }
            '\t' => {
                rec.push(std::mem::take(&mut cell));
                at_start = false;
            }
            '\r' if chars.peek() == Some(&'\n') => {}
            '\n' => {
                rec.push(std::mem::take(&mut cell));
                if !(rec.len() == 1 && rec[0].is_empty() && at_start) {
                    out.push((start_line, std::mem::take(&mut rec)));
                } else {
                    rec.clear();
                }
                line += 1;
                start_line = line;
                at_start = true;
            }
            _ => {
                cell.push(c);
                at_start = false;
            }
        }
    }
    if in_quote {
        return Err(PynError::Unterminated {
            path: path.to_path_buf(),
            line: start_line,
        });
    }
    if !cell.is_empty() || !rec.is_empty() {
        rec.push(cell);
        out.push((start_line, rec));
    }
    Ok(out)
}

/// Read a pynetworkin result file (see the module documentation).
///
/// # Errors
/// An unreadable file, an unterminated quote, or a header that is not pynetworkin's.
pub fn read_pynetworkin(path: &Path) -> Result<PynFile, PynError> {
    let bytes = std::fs::read(path).map_err(|e| PynError::Read {
        path: path.to_path_buf(),
        message: e.to_string(),
    })?;
    let sha256 = ptmlink::data::cache::hex(&Sha256::digest(&bytes));
    let text = String::from_utf8(bytes).map_err(|e| PynError::Read {
        path: path.to_path_buf(),
        message: format!("not UTF-8: {e}"),
    })?;
    let recs = records(&text, path)?;
    let Some((_, header)) = recs.first() else {
        return Err(PynError::Header {
            path: path.to_path_buf(),
            detail: "the file is empty".into(),
        });
    };
    let columns = if header.len() == 18 || header.len() == 16 {
        header.len()
    } else {
        return Err(PynError::Header {
            path: path.to_path_buf(),
            detail: format!("it has {} columns", header.len()),
        });
    };
    if let Some((i, (got, want))) = header
        .iter()
        .zip(COLUMNS.iter())
        .enumerate()
        .find(|(_, (g, w))| g.as_str() != **w)
    {
        return Err(PynError::Header {
            path: path.to_path_buf(),
            detail: format!("column {} is {got:?}, expected {want:?}", i + 1),
        });
    }
    let mut rows = Vec::new();
    let mut bad = 0;
    for (_, r) in &recs[1..] {
        if r.len() != columns {
            bad += 1;
            continue;
        }
        rows.push(PynRow {
            name: r[0].clone(),
            position: r[1].clone(),
            tree: r[2].clone(),
            enzyme: r[4].clone(),
            score: r[5].clone(),
            recovered: (columns == 18).then(|| r[16].clone()),
        });
    }
    Ok(PynFile {
        path: path.display().to_string(),
        sha256,
        columns,
        rows,
        bad_rows: bad,
    })
}

/// What mapping did, every row accounted for.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PynCounts {
    /// Data rows in the file (rows with the wrong number of cells are in `bad_rows` of the file and not here).
    pub rows_read: usize,
    /// Rows not mapped, by reason.
    pub unmapped: BTreeMap<&'static str, usize>,
    /// Rows that repeat a mapped pair (merged with the larger score).
    pub duplicate_pairs_merged: usize,
    /// Distinct (kinase, site) pairs mapped to benchmark rows.
    pub pairs_mapped: usize,
    /// Benchmark rows that got a score (a pair can have several rows, one per matrix).
    pub rows_scored: usize,
    /// Benchmark rows with no pynetworkin score (pynetworkin did not report the pair).
    pub rows_not_reported: usize,
}

/// pynetworkin's scores on the benchmark rows.
#[derive(Debug, Clone, PartialEq)]
pub struct Mapped {
    /// The score of each benchmark row, `None` when the pair is not in the file.
    pub score: Vec<Option<f64>>,
    /// Counts.
    pub counts: PynCounts,
    /// Mapped pairs as (kinase accession, site id) with the score (for the local pair list).
    pub pairs: Vec<(String, String, f64)>,
}

/// Map the rows of a pynetworkin file to the benchmark rows (module documentation: rules and reasons).
pub fn map_to_table(file: &PynFile, table: &Table) -> Mapped {
    let mut counts = PynCounts {
        rows_read: file.rows.len(),
        ..PynCounts::default()
    };
    let mut gene_to: HashMap<&str, Vec<u32>> = HashMap::new();
    for (k, g) in table.kinase_gene.iter().enumerate() {
        if let Some(g) = g {
            gene_to.entry(g.as_str()).or_default().push(k as u32);
        }
    }
    let site_ix: HashMap<&str, u32> = table
        .sites
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i as u32))
        .collect();
    let mut rows_of: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for i in 0..table.n() {
        rows_of
            .entry((table.kinase[i], table.site[i]))
            .or_default()
            .push(i);
    }
    let mut best: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    let mut unmapped = |why: &'static str| *counts.unmapped.entry(why).or_default() += 1;
    for r in &file.rows {
        if r.position.is_empty() {
            if r.recovered.as_deref() == Some("True") {
                unmapped("recovered_no_position");
            } else {
                unmapped("no_position");
            }
            continue;
        }
        if r.tree != "KIN" {
            unmapped("tree_not_kin");
            continue;
        }
        let Ok(score) = r.score.trim().parse::<f64>() else {
            unmapped("bad_score");
            continue;
        };
        if !score.is_finite() {
            unmapped("bad_score");
            continue;
        }
        let Ok(acc) = Accession::parse(&r.name) else {
            unmapped("name_not_uniprot_accession");
            continue;
        };
        let mut chars = r.position.chars();
        let (Some(res), rest) = (chars.next(), chars.as_str()) else {
            unmapped("bad_position");
            continue;
        };
        let Some(pos) = (!rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()))
            .then(|| rest.parse::<u32>().ok())
            .flatten()
        else {
            unmapped("bad_position");
            continue;
        };
        let Ok(site) = SiteId::new(acc, res, pos, ptmlink::ids::PtmKind::Phospho) else {
            unmapped("bad_position");
            continue;
        };
        let Some(&s) = site_ix.get(site.to_string().as_str()) else {
            unmapped("site_not_in_rows");
            continue;
        };
        let k = match gene_to.get(r.enzyme.as_str()) {
            None => {
                unmapped("kinase_name_not_in_rows");
                continue;
            }
            Some(v) if v.len() > 1 => {
                unmapped("kinase_name_ambiguous");
                continue;
            }
            Some(v) => v[0],
        };
        if !rows_of.contains_key(&(k, s)) {
            unmapped("pair_not_a_row");
            continue;
        }
        match best.get_mut(&(k, s)) {
            Some(b) => {
                counts.duplicate_pairs_merged += 1;
                if score > *b {
                    *b = score;
                }
            }
            None => {
                best.insert((k, s), score);
            }
        }
    }
    let mut score = vec![None; table.n()];
    let mut pairs = Vec::new();
    for ((k, s), v) in &best {
        for i in &rows_of[&(*k, *s)] {
            score[*i] = Some(*v);
            counts.rows_scored += 1;
        }
        pairs.push((
            table.kinases[*k as usize].clone(),
            table.sites[*s as usize].clone(),
            *v,
        ));
    }
    counts.pairs_mapped = best.len();
    counts.rows_not_reported = table.n() - counts.rows_scored;
    Mapped {
        score,
        counts,
        pairs,
    }
}

/// Scores for ranking: a row pynetworkin did not report is ranked **below every reported row** (it was not scored
/// above the 0.02 floor; this is not a score of 0, and the number returned counts the rows it applies to).
pub fn ranking_scores(score: &[Option<f64>]) -> (Vec<f64>, usize) {
    let min = score
        .iter()
        .flatten()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let floor = if min.is_finite() { min - 1.0 } else { -1.0 };
    let missing = score.iter().filter(|s| s.is_none()).count();
    (score.iter().map(|s| s.unwrap_or(floor)).collect(), missing)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(cells: &[&str]) -> String {
        cells.join("\t")
    }

    fn header18() -> String {
        COLUMNS.join("\t")
    }

    fn row(name: &str, pos: &str, tree: &str, enz: &str, score: &str, rec: &str) -> String {
        line(&[
            name,
            pos,
            tree,
            enz,
            enz,
            score,
            "0.5",
            "0.5",
            "9606.ENSPA",
            "9606.ENSPB",
            name,
            enz,
            "d1",
            "d2",
            "AAAAAAAsAAAAAAA",
            "notdef",
            rec,
            "",
        ])
    }

    fn write(dir: &Path, name: &str, body: &str) -> PathBuf {
        let p = dir.join(name);
        std::fs::write(&p, body).unwrap();
        p
    }

    #[test]
    fn reads_the_verified_header_and_quoted_fields() {
        let d = tempfile::tempdir().unwrap();
        let mut r = row("Q0P001", "S10", "KIN", "FAKA", "0.5", "False");
        r = r.replace("d1", "\"has \"\"quotes\"\" and\ttab\"");
        let p = write(d.path(), "a.tsv", &format!("{}\n{r}\n", header18()));
        let f = read_pynetworkin(&p).unwrap();
        assert_eq!((f.columns, f.rows.len(), f.bad_rows), (18, 1, 0));
        assert_eq!(f.rows[0].name, "Q0P001");
        assert_eq!(f.rows[0].enzyme, "FAKA");
        assert_eq!(f.rows[0].recovered.as_deref(), Some("False"));
    }

    #[test]
    fn accepts_the_original_16_columns_and_refuses_anything_else() {
        let d = tempfile::tempdir().unwrap();
        let h16 = COLUMNS[..16].join("\t");
        let r16 = row("Q0P001", "S10", "KIN", "FAKA", "0.5", "False");
        let r16: Vec<&str> = r16.split('\t').take(16).collect();
        let p = write(d.path(), "b.tsv", &format!("{h16}\n{}\n", r16.join("\t")));
        let f = read_pynetworkin(&p).unwrap();
        assert_eq!((f.columns, f.rows[0].recovered.clone()), (16, None));
        // wrong name
        let p = write(d.path(), "c.tsv", &header18().replace("Position", "Pos"));
        assert!(matches!(
            read_pynetworkin(&p),
            Err(PynError::Header { detail, .. }) if detail.contains("column 2")
        ));
        // wrong count
        let p = write(d.path(), "d.tsv", "Name\tPosition\n");
        assert!(matches!(read_pynetworkin(&p), Err(PynError::Header { .. })));
        // empty
        let p = write(d.path(), "e.tsv", "");
        assert!(matches!(read_pynetworkin(&p), Err(PynError::Header { .. })));
        // unterminated quote
        let p = write(d.path(), "f.tsv", &format!("{}\n\"abc\n", header18()));
        assert!(matches!(
            read_pynetworkin(&p),
            Err(PynError::Unterminated { .. })
        ));
    }

    #[test]
    fn short_rows_are_counted_not_half_read() {
        let d = tempfile::tempdir().unwrap();
        let p = write(
            d.path(),
            "g.tsv",
            &format!("{}\nQ0P001\tS10\tKIN\n", header18()),
        );
        let f = read_pynetworkin(&p).unwrap();
        assert_eq!((f.rows.len(), f.bad_rows), (0, 1));
    }

    #[test]
    fn missing_rows_rank_below_every_reported_row_and_are_counted() {
        let (s, missing) = ranking_scores(&[Some(0.3), None, Some(0.02)]);
        assert_eq!(missing, 1);
        assert!(s[1] < s[2] && s[2] < s[0]);
        let (s, missing) = ranking_scores(&[None, None]);
        assert_eq!((missing, s[0] == s[1]), (2, true));
    }

    #[test]
    fn verified_constants() {
        assert_eq!(COLUMNS.len(), 18);
        assert_eq!(COLUMNS[5], "NetworKIN score");
        assert!(VERIFIED_AT.contains("39f012f"));
    }
}
