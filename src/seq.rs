//! Canonical sequences: a FASTA file of UniProt entries, or the UniProt mapping table of ptmweave.

use crate::ids::{Accession, IdError};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Why a sequence input could not be read as a whole. Individual bad records are never an error: they are counted in
/// [`ReadReport::skipped`].
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SeqError {
    /// The file could not be read.
    #[error("{path}: {source}")]
    Io {
        /// The file.
        path: PathBuf,
        /// The cause.
        #[source]
        source: std::io::Error,
    },
    /// The file is not UTF-8 text.
    #[error("{path}: not UTF-8 text")]
    NotText {
        /// The file.
        path: PathBuf,
    },
    /// The file holds no record at all.
    #[error("{path}: no sequence records")]
    NoRecords {
        /// The file.
        path: PathBuf,
    },
    /// A table lacks a required column.
    #[error("{path}: no column '{column}' (the header has: {header})")]
    MissingColumn {
        /// The file.
        path: PathBuf,
        /// The column that is needed.
        column: &'static str,
        /// The header cells, joined with ', '.
        header: String,
    },
    /// The same accession appears twice with different sequences.
    #[error(
        "{path}: accession {accession} has two different sequences: line {first_line} ({first_len} residues) and line {second_line} ({second_len} residues) first differ at residue {first_difference}"
    )]
    Conflict {
        /// The file.
        path: PathBuf,
        /// The accession.
        accession: String,
        /// Line of the first record.
        first_line: usize,
        /// Length of the first sequence.
        first_len: usize,
        /// Line of the second record.
        second_line: usize,
        /// Length of the second sequence.
        second_len: usize,
        /// 1-based position of the first difference (or of the end of the shorter sequence).
        first_difference: usize,
    },
}

/// What a read did with its input. Invariant: `kept() + skipped` counts equal `read`.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ReadReport {
    /// Records seen in the input (FASTA records or table rows).
    pub read: usize,
    /// Records not kept, by stable reason code, with counts, in first-seen order.
    pub skipped: Vec<(String, usize)>,
    /// Kept sequences that contain a letter outside the 20 standard amino acids (kept and counted).
    pub nonstandard: usize,
}

impl ReadReport {
    /// Records kept: `read` minus every skipped count.
    pub fn kept(&self) -> usize {
        self.read - self.skipped.iter().map(|(_, n)| n).sum::<usize>()
    }
}

/// Canonical sequences keyed by accession (upper case, letters only).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SequenceStore {
    sequences: BTreeMap<Accession, String>,
    source_sha256: String,
}

impl SequenceStore {
    /// Read a FASTA file of UniProt entries: `>sp|ACC|NAME ...`, `>tr|ACC|NAME ...` or a bare `>ACC`.
    pub fn read_fasta(path: &Path) -> Result<(SequenceStore, ReadReport), SeqError> {
        let (text, sha) = read_input(path)?;
        let mut builder = Builder::new(path);
        parse_fasta(&text, &mut builder)?;
        builder.finish(sha)
    }

    /// Read a UniProt mapping table, CSV or TSV: accession in `uniprot` (ptmweave) or `Entry` (UniProt download), and
    /// the sequence in `sequence` or `Sequence`.
    pub fn read_table(path: &Path) -> Result<(SequenceStore, ReadReport), SeqError> {
        let (text, sha) = read_input(path)?;
        let mut builder = Builder::new(path);
        parse_table(&text, &mut builder)?;
        builder.finish(sha)
    }

    /// The canonical sequence of `accession`, or `None` if the input did not have it.
    pub fn get(&self, accession: &Accession) -> Option<&str> {
        self.sequences.get(accession).map(String::as_str)
    }

    /// Number of sequences.
    pub fn len(&self) -> usize {
        self.sequences.len()
    }

    /// True when there are no sequences.
    pub fn is_empty(&self) -> bool {
        self.sequences.is_empty()
    }

    /// Every (accession, sequence) pair, in accession order.
    pub fn iter(&self) -> impl Iterator<Item = (&Accession, &str)> {
        self.sequences.iter().map(|(a, s)| (a, s.as_str()))
    }

    /// SHA-256 of the input file, lower-case hex, for the manifest.
    pub fn source_sha256(&self) -> &str {
        &self.source_sha256
    }
}

/// The 20 standard one-letter amino acid codes.
const STANDARD: &str = "ACDEFGHIKLMNPQRSTVWY";

/// Read a whole input: its text and the SHA-256 of its bytes.
fn read_input(path: &Path) -> Result<(String, String), SeqError> {
    let bytes = std::fs::read(path).map_err(|source| SeqError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let sha: String = <sha2::Sha256 as sha2::Digest>::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let text = String::from_utf8(bytes).map_err(|_| SeqError::NotText {
        path: path.to_path_buf(),
    })?;
    Ok((text, sha))
}

/// A record that was kept: where it came from and its sequence.
struct Kept {
    line: usize,
    sequence: String,
}

/// Collects records, applies the rules and counts what is refused.
struct Builder<'a> {
    path: &'a Path,
    kept: BTreeMap<Accession, Kept>,
    report: ReadReport,
}

impl<'a> Builder<'a> {
    fn new(path: &'a Path) -> Self {
        Builder {
            path,
            kept: BTreeMap::new(),
            report: ReadReport::default(),
        }
    }

    /// Count one record, refused for `reason`.
    fn skip(&mut self, reason: &'static str) {
        self.report.read += 1;
        self.count(reason);
    }

    fn count(&mut self, reason: &'static str) {
        match self.report.skipped.iter_mut().find(|(r, _)| r == reason) {
            Some((_, n)) => *n += 1,
            None => self.report.skipped.push((reason.to_owned(), 1)),
        }
    }

    /// Offer one record: an accession and its raw sequence text, from `line`.
    fn offer(
        &mut self,
        accession: Result<Accession, &'static str>,
        raw: &str,
        line: usize,
    ) -> Result<(), SeqError> {
        let accession = match accession {
            Ok(accession) => accession,
            Err(reason) => {
                self.skip(reason);
                return Ok(());
            }
        };
        let sequence = match clean(raw) {
            Ok(sequence) => sequence,
            Err(reason) => {
                self.skip(reason);
                return Ok(());
            }
        };
        self.report.read += 1;
        if let Some(previous) = self.kept.get(&accession) {
            if previous.sequence == sequence {
                self.count("duplicate_identical");
                return Ok(());
            }
            let first_difference = previous
                .sequence
                .bytes()
                .zip(sequence.bytes())
                .position(|(a, b)| a != b)
                .unwrap_or_else(|| previous.sequence.len().min(sequence.len()))
                + 1;
            return Err(SeqError::Conflict {
                path: self.path.to_path_buf(),
                accession: accession.to_string(),
                first_line: previous.line,
                first_len: previous.sequence.len(),
                second_line: line,
                second_len: sequence.len(),
                first_difference,
            });
        }
        if sequence.bytes().any(|b| !STANDARD.as_bytes().contains(&b)) {
            self.report.nonstandard += 1;
        }
        self.kept.insert(accession, Kept { line, sequence });
        Ok(())
    }

    fn finish(self, sha: String) -> Result<(SequenceStore, ReadReport), SeqError> {
        if self.report.read == 0 {
            return Err(SeqError::NoRecords {
                path: self.path.to_path_buf(),
            });
        }
        let sequences = self
            .kept
            .into_iter()
            .map(|(accession, kept)| (accession, kept.sequence))
            .collect();
        Ok((
            SequenceStore {
                sequences,
                source_sha256: sha,
            },
            self.report,
        ))
    }
}

/// Upper-cased sequence, or the reason it is refused: empty, or with a character that is not a letter.
fn clean(raw: &str) -> Result<String, &'static str> {
    if raw.is_empty() {
        return Err("empty_sequence");
    }
    if !raw.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Err("non_letter");
    }
    Ok(raw.to_ascii_uppercase())
}

/// The reason code for an accession that does not parse.
fn accession_reason(error: IdError) -> &'static str {
    match error {
        IdError::Empty => "empty_accession",
        other => other.reason_code(),
    }
}

/// The accession of a FASTA header (text after `>`): `sp|ACC|NAME`, `tr|ACC|NAME` or a bare `ACC`.
fn header_accession(header: &str) -> Result<Accession, &'static str> {
    let token = header.split_whitespace().next().unwrap_or("");
    if token.is_empty() {
        return Err("bad_header");
    }
    let text = if token.contains('|') {
        match token.split('|').collect::<Vec<&str>>().as_slice() {
            [db, acc, name] if (*db == "sp" || *db == "tr") && !name.is_empty() => *acc,
            _ => return Err("bad_header"),
        }
    } else {
        token
    };
    Accession::parse(text).map_err(accession_reason)
}

/// FASTA: a `>` line starts a record; sequence lines are joined. Text before the first header is one record.
fn parse_fasta(text: &str, builder: &mut Builder<'_>) -> Result<(), SeqError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut current: Option<(Result<Accession, &'static str>, usize, String)> = None;
    for (index, line) in text.lines().enumerate() {
        let line_no = index + 1;
        if let Some(header) = line.strip_prefix('>') {
            if let Some((accession, line, raw)) = current.take() {
                builder.offer(accession, &raw, line)?;
            }
            current = Some((header_accession(header), line_no, String::new()));
            continue;
        }
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        match current.as_mut() {
            Some((_, _, raw)) => raw.push_str(line),
            None => current = Some((Err("no_header"), line_no, line.to_owned())),
        }
    }
    if let Some((accession, line, raw)) = current {
        builder.offer(accession, &raw, line)?;
    }
    Ok(())
}

/// Split one table line on `delim`; with `,`, double quotes group a field and `""` is a quote.
pub(crate) fn split_fields(line: &str, delim: char) -> Vec<String> {
    if delim == '\t' {
        return line.split('\t').map(|c| c.trim().to_owned()).collect();
    }
    let mut out = Vec::new();
    let mut cell = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                cell.push('"');
                chars.next();
            }
            '"' => quoted = !quoted,
            ',' if !quoted => out.push(std::mem::take(&mut cell).trim().to_owned()),
            _ => cell.push(c),
        }
    }
    out.push(cell.trim().to_owned());
    out
}

/// Index of the first header cell that is one of `names`.
fn find_column(header: &[String], names: &[&str]) -> Option<usize> {
    names
        .iter()
        .find_map(|name| header.iter().position(|h| h == name))
}

/// Mapping table: the first non-blank line is the header; each later line is one row.
fn parse_table(text: &str, builder: &mut Builder<'_>) -> Result<(), SeqError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = text
        .lines()
        .enumerate()
        .map(|(index, line)| (index + 1, line))
        .filter(|(_, line)| !line.trim().is_empty());
    let Some((_, header_line)) = lines.next() else {
        return Err(SeqError::NoRecords {
            path: builder.path.to_path_buf(),
        });
    };
    let delim = if header_line.contains('\t') {
        '\t'
    } else {
        ','
    };
    let header = split_fields(header_line, delim);
    let missing = |column: &'static str| SeqError::MissingColumn {
        path: builder.path.to_path_buf(),
        column,
        header: header.join(", "),
    };
    let acc_col = find_column(&header, &["uniprot", "Entry"]).ok_or_else(|| missing("uniprot"))?;
    let seq_col =
        find_column(&header, &["sequence", "Sequence"]).ok_or_else(|| missing("sequence"))?;
    for (line_no, line) in lines {
        let cells = split_fields(line, delim);
        if cells.len() != header.len() {
            builder.skip("bad_row");
            continue;
        }
        let accession = Accession::parse(&cells[acc_col]).map_err(accession_reason);
        builder.offer(accession, &cells[seq_col], line_no)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    use sha2::{Digest, Sha256};

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/seq")
            .join(name)
    }

    fn acc(text: &str) -> Accession {
        Accession::parse(text).expect("valid accession in a test")
    }

    fn skipped(report: &ReadReport, reason: &str) -> usize {
        report
            .skipped
            .iter()
            .find(|(r, _)| r == reason)
            .map_or(0, |(_, n)| *n)
    }

    fn write_temp(name: &str, bytes: &[u8]) -> (tempfile::TempDir, PathBuf) {
        let dir = tempfile::tempdir().expect("temp dir");
        let path = dir.path().join(name);
        std::fs::write(&path, bytes).expect("write temp file");
        (dir, path)
    }

    #[test]
    fn a_byte_order_mark_is_not_part_of_the_first_fasta_header() {
        let (_d, p) = write_temp("a.fasta", "\u{feff}>sp|Q0SEQ1|X_Y\nMKTAY\n".as_bytes());
        let (store, report) = SequenceStore::read_fasta(&p).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ1")), Some("MKTAY"));
        assert_eq!(skipped(&report, "no_header"), 0);
        assert_eq!(report.kept(), 1);
    }

    #[test]
    fn a_byte_order_mark_is_not_part_of_the_first_mapping_header() {
        let (_d, p) = write_temp(
            "a.csv",
            "\u{feff}uniprot,sequence\nQ0SEQ1,MKTAY\n".as_bytes(),
        );
        let (store, _) = SequenceStore::read_table(&p).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ1")), Some("MKTAY"));
    }

    #[test]
    fn csv_fields_group_on_quotes_and_double_quotes_are_literal_quotes() {
        assert_eq!(
            split_fields(r#"a,"b,c",d"#, ','),
            ["a", "b,c", "d"].map(String::from)
        );
        assert_eq!(
            split_fields(r#""say ""hi""",x"#, ','),
            [r#"say "hi""#, "x"].map(String::from)
        );
        // A quote inside an unquoted field only toggles grouping; a lone closing quote followed by text is not a pair.
        assert_eq!(split_fields(r#""a""#, ','), ["a".to_string()]);
        assert_eq!(split_fields(r#""""#, ','), [String::new()]);
    }

    #[test]
    fn fasta_keeps_sp_tr_and_bare_headers_with_multi_line_sequences() {
        let (store, _) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(
            store.get(&acc("Q0SEQ1")),
            Some("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT")
        );
        assert_eq!(
            store.get(&acc("Q0SEQ2")),
            Some("ACDEFGHIKLMNPQRSTVWY"),
            "tr| header"
        );
        assert_eq!(
            store.get(&acc("Q0SEQ3")),
            Some("MKVLAAGIV"),
            "bare header, lower case uppercased"
        );
        assert_eq!(store.get(&acc("Q0SEQ9")), Some("GSHMSLFNKRPQWIDTEVYAC"));
    }

    #[test]
    fn every_skipped_record_is_counted_with_its_reason() {
        let (store, report) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(report.read, 10);
        assert_eq!(store.len(), 5);
        assert_eq!(report.kept(), 5);
        assert_eq!(skipped(&report, "isoform_not_canonical"), 1);
        assert_eq!(skipped(&report, "empty_sequence"), 1);
        assert_eq!(skipped(&report, "bad_header"), 1);
        assert_eq!(skipped(&report, "non_letter"), 1);
        assert_eq!(skipped(&report, "duplicate_identical"), 1);
        assert_eq!(report.skipped.len(), 5, "no unexpected reasons");
        assert_eq!(report.read, report.kept() + 5);
    }

    #[test]
    fn isoform_two_is_refused_and_not_stored() {
        let (store, _) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ4")), None, "a missing entry is None");
    }

    #[test]
    fn non_standard_letters_are_kept_and_counted() {
        let (store, report) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ7")), Some("MKBXZAAJ"));
        assert_eq!(report.nonstandard, 1);
    }

    #[test]
    fn identical_duplicate_is_counted_once_and_kept_once() {
        let (store, report) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ1")).map(str::len), Some(44));
        assert_eq!(skipped(&report, "duplicate_identical"), 1);
    }

    #[test]
    fn duplicate_with_a_different_sequence_is_an_error_naming_both() {
        let err = SequenceStore::read_fasta(&fixture("conflict.fasta")).unwrap_err();
        match &err {
            SeqError::Conflict {
                accession,
                first_line,
                first_len,
                second_line,
                second_len,
                first_difference,
                ..
            } => {
                assert_eq!(accession, "Q0SEQ0");
                assert_eq!((*first_line, *first_len), (1, 22));
                assert_eq!((*second_line, *second_len), (3, 22));
                assert_eq!(*first_difference, 22);
            }
            other => panic!("expected a conflict, got {other:?}"),
        }
        let text = err.to_string();
        assert!(text.contains("Q0SEQ0"), "{text}");
        assert!(text.contains("line 1") && text.contains("line 3"), "{text}");
    }

    #[test]
    fn source_sha256_is_the_file_digest() {
        let path = fixture("invented.fasta");
        let (store, _) = SequenceStore::read_fasta(&path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let expected: String = Sha256::digest(&bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(store.source_sha256(), expected);
        assert_eq!(store.source_sha256().len(), 64);
    }

    #[test]
    fn missing_file_is_an_io_error_not_a_panic() {
        let err =
            SequenceStore::read_fasta(Path::new("/nonexistent/ptmlink/none.fasta")).unwrap_err();
        assert!(matches!(err, SeqError::Io { .. }), "{err:?}");
    }

    #[test]
    fn empty_and_non_text_inputs_are_errors() {
        let (_d, empty) = write_temp("empty.fasta", b"");
        assert!(matches!(
            SequenceStore::read_fasta(&empty),
            Err(SeqError::NoRecords { .. })
        ));
        let (_d2, binary) = write_temp("binary.fasta", &[0xff, 0xfe, 0x00, 0x41]);
        assert!(matches!(
            SequenceStore::read_fasta(&binary),
            Err(SeqError::NotText { .. })
        ));
    }

    #[test]
    fn text_before_the_first_header_is_counted_as_no_header() {
        let (_d, path) = write_temp(
            "headless.fasta",
            b"MKTAYIAK\n>sp|Q0SEQ1|FAKE1_HUMAN x\nMKTAYIAKQ\n",
        );
        let (store, report) = SequenceStore::read_fasta(&path).unwrap();
        assert_eq!(skipped(&report, "no_header"), 1);
        assert_eq!(report.read, 2);
        assert_eq!(store.len(), 1);
    }

    #[test]
    fn bare_gt_missing_name_and_empty_accession_are_refused_with_reasons() {
        let (_d, path) = write_temp(
            "bare.fasta",
            b">\nMKTAY\n>sp||NAME\nMKTAY\n>sp|Q0SEQ1|\nMKTAY\n",
        );
        let (store, report) = SequenceStore::read_fasta(&path).unwrap();
        assert_eq!(store.len(), 0);
        assert_eq!(
            skipped(&report, "bad_header"),
            2,
            "a bare > and a missing name"
        );
        assert_eq!(
            skipped(&report, "empty_accession"),
            1,
            "sp||NAME has no accession"
        );
    }

    #[test]
    fn ptmweave_csv_table_is_read_with_its_skips_counted() {
        let (store, report) = SequenceStore::read_table(&fixture("mapping_ptmweave.csv")).unwrap();
        assert_eq!(
            store.get(&acc("Q0SEQ1")),
            Some("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT")
        );
        assert_eq!(store.get(&acc("Q0SEQ4")), Some("PEPTIDE"));
        assert_eq!(report.read, 5);
        assert_eq!(store.len(), 3);
        assert_eq!(skipped(&report, "empty_sequence"), 1);
        assert_eq!(skipped(&report, "bad_row"), 1);
        assert_eq!(report.read, report.kept() + 2);
    }

    #[test]
    fn uniprot_download_tsv_is_read_by_its_own_column_names() {
        let (store, report) = SequenceStore::read_table(&fixture("uniprot_raw.tsv")).unwrap();
        assert_eq!(store.len(), 3);
        assert_eq!(report.read, 4);
        assert_eq!(skipped(&report, "empty_sequence"), 1);
        let (fasta, _) = SequenceStore::read_fasta(&fixture("invented.fasta")).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ1")), fasta.get(&acc("Q0SEQ1")));
    }

    #[test]
    fn table_without_a_sequence_column_is_an_error_naming_the_header() {
        let err = SequenceStore::read_table(&fixture("no_sequence.tsv")).unwrap_err();
        match err {
            SeqError::MissingColumn { column, header, .. } => {
                assert_eq!(column, "sequence");
                assert!(header.contains("uniprot"), "{header}");
            }
            other => panic!("expected MissingColumn, got {other:?}"),
        }
    }

    #[test]
    fn a_row_with_the_wrong_cell_count_is_bad_row() {
        let (store, report) = SequenceStore::read_table(&fixture("bad_row.tsv")).unwrap();
        assert!(store.is_empty());
        assert_eq!(report.read, 1);
        assert_eq!(skipped(&report, "bad_row"), 1);
    }

    #[test]
    fn csv_quoted_fields_keep_their_commas() {
        let (_d, path) = write_temp(
            "quoted.csv",
            b"uniprot,entry_name,gene,synonyms,sequence\nQ0SEQ1,FAKE1_HUMAN,FAKE1,\"A,B\",MKTAY\n",
        );
        let (store, report) = SequenceStore::read_table(&path).unwrap();
        assert_eq!(store.get(&acc("Q0SEQ1")), Some("MKTAY"));
        assert_eq!(report.read, 1);
    }

    proptest! {
        #[test]
        fn arbitrary_text_never_panics_and_is_always_accounted_for(text in "[ -~\n\t>|,\"]{0,300}") {
            let (_d, path) = write_temp("prop.fasta", text.as_bytes());
            if let Ok((store, report)) = SequenceStore::read_fasta(&path) {
                prop_assert_eq!(report.kept(), store.len());
            }
            let (_d2, table) = write_temp("prop.tsv", text.as_bytes());
            if let Ok((store, report)) = SequenceStore::read_table(&table) {
                prop_assert_eq!(report.kept(), store.len());
            }
        }
    }
}
