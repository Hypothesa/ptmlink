//! `ptmlink inspect`: what a sites file contains and what would not be scored, with the reasons.

use crate::args::InspectArgs;
use crate::util::{Fail, fail};
use ptmlink::pipeline::read_sequences;
use ptmlink::seq::ReadReport;
use ptmlink::sites::{self, SiteOptions, SiteStatus, SiteTable};
use std::fmt::Write as _;

/// The sites reasons that need the user to do something, with a sentence for the line of the report.
/// Reason codes are those of `ptmlink::sites` (stable); an unknown code is printed as it is.
fn reason_note(code: &str) -> &'static str {
    match code {
        "no_sequence" => "no sequence was given for this protein (pass --sequences)",
        "unknown_protein" => "the protein is not in the sequences",
        "residue_mismatch" => "the residue is not at that position in the sequence",
        "position_beyond_sequence" => "the position is past the end of the sequence",
        "not_phospho" => {
            "the modification is not phosphorylation (ptmlink scores phosphorylation only)"
        }
        "residue_not_STY" => "the residue is not Ser, Thr or Tyr",
        "duplicate_site_id" => "the same site appeared earlier; the first row is kept",
        "isoform_not_canonical" => "the site is on an isoform; only canonical sequences are used",
        "position_not_integer" => "the position is not a whole number",
        "ptm_unknown" => "the modification name is not known",
        "ptm_missing" => "the ptm cell is empty",
        "bad_row" => "the row does not have as many cells as the header",
        _ => "",
    }
}

/// The report as text. Pure: the same inputs give the same text.
pub fn render(
    sites_path: &str,
    table: &SiteTable,
    sequences: Option<(&str, &ReadReport)>,
) -> String {
    let r = &table.report;
    let mut s = String::new();
    let _ = writeln!(s, "sites file: {sites_path}");
    let _ = writeln!(s, "  sha256: {}", table.source_sha256);
    let _ = writeln!(s, "  columns read as: {:?}", r.shape);
    if r.ptm_assumed {
        let _ = writeln!(s, "  no ptm column: every row is taken as phosphorylation");
    }
    if let Some((path, rep)) = sequences {
        let _ = writeln!(s, "sequences file: {path}");
        let _ = writeln!(
            s,
            "  records read {}, kept {}, not kept {}",
            rep.read,
            rep.kept(),
            rep.read - rep.kept()
        );
        for (reason, n) in &rep.skipped {
            let _ = writeln!(s, "    not kept: {n:>6}  {reason}");
        }
        if rep.nonstandard > 0 {
            let _ = writeln!(
                s,
                "  kept with a non-standard letter (counted, not removed): {}",
                rep.nonstandard
            );
        }
    }
    let _ = writeln!(s, "rows: {} read", r.input_rows);
    let _ = writeln!(s, "  would be scored: {:>6}", r.used);
    let _ = writeln!(s, "  would not be scored: {:>6}", r.unused_total());
    if !r.unused.is_empty() {
        let _ = writeln!(
            s,
            "Nothing is dropped silently: each row that would not be scored is counted here with its reason and is listed in sites.csv by `ptmlink score`."
        );
    }
    for (reason, n) in &r.unused {
        let note = reason_note(reason);
        if note.is_empty() {
            let _ = writeln!(s, "    {n:>6}  {reason}");
        } else {
            let _ = writeln!(s, "    {n:>6}  {reason}: {note}");
        }
        let first = table.records.iter().find_map(|rec| match &rec.status {
            SiteStatus::Unused { reason: r2, detail } if r2 == reason => {
                Some((rec.input_row, detail))
            }
            _ => None,
        });
        if let Some((row, detail)) = first {
            let _ = writeln!(s, "            first: row {row}: {detail}");
        }
    }
    s
}

/// Run `inspect`; the report goes to stdout.
pub fn run(a: &InspectArgs) -> Result<(), Fail> {
    let seqs = match &a.sequences {
        Some(p) => Some((p, read_sequences(p)?)),
        None => None,
    };
    let table = sites::read(
        &a.sites,
        seqs.as_ref().map(|(_, (s, _))| s),
        &SiteOptions::default(),
    )
    .map_err(|e| {
        fail(e).hint(
            "a sites table has uniprot, residue, position (and ptm), or site_id, or window columns",
        )
    })?;
    let seq_view = seqs
        .as_ref()
        .map(|(p, (_, rep))| (p.display().to_string(), rep));
    let text = render(
        &a.sites.display().to_string(),
        &table,
        seq_view.as_ref().map(|(p, r)| (p.as_str(), *r)),
    );
    crate::util::out(&text)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn fixtures() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
    }

    #[test]
    fn the_report_counts_every_reason_and_adds_up() {
        let seq = fixtures().join("seq/invented.fasta");
        let (store, rep) = ptmlink::seq::SequenceStore::read_fasta(&seq).unwrap();
        let table = sites::read(
            &fixtures().join("sites/shape1.csv"),
            Some(&store),
            &SiteOptions::default(),
        )
        .unwrap();
        let text = render("shape1.csv", &table, Some(("invented.fasta", &rep)));
        assert!(text.contains("Nothing is dropped silently"));
        assert!(text.contains(&format!("would be scored: {:>6}", table.report.used)));
        assert!(text.contains("residue_mismatch"));
        assert!(text.contains("first: row"));
        let total: usize = table.report.used + table.report.unused_total();
        assert_eq!(total, table.report.input_rows);
        for (reason, n) in &table.report.unused {
            assert!(text.contains(&format!("{n:>6}  {reason}")), "{reason}");
        }
        assert!(text.contains("records read"));
    }

    #[test]
    fn without_sequences_rows_say_so() {
        let table = sites::read(
            &fixtures().join("sites/shape1.csv"),
            None,
            &SiteOptions::default(),
        )
        .unwrap();
        let text = render("shape1.csv", &table, None);
        assert!(text.contains("no_sequence"));
        assert!(text.contains("pass --sequences"));
        assert!(!text.contains("sequences file"));
    }
}
