//! Identifiers: UniProt accessions and ptmweave site ids.
//!
//! Compared with ptmweave's `ids.py` (checked 2026-12-21, phase 2 review: PTM spellings and accession/`-N` handling
//! agree on every input tried), the parsers here are deliberately stricter, never looser: [`SiteId::parse`] validates
//! the accession (ptmweave's `parse_id` does not), requires a position in `1..=4294967295` (ptmweave accepts 0 and
//! larger values in `parse_id`), and accepts ASCII digits only (Python's `str.isdigit` accepts others).

use std::fmt;
use std::num::NonZeroU32;
use std::str::FromStr;

/// Why an identifier was refused.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum IdError {
    /// The identifier is empty.
    #[error("empty identifier")]
    Empty,
    /// Not a canonical UniProt accession.
    #[error("not a UniProt accession: '{text}'")]
    NotAccession {
        /// The text as given (trimmed).
        text: String,
    },
    /// An isoform other than `-1` (for a protein accession; a site on `-1` is [`IdError::IsoformOneNotAssumed`]).
    #[error("site on isoform {text}: its position is not on the canonical sequence")]
    IsoformNotCanonical {
        /// The text as given (trimmed).
        text: String,
    },
    /// A site on isoform `-1`. Since v0.2.0 `-1` is not assumed to be the canonical isoform: UniProt's canonical
    /// isoform can carry another number, so the position is not confirmed on the canonical sequence. Same reason
    /// code as [`IdError::IsoformNotCanonical`].
    #[error(
        "site on isoform {text}: -1 is not assumed canonical because UniProt's canonical isoform can carry another number; its position is not confirmed on the canonical sequence"
    )]
    IsoformOneNotAssumed {
        /// The text as given (trimmed).
        text: String,
    },
    /// Not the four `-`-separated parts of a site id.
    #[error("not a canonical ptmweave id: '{text}'")]
    SiteFormat {
        /// The text as given.
        text: String,
    },
    /// The residue is not one of the 20 one-letter amino acids.
    #[error("residue '{text}' is not a one-letter amino acid")]
    Residue {
        /// The residue as given.
        text: String,
    },
    /// The position is not made of ASCII digits.
    #[error("position '{text}' is not an integer")]
    PositionNotInteger {
        /// The position as given.
        text: String,
    },
    /// The position is zero.
    #[error("position 0 is not positive")]
    PositionNotPositive,
    /// The position does not fit in 32 bits.
    #[error("position '{text}' is larger than 4294967295")]
    PositionTooLarge {
        /// The position as given.
        text: String,
    },
    /// The PTM is not a canonical PTM name.
    #[error("PTM '{text}' is not known (see ptmweave.ids.PTM_ALIASES)")]
    UnknownPtm {
        /// The PTM as given.
        text: String,
    },
}

impl IdError {
    /// Stable machine-readable reason, for the `sites.csv` reason column. Never changes once released.
    pub fn reason_code(&self) -> &'static str {
        match self {
            IdError::Empty => "empty",
            IdError::NotAccession { .. } => "not_accession",
            IdError::IsoformNotCanonical { .. } | IdError::IsoformOneNotAssumed { .. } => {
                "isoform_not_canonical"
            }
            IdError::SiteFormat { .. } => "site_format",
            IdError::Residue { .. } => "residue",
            IdError::PositionNotInteger { .. } => "position_not_integer",
            IdError::PositionNotPositive => "position_not_positive",
            IdError::PositionTooLarge { .. } => "position_too_large",
            IdError::UnknownPtm { .. } => "ptm_unknown",
        }
    }
}

/// The one-letter amino acid codes, upper case.
const RESIDUES: &str = "ACDEFGHIKLMNPQRSTVWY";

/// True for the 20 one-letter amino acid codes (upper case).
pub fn is_residue(c: char) -> bool {
    RESIDUES.contains(c)
}

/// ptmweave's `PTM_ALIASES`: canonical name first, then every spelling the sources use (lower case).
const PTM_ALIASES: [(PtmKind, &str, &[&str]); 19] = [
    (
        PtmKind::Phospho,
        "phospho",
        &[
            "phospho",
            "phosphorylation",
            "p",
            "ph",
            "phosphorylated",
            "dephosphorylation",
        ],
    ),
    (
        PtmKind::Acetyl,
        "acetyl",
        &["acetyl", "acetylation", "ac", "deacetylation"],
    ),
    (
        PtmKind::Ubiquitin,
        "ubiquitin",
        &[
            "ubiquitin",
            "ubiquitination",
            "ubiquitylation",
            "ub",
            "ubi",
            "deubiquitination",
        ],
    ),
    (
        PtmKind::Sumo,
        "sumo",
        &["sumo", "sumoylation", "desumoylation"],
    ),
    (
        PtmKind::Methyl,
        "methyl",
        &["methyl", "methylation", "me", "demethylation"],
    ),
    (
        PtmKind::Glcnac,
        "glcnac",
        &[
            "glcnac",
            "o-glcnac",
            "o-glcnac glycosylation",
            "o-linked glycosylation",
        ],
    ),
    (
        PtmKind::Nglyco,
        "nglyco",
        &["nglyco", "n-linked glycosylation"],
    ),
    (
        PtmKind::Nitrosyl,
        "nitrosyl",
        &["nitrosyl", "nitrosylation", "s-nitrosylation"],
    ),
    (
        PtmKind::Palmitoyl,
        "palmitoyl",
        &["palmitoyl", "palmitoylation", "s-palmitoylation"],
    ),
    (
        PtmKind::Hydroxyl,
        "hydroxyl",
        &["hydroxyl", "hydroxylation"],
    ),
    (
        PtmKind::Succinyl,
        "succinyl",
        &["succinyl", "succinylation"],
    ),
    (
        PtmKind::Sulfation,
        "sulfation",
        &["sulfation", "sulfo", "sulfonation"],
    ),
    (
        PtmKind::Crotonyl,
        "crotonyl",
        &["crotonyl", "crotonylation"],
    ),
    (PtmKind::Malonyl, "malonyl", &["malonyl", "malonylation"]),
    (PtmKind::Neddyl, "neddyl", &["neddyl", "neddylation"]),
    (
        PtmKind::Citrullin,
        "citrullin",
        &["citrullin", "citrullination"],
    ),
    (
        PtmKind::Adpribosyl,
        "adpribosyl",
        &["adpribosyl", "adp-ribosylation"],
    ),
    (
        PtmKind::Carbonyl,
        "carbonyl",
        &["carbonyl", "carbonylation"],
    ),
    (
        PtmKind::Cleavage,
        "cleavage",
        &["cleavage", "proteolytic cleavage"],
    ),
];

/// True for a canonical UniProt accession (format only; no mapping table).
fn is_accession(text: &str) -> bool {
    let b = text.as_bytes();
    let upper_alnum = |c: u8| c.is_ascii_uppercase() || c.is_ascii_digit();
    // [OPQ][0-9][A-Z0-9]{3}[0-9]
    if b.len() == 6
        && matches!(b[0], b'O'..=b'Q')
        && b[1].is_ascii_digit()
        && b[2..5].iter().all(|&c| upper_alnum(c))
        && b[5].is_ascii_digit()
    {
        return true;
    }
    // [A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}
    if (b.len() == 6 || b.len() == 10)
        && b[0].is_ascii_uppercase()
        && !matches!(b[0], b'O'..=b'Q')
        && b[1].is_ascii_digit()
    {
        return b[2..].chunks(4).all(|g| {
            g.len() == 4
                && g[0].is_ascii_uppercase()
                && upper_alnum(g[1])
                && upper_alnum(g[2])
                && g[3].is_ascii_digit()
        });
    }
    false
}

/// A post-translational modification kind, as ptmweave names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PtmKind {
    /// `phospho`.
    Phospho,
    /// `acetyl`.
    Acetyl,
    /// `ubiquitin`.
    Ubiquitin,
    /// `sumo`.
    Sumo,
    /// `methyl`.
    Methyl,
    /// `glcnac`.
    Glcnac,
    /// `nglyco`.
    Nglyco,
    /// `nitrosyl`.
    Nitrosyl,
    /// `palmitoyl`.
    Palmitoyl,
    /// `hydroxyl`.
    Hydroxyl,
    /// `succinyl`.
    Succinyl,
    /// `sulfation`.
    Sulfation,
    /// `crotonyl`.
    Crotonyl,
    /// `malonyl`.
    Malonyl,
    /// `neddyl`.
    Neddyl,
    /// `citrullin`.
    Citrullin,
    /// `adpribosyl`.
    Adpribosyl,
    /// `carbonyl`.
    Carbonyl,
    /// `cleavage`.
    Cleavage,
}

impl PtmKind {
    /// Every kind, in ptmweave's order.
    pub const ALL: [PtmKind; 19] = [
        PtmKind::Phospho,
        PtmKind::Acetyl,
        PtmKind::Ubiquitin,
        PtmKind::Sumo,
        PtmKind::Methyl,
        PtmKind::Glcnac,
        PtmKind::Nglyco,
        PtmKind::Nitrosyl,
        PtmKind::Palmitoyl,
        PtmKind::Hydroxyl,
        PtmKind::Succinyl,
        PtmKind::Sulfation,
        PtmKind::Crotonyl,
        PtmKind::Malonyl,
        PtmKind::Neddyl,
        PtmKind::Citrullin,
        PtmKind::Adpribosyl,
        PtmKind::Carbonyl,
        PtmKind::Cleavage,
    ];

    /// The canonical name used in site ids.
    pub fn as_str(self) -> &'static str {
        self.row().1
    }

    /// The kind for a canonical name (exact, lower case), as used in site ids.
    pub fn from_canonical(text: &str) -> Option<PtmKind> {
        PTM_ALIASES
            .iter()
            .find(|row| row.1 == text)
            .map(|row| row.0)
    }

    /// The kind for any spelling a source uses (any case, surrounding whitespace ignored).
    pub fn from_spelling(text: &str) -> Option<PtmKind> {
        let lower = text.trim().to_lowercase();
        PTM_ALIASES
            .iter()
            .find(|row| row.2.contains(&lower.as_str()))
            .map(|row| row.0)
    }

    /// Every spelling accepted for this kind, lower case, the canonical name included.
    pub fn spellings(self) -> &'static [&'static str] {
        self.row().2
    }

    fn row(self) -> (PtmKind, &'static str, &'static [&'static str]) {
        PTM_ALIASES
            .iter()
            .copied()
            .find(|row| row.0 == self)
            .expect("every kind has a row in PTM_ALIASES")
    }
}

impl fmt::Display for PtmKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// A canonical UniProt accession such as `P04637`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Accession(String);

impl Accession {
    /// Parse the accession of a protein **sequence** (a FASTA record, a row of a sequence table). Surrounding whitespace
    /// is ignored; the isoform suffix `-1` is accepted and stripped; any other isoform is refused, because its
    /// sequence is not the canonical one.
    ///
    /// For a protein **id in a list** (an expression list, a network or edge list, a curated pair's kinase) use
    /// [`Accession::parse_protein`], which follows ptmweave's id rules; for the accession of a **site** use
    /// [`Accession::parse_site`].
    pub fn parse(text: &str) -> Result<Accession, IdError> {
        let text = text.trim();
        if text.is_empty() {
            return Err(IdError::Empty);
        }
        if let Some((acc, iso)) = text.rsplit_once('-') {
            if !iso.is_empty() && iso.bytes().all(|c| c.is_ascii_digit()) && is_accession(acc) {
                return if iso == "1" {
                    Ok(Accession(acc.to_string()))
                } else {
                    Err(IdError::IsoformNotCanonical {
                        text: text.to_string(),
                    })
                };
            }
        }
        if is_accession(text) {
            Ok(Accession(text.to_string()))
        } else {
            Err(IdError::NotAccession {
                text: text.to_string(),
            })
        }
    }

    /// Parse a protein **id in a list** as ptmweave's id rules do (`schema/id-rules-v1.json`, `isoform`, ptmweave
    /// 0.4.0): a protein `ACC-n`, whatever `n`, is the protein `ACC` (owner decision 2026-12-24). Used for expression
    /// lists, the ids of ptmweave networks and generic edge lists, and the kinase of a curated pair, where no
    /// sequence is read. Surrounding whitespace is ignored. Sequences keep [`Accession::parse`], sites
    /// [`Accession::parse_site`].
    pub fn parse_protein(text: &str) -> Result<Accession, IdError> {
        let text = text.trim();
        if let Some((acc, iso)) = text.rsplit_once('-') {
            if !iso.is_empty() && iso.bytes().all(|c| c.is_ascii_digit()) && is_accession(acc) {
                return Ok(Accession(acc.to_string()));
            }
        }
        Accession::parse(text)
    }

    /// Parse the accession of a **site** (a `uniprot` cell of a sites table, the accession part of a site id).
    ///
    /// As [`Accession::parse`], except that `ACC-1` is refused too, with reason `isoform_not_canonical` (owner
    /// decision 2026-12-22, v0.2.0, breaking for callers that relied on `-1`): UniProt's canonical isoform can
    /// carry another number than 1, so the position of a site on `-1` is not confirmed on the canonical sequence
    /// (98 of 184 `-1` sites of PXD054441 point at a wrong or unconfirmed position).
    pub fn parse_site(text: &str) -> Result<Accession, IdError> {
        let text = text.trim();
        if let Some((acc, "1")) = text.rsplit_once('-') {
            if is_accession(acc) {
                return Err(IdError::IsoformOneNotAssumed {
                    text: text.to_string(),
                });
            }
        }
        Accession::parse(text)
    }

    /// The accession text.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl fmt::Display for Accession {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl FromStr for Accession {
    type Err = IdError;
    fn from_str(s: &str) -> Result<Self, IdError> {
        Accession::parse(s)
    }
}

/// A site id `UNIPROT-RESIDUE-POSITION-PTM`, e.g. `P04637-S-15-phospho`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SiteId {
    accession: Accession,
    residue: char,
    position: NonZeroU32,
    ptm: PtmKind,
}

impl SiteId {
    /// Build a site id; the residue must be a one-letter amino acid and the position at least 1.
    pub fn new(
        accession: Accession,
        residue: char,
        position: u32,
        ptm: PtmKind,
    ) -> Result<SiteId, IdError> {
        if !is_residue(residue) {
            return Err(IdError::Residue {
                text: residue.to_string(),
            });
        }
        let position = NonZeroU32::new(position).ok_or(IdError::PositionNotPositive)?;
        Ok(SiteId {
            accession,
            residue,
            position,
            ptm,
        })
    }

    /// Parse a canonical site id. Only canonical PTM names are accepted here; use [`PtmKind::from_spelling`] for
    /// source spellings.
    pub fn parse(text: &str) -> Result<SiteId, IdError> {
        let parts: Vec<&str> = text.split('-').collect();
        let [acc, residue, position, ptm] = parts.as_slice() else {
            // `ACC-N-RES-POS-PTM`: a site on a numbered isoform (see `Accession::parse_site`).
            if let [acc, iso, _, _, _] = parts.as_slice() {
                if is_accession(acc) && !iso.is_empty() && iso.bytes().all(|c| c.is_ascii_digit()) {
                    Accession::parse_site(&format!("{acc}-{iso}"))?;
                }
            }
            return Err(IdError::SiteFormat {
                text: text.to_string(),
            });
        };
        let accession = Accession::parse_site(acc)?;
        let mut letters = residue.chars();
        let residue = match (letters.next(), letters.next()) {
            (Some(c), None) if is_residue(c) => c,
            _ => {
                return Err(IdError::Residue {
                    text: residue.to_string(),
                });
            }
        };
        if position.is_empty() || !position.bytes().all(|c| c.is_ascii_digit()) {
            return Err(IdError::PositionNotInteger {
                text: position.to_string(),
            });
        }
        let number = position
            .parse::<u32>()
            .map_err(|_| IdError::PositionTooLarge {
                text: position.to_string(),
            })?;
        let ptm = PtmKind::from_canonical(ptm).ok_or_else(|| IdError::UnknownPtm {
            text: ptm.to_string(),
        })?;
        SiteId::new(accession, residue, number, ptm)
    }

    /// The protein.
    pub fn accession(&self) -> &Accession {
        &self.accession
    }

    /// The one-letter residue.
    pub fn residue(&self) -> char {
        self.residue
    }

    /// The 1-based position.
    pub fn position(&self) -> u32 {
        self.position.get()
    }

    /// The modification.
    pub fn ptm(&self) -> PtmKind {
        self.ptm
    }
}

impl fmt::Display for SiteId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}-{}-{}-{}",
            self.accession, self.residue, self.position, self.ptm
        )
    }
}

impl FromStr for SiteId {
    type Err = IdError;
    fn from_str(s: &str) -> Result<Self, IdError> {
        SiteId::parse(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn acc(text: &str) -> Accession {
        Accession::parse(text).expect("valid accession in a test")
    }

    #[test]
    fn accessions_in_both_canonical_shapes_parse() {
        assert_eq!(acc("P04637").as_str(), "P04637");
        assert_eq!(acc("Q9ZZB2").as_str(), "Q9ZZB2");
        assert_eq!(acc("P00000").as_str(), "P00000");
        assert_eq!(acc("A0A024R161").as_str(), "A0A024R161");
        assert_eq!(acc("  P04637  ").as_str(), "P04637");
    }

    #[test]
    fn protein_isoform_one_is_stripped_and_others_are_refused() {
        assert_eq!(acc("P04637-1"), acc("P04637"));
        assert_eq!(
            Accession::parse("P04637-2"),
            Err(IdError::IsoformNotCanonical {
                text: "P04637-2".into()
            })
        );
        assert_eq!(
            Accession::parse("P04637-01").unwrap_err().reason_code(),
            "isoform_not_canonical"
        );
        assert_eq!(
            Accession::parse("P04637-2").unwrap_err().to_string(),
            "site on isoform P04637-2: its position is not on the canonical sequence"
        );
    }

    #[test]
    fn site_accession_refuses_isoform_one_with_the_isoform_reason() {
        let err = Accession::parse_site("P04637-1").unwrap_err();
        assert_eq!(
            err,
            IdError::IsoformOneNotAssumed {
                text: "P04637-1".into()
            }
        );
        assert_eq!(err.reason_code(), "isoform_not_canonical");
        let msg = err.to_string();
        assert!(msg.contains("-1 is not assumed canonical"), "{msg}");
        assert!(
            msg.contains("not confirmed on the canonical sequence"),
            "{msg}"
        );
        assert_eq!(
            Accession::parse_site("  P04637-1 ")
                .unwrap_err()
                .reason_code(),
            "isoform_not_canonical"
        );
        // -2 and -01 are still refused, a plain accession is still accepted.
        assert_eq!(
            Accession::parse_site("P04637-2").unwrap_err().reason_code(),
            "isoform_not_canonical"
        );
        assert_eq!(
            Accession::parse_site("P04637-01")
                .unwrap_err()
                .reason_code(),
            "isoform_not_canonical"
        );
        assert_eq!(Accession::parse_site("P04637"), Ok(acc("P04637")));
        // Not an accession stays not_accession.
        assert_eq!(
            Accession::parse_site("SB2-1").unwrap_err().reason_code(),
            "not_accession"
        );
        // A protein accession keeps the old rule.
        assert_eq!(acc("P04637-1"), acc("P04637"));
    }

    #[test]
    fn site_ids_on_isoform_one_are_refused() {
        for text in ["P04637-1-S-15-phospho", "Q9ZZB2-1-T-7-phospho"] {
            let err = SiteId::parse(text).unwrap_err();
            assert_eq!(err.reason_code(), "isoform_not_canonical", "{text}");
        }
    }

    #[test]
    fn malformed_accessions_are_refused_with_reasons() {
        assert_eq!(Accession::parse(""), Err(IdError::Empty));
        assert_eq!(Accession::parse("   "), Err(IdError::Empty));
        assert_eq!(
            Accession::parse("").unwrap_err().to_string(),
            "empty identifier"
        );
        for bad in [
            "p04637",
            "P0463",
            "P04637x",
            "O1234",
            "SB2",
            "P04637-",
            "P04637-x",
            "P04637-1-2",
            "B2RX1-",
        ] {
            let err = Accession::parse(bad).unwrap_err();
            assert_eq!(err.reason_code(), "not_accession", "{bad}");
        }
        assert_eq!(
            Accession::parse("SB2").unwrap_err().to_string(),
            "not a UniProt accession: 'SB2'"
        );
    }

    #[test]
    fn site_ids_parse_and_format() {
        let site: SiteId = "P04637-S-15-phospho".parse().unwrap();
        assert_eq!(site.accession().as_str(), "P04637");
        assert_eq!(site.residue(), 'S');
        assert_eq!(site.position(), 15);
        assert_eq!(site.ptm(), PtmKind::Phospho);
        assert_eq!(site.to_string(), "P04637-S-15-phospho");
        let other = SiteId::parse("Q9ZZB2-S-10-phospho").unwrap();
        assert_eq!(other.to_string(), "Q9ZZB2-S-10-phospho");
    }

    #[test]
    fn site_ids_with_a_protein_or_bad_shape_are_refused() {
        assert_eq!(
            SiteId::parse("Q9ZZB2").unwrap_err().to_string(),
            "not a canonical ptmweave id: 'Q9ZZB2'"
        );
        assert_eq!(
            SiteId::parse("Q9ZZB2").unwrap_err().reason_code(),
            "site_format"
        );
    }

    #[test]
    fn site_ids_on_other_isoforms_report_the_isoform_reason() {
        assert_eq!(
            SiteId::parse("P04637-2-S-15-phospho"),
            Err(IdError::IsoformNotCanonical {
                text: "P04637-2".into()
            })
        );
        for text in ["P04637-01-S-15-phospho", "Q9ZZB2-12-T-7-phospho"] {
            let err = SiteId::parse(text).unwrap_err();
            assert_eq!(err.reason_code(), "isoform_not_canonical", "{text}");
        }
        // Not an isoform site id: the shape stays the reason.
        for text in [
            "SB2-2-S-15-phospho",
            "P04637-x-S-15-phospho",
            "P04637-2-S-15",
            "P04637-2-3-S-15-phospho",
        ] {
            let err = SiteId::parse(text).unwrap_err();
            assert_ne!(err.reason_code(), "isoform_not_canonical", "{text}");
        }
    }

    #[test]
    fn site_parts_are_checked_in_ptmweave_order() {
        let err = SiteId::parse("Q9ZZB2-S-x-phospho").unwrap_err();
        assert_eq!(err.to_string(), "position 'x' is not an integer");
        assert_eq!(err.reason_code(), "position_not_integer");
        assert_eq!(
            SiteId::parse("P04637-Ser-15-phospho")
                .unwrap_err()
                .to_string(),
            "residue 'Ser' is not a one-letter amino acid"
        );
        assert_eq!(
            SiteId::parse("P04637-B-15-phospho")
                .unwrap_err()
                .reason_code(),
            "residue"
        );
        assert_eq!(
            SiteId::parse("P04637-s-15-phospho")
                .unwrap_err()
                .reason_code(),
            "residue"
        );
        assert_eq!(
            SiteId::parse("P04637-S-0-phospho").unwrap_err().to_string(),
            "position 0 is not positive"
        );
        assert_eq!(
            SiteId::parse("P04637-S--1-phospho")
                .unwrap_err()
                .reason_code(),
            "site_format"
        );
        assert_eq!(
            SiteId::parse("P04637-S-+1-phospho")
                .unwrap_err()
                .reason_code(),
            "position_not_integer"
        );
        assert_eq!(
            SiteId::parse("P04637-S--phospho")
                .unwrap_err()
                .reason_code(),
            "position_not_integer"
        );
        assert_eq!(
            SiteId::parse("P04637-S-4294967296-phospho")
                .unwrap_err()
                .reason_code(),
            "position_too_large"
        );
        assert_eq!(
            SiteId::parse("P04637-S-15-glowing")
                .unwrap_err()
                .to_string(),
            "PTM 'glowing' is not known (see ptmweave.ids.PTM_ALIASES)"
        );
        assert_eq!(
            SiteId::parse("P04637-S-15-phosphorylation")
                .unwrap_err()
                .reason_code(),
            "ptm_unknown"
        );
        assert_eq!(
            SiteId::parse("-S-15-phospho").unwrap_err().reason_code(),
            "empty"
        );
    }

    #[test]
    fn leading_zeros_are_read_and_formatted_canonically() {
        assert_eq!(
            SiteId::parse("P04637-S-015-phospho").unwrap().to_string(),
            "P04637-S-15-phospho"
        );
    }

    #[test]
    fn ptm_spellings_from_ptmweave_resolve() {
        assert_eq!(
            PtmKind::from_spelling("Phosphorylation"),
            Some(PtmKind::Phospho)
        );
        assert_eq!(PtmKind::from_spelling("phospho"), Some(PtmKind::Phospho));
        assert_eq!(PtmKind::from_spelling("  p "), Some(PtmKind::Phospho));
        assert_eq!(
            PtmKind::from_spelling("dephosphorylation"),
            Some(PtmKind::Phospho)
        );
        assert_eq!(PtmKind::from_spelling("SUMOylation"), Some(PtmKind::Sumo));
        assert_eq!(
            PtmKind::from_spelling("N-linked Glycosylation"),
            Some(PtmKind::Nglyco)
        );
        assert_eq!(PtmKind::from_spelling("O-GlcNAc"), Some(PtmKind::Glcnac));
        assert_eq!(PtmKind::from_spelling("ub"), Some(PtmKind::Ubiquitin));
        assert_eq!(
            PtmKind::from_spelling("S-nitrosylation"),
            Some(PtmKind::Nitrosyl)
        );
        assert_eq!(PtmKind::from_spelling("glowing"), None);
        assert_eq!(PtmKind::from_spelling(""), None);
        assert_eq!(PtmKind::from_canonical("phospho"), Some(PtmKind::Phospho));
        assert_eq!(PtmKind::from_canonical("Phospho"), None);
        assert_eq!(PtmKind::from_canonical("Phosphorylation"), None);
    }

    #[test]
    fn there_are_nineteen_kinds_with_their_canonical_names() {
        assert_eq!(PtmKind::ALL.len(), 19);
        let names: Vec<&str> = PtmKind::ALL.iter().map(|k| k.as_str()).collect();
        assert_eq!(
            names,
            [
                "phospho",
                "acetyl",
                "ubiquitin",
                "sumo",
                "methyl",
                "glcnac",
                "nglyco",
                "nitrosyl",
                "palmitoyl",
                "hydroxyl",
                "succinyl",
                "sulfation",
                "crotonyl",
                "malonyl",
                "neddyl",
                "citrullin",
                "adpribosyl",
                "carbonyl",
                "cleavage",
            ]
        );
    }

    #[test]
    fn residues_are_the_twenty_amino_acids() {
        for c in "ACDEFGHIKLMNPQRSTVWY".chars() {
            assert!(is_residue(c), "{c}");
        }
        for c in "BJOUXZacdb1 -".chars() {
            assert!(!is_residue(c), "{c}");
        }
    }

    #[test]
    fn reason_codes_are_stable_and_distinct() {
        let all = [
            (IdError::Empty, "empty"),
            (
                IdError::NotAccession {
                    text: String::new(),
                },
                "not_accession",
            ),
            (
                IdError::IsoformNotCanonical {
                    text: String::new(),
                },
                "isoform_not_canonical",
            ),
            (
                IdError::SiteFormat {
                    text: String::new(),
                },
                "site_format",
            ),
            (
                IdError::Residue {
                    text: String::new(),
                },
                "residue",
            ),
            (
                IdError::PositionNotInteger {
                    text: String::new(),
                },
                "position_not_integer",
            ),
            (IdError::PositionNotPositive, "position_not_positive"),
            (
                IdError::PositionTooLarge {
                    text: String::new(),
                },
                "position_too_large",
            ),
            (
                IdError::UnknownPtm {
                    text: String::new(),
                },
                "ptm_unknown",
            ),
        ];
        // The `-1` variant shares the reason code of the other isoforms on purpose.
        assert_eq!(
            IdError::IsoformOneNotAssumed {
                text: String::new()
            }
            .reason_code(),
            "isoform_not_canonical"
        );
        let mut codes: Vec<&str> = all
            .iter()
            .map(|(e, want)| {
                assert_eq!(e.reason_code(), *want);
                *want
            })
            .collect();
        codes.sort_unstable();
        codes.dedup();
        assert_eq!(codes.len(), all.len());
    }

    #[test]
    fn site_new_checks_residue_and_position() {
        let a = acc("P04637");
        assert!(SiteId::new(a.clone(), 'S', 15, PtmKind::Phospho).is_ok());
        assert_eq!(
            SiteId::new(a.clone(), 'B', 15, PtmKind::Phospho)
                .unwrap_err()
                .reason_code(),
            "residue"
        );
        assert_eq!(
            SiteId::new(a, 'S', 0, PtmKind::Phospho)
                .unwrap_err()
                .reason_code(),
            "position_not_positive"
        );
    }

    fn accession_text() -> impl Strategy<Value = String> {
        proptest::string::string_regex(
            "[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}",
        )
        .expect("valid pattern")
    }

    proptest! {
        #[test]
        fn valid_site_ids_round_trip(
            a in accession_text(),
            residue in proptest::sample::select("ACDEFGHIKLMNPQRSTVWY".chars().collect::<Vec<char>>()),
            position in 1u32..=u32::MAX,
            ptm in proptest::sample::select(PtmKind::ALL.to_vec()),
        ) {
            let id = SiteId::new(Accession::parse(&a).unwrap(), residue, position, ptm).unwrap();
            let text = id.to_string();
            prop_assert_eq!(SiteId::parse(&text), Ok(id.clone()));
            prop_assert_eq!(text.parse::<SiteId>().unwrap().to_string(), text);
        }

        #[test]
        fn valid_accessions_round_trip_and_strip_isoform_one(a in accession_text()) {
            let parsed = Accession::parse(&a).unwrap();
            prop_assert_eq!(Accession::parse(parsed.as_str()), Ok(parsed.clone()));
            prop_assert_eq!(Accession::parse(&format!("{a}-1")), Ok(parsed.clone()));
            prop_assert_eq!(Accession::parse_site(&a), Ok(parsed));
        }

        #[test]
        fn site_isoform_one_is_always_refused(a in accession_text()) {
            let err = Accession::parse_site(&format!("{a}-1")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
            let err = SiteId::parse(&format!("{a}-1-S-15-phospho")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
            let err = Accession::parse_site(&format!("{a}-2")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
        }

        #[test]
        fn other_isoforms_are_always_refused(a in accession_text(), n in 2u32..1000) {
            let err = Accession::parse(&format!("{a}-{n}")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
            let err = SiteId::parse(&format!("{a}-{n}-S-15-phospho")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
        }

        #[test]
        fn a_protein_id_on_any_isoform_is_its_protein(a in accession_text(), n in 0u32..1000) {
            let parsed = Accession::parse(&a).unwrap();
            prop_assert_eq!(Accession::parse_protein(&format!("{a}-{n}")), Ok(parsed.clone()));
            prop_assert_eq!(Accession::parse_protein(&format!(" {a}-0{n} ")), Ok(parsed.clone()));
            prop_assert_eq!(Accession::parse_protein(&a), Ok(parsed));
            let err = Accession::parse_protein(&format!("{a}-{n}x")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "not_accession");
        }

        #[test]
        fn every_spelling_of_a_kind_resolves_to_it(kind in proptest::sample::select(PtmKind::ALL.to_vec())) {
            for spelling in kind.spellings() {
                prop_assert_eq!(PtmKind::from_spelling(spelling), Some(kind));
                prop_assert_eq!(PtmKind::from_spelling(&spelling.to_uppercase()), Some(kind));
            }
        }

        #[test]
        fn arbitrary_text_never_panics(text in any::<String>()) {
            if let Err(e) = Accession::parse(&text) { prop_assert!(!e.reason_code().is_empty()); }
            if let Err(e) = SiteId::parse(&text) { prop_assert!(!e.reason_code().is_empty()); }
            let _ = PtmKind::from_spelling(&text);
            let _ = PtmKind::from_canonical(&text);
        }

        #[test]
        fn hyphenated_junk_never_panics(text in "[A-Za-z0-9 -]{0,40}") {
            let _ = Accession::parse(&text);
            let _ = SiteId::parse(&text);
        }
    }
}
