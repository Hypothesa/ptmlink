//! ptmlink's id rules (`src/ids.rs`) against ptmweave's published ones.
//!
//! The rules are a copy of ptmweave's `schema/id-rules-v1.json` (`tests/fixtures/ptmweave/`; its source, tag and
//! sha256 are in `tests/fixtures/README.md`). Each rule of the file is checked on fixed cases and on generated ids,
//! by running the file's own patterns next to ptmlink's parsers.
//!
//! Two rules of ptmlink are stricter than the file's patterns, and each is checked by name, not skipped:
//!
//! * a site's **position is at least 1**: the pattern allows `0`, but ptmweave refuses a position below 1 when it maps
//!   a site (`src/ptmweave/ids.py`, `Resolver.site`, read at v0.4.0 on 2026-12-24), as ptmlink does;
//! * a site's **position fits in 32 bits** (at most 4,294,967,295; `position_too_large` above): the pattern has no
//!   bound and ptmweave's Python integers have none, but no protein is that long.
//!
//! Protein ids follow the file's `isoform` rule through [`Accession::parse_protein`] (owner decision 2026-12-24); the
//! accession of a protein **sequence** keeps [`Accession::parse`], which refuses `ACC-n` for `n >= 2` because that
//! sequence is not the canonical one. The file has no rule for sequences.

use std::collections::{BTreeMap, BTreeSet};

use proptest::prelude::*;
use ptmlink::ids::{Accession, PtmKind, SiteId, is_residue};
use regex::Regex;
use serde_json::Value;

const RULES: &str = include_str!("fixtures/ptmweave/id-rules-v1.json");

fn rules() -> Value {
    serde_json::from_str(RULES).expect("the copy of ptmweave's id rules is JSON")
}

fn pattern(key: &str) -> String {
    rules()[key]["pattern"]
        .as_str()
        .unwrap_or_else(|| panic!("{key}.pattern"))
        .to_string()
}

fn re(key: &str) -> Regex {
    Regex::new(&pattern(key)).unwrap_or_else(|e| panic!("{key}.pattern: {e}"))
}

/// The file's pattern without its anchors, for proptest's generator (which has no anchors).
fn unanchored(key: &str) -> String {
    let p = pattern(key);
    p.strip_prefix('^')
        .and_then(|p| p.strip_suffix('$'))
        .unwrap_or_else(|| panic!("{key}.pattern is anchored"))
        .to_string()
}

/// The file's PTM names: canonical name -> its spellings.
fn ptm_names() -> BTreeMap<String, BTreeSet<String>> {
    rules()["ptm"]["names"]
        .as_object()
        .expect("ptm.names")
        .iter()
        .map(|(k, v)| {
            let spellings = v
                .as_array()
                .expect("a list of spellings")
                .iter()
                .map(|s| s.as_str().expect("a spelling").to_string())
                .collect();
            (k.clone(), spellings)
        })
        .collect()
}

#[test]
fn the_copy_has_the_format_and_the_rules_this_test_knows() {
    let r = rules();
    assert_eq!(r["format"], "ptmweave-id-rules/1");
    // A newer copy with another rule fails here until the rule is checked below.
    let keys: BTreeSet<&str> = r.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(
        keys,
        BTreeSet::from([
            "format",
            "protein_id",
            "accession",
            "isoform",
            "site_id",
            "residues",
            "ptm"
        ])
    );
    assert_eq!(
        r["site_id"]["template"],
        "{uniprot}-{residue}-{position}-{ptm}"
    );
    assert_eq!(
        r["ptm"]["rule"],
        "a spelling is compared lower-cased, with surrounding space removed"
    );
}

#[test]
fn the_residues_are_the_same() {
    let residues = rules()["residues"].as_str().unwrap().to_string();
    for c in (0u8..=127).map(char::from) {
        assert_eq!(is_residue(c), residues.contains(c), "{c:?}");
    }
}

#[test]
fn the_ptm_names_and_spellings_are_the_same() {
    let theirs = ptm_names();
    let ours: BTreeMap<String, BTreeSet<String>> = PtmKind::ALL
        .iter()
        .map(|k| {
            let spellings = k.spellings().iter().map(|s| s.to_string()).collect();
            (k.as_str().to_string(), spellings)
        })
        .collect();
    assert_eq!(ours, theirs);
    for (name, spellings) in &theirs {
        let kind = PtmKind::from_canonical(name).unwrap();
        assert!(
            spellings.contains(name),
            "{name} is one of its own spellings"
        );
        for s in spellings {
            // "compared lower-cased, with surrounding space removed"
            assert_eq!(PtmKind::from_spelling(s), Some(kind), "{s}");
            assert_eq!(
                PtmKind::from_spelling(&format!(" \t{}  ", s.to_uppercase())),
                Some(kind),
                "{s}"
            );
        }
    }
}

#[test]
fn the_site_id_pattern_names_exactly_the_canonical_ptms() {
    let site = re("site_id");
    let names = ptm_names();
    let spellings: BTreeSet<&String> = names.values().flatten().collect();
    for s in spellings {
        let text = format!("P04637-S-15-{s}");
        let canonical = names.contains_key(s.as_str());
        assert_eq!(site.is_match(&text), canonical, "{text}");
        assert_eq!(SiteId::parse(&text).is_ok(), canonical, "{text}");
    }
}

#[test]
fn the_example_and_fixed_cases() {
    let r = rules();
    let example = r["site_id"]["example"].as_str().unwrap();
    let id = SiteId::parse(example).unwrap();
    assert_eq!(id.to_string(), example);
    assert_eq!(
        r["protein_id"],
        "the UniProt accession of the canonical isoform, e.g. P04637"
    );
    assert_eq!(
        Accession::parse_protein("P04637").unwrap().as_str(),
        "P04637"
    );
    // The accession rule's examples of gene symbols with an accession's shape: their shape is an accession's (the
    // mapping table decides in ptmweave; ptmlink has no mapping table and reads accessions only).
    let acc = re("accession");
    for gene in ["R3HDM1", "P2RY12", "H2BC11"] {
        assert!(acc.is_match(gene), "{gene}");
        assert!(Accession::parse(gene).is_ok(), "{gene}");
    }
}

/// Accession-like texts: the file's own accessions, near misses of them, and random texts.
fn accession_like() -> impl Strategy<Value = String> {
    let good = proptest::string::string_regex(&unanchored("accession")).expect("accession pattern");
    let near = (
        proptest::string::string_regex(&unanchored("accession")).unwrap(),
        any::<prop::sample::Index>(),
        proptest::char::range('0', 'Z'),
    )
        .prop_map(|(s, i, c)| {
            let mut chars: Vec<char> = s.chars().collect();
            let i = i.index(chars.len());
            chars[i] = c;
            chars.into_iter().collect()
        });
    prop_oneof![
        4 => good,
        3 => near,
        1 => "[A-Z0-9]{0,12}",
        1 => "[a-z0-9]{6}",
    ]
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(2000))]

    #[test]
    fn an_accession_is_what_the_accession_pattern_matches(t in accession_like()) {
        let acc = re("accession");
        let parsed = Accession::parse_protein(&t);
        prop_assert_eq!(parsed.is_ok(), acc.is_match(&t), "{}", t);
        prop_assert_eq!(Accession::parse(&t).is_ok(), acc.is_match(&t), "{}", t);
        if let Ok(a) = parsed {
            prop_assert_eq!(a.as_str(), t.as_str());
        }
    }

    /// "a protein ACC-n is the protein ACC; a site on ACC-n, ACC-1 included, is not mapped (status isoform)"
    #[test]
    fn a_protein_on_an_isoform_is_its_protein_and_a_site_on_it_is_refused(
        t in accession_like(),
        n in "[0-9]{1,4}",
    ) {
        let acc = re("accession");
        let iso = re("isoform");
        let text = format!("{t}-{n}");
        // `(.+)-([0-9]+)`: an empty `t` is not an isoform of anything.
        let caps = iso.captures(&text);
        prop_assert_eq!(caps.is_some(), !t.is_empty());
        if let Some(c) = &caps {
            prop_assert_eq!(&c[1], t.as_str());
            prop_assert_eq!(&c[2], n.as_str());
        }
        let protein = Accession::parse_protein(&text).ok();
        let expected = caps.filter(|c| acc.is_match(&c[1])).map(|c| c[1].to_string());
        prop_assert_eq!(protein.as_ref().map(Accession::as_str), expected.as_deref(), "{}", text);
        if acc.is_match(&t) {
            let err = Accession::parse_site(&text).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
            let err = SiteId::parse(&format!("{text}-S-15-phospho")).unwrap_err();
            prop_assert_eq!(err.reason_code(), "isoform_not_canonical");
            let site_text = format!("{text}-S-15-phospho");
            prop_assert!(!re("site_id").is_match(&site_text));
        }
    }

    /// A site id is what the site id pattern matches, on a protein the accession pattern matches, with ptmlink's two
    /// stricter position rules (see the module documentation).
    #[test]
    fn a_site_id_is_what_the_site_id_pattern_matches(
        t in accession_like(),
        residue in proptest::char::range('0', 'z'),
        position in prop_oneof!["[1-9][0-9]{0,4}", "0", "0[0-9]{1,3}", "[1-9][0-9]{9,11}"],
        ptm in prop_oneof![
            prop::sample::select(PtmKind::ALL.iter().map(|k| k.as_str().to_string()).collect::<Vec<_>>()),
            prop::sample::select(vec!["phosphorylation".to_string(), "Phospho".into(), "p".into(), "".into()]),
        ],
    ) {
        let text = format!("{t}-{residue}-{position}-{ptm}");
        let caps = re("site_id").captures(&text);
        let theirs = caps.as_ref().is_some_and(|c| re("accession").is_match(&c[1]));
        let number: u64 = position.parse().unwrap();
        let in_range = (1..=u64::from(u32::MAX)).contains(&number);
        let ours = SiteId::parse(&text);
        prop_assert_eq!(ours.is_ok(), theirs && in_range, "{}: {:?}", text, ours);
        if let (Ok(id), Some(c)) = (&ours, &caps) {
            prop_assert_eq!(id.accession().as_str(), &c[1]);
            prop_assert_eq!(id.residue().to_string(), &c[2]);
            prop_assert_eq!(u64::from(id.position()), number);
            prop_assert_eq!(id.ptm().as_str(), &c[4]);
        }
        if theirs && number == 0 {
            prop_assert_eq!(ours.unwrap_err().reason_code(), "position_not_positive");
        } else if theirs && number > u64::from(u32::MAX) {
            prop_assert_eq!(ours.unwrap_err().reason_code(), "position_too_large");
        }
    }
}
