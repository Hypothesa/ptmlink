//! Reader of the STRING v12 native files (human): the links file and the aliases file, as downloaded by the user.
//!
//! ## What was checked, and when
//!
//! Checked on **2026-12-21** against the STRING download page (`https://string-db.org/cgi/download`, which then listed
//! the v12.5 files, among them `protein.links.v12.5.txt.gz` and `protein.aliases.v12.5.txt.gz`) and against the real
//! per-species v12.0 files served from `stringdb-downloads.org` (`9606.protein.links.v12.0.txt.gz`, 83 164 437 bytes, and
//! `9606.protein.aliases.v12.0.txt.gz`, 19 777 800 bytes; a `9606.protein.links.v12.5.txt.gz` also exists). Read from the
//! real files:
//!
//! * links: text, **space** separated, header line `protein1 protein2 combined_score`, one row per directed pair
//!   (`9606.ENSP... 9606.ENSP... <integer>`); `combined_score` is an integer (the first rows read were 173, 154, 151).
//!   Whether every pair is present in both directions was **not** established (the file is sorted by `protein1`, and
//!   only its first 200 000 rows were read); this reader does not rely on it: pairs are treated as undirected and a
//!   pair given twice is merged with the largest weight.
//! * aliases: text, **tab** separated, header line `#string_protein_id<TAB>alias<TAB>source`, 3 889 208 rows in the
//!   v12.0 human file. UniProt accessions are the rows whose source is exactly `UniProt_AC` (88 155 rows; other sources
//!   such as `Ensembl_UniProt`, `UniProt_ID`, `UniProt_GN_Name` carry other things and are not read). In that file 19 399
//!   distinct STRING ids have at least one `UniProt_AC` row, 17 224 of them have **several** (secondary and TrEMBL
//!   accessions), and 230 accessions belong to more than one STRING id. Ambiguity is therefore the normal case and
//!   must be handled, never guessed: see below.
//! * licence: "All data and download files in STRING are freely available under the Creative Commons Attribution 4.0
//!   (CC BY 4.0) licence. When using the data, please credit STRING and indicate any changes or additions you made to
//!   the data" (download page; `https://string-db.org/cgi/access`, read the same day). [`Provenance`] records the licence
//!   and, in `changes`, what ptmlink did to the data.
//!
//! The files are never committed (the fixtures of `tests/fixtures/networks/string_like/` are invented) and ptmlink never
//! downloads them (hard rule 6).
//!
//! ## Mapping to UniProt, in order
//!
//! 1. A STRING id's candidates are the distinct, valid ([`Accession::parse`]) aliases of its `UniProt_AC` rows. A
//!    `UniProt_AC` alias that is not a canonical accession is counted (`alias_rows_not_accession`) and ignored.
//! 2. An id with **exactly one** valid accession is mapped to it (`ids_single_accession`), whatever the caller's known
//!    set holds: the known set is never used to remove an unambiguous id (an earlier version did, which turned the
//!    graph into the subgraph induced on the user's proteins and changed every walk).
//! 3. An id with **several** accessions is resolved only by [`StringOptions::known`] (the kinome, the accessions of a
//!    sequence file or of a `--string-known` file): the candidates outside it are dropped. This is the **only** way to
//!    choose between accessions and it chooses nothing by order or by guess. Exactly one left: mapped
//!    (`ids_resolved_by_known`). Several left: `ids_ambiguous`, not mapped. None left: `ids_not_in_known_set`, not mapped.
//!    Without a known set every id with several accessions is ambiguous. A site FASTA is enough to resolve the ids of
//!    its proteins; a reviewed-proteome accession list resolves almost all (docs/method.md).
//!
//! A link row with an end that is not mapped is skipped as `endpoint_unmapped` (also an id that is not in the aliases
//! file) or `endpoint_ambiguous`. Two STRING ids with the same accession become one node (`ids_sharing_accession`); a
//! link between them is a `self_loop`.
//!
//! ## Rows, in order of the first reason that applies
//!
//! `bad_row` (not 3 cells), `bad_score` (not an integer, or above 1000), `zero_score` (weight would be 0),
//! `below_threshold` (`combined_score < threshold`), `endpoint_unmapped`, `endpoint_ambiguous`, `self_loop`. A kept row
//! has weight `combined_score / 1000`, in (0, 1].
//!
//! ## The threshold has no default yet
//!
//! The spec (5.2) says the default threshold is chosen on training folds. Until the calibration phase has done that,
//! [`STRING_THRESHOLD_UNSET`] is `None` and [`read_string`] refuses to run without an explicit
//! [`StringOptions::threshold`]. No number is invented here.

use super::graph::{GraphBuilder, GraphReport, KnownSetRecord, MappingReport, tally, tally_vec};
use super::{NetworkError, NetworkKind, Provenance, input_file};
use crate::context::Graph;
use crate::ids::Accession;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, BufReader};
use std::path::Path;

/// The `combined_score` threshold to use when the caller gives none: there is none yet (spec 5.2: chosen on training
/// folds in the calibration phase), so [`read_string`] returns [`NetworkError::StringThresholdUnset`].
pub const STRING_THRESHOLD_UNSET: Option<u32> = None;

/// The STRING licence, as read on 2026-12-21.
const STRING_LICENCE: &str = "CC BY 4.0";
const STRING_LICENCE_URL: &str = "https://string-db.org/cgi/access";

/// Options for [`read_string`].
#[derive(Debug, Clone, Default)]
pub struct StringOptions {
    /// Keep links with `combined_score >= threshold` (0 to 1000). Required: see [`STRING_THRESHOLD_UNSET`].
    pub threshold: Option<u32>,
    /// Accessions the caller knows (see the module documentation, step 2). `None`: no filter.
    pub known: Option<BTreeSet<Accession>>,
    /// Where `known` comes from, in words, for the manifest.
    pub known_source: Option<String>,
    /// The file `known` was read from, as `(path, sha256)`, for the manifest.
    pub known_file: Option<(String, String)>,
    /// The STRING version, for example `v12.0`. `None`: read from the links file name (`...links.v12.0.txt.gz`), else
    /// recorded as unknown.
    pub version: Option<String>,
}

/// A STRING id after the mapping.
enum Mapped {
    One(Accession),
    Ambiguous,
    Unmapped,
}

/// Open a text file, through gzip when it starts with the gzip magic bytes (not judged by extension).
fn open_lines(path: &Path) -> Result<Box<dyn BufRead>, NetworkError> {
    let file = std::fs::File::open(path).map_err(|e| NetworkError::io(path, e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let gz = reader
        .fill_buf()
        .map_err(|e| NetworkError::io(path, e))?
        .starts_with(&[0x1f, 0x8b]);
    if gz {
        #[cfg(feature = "gzip")]
        return Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::read::MultiGzDecoder::new(reader),
        )));
        #[cfg(not(feature = "gzip"))]
        return Err(NetworkError::GzipDisabled {
            path: path.to_path_buf(),
        });
    }
    Ok(Box::new(reader))
}

/// The next line without its line ending; `None` at the end.
fn next_line(
    reader: &mut dyn BufRead,
    path: &Path,
    line: &mut String,
) -> Result<Option<()>, NetworkError> {
    line.clear();
    match reader.read_line(line) {
        Ok(0) => Ok(None),
        Ok(_) => {
            while line.ends_with(['\n', '\r']) {
                line.pop();
            }
            Ok(Some(()))
        }
        Err(e) if e.kind() == std::io::ErrorKind::InvalidData => Err(NetworkError::NotText {
            path: path.to_path_buf(),
        }),
        Err(e) => Err(NetworkError::io(path, e)),
    }
}

/// `v12.0` from `9606.protein.links.v12.0.txt.gz`: a `v<digits>` part followed by a digits part.
fn version_in_name(path: &Path) -> Option<String> {
    let name = path.file_name()?.to_str()?;
    let parts: Vec<&str> = name.split('.').collect();
    parts.windows(2).find_map(|w| {
        let major = w[0].strip_prefix('v')?;
        let all_digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
        (all_digits(major) && all_digits(w[1])).then(|| format!("v{major}.{}", w[1]))
    })
}

fn check_version(path: &Path, version: &str) -> Result<(), NetworkError> {
    let major = version
        .trim_start_matches('v')
        .split('.')
        .next()
        .unwrap_or("");
    if major == "12" {
        Ok(())
    } else {
        Err(NetworkError::StringVersion {
            path: path.to_path_buf(),
            found: version.to_string(),
        })
    }
}

/// Read the aliases file: STRING id to the set of valid `UniProt_AC` accessions, with the counts.
fn read_aliases(
    path: &Path,
    options: &StringOptions,
) -> Result<(HashMap<String, Mapped>, MappingReport), NetworkError> {
    let mut reader = open_lines(path)?;
    let mut line = String::new();
    while next_line(&mut *reader, path, &mut line)?.is_some() && line.trim().is_empty() {}
    if line.trim().is_empty() {
        return Err(NetworkError::Empty {
            path: path.to_path_buf(),
        });
    }
    let header: Vec<&str> = line
        .trim_start_matches('#')
        .split('\t')
        .map(str::trim)
        .collect();
    let col = |name: &str| {
        header
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| NetworkError::MissingColumn {
                path: path.to_path_buf(),
                column: name.to_string(),
            })
    };
    let (i_id, i_alias, i_source) = (col("string_protein_id")?, col("alias")?, col("source")?);
    let width = header.len();

    let mut report = MappingReport::default();
    let mut candidates: BTreeMap<String, BTreeSet<Accession>> = BTreeMap::new();
    let mut body = String::new();
    while next_line(&mut *reader, path, &mut body)?.is_some() {
        if body.trim().is_empty() {
            continue;
        }
        report.alias_rows_read += 1;
        let cells: Vec<&str> = body.split('\t').collect();
        if cells.len() != width {
            report.alias_rows_bad += 1;
            continue;
        }
        if cells[i_source] != "UniProt_AC" {
            continue;
        }
        report.alias_rows_uniprot_ac += 1;
        match Accession::parse(cells[i_alias]) {
            Ok(a) => {
                candidates
                    .entry(cells[i_id].to_string())
                    .or_default()
                    .insert(a);
            }
            Err(_) => report.alias_rows_not_accession += 1,
        }
    }

    let mut mapped: HashMap<String, Mapped> = HashMap::with_capacity(candidates.len());
    let mut per_accession: HashMap<Accession, usize> = HashMap::new();
    for (id, set) in candidates {
        report.string_ids_with_uniprot_ac += 1;
        let several = set.len() > 1;
        let kept: Vec<Accession> = match (&options.known, several) {
            (Some(known), true) => set.into_iter().filter(|a| known.contains(a)).collect(),
            _ => set.into_iter().collect(),
        };
        let entry = match kept.len() {
            0 => {
                report.ids_not_in_known_set += 1;
                Mapped::Unmapped
            }
            1 => {
                report.ids_mapped += 1;
                if several {
                    report.ids_resolved_by_known += 1;
                } else {
                    report.ids_single_accession += 1;
                }
                let a = kept.into_iter().next().expect("one accession");
                *per_accession.entry(a.clone()).or_insert(0) += 1;
                Mapped::One(a)
            }
            _ => {
                report.ids_ambiguous += 1;
                Mapped::Ambiguous
            }
        };
        mapped.insert(id, entry);
    }
    report.ids_sharing_accession = per_accession.values().filter(|&&n| n > 1).sum();
    Ok((mapped, report))
}

/// Read STRING links and aliases into a [`Graph`] (see the module documentation). `.gz` files are read as they are.
pub fn read_string(
    links: &Path,
    aliases: &Path,
    options: &StringOptions,
) -> Result<Graph, NetworkError> {
    let threshold = options
        .threshold
        .ok_or(NetworkError::StringThresholdUnset)?;
    if threshold > 1000 {
        return Err(NetworkError::StringThresholdRange { value: threshold });
    }
    let version = options.version.clone().or_else(|| version_in_name(links));
    if let Some(v) = &version {
        check_version(links, v)?;
    }

    let (mapped, mapping) = read_aliases(aliases, options)?;

    let mut reader = open_lines(links)?;
    let mut line = String::new();
    while next_line(&mut *reader, links, &mut line)?.is_some() && line.trim().is_empty() {}
    let found: Vec<&str> = line.split_whitespace().collect();
    if found != ["protein1", "protein2", "combined_score"] {
        return Err(NetworkError::StringHeader {
            path: links.to_path_buf(),
            found: line.clone(),
        });
    }

    let mut builder = GraphBuilder::new();
    let mut skipped = BTreeMap::new();
    let mut rows_read = 0usize;
    while next_line(&mut *reader, links, &mut line)?.is_some() {
        if line.trim().is_empty() {
            continue;
        }
        rows_read += 1;
        let mut cells = line.split_whitespace();
        let (Some(p1), Some(p2), Some(score), None) =
            (cells.next(), cells.next(), cells.next(), cells.next())
        else {
            tally(&mut skipped, "bad_row");
            continue;
        };
        let score = match score.parse::<u32>() {
            Ok(s) if s <= 1000 => s,
            _ => {
                tally(&mut skipped, "bad_score");
                continue;
            }
        };
        if score == 0 {
            tally(&mut skipped, "zero_score");
            continue;
        }
        if score < threshold {
            tally(&mut skipped, "below_threshold");
            continue;
        }
        let mut ends = [None, None];
        let mut refused = None;
        for (slot, id) in ends.iter_mut().zip([p1, p2]) {
            match mapped.get(id) {
                Some(Mapped::One(a)) => *slot = Some(a),
                Some(Mapped::Ambiguous) => {
                    refused = Some("endpoint_ambiguous");
                    break;
                }
                Some(Mapped::Unmapped) | None => {
                    refused = Some("endpoint_unmapped");
                    break;
                }
            }
        }
        if let Some(reason) = refused {
            tally(&mut skipped, reason);
            continue;
        }
        let (a, b) = (ends[0].expect("mapped"), ends[1].expect("mapped"));
        if a == b {
            tally(&mut skipped, "self_loop");
            continue;
        }
        let (i, j) = (builder.node(a), builder.node(b));
        builder.edge_by_index(i, j, f64::from(score) / 1000.0);
    }

    let report = GraphReport {
        rows_read,
        skipped: tally_vec(skipped),
        mapping: Some(mapping),
        ..GraphReport::default()
    };
    let mut provenance = Provenance::new(NetworkKind::String);
    provenance.files = vec![input_file("links", links)?, input_file("aliases", aliases)?];
    provenance.source_version = version;
    provenance.licence = Some(STRING_LICENCE.into());
    provenance.licence_url = Some(STRING_LICENCE_URL.into());
    provenance.changes = vec![
        format!("thresholded: only links with combined_score >= {threshold} (of 1000) kept"),
        "weight = combined_score / 1000; links treated as undirected, repeated pairs merged with the largest weight"
            .into(),
        "mapped to UniProt: STRING protein ids replaced by UniProt accessions through the aliases file (source \
         UniProt_AC); ids with no accession, or with several accessions of which none or more than one is in the known set, are dropped and counted"
            .into(),
        "used as random-walk-with-restart context features".into(),
    ];
    provenance
        .parameters
        .push(("combined_score_min".into(), threshold.to_string()));
    if let Some(k) = &options.known {
        provenance
            .parameters
            .push(("known_accessions".into(), k.len().to_string()));
    }
    let mut report = report;
    if let (Some(m), Some(k)) = (report.mapping.as_mut(), &options.known) {
        m.known_set = Some(KnownSetRecord {
            source: options
                .known_source
                .clone()
                .unwrap_or_else(|| "accessions given by the caller".into()),
            size: k.len(),
            file: options.known_file.as_ref().map(|f| f.0.clone()),
            sha256: options.known_file.as_ref().map(|f| f.1.clone()),
        });
    }
    Ok(builder.build(report, NetworkKind::String, provenance))
}
