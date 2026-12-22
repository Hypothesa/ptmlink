//! Validate a result bundle (`ptmlink check`, spec sections 6 and 7; task 4.2).
//!
//! [`check_bundle`] reads a folder written by [`BundleWriter`](super::BundleWriter) and returns every problem it finds
//! as a [`Finding`]. It does not stop at the first problem, it never panics on a malformed bundle (a truncated parquet
//! file, invalid JSON, a missing file are findings), and it changes nothing. `ok` is true when there is no
//! [`Severity::Error`].
//!
//! What is checked, in order:
//!
//! * `manifest.json` exists, parses and has the shape of `schema/manifest.schema.json` (types, required and extra
//!   keys, enumerations, patterns, the `format` string): see [`manifest_errors`]. Each difference is reported with
//!   its JSON path.
//! * every entry of `outputs` names a file of the bundle that exists, with the recorded size and sha256; every
//!   bundle file present is listed in `outputs`, and `links.parquet`, `edges.parquet` and `sites.csv` always are.
//! * `links.parquet` and `edges.parquet` have the column names, order, Arrow types and nullability of
//!   `schema/links.schema.json` and `schema/edges.schema.json` (`x-arrow-type`, `required`, `type`), and every row
//!   decodes.
//! * counts: the rows of each table equal the manifest's (`counts.links.written`, `counts.edges.written`,
//!   `counts.sites.read`, the declared `outputs` rows); `sites.csv` has the columns of the writer, its used and unused
//!   rows and the reasons of the unused ones agree with the counts, and its `links` column sums to the links written;
//!   the number of nulls in `percentile` is `counts.links.missing_percentile`.
//! * the sum identities of the manifest (see [`manifest`](super::manifest)), and `links.written = links.kept`,
//!   `edges.written + sum(edges.not_written) = links.written`, `inputs.sites.rows = counts.sites.read`.
//! * licence: when the bundle holds scores (links rows > 0), the licence summary lists CC BY-NC-SA 3.0, a note
//!   mentions it, and `non_commercial` is true.
//! * content, from the bundle's own data (a bundle edited and then re-hashed fails here): every edge row has the
//!   constants the writer writes (`edge_type`, `sign` +1, `evidence_class`, `source_db`, licence, `reference`,
//!   `db_version` equal to the manifest's library version, `score_kind`, a canonical `target_id`), and the edges are
//!   exactly the deduplicated links: for each (enzyme accession, site id) the link with the highest percentile (ties:
//!   higher `log2_score`, then smaller matrix name), in the order of those links, with `score` equal to the
//!   percentile, and the manifest's `links_with_ids`, `written` and `collapsed` agree;
//!   every links row has a percentile in 0 to 100 (above `min_percentile`), a `kin_type` that fits the residue of its
//!   site and is one per matrix, ranks that follow the values within a site, at most `top_k` rows per site, no more
//!   decimals than the parity mode, and an `input_row` of `sites.csv` whose `site_id` it repeats; `links.csv` equals
//!   `links.parquet` cell by cell; the `links` column of `sites.csv` equals the rows of `links.parquet` per site and
//!   `counts.sites.zero_links` + `encode_failed` equals the used sites without a link; the manifest's citations,
//!   licence notes, scoring-mode text, matrix counts and licence list are what the writer writes for the recorded
//!   options.
//! * a file in the folder that is not one of the five bundle files is a warning.
//!
//! What this cannot do: the manifest is not signed, so a person who edits files **and** every number that describes
//! them consistently (and the input hashes, which need the inputs) produces a bundle that passes. `check` proves that
//! a bundle is intact and internally consistent, not who wrote it.
//!
//! The checks that need the manifest's values are skipped, with the schema error as the reason, when those values
//! are missing or of the wrong type.

use super::content::{EdgesAcc, Facts, Issues, LinksAcc, SiteRow, manifest_constants, site_rows};
use super::tables::SITES_COLUMNS;
use super::{KL_LICENCE, MANIFEST_FORMAT};
use arrow_array::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::Read;
use std::panic::AssertUnwindSafe;
use std::path::Path;

/// The links table's schema, as shipped in `schema/`.
const LINKS_SCHEMA: &str = include_str!("../../schema/links.schema.json");
/// The edges table's schema, as shipped in `schema/`.
const EDGES_SCHEMA: &str = include_str!("../../schema/edges.schema.json");
/// The five files of a bundle (the writer's `FILES`).
const BUNDLE_FILES: [&str; 5] = [
    "links.parquet",
    "links.csv",
    "edges.parquet",
    "sites.csv",
    "manifest.json",
];
/// How many unexpected files are named in warnings before the rest is only counted.
const EXTRA_FILE_WARNINGS: usize = 10;
/// Files that `outputs` may list.
const OUTPUT_FILES: [&str; 4] = ["links.parquet", "links.csv", "edges.parquet", "sites.csv"];
/// Files that every bundle has.
const REQUIRED_OUTPUTS: [&str; 3] = ["links.parquet", "edges.parquet", "sites.csv"];

/// How serious a finding is. A bundle with an [`Severity::Error`] is not ok.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Severity {
    /// The bundle is wrong or incomplete.
    Error,
    /// Something to look at that does not make the bundle wrong.
    Warning,
}

/// One problem found in a bundle.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    /// How serious it is.
    pub severity: Severity,
    /// A stable code (for example `file.sha256`, `counts.identity`), listed in the rustdoc of [`check_bundle`].
    pub code: &'static str,
    /// What was found, in a sentence.
    pub message: String,
}

/// The result of [`check_bundle`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CheckReport {
    /// True when no finding is an error.
    pub ok: bool,
    /// Every finding, errors and warnings, in the order they were found.
    pub findings: Vec<Finding>,
}

/// Validate the bundle in `dir`. See the [module documentation](self) for what is checked.
///
/// Codes: `bundle.missing`, `bundle.unreadable`, `bundle.extra_file` (warning), `manifest.missing`,
/// `manifest.unreadable`, `manifest.schema`, `file.missing`, `file.unreadable`, `file.bytes`, `file.sha256`,
/// `outputs.incomplete`, `parquet.unreadable`, `parquet.columns`, `sites.unreadable`, `sites.columns`, `counts.rows`,
/// `counts.identity`, `licence.kinase_library`, `manifest.constants`, `links.values`, `links.sites`, `links.order`,
/// `links.csv`, `edges.values`, `edges.derivation`, `sites.links`, `sites.rows`, and for a calibrated bundle
/// `calibration.features`, `calibration.context` and (with the file) `calibration.file`.
pub fn check_bundle(dir: &Path) -> CheckReport {
    check_bundle_against(dir, None)
}

/// As [`check_bundle`], and, when `calibration` is given, the manifest's `calibration` block is also compared with that
/// `calibration.json` (its sha256 and the facts copied from it: `calibration.file`). Without the file the sha256 of the
/// block cannot be checked: it is a record of a file the bundle does not hold.
pub fn check_bundle_against(dir: &Path, calibration: Option<&Path>) -> CheckReport {
    let mut c = Checks {
        calibration_file: calibration.map(Path::to_path_buf),
        ..Checks::default()
    };
    c.run(dir);
    let ok = !c.findings.iter().any(|f| f.severity == Severity::Error);
    CheckReport {
        ok,
        findings: c.findings,
    }
}

#[derive(Default)]
struct Checks {
    findings: Vec<Finding>,
    calibration_file: Option<std::path::PathBuf>,
}

impl Checks {
    fn error(&mut self, code: &'static str, message: impl Into<String>) {
        self.findings.push(Finding {
            severity: Severity::Error,
            code,
            message: message.into(),
        });
    }

    fn warn(&mut self, code: &'static str, message: impl Into<String>) {
        self.findings.push(Finding {
            severity: Severity::Warning,
            code,
            message: message.into(),
        });
    }

    fn run(&mut self, dir: &Path) {
        if !dir.is_dir() {
            self.error(
                "bundle.missing",
                format!("{} is not a folder", dir.display()),
            );
            return;
        }
        let names = match list_names(dir) {
            Ok(n) => n,
            Err(e) => {
                self.error("bundle.unreadable", format!("{}: {e}", dir.display()));
                return;
            }
        };
        // At most EXTRA_FILE_WARNINGS are listed (`ptmlink check /etc` would print one line per file): review M6.
        let extra: Vec<&String> = names
            .iter()
            .filter(|n| !BUNDLE_FILES.contains(&n.as_str()))
            .collect();
        for n in extra.iter().take(EXTRA_FILE_WARNINGS) {
            self.warn("bundle.extra_file", format!("{n} is not a bundle file"));
        }
        if extra.len() > EXTRA_FILE_WARNINGS {
            self.warn(
                "bundle.extra_file",
                format!(
                    "and {} more files that are not bundle files",
                    extra.len() - EXTRA_FILE_WARNINGS
                ),
            );
        }

        let manifest = match self.read_manifest(dir) {
            Some(m) => m,
            None => return,
        };
        let declared = self.check_outputs(dir, &manifest, &names);
        let facts = Facts::from_manifest(&manifest);
        // The context columns are in the tables if and only if the manifest has a `context` block.
        let has_ctx = manifest.get("context").is_some_and(|c| !c.is_null());
        // The `gate` column is in the tables if and only if the manifest has a `gate` block (it is the last column).
        let has_gate = manifest.get("gate").is_some_and(|c| !c.is_null());
        // The `probability` column is in the links table if and only if the manifest has a `calibration` block (last).
        let has_cal = manifest.get("calibration").is_some_and(|c| !c.is_null());
        let sites = self.check_sites(dir, &declared);
        let mut content = Issues::default();
        let site_info: Option<Vec<SiteRow>> =
            sites.as_ref().map(|s| site_rows(&s.rows, &mut content));
        let csv_rows = self.read_links_csv(dir, &declared, has_ctx, has_gate, has_cal);
        // The rows of both tables are visited while they are decoded; the content checks need sites.csv, so they
        // are skipped when it cannot be read (reported already).
        let mut links_acc = site_info
            .as_deref()
            .map(|s| LinksAcc::new(s, facts.clone(), csv_rows.as_deref(), has_ctx, has_gate));
        let mut edges_acc = EdgesAcc::new(facts.clone());
        let links = self.check_table(
            dir,
            "links.parquet",
            LINKS_SCHEMA,
            &declared,
            (has_ctx, has_gate, has_cal),
            &mut |b| {
                if let Some(a) = links_acc.as_mut() {
                    a.batch(b);
                }
            },
        );
        let edges = self.check_table(
            dir,
            "edges.parquet",
            EDGES_SCHEMA,
            &declared,
            (false, false, false),
            &mut |b| {
                edges_acc.batch(b);
            },
        );
        self.check_identities(&manifest);
        self.check_context(&manifest, links.as_ref());
        if let Some(rows) = links.as_ref().map(|t| t.rows) {
            if let Some(w) = count(&manifest, "counts.links.written") {
                if rows != w {
                    self.error(
                        "counts.rows",
                        format!("links.parquet has {rows} rows, the manifest says {w} written"),
                    );
                }
            }
            if let Some(m) = count(&manifest, "counts.links.missing_percentile") {
                let nulls = links
                    .as_ref()
                    .and_then(|t| t.nulls.get("percentile").copied())
                    .unwrap_or(0);
                if nulls != m {
                    self.error(
                        "counts.rows",
                        format!("{nulls} null percentiles in links.parquet, the manifest says {m}"),
                    );
                }
            }
        }
        if let Some(t) = &edges {
            if let Some(w) = count(&manifest, "counts.edges.written") {
                if t.rows != w {
                    self.error(
                        "counts.rows",
                        format!(
                            "edges.parquet has {} rows, the manifest says {w} written",
                            t.rows
                        ),
                    );
                }
            }
        }
        if let Some(s) = &sites {
            self.check_site_rows(s, &manifest);
        }
        self.check_licence(&manifest, links.as_ref().map(|t| t.rows));
        let has_scores = links.as_ref().is_some_and(|t| t.rows > 0)
            || count(&manifest, "counts.links.written").is_some_and(|n| n > 0);
        for msg in manifest_constants(&manifest, has_scores) {
            self.error("manifest.constants", msg);
        }
        // Row content: what the rows of the tables must satisfy, from the bundle's own data.
        let edge_digest = edges.as_ref().map(|_| edges_acc.finish());
        content
            .into_findings()
            .into_iter()
            .for_each(|f| self.findings.push(f));
        edges_acc
            .issues
            .into_findings()
            .into_iter()
            .for_each(|f| self.findings.push(f));
        if let (Some(mut acc), Some(t), Some(site_info)) =
            (links_acc, links.as_ref(), site_info.as_ref())
        {
            let link_digest = acc.finish();
            if let Some(csv) = csv_rows.as_ref() {
                if csv.len() as u64 != t.rows {
                    self.error(
                        "links.csv",
                        format!(
                            "links.csv has {} rows, links.parquet has {}",
                            csv.len(),
                            t.rows
                        ),
                    );
                }
            }
            self.check_links_vs_sites(&acc, site_info, &manifest);
            self.check_gate(&manifest, &acc, links.as_ref());
            self.check_calibration(&manifest, &acc, links.as_ref());
            if let Some(w) = count(&manifest, "counts.edges.links_with_ids") {
                if w != acc.edgeable {
                    self.error(
                        "counts.rows",
                        format!(
                            "links.parquet has {} links with an enzyme accession and a site id, the manifest says {w}",
                            acc.edgeable
                        ),
                    );
                }
            }
            if let Some(w) = count(&manifest, "counts.edges.collapsed") {
                if w != acc.collapsed {
                    self.error(
                        "counts.rows",
                        format!(
                            "{} links lose to a better link of the same (enzyme, site), the manifest says {w} collapsed",
                            acc.collapsed
                        ),
                    );
                }
            }
            if let (Some(d), Some(e)) = (edge_digest, edges.as_ref()) {
                if acc.winners != e.rows {
                    self.error(
                        "edges.derivation",
                        format!(
                            "edges.parquet has {} rows, one per (enzyme, site) of the links gives {}",
                            e.rows, acc.winners
                        ),
                    );
                } else if d != link_digest {
                    self.error(
                        "edges.derivation",
                        "the rows of edges.parquet are not the best link of each (enzyme accession, site id), with its percentile, in the order of the links",
                    );
                }
            }
            for f in acc.issues.into_findings() {
                self.findings.push(f);
            }
        }
    }

    /// `links.csv` rows (without the header), when the file is listed and parses.
    fn read_links_csv(
        &mut self,
        dir: &Path,
        declared: &BTreeMap<String, u64>,
        context: bool,
        gate: bool,
        calibration: bool,
    ) -> Option<Vec<Vec<String>>> {
        let p = dir.join("links.csv");
        if !p.is_file() {
            return None;
        }
        let text = match std::fs::read(&p).map(String::from_utf8) {
            Ok(Ok(t)) => t,
            _ => {
                self.error("links.csv", "links.csv cannot be read as UTF-8 text");
                return None;
            }
        };
        let records = match parse_csv(&text) {
            Ok(r) => r,
            Err(e) => {
                self.error("links.csv", format!("links.csv: {e}"));
                return None;
            }
        };
        let (header, rows) = records.split_first()?;
        let mut want: Vec<&str> = super::LINKS_COLUMNS.to_vec();
        if context {
            want.extend(crate::context::CONTEXT_COLUMNS);
        }
        if gate {
            want.push(super::GATE_COLUMN);
        }
        if calibration {
            want.push(super::PROBABILITY_COLUMN);
        }
        if header.iter().map(String::as_str).collect::<Vec<_>>() != want
            || rows.iter().any(|r| r.len() != want.len())
        {
            self.error(
                "links.csv",
                "links.csv does not have the columns of links.parquet",
            );
            return None;
        }
        if let Some(d) = declared.get("links.csv") {
            if *d != rows.len() as u64 {
                self.error(
                    "counts.rows",
                    format!(
                        "links.csv has {} rows, the manifest's outputs say {d}",
                        rows.len()
                    ),
                );
            }
        }
        Some(rows.to_vec())
    }

    /// Links per site against `sites.csv`, zero-link and matrix counts against the manifest.
    fn check_links_vs_sites(&mut self, acc: &LinksAcc<'_>, sites: &[SiteRow], m: &Value) {
        let mut issues = Issues::default();
        for (i, (s, n)) in sites.iter().zip(&acc.per_site).enumerate() {
            if s.links.is_some_and(|l| l != *n) {
                issues.add("sites.links", "links", || {
                    format!(
                        "sites.csv says input_row {} has {} links, links.parquet has {n}",
                        i + 1,
                        s.links.unwrap_or(0)
                    )
                });
            }
        }
        let used_without_links = sites
            .iter()
            .zip(&acc.per_site)
            .filter(|(s, n)| s.used && **n == 0)
            .count() as u64;
        if let (Some(z), Some(e)) = (
            count(m, "counts.sites.zero_links"),
            count(m, "counts.sites.encode_failed"),
        ) {
            if z + e != used_without_links {
                issues.add("counts.rows", "zero_links", || {
                    format!(
                        "{used_without_links} used sites have no link, counts.sites.zero_links ({z}) + encode_failed ({e}) says {}",
                        z + e
                    )
                });
            }
        }
        for (kind, names) in &acc.matrices {
            if let Some(scored) = count(m, &format!("counts.matrices.{kind}.scored")) {
                if names.len() as u64 > scored {
                    issues.add("counts.rows", "matrices", || {
                        format!(
                            "links.parquet has {} {kind} matrices, counts.matrices.{kind}.scored is {scored}",
                            names.len()
                        )
                    });
                }
            } else {
                issues.add("counts.rows", "matrices", || {
                    format!("links.parquet has {kind} links, but counts.matrices has no {kind}")
                });
            }
        }
        for f in issues.into_findings() {
            self.findings.push(f);
        }
    }

    /// Read and validate `manifest.json`. `None` when it cannot be read or parsed (nothing else can be checked).
    fn read_manifest(&mut self, dir: &Path) -> Option<Value> {
        let p = dir.join("manifest.json");
        if !p.is_file() {
            self.error("manifest.missing", "manifest.json is not in the folder");
            return None;
        }
        let text = match std::fs::read_to_string(&p) {
            Ok(t) => t,
            Err(e) => {
                self.error("manifest.unreadable", format!("manifest.json: {e}"));
                return None;
            }
        };
        let m: Value = match serde_json::from_str(&text) {
            Ok(v) => v,
            Err(e) => {
                self.error(
                    "manifest.unreadable",
                    format!("manifest.json is not JSON: {e}"),
                );
                return None;
            }
        };
        for e in manifest_errors(&m) {
            self.error("manifest.schema", e);
        }
        Some(m)
    }

    /// Check each listed output's presence, size and sha256. Returns the declared rows by file name.
    fn check_outputs(&mut self, dir: &Path, m: &Value, names: &[String]) -> BTreeMap<String, u64> {
        let mut declared = BTreeMap::new();
        let Some(outputs) = m.get("outputs").and_then(Value::as_array) else {
            // The schema reports the missing or wrong `outputs`.
            return declared;
        };
        for o in outputs {
            let Some(file) = o.get("file").and_then(Value::as_str) else {
                continue;
            };
            if !OUTPUT_FILES.contains(&file) {
                continue;
            }
            if let Some(rows) = o.get("rows").and_then(Value::as_u64) {
                declared.insert(file.to_string(), rows);
            }
            let p = dir.join(file);
            if !p.is_file() {
                self.error(
                    "file.missing",
                    format!("{file} is listed in the manifest but missing"),
                );
                continue;
            }
            match digest(&p) {
                Ok((bytes, sha)) => {
                    if let Some(want) = o.get("bytes").and_then(Value::as_u64) {
                        if want != bytes {
                            self.error(
                                "file.bytes",
                                format!("{file} is {bytes} bytes, the manifest says {want}"),
                            );
                        }
                    }
                    if o.get("sha256").and_then(Value::as_str) != Some(sha.as_str()) {
                        self.error(
                            "file.sha256",
                            format!("{file} sha256 is {sha}, not the manifest's"),
                        );
                    }
                }
                Err(e) => self.error("file.unreadable", format!("{file}: {e}")),
            }
        }
        for f in OUTPUT_FILES {
            let on_disk = names.iter().any(|n| n == f);
            let listed = declared.contains_key(f);
            if (REQUIRED_OUTPUTS.contains(&f) || on_disk) && !listed {
                self.error(
                    "outputs.incomplete",
                    format!("{f} is not listed in the manifest's outputs"),
                );
            }
        }
        declared
    }

    /// Check one parquet table against its schema and decode it. `None` when it cannot be read (the reason is a
    /// finding).
    fn check_table(
        &mut self,
        dir: &Path,
        file: &str,
        schema_text: &str,
        declared: &BTreeMap<String, u64>,
        optional: (bool, bool, bool),
        visit: &mut dyn FnMut(&RecordBatch),
    ) -> Option<Table> {
        let p = dir.join(file);
        if !p.is_file() {
            // Reported by check_outputs when listed; a bundle without it is reported there too.
            return None;
        }
        let schema: Value = serde_json::from_str(schema_text).unwrap_or(Value::Null);
        let read = guarded(|| read_parquet(&p, visit));
        let table = match read {
            Ok(Ok(t)) => t,
            Ok(Err(e)) | Err(e) => {
                self.error("parquet.unreadable", format!("{file}: {e}"));
                return None;
            }
        };
        for problem in column_problems(&table.columns, &schema, optional) {
            self.error("parquet.columns", format!("{file}: {problem}"));
        }
        if let Some(d) = declared.get(file) {
            if *d != table.rows {
                self.error(
                    "counts.rows",
                    format!(
                        "{file} has {} rows, the manifest's outputs say {d}",
                        table.rows
                    ),
                );
            }
        }
        Some(table)
    }

    /// Read `sites.csv`. `None` when it cannot be read or its header is wrong.
    fn check_sites(&mut self, dir: &Path, declared: &BTreeMap<String, u64>) -> Option<Sites> {
        let p = dir.join("sites.csv");
        if !p.is_file() {
            return None;
        }
        let text = match std::fs::read(&p) {
            Ok(b) => match String::from_utf8(b) {
                Ok(t) => t,
                Err(_) => {
                    self.error("sites.unreadable", "sites.csv is not UTF-8");
                    return None;
                }
            },
            Err(e) => {
                self.error("sites.unreadable", format!("sites.csv: {e}"));
                return None;
            }
        };
        let records = match parse_csv(&text) {
            Ok(r) => r,
            Err(e) => {
                self.error("sites.unreadable", format!("sites.csv: {e}"));
                return None;
            }
        };
        let Some((header, rows)) = records.split_first() else {
            self.error("sites.columns", "sites.csv is empty");
            return None;
        };
        let want: Vec<&str> = SITES_COLUMNS.to_vec();
        let got: Vec<&str> = header.iter().map(String::as_str).collect();
        if got != want {
            self.error(
                "sites.columns",
                format!("sites.csv header is {got:?}, expected {want:?}"),
            );
            return None;
        }
        if let Some((i, bad)) = rows.iter().enumerate().find(|(_, r)| r.len() != want.len()) {
            self.error(
                "sites.columns",
                format!(
                    "sites.csv row {} has {} fields, expected {}",
                    i + 1,
                    bad.len(),
                    want.len()
                ),
            );
            return None;
        }
        if let Some(d) = declared.get("sites.csv") {
            if *d != rows.len() as u64 {
                self.error(
                    "counts.rows",
                    format!(
                        "sites.csv has {} rows, the manifest's outputs say {d}",
                        rows.len()
                    ),
                );
            }
        }
        Some(Sites {
            rows: rows.to_vec(),
        })
    }

    /// Sum identities of the manifest's counts, and the input count.
    fn check_identities(&mut self, m: &Value) {
        let get = |k: &str| count(m, k);
        let mut identity = |ok: Option<bool>, what: &str| {
            if ok == Some(false) {
                self.findings.push(Finding {
                    severity: Severity::Error,
                    code: "counts.identity",
                    message: format!("{what} does not hold"),
                });
            }
        };
        identity(
            match (
                get("counts.sites.read"),
                get("counts.sites.used"),
                get("counts.sites.unused"),
            ) {
                (Some(r), Some(u), Some(x)) => Some(r == u + x),
                _ => None,
            },
            "sites.read = sites.used + sites.unused",
        );
        identity(
            sum_map(m, "counts.sites.unused_by_reason")
                .zip(get("counts.sites.unused"))
                .map(|(s, x)| s == x),
            "sites.unused = sum(unused_by_reason)",
        );
        identity(
            match (
                get("counts.sites.used"),
                get("counts.sites.scored_serthr"),
                get("counts.sites.scored_tyr"),
                get("counts.sites.encode_failed"),
            ) {
                (Some(u), Some(a), Some(b), Some(e)) => Some(u == a + b + e),
                _ => None,
            },
            "sites.used = scored_serthr + scored_tyr + encode_failed",
        );
        identity(
            match (
                get("counts.links.evaluated"),
                get("counts.links.kept"),
                get("counts.links.dropped.total"),
            ) {
                (Some(e), Some(k), Some(d)) => Some(e == k + d),
                _ => None,
            },
            "links.evaluated = links.kept + links.dropped.total",
        );
        identity(
            match (get("counts.links.kept"), get("counts.links.written")) {
                (Some(k), Some(w)) => Some(k == w),
                _ => None,
            },
            "links.kept = links.written",
        );
        identity(
            match (
                get("counts.links.dropped.total"),
                get("counts.links.dropped.min_percentile"),
                get("counts.links.dropped.no_percentile"),
                get("counts.links.dropped.top_k"),
            ) {
                (Some(t), Some(a), Some(b), Some(c)) => Some(t == a + b + c),
                _ => None,
            },
            "links.dropped.total = min_percentile + no_percentile + top_k",
        );
        identity(
            match (
                get("counts.edges.links_with_ids"),
                get("counts.edges.written"),
                get("counts.edges.collapsed"),
            ) {
                (Some(i), Some(w), Some(c)) => Some(i == w + c),
                _ => None,
            },
            "edges.links_with_ids = edges.written + edges.collapsed",
        );
        identity(
            match (
                get("counts.edges.links_with_ids"),
                sum_map(m, "counts.edges.not_written"),
                get("counts.links.written"),
            ) {
                (Some(i), Some(n), Some(l)) => Some(i + n == l),
                _ => None,
            },
            "edges.links_with_ids + sum(edges.not_written) = links.written",
        );
        identity(
            match (get("inputs.sites.rows"), get("counts.sites.read")) {
                (Some(a), Some(b)) => Some(a == b),
                _ => None,
            },
            "inputs.sites.rows = counts.sites.read",
        );
    }

    /// The `gate` block against the links: the column is there exactly when the block is (checked with the columns), the
    /// counts of true, false and null links equal the manifest's, the nulls are those of the links without an enzyme
    /// accession, a kinase has one value, and the block's own sums agree. What the bundle cannot show is whether the
    /// expressed list was the one named: the file's sha256 is recorded, not checkable here.
    /// The `calibration` block against the `probability` column: counts, nulls and their reasons.
    fn check_calibration(
        &mut self,
        m: &Value,
        acc: &super::content::LinksAcc<'_>,
        links: Option<&Table>,
    ) {
        let Some(c) = m.get("calibration").filter(|c| !c.is_null()) else {
            return;
        };
        let get = |p: &str| count(c, p);
        let written = count(m, "counts.links.written");
        let mut identity = |ok: Option<bool>, what: &str| {
            if ok == Some(false) {
                self.findings.push(Finding {
                    severity: Severity::Error,
                    code: "counts.identity",
                    message: format!("calibration: {what} does not hold"),
                });
            }
        };
        identity(
            match (get("counts.links"), written) {
                (Some(l), Some(w)) => Some(l == w),
                _ => None,
            },
            "counts.links = counts.links.written",
        );
        identity(
            match (
                get("counts.with_probability"),
                get("counts.null"),
                get("counts.links"),
            ) {
                (Some(p), Some(n), Some(l)) => Some(p + n == l),
                _ => None,
            },
            "with_probability + null = links",
        );
        identity(
            sum_map(c, "counts.null_by_reason")
                .zip(get("counts.null"))
                .map(|(a, b)| a == b),
            "sum(null_by_reason) = null",
        );
        identity(
            get("counts.null")
                .zip(links.map(|t| t.nulls.get("probability").copied().unwrap_or(0)))
                .map(|(a, b)| a == b),
            "counts.null = the null probabilities of links.parquet",
        );
        let by = |k: &str| {
            c.pointer(&format!("/counts/null_by_reason/{k}"))
                .and_then(Value::as_u64)
                .unwrap_or(0)
        };
        identity(
            Some(by("no_percentile") == acc.prob_null_no_percentile),
            "null_by_reason.no_percentile = the links whose percentile is null",
        );
        identity(
            Some(by("no_log2_score") == acc.prob_null_no_log2),
            "null_by_reason.no_log2_score = the links with a percentile and no log2 score",
        );
        self.check_calibration_features(m, c, acc);
        self.check_calibration_context(m, c);
        self.check_calibration_file(c);
    }

    /// The feature list is the one the model's networks and gate imply, and the imputed counts are what the links show.
    fn check_calibration_features(
        &mut self,
        m: &Value,
        c: &Value,
        acc: &super::content::LinksAcc<'_>,
    ) {
        let Some(features) = c.get("features").and_then(Value::as_array) else {
            return;
        };
        let names: Vec<&str> = features.iter().filter_map(Value::as_str).collect();
        // networks of the model, in feature order: `context_N` is followed by `missing_N`
        let nets: Vec<&str> = names
            .iter()
            .filter_map(|n| n.strip_prefix("context_"))
            .collect();
        let gate = names.contains(&"gate");
        let mut expected: Vec<String> = vec!["logit_percentile".into(), "log2_score".into()];
        for n in &nets {
            expected.push(format!("context_{n}"));
            expected.push(format!("missing_{n}"));
        }
        if gate {
            expected.push("gate".into());
            expected.push("gate_missing".into());
        }
        let known = |n: &&str| matches!(*n, "omnipath" | "string");
        if names != expected || !nets.iter().all(known) || nets.windows(2).any(|w| w[0] >= w[1]) {
            self.error(
                "calibration.features",
                format!(
                    "calibration.features is {names:?}; a model with the networks {nets:?}{} has the features {expected:?} in that order",
                    if gate { " and the gate" } else { "" }
                ),
            );
            return;
        }
        // the model's networks and the gate are those of the bundle
        let bundle_nets: Vec<&str> = ["omnipath", "string"]
            .into_iter()
            .filter(|n| {
                m.pointer(&format!("/context/networks/{n}"))
                    .is_some_and(|v| !v.is_null())
            })
            .collect();
        let has_gate = m.get("gate").is_some_and(|g| !g.is_null());
        if nets != bundle_nets || gate != has_gate {
            self.error(
                "calibration.features",
                format!(
                    "calibration.features has the networks {nets:?} and gate {gate}, the bundle has the networks {bundle_nets:?} and gate {has_gate}"
                ),
            );
            return;
        }
        // Imputed counts: recomputed from the links that have a probability. Which column enters (raw or
        // degree-corrected) is not in the manifest, so the counts must agree with at least one choice for each network.
        let counts = c.pointer("/counts/imputed");
        let listed = |k: &str| {
            counts
                .and_then(|i| i.get(k))
                .and_then(Value::as_u64)
                .unwrap_or(0)
        };
        let n_pat = |f: &dyn Fn(usize) -> bool| -> u64 {
            (0..32)
                .filter(|b| f(*b))
                .map(|b| acc.prob_null_patterns[b])
                .sum()
        };
        let slot = |n: &str| if n == "omnipath" { 0 } else { 2 };
        let gate_null = n_pat(&|b| b >> 4 & 1 == 1);
        let with = c
            .pointer("/counts/links_with_imputation")
            .and_then(Value::as_u64);
        let listed_keys: Vec<&str> = counts
            .and_then(Value::as_object)
            .map(|o| o.keys().map(String::as_str).collect())
            .unwrap_or_default();
        let mut allowed: BTreeSet<String> = nets.iter().map(|n| format!("context_{n}")).collect();
        if gate {
            allowed.insert("gate".into());
        }
        let stray = listed_keys.iter().find(|k| !allowed.contains(**k));
        let mut fits = false;
        for variant in 0..(1usize << nets.len()) {
            let used: Vec<usize> = nets
                .iter()
                .enumerate()
                .map(|(j, n)| slot(n) + (variant >> j & 1))
                .collect();
            let per_net_ok = nets
                .iter()
                .zip(&used)
                .all(|(n, u)| listed(&format!("context_{n}")) == n_pat(&|b| b >> u & 1 == 1));
            let gate_ok = !gate || listed("gate") == gate_null;
            let any = n_pat(&|b| used.iter().any(|u| b >> u & 1 == 1) || (gate && b >> 4 & 1 == 1));
            if per_net_ok && gate_ok && with == Some(any) {
                fits = true;
                break;
            }
        }
        if !fits || stray.is_some() {
            self.error(
                "counts.identity",
                format!(
                    "calibration: counts.imputed {counts:?} and links_with_imputation {with:?} do not agree with the null context and gate columns of the links that have a probability (for any choice of raw or degree-corrected column){}",
                    stray.map_or(String::new(), |k| format!("; {k} is not a feature of the model"))
                ),
            );
        }
    }

    /// A calibration was applied, so the walk and the networks of the bundle must be those it records.
    fn check_calibration_context(&mut self, m: &Value, c: &Value) {
        let Some(ctx) = m.get("context").filter(|x| !x.is_null()) else {
            return;
        };
        let mut diffs: Vec<String> = Vec::new();
        // The restart probability is what the calibration was fitted with; the tolerance and the iteration limit are
        // numerical and may differ (a calibration is not refused for them).
        let restart = |v: Option<&Value>| v.and_then(|r| r.get("restart")).and_then(Value::as_f64);
        if restart(ctx.get("rwr")) != restart(c.get("rwr")) {
            diffs.push(format!(
                "rwr.restart: context says {:?}, the calibration block says {:?}",
                restart(ctx.get("rwr")),
                restart(c.get("rwr"))
            ));
        }
        for n in ["omnipath", "string"] {
            let net = ctx
                .pointer(&format!("/networks/{n}"))
                .filter(|v| !v.is_null());
            let cal = c
                .pointer(&format!("/networks/{n}"))
                .filter(|v| !v.is_null());
            if net.is_some() != cal.is_some() {
                diffs.push(format!(
                    "{n}: present in only one of context and the calibration block"
                ));
                continue;
            }
            let (Some(net), Some(cal)) = (net, cal) else {
                continue;
            };
            let files = |v: &Value| -> BTreeMap<String, String> {
                v.get("files")
                    .and_then(Value::as_array)
                    .map(|a| {
                        a.iter()
                            .filter_map(|f| {
                                Some((
                                    f.get("role")?.as_str()?.to_string(),
                                    f.get("sha256")?.as_str()?.to_string(),
                                ))
                            })
                            .collect()
                    })
                    .unwrap_or_default()
            };
            // the calibration records `files` as a role -> sha256 object, the context as a list of records
            let cal_files: BTreeMap<String, String> = cal
                .get("files")
                .and_then(Value::as_object)
                .map(|o| {
                    o.iter()
                        .filter_map(|(k, v)| Some((k.clone(), v.as_str()?.to_string())))
                        .collect()
                })
                .unwrap_or_default();
            if files(net) != cal_files {
                diffs.push(format!("{n}: the input file hashes differ"));
            }
            if net.get("source_version") != cal.get("source_version") {
                diffs.push(format!("{n}: source_version differs"));
            }
            let (ta, tb) = (net.get("threshold"), cal.get("string_threshold"));
            if ta != tb {
                diffs.push(format!(
                    "{n}: threshold is {ta:?} in context, {tb:?} in the calibration block"
                ));
            }
        }
        if !diffs.is_empty() {
            self.error(
                "calibration.context",
                format!(
                    "the context block does not match what the applied calibration records: {}",
                    diffs.join("; ")
                ),
            );
        }
    }

    /// With the calibration file at hand: the block is a copy of it.
    fn check_calibration_file(&mut self, c: &Value) {
        let Some(path) = self.calibration_file.clone() else {
            return;
        };
        let cal = match crate::calibrate::model::Calibration::read(&path) {
            Ok(x) => x,
            Err(e) => {
                self.error("calibration.file", format!("{}: {e}", path.display()));
                return;
            }
        };
        let doc = cal.document();
        let mut diffs: Vec<String> = Vec::new();
        if c.get("sha256").and_then(Value::as_str) != Some(cal.sha256()) {
            diffs.push(format!(
                "sha256: the manifest says {:?}, the file's is {}",
                c.get("sha256"),
                cal.sha256()
            ));
        }
        let file_features: Vec<&str> = cal.feature_names();
        let block_features: Vec<&str> = c
            .get("features")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        if file_features != block_features {
            diffs.push(format!(
                "features: the manifest says {block_features:?}, the file has {file_features:?}"
            ));
        }
        for (key, ptr) in [
            ("created", "/created"),
            ("fitted_with", "/generator"),
            ("matrix", "/requires/matrix"),
            ("networks", "/requires/networks"),
            ("rwr", "/requires/rwr"),
        ] {
            if c.get(key) != doc.pointer(ptr) {
                diffs.push(format!("{key} differs from the file's {ptr}"));
            }
        }
        if !diffs.is_empty() {
            self.error(
                "calibration.file",
                format!(
                    "the calibration block does not match {}: {}",
                    path.display(),
                    diffs.join("; ")
                ),
            );
        }
    }

    fn check_gate(&mut self, m: &Value, acc: &super::content::LinksAcc<'_>, links: Option<&Table>) {
        let Some(g) = m.get("gate").filter(|c| !c.is_null()) else {
            return;
        };
        let mut identity = |ok: Option<bool>, what: &str| {
            if ok == Some(false) {
                self.findings.push(Finding {
                    severity: Severity::Error,
                    code: "counts.identity",
                    message: format!("gate: {what} does not hold"),
                });
            }
        };
        let get = |p: &str| count(g, p);
        let written = count(m, "counts.links.written");
        identity(
            match (
                get("expressed.rows_read"),
                get("expressed.accessions"),
                get("expressed.duplicates"),
                get("expressed.invalid"),
            ) {
                (Some(r), Some(a), Some(d), Some(i)) => Some(r == a + d + i),
                _ => None,
            },
            "expressed.rows_read = accessions + duplicates + invalid",
        );
        identity(
            get("expressed.accessions").map(|a| a >= 1),
            "expressed.accessions >= 1 (a list with no accession is refused)",
        );
        identity(
            get("expressed.invalid").map(|i| i == 0),
            "expressed.invalid = 0 (a list with an invalid accession is refused, so none is recorded)",
        );
        identity(
            match (
                get("links.true"),
                get("links.false"),
                get("links.null"),
                written,
            ) {
                (Some(t), Some(f), Some(n), Some(w)) => Some(t + f + n == w),
                _ => None,
            },
            "links.true + false + null = counts.links.written",
        );
        identity(
            sum_map(g, "links.null_by_reason")
                .zip(get("links.null"))
                .map(|(a, b)| a == b),
            "links.null = sum(null_by_reason)",
        );
        identity(
            match (
                get("kinases.in_kinome"),
                get("kinases.detected"),
                get("kinases.not_detected"),
            ) {
                (Some(k), Some(d), Some(n)) => Some(k == d + n),
                _ => None,
            },
            "kinases.in_kinome = detected + not_detected",
        );
        identity(
            get("kinases.detected")
                .zip(get("expressed.accessions"))
                .map(|(d, a)| d <= a),
            "kinases.detected <= expressed.accessions",
        );
        // The rows.
        let s = &acc.gate_seen;
        let null_rows: u64 = s.null_by_reason.values().sum();
        for (what, rows, want) in [
            ("true", s.true_links, get("links.true")),
            ("false", s.false_links, get("links.false")),
            ("null", null_rows, get("links.null")),
        ] {
            if want.is_some_and(|w| w != rows) {
                self.error(
                    "counts.rows",
                    format!(
                        "{rows} links have gate {what} in links.parquet, the manifest says {}",
                        want.unwrap_or(0)
                    ),
                );
            }
        }
        if let Some(n) = links.and_then(|t| t.nulls.get("gate").copied()) {
            if n != null_rows {
                self.error(
                    "counts.rows",
                    format!("{n} null gates in links.parquet, but {null_rows} links lack a kinase accession"),
                );
            }
        }
        for (reason, rows) in &s.null_by_reason {
            let want = g
                .pointer(&format!("/links/null_by_reason/{reason}"))
                .and_then(Value::as_u64)
                .unwrap_or(0);
            if want != *rows {
                self.error(
                    "counts.rows",
                    format!("{rows} links have a null gate for {reason} in links.parquet, the manifest says {want}"),
                );
            }
        }
        // Kinases seen on links are some of the kinome's.
        for (what, seen, key) in [
            ("detected", s.true_enzymes.len() as u64, "kinases.detected"),
            (
                "not detected",
                s.false_enzymes.len() as u64,
                "kinases.not_detected",
            ),
        ] {
            if get(key).is_some_and(|k| seen > k) {
                self.error(
                    "counts.identity",
                    format!(
                        "gate: links.parquet has {seen} distinct kinases {what}, more than the manifest's {key}"
                    ),
                );
            }
        }
    }

    /// The `context` block against the tables: nulls per context column equal the manifest's counts (a network that was
    /// omitted has only nulls), and the block's own sums agree.
    fn check_context(&mut self, m: &Value, links: Option<&Table>) {
        let Some(ctx) = m.get("context").filter(|c| !c.is_null()) else {
            return;
        };
        let written = count(m, "counts.links.written");
        for (i, name) in ["omnipath", "string"].into_iter().enumerate() {
            let raw = crate::context::CONTEXT_COLUMNS[2 * i];
            let dc = crate::context::CONTEXT_COLUMNS[2 * i + 1];
            let nulls = |c: &str| links.and_then(|t| t.nulls.get(c).copied());
            let net = ctx.pointer(&format!("/networks/{name}"));
            let Some(net) = net.filter(|n| n.is_object()) else {
                // Omitted: every link has a null.
                if net.is_some() {
                    for c in [raw, dc] {
                        if let (Some(n), Some(w)) = (nulls(c), written) {
                            if n != w {
                                self.error(
                                    "counts.rows",
                                    format!("{name} was omitted, so every link has a null {c}; links.parquet has {n} nulls for {w} links"),
                                );
                            }
                        }
                    }
                }
                continue;
            };
            let mut identity = |ok: Option<bool>, what: String| {
                if ok == Some(false) {
                    self.findings.push(Finding {
                        severity: Severity::Error,
                        code: "counts.identity",
                        message: format!("context {name}: {what} does not hold"),
                    });
                }
            };
            let get = |p: &str| count(net, p);
            identity(
                get("counts.links").zip(written).map(|(a, b)| a == b),
                "counts.links = counts.links.written".to_string(),
            );
            identity(
                sum_map(net, "counts.null_by_reason")
                    .zip(get("counts.links_null_context"))
                    .map(|(a, b)| a == b),
                "links_null_context = sum(null_by_reason)".to_string(),
            );
            identity(
                get("counts.links_null_context_dc")
                    .zip(
                        get("counts.links_null_context")
                            .zip(get("counts.dc_null_substrate_isolated")),
                    )
                    .map(|(d, (r, i))| d == r + i),
                "links_null_context_dc = links_null_context + dc_null_substrate_isolated"
                    .to_string(),
            );
            identity(
                match (
                    get("counts.kinases.distinct"),
                    get("counts.kinases.present"),
                    get("counts.kinases.missing"),
                    get("counts.kinases.invalid_accession"),
                ) {
                    (Some(d), Some(p), Some(x), Some(v)) => Some(d == p + x + v),
                    _ => None,
                },
                "kinases.distinct = present + missing + invalid_accession".to_string(),
            );
            identity(
                match (
                    get("counts.substrates.distinct"),
                    get("counts.substrates.present"),
                    get("counts.substrates.missing"),
                ) {
                    (Some(d), Some(p), Some(x)) => Some(d == p + x),
                    _ => None,
                },
                "substrates.distinct = present + missing".to_string(),
            );
            identity(
                get("rwr.kinases_walked")
                    .zip(get("counts.kinases.present"))
                    .map(|(a, b)| a == b),
                "rwr.kinases_walked = kinases.present".to_string(),
            );
            for (c, key) in [
                (raw, "counts.links_null_context"),
                (dc, "counts.links_null_context_dc"),
            ] {
                if let (Some(n), Some(want)) = (nulls(c), get(key)) {
                    if n != want {
                        self.error(
                            "counts.rows",
                            format!("{n} null {c} in links.parquet, the manifest says {want}"),
                        );
                    }
                }
            }
        }
    }

    /// Compare `sites.csv` with the counts: every input row, used and unused by reason, links kept.
    fn check_site_rows(&mut self, s: &Sites, m: &Value) {
        let col = |name: &str| SITES_COLUMNS.iter().position(|c| *c == name).unwrap_or(0);
        let (status, reason, links) = (col("status"), col("reason"), col("links"));
        let mut used = 0u64;
        let mut unused: BTreeMap<String, u64> = BTreeMap::new();
        let mut links_sum = 0u64;
        let mut bad_links = 0usize;
        for r in &s.rows {
            match r[status].as_str() {
                "used" => used += 1,
                "unused" => *unused.entry(r[reason].clone()).or_insert(0) += 1,
                _ => {
                    self.error(
                        "sites.columns",
                        format!(
                            "sites.csv status {:?} is neither used nor unused",
                            r[status]
                        ),
                    );
                    return;
                }
            }
            match r[links].parse::<u64>() {
                Ok(n) => links_sum += n,
                Err(_) => bad_links += 1,
            }
        }
        if bad_links > 0 {
            self.error(
                "sites.columns",
                format!("{bad_links} sites.csv rows have a links count that is not a number"),
            );
        }
        if let Some(read) = count(m, "counts.sites.read") {
            if read != s.rows.len() as u64 {
                self.error(
                    "counts.rows",
                    format!(
                        "sites.csv has {} rows, counts.sites.read is {read}",
                        s.rows.len()
                    ),
                );
            }
        }
        if let Some(u) = count(m, "counts.sites.used") {
            if u != used {
                self.error(
                    "counts.rows",
                    format!("sites.csv has {used} used rows, counts.sites.used is {u}"),
                );
            }
        }
        let reasons: BTreeMap<String, u64> = m
            .pointer("/counts/sites/unused_by_reason")
            .and_then(Value::as_object)
            .map(|o| {
                o.iter()
                    .filter_map(|(k, v)| v.as_u64().map(|n| (k.clone(), n)))
                    .collect()
            })
            .unwrap_or_default();
        if m.pointer("/counts/sites/unused_by_reason").is_some() && reasons != unused {
            self.error(
                "counts.rows",
                format!(
                    "sites.csv unused reasons {unused:?} differ from unused_by_reason {reasons:?}"
                ),
            );
        }
        if let Some(w) = count(m, "counts.links.written") {
            if links_sum != w {
                self.error(
                    "counts.rows",
                    format!("sites.csv links sum to {links_sum}, counts.links.written is {w}"),
                );
            }
        }
    }

    /// The licence summary, when the bundle holds scores.
    fn check_licence(&mut self, m: &Value, links_rows: Option<u64>) {
        let has_scores = links_rows.is_some_and(|n| n > 0)
            || count(m, "counts.links.written").is_some_and(|n| n > 0);
        if !has_scores {
            return;
        }
        let listed = m
            .pointer("/licences/licences")
            .and_then(Value::as_array)
            .is_some_and(|a| a.iter().any(|v| v.as_str() == Some(KL_LICENCE)));
        let noted = m
            .pointer("/licences/notes")
            .and_then(Value::as_array)
            .is_some_and(|a| {
                a.iter()
                    .any(|v| v.as_str().is_some_and(|s| s.contains(KL_LICENCE)))
            });
        let non_commercial = m
            .pointer("/licences/non_commercial")
            .and_then(Value::as_bool)
            == Some(true);
        if !listed || !noted || !non_commercial {
            self.error(
                "licence.kinase_library",
                format!(
                    "the bundle holds Kinase Library scores ({KL_LICENCE}): the licence list {}, a note {}, non_commercial {}",
                    if listed { "has it" } else { "lacks it" },
                    if noted { "mentions it" } else { "does not mention it" },
                    if non_commercial { "is true" } else { "is not true" },
                ),
            );
        }
    }
}

/// What was read from a parquet table.
struct Table {
    /// Rows decoded.
    rows: u64,
    /// Nulls by column.
    nulls: BTreeMap<String, u64>,
    /// Column name, Arrow type text, nullable; in file order.
    columns: Vec<(String, String, bool)>,
}

/// The rows of `sites.csv` (without the header).
struct Sites {
    rows: Vec<Vec<String>>,
}

fn read_parquet(path: &Path, visit: &mut dyn FnMut(&RecordBatch)) -> Result<Table, String> {
    let f = File::open(path).map_err(|e| e.to_string())?;
    let b = ParquetRecordBatchReaderBuilder::try_new(f).map_err(|e| e.to_string())?;
    let columns: Vec<(String, String, bool)> = b
        .schema()
        .fields()
        .iter()
        .map(|f| (f.name().clone(), f.data_type().to_string(), f.is_nullable()))
        .collect();
    let footer = b.metadata().file_metadata().num_rows();
    let reader = b.build().map_err(|e| e.to_string())?;
    let mut rows = 0u64;
    let mut nulls: BTreeMap<String, u64> = BTreeMap::new();
    for batch in reader {
        let batch = batch.map_err(|e| e.to_string())?;
        visit(&batch);
        rows += batch.num_rows() as u64;
        for (f, c) in batch.schema().fields().iter().zip(batch.columns()) {
            *nulls.entry(f.name().clone()).or_insert(0) += c.null_count() as u64;
        }
    }
    if i64::try_from(rows).ok() != Some(footer) {
        return Err(format!("{rows} rows decoded, the footer says {footer}"));
    }
    Ok(Table {
        rows,
        nulls,
        columns,
    })
}

/// Run `f`, turning a panic of a third-party decoder on damaged input into an error.
fn guarded<T>(f: impl FnOnce() -> T) -> Result<T, String> {
    std::panic::catch_unwind(AssertUnwindSafe(f))
        .map_err(|_| "the parquet reader failed on this file".to_string())
}

/// Differences between the table's columns and a schema's `required` list, types and nullability.
fn column_problems(
    found: &[(String, String, bool)],
    schema: &Value,
    (context, gate, probability): (bool, bool, bool),
) -> Vec<String> {
    let mut out = Vec::new();
    let mut want: Vec<&str> = schema
        .get("required")
        .and_then(Value::as_array)
        .map(|a| a.iter().filter_map(Value::as_str).collect())
        .unwrap_or_default();
    if context {
        want.extend(crate::context::CONTEXT_COLUMNS);
    }
    if gate {
        want.push(super::GATE_COLUMN);
    }
    if probability {
        want.push(super::PROBABILITY_COLUMN);
    }
    let names: Vec<&str> = found.iter().map(|c| c.0.as_str()).collect();
    if names != want {
        out.push(format!("columns are {names:?}, expected {want:?}"));
        return out;
    }
    for (name, ty, nullable) in found {
        let p = &schema["properties"][name.as_str()];
        let want_ty = p.get("x-arrow-type").and_then(Value::as_str).unwrap_or("");
        if ty != want_ty {
            out.push(format!("{name} is {ty}, expected {want_ty}"));
        }
        let may_be_null = p
            .get("type")
            .and_then(Value::as_array)
            .is_some_and(|a| a.iter().any(|v| v.as_str() == Some("null")));
        if *nullable != may_be_null {
            out.push(format!(
                "{name} is {}, expected {}",
                if *nullable {
                    "nullable"
                } else {
                    "not nullable"
                },
                if may_be_null {
                    "nullable"
                } else {
                    "not nullable"
                }
            ));
        }
    }
    out
}

/// A non-negative integer at a dotted path of the manifest (`counts.links.kept`), `None` when absent or not one.
fn count(m: &Value, path: &str) -> Option<u64> {
    let mut v = m;
    for k in path.split('.') {
        v = v.get(k)?;
    }
    v.as_u64()
}

/// The sum of the values of an object of counts at a dotted path, `None` when absent or not counts.
fn sum_map(m: &Value, path: &str) -> Option<u64> {
    let mut v = m;
    for k in path.split('.') {
        v = v.get(k)?;
    }
    v.as_object()?
        .values()
        .map(Value::as_u64)
        .try_fold(0u64, |acc, n| n.map(|n| acc + n))
}

/// Names of the entries of a folder.
fn list_names(dir: &Path) -> std::io::Result<Vec<String>> {
    let mut out = Vec::new();
    for e in std::fs::read_dir(dir)? {
        let e = e?;
        out.push(e.file_name().to_string_lossy().into_owned());
    }
    out.sort();
    Ok(out)
}

/// Size and sha256 of a file, streamed.
fn digest(path: &Path) -> std::io::Result<(u64, String)> {
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut total = 0u64;
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
        total += n as u64;
    }
    let sha: String = h.finalize().iter().map(|b| format!("{b:02x}")).collect();
    Ok((total, sha))
}

/// Parse RFC 4180 text into records of fields. A quoted field may hold commas, newlines and doubled quotes. A line
/// ending may be LF or CRLF; a final line without one is a record. An unterminated quote is an error.
fn parse_csv(text: &str) -> Result<Vec<Vec<String>>, String> {
    let mut records = Vec::new();
    let mut fields: Vec<String> = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if quoted {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    field.push('"');
                } else {
                    quoted = false;
                }
            } else {
                field.push(c);
            }
        } else {
            match c {
                '"' if field.is_empty() => quoted = true,
                ',' => fields.push(std::mem::take(&mut field)),
                '\n' => {
                    fields.push(std::mem::take(&mut field));
                    records.push(std::mem::take(&mut fields));
                }
                '\r' => {}
                _ => field.push(c),
            }
        }
    }
    if quoted {
        return Err("a quoted field is not closed".into());
    }
    if !field.is_empty() || !fields.is_empty() {
        fields.push(field);
        records.push(fields);
    }
    Ok(records)
}

/// A shape, written out from `schema/manifest.schema.json`: the types, required and extra keys, enumerations and
/// patterns of the schema. Written in Rust because the JSON Schema validator is a dev-dependency only (see
/// `Cargo.toml`). Not mirrored: the numeric bounds, except the non-negative integers and the timings, and the
/// `minItems` of `citations`. The tests compare this shape with the schema on a set of changed manifests.
enum T {
    /// An integer >= 0.
    Int,
    /// A number >= 0.
    Pos,
    /// Any number.
    Num,
    Str,
    Bool,
    /// `YYYY-MM-DDTHH:MM:SSZ`.
    Ts,
    /// Lower-case hex of 64 digits.
    Sha,
    /// Lower-case hex of this many digits.
    Hex(usize),
    /// This string.
    Const(&'static str),
    /// One of these strings.
    Enum(&'static [&'static str]),
    /// `null`, or the shape.
    Opt(&'static T),
    /// An object with exactly these keys, all required.
    Obj(&'static [(&'static str, &'static T)]),
    /// An object whose values have the shape.
    Map(&'static T),
    /// An array of the shape.
    Arr(&'static T),
    /// Anything (a block copied from another source's manifest).
    Any,
}

static SITES_COUNTS: T = T::Obj(&[
    ("read", &T::Int),
    ("used", &T::Int),
    ("unused", &T::Int),
    ("unused_by_reason", &T::Map(&T::Int)),
    ("scored_serthr", &T::Int),
    ("scored_tyr", &T::Int),
    ("encode_failed", &T::Int),
    ("zero_links", &T::Int),
]);
static LINKS_COUNTS: T = T::Obj(&[
    ("evaluated", &T::Int),
    ("kept", &T::Int),
    (
        "dropped",
        &T::Obj(&[
            ("min_percentile", &T::Int),
            ("no_percentile", &T::Int),
            ("top_k", &T::Int),
            ("total", &T::Int),
        ]),
    ),
    ("written", &T::Int),
    ("missing_percentile", &T::Int),
]);
static EDGES_COUNTS: T = T::Obj(&[
    ("links_with_ids", &T::Int),
    ("written", &T::Int),
    ("collapsed", &T::Int),
    ("not_written", &T::Map(&T::Int)),
]);
static MATRIX: T = T::Obj(&[
    ("total", &T::Int),
    ("canonical", &T::Int),
    ("non_canonical", &T::Int),
    ("scored", &T::Int),
]);
static COUNTS: T = T::Obj(&[
    ("sites", &SITES_COUNTS),
    ("links", &LINKS_COUNTS),
    ("edges", &EDGES_COUNTS),
    ("matrices", &T::Map(&MATRIX)),
]);
static SITES_INPUT: T = T::Obj(&[
    ("file", &T::Opt(&T::Str)),
    ("sha256", &T::Sha),
    ("rows", &T::Int),
    (
        "shape",
        &T::Enum(&["columns", "site_id", "window", "entities"]),
    ),
    ("ptm_assumed", &T::Bool),
]);
static SEQUENCES_INPUT: T = T::Obj(&[
    ("file", &T::Opt(&T::Str)),
    ("sha256", &T::Sha),
    ("records_read", &T::Int),
    ("records_kept", &T::Int),
    ("skipped", &T::Map(&T::Int)),
    ("nonstandard", &T::Int),
]);
static LIBRARY_INPUT: T = T::Obj(&[
    ("package", &T::Str),
    ("source", &T::Opt(&T::Str)),
    ("version", &T::Opt(&T::Str)),
    ("url", &T::Opt(&T::Str)),
    ("sdist_sha256", &T::Opt(&T::Sha)),
    ("path", &T::Opt(&T::Str)),
    ("retrieved", &T::Opt(&T::Str)),
    ("licence", &T::Const(KL_LICENCE)),
    ("cache_key", &T::Sha),
    (
        "warnings",
        &T::Arr(&T::Obj(&[
            ("kind", &T::Opt(&T::Enum(&["ser_thr", "tyrosine"]))),
            ("subject", &T::Str),
            ("reason", &T::Str),
        ])),
    ),
]);
static OPTIONS: T = T::Obj(&[
    ("parity", &T::Bool),
    ("score_decimals", &T::Int),
    ("percentile_decimals", &T::Int),
    ("min_percentile", &T::Opt(&T::Num)),
    ("top_k", &T::Opt(&T::Int)),
    ("include_noncanonical", &T::Bool),
    ("scoring_mode", &T::Str),
    ("parity_library_verified", &T::Bool),
    ("known_limits", &T::Arr(&T::Str)),
]);
static LICENCES: T = T::Obj(&[
    ("licences", &T::Arr(&T::Str)),
    ("non_commercial", &T::Bool),
    ("no_redistribution", &T::Bool),
    ("notes", &T::Arr(&T::Str)),
    (
        "inputs",
        &T::Arr(&T::Obj(&[
            ("name", &T::Str),
            ("licence", &T::Str),
            ("note", &T::Opt(&T::Str)),
        ])),
    ),
]);
static CITATION: T = T::Obj(&[
    ("authors", &T::Str),
    ("title", &T::Str),
    ("journal", &T::Str),
    ("year", &T::Int),
    ("volume", &T::Int),
    ("pages", &T::Str),
    ("doi", &T::Str),
]);
static NET_FILE: T = T::Obj(&[("role", &T::Str), ("file", &T::Str), ("sha256", &T::Sha)]);
static NET_GRAPH: T = T::Obj(&[
    ("rows_read", &T::Int),
    ("edges", &T::Int),
    ("nodes", &T::Int),
    ("isolated_nodes", &T::Int),
    ("duplicates_merged", &T::Int),
    ("skipped", &T::Map(&T::Int)),
    ("adjusted", &T::Map(&T::Int)),
    ("node_rows_read", &T::Int),
    ("node_skipped", &T::Map(&T::Int)),
]);
static NET_MAPPING: T = T::Obj(&[
    ("alias_rows_read", &T::Int),
    ("alias_rows_bad", &T::Int),
    ("alias_rows_uniprot_ac", &T::Int),
    ("alias_rows_not_accession", &T::Int),
    ("string_ids_with_uniprot_ac", &T::Int),
    ("ids_mapped", &T::Int),
    ("ids_ambiguous", &T::Int),
    ("ids_not_in_known_set", &T::Int),
    ("ids_sharing_accession", &T::Int),
    ("ids_single_accession", &T::Int),
    ("ids_resolved_by_known", &T::Int),
    ("known_set", &T::Opt(&NET_KNOWN)),
]);
static NET_KNOWN: T = T::Obj(&[
    ("source", &T::Str),
    ("size", &T::Int),
    ("file", &T::Opt(&T::Str)),
    ("sha256", &T::Opt(&T::Sha)),
]);
static NET_COUNTS: T = T::Obj(&[
    (
        "kinases",
        &T::Obj(&[
            ("distinct", &T::Int),
            ("present", &T::Int),
            ("missing", &T::Int),
            ("invalid_accession", &T::Int),
            ("without_accession", &T::Int),
        ]),
    ),
    (
        "substrates",
        &T::Obj(&[
            ("distinct", &T::Int),
            ("present", &T::Int),
            ("missing", &T::Int),
        ]),
    ),
    ("links", &T::Int),
    ("links_null_context", &T::Int),
    ("links_null_context_dc", &T::Int),
    ("null_by_reason", &T::Map(&T::Int)),
    ("dc_null_substrate_isolated", &T::Int),
    ("links_non_converged_source", &T::Int),
]);
static NETWORK: T = T::Obj(&[
    ("kind", &T::Enum(&["omnipath", "string"])),
    ("format", &T::Opt(&T::Str)),
    ("source_version", &T::Opt(&T::Str)),
    ("files", &T::Arr(&NET_FILE)),
    ("licence", &T::Opt(&T::Str)),
    ("licence_url", &T::Opt(&T::Str)),
    ("licences_block", &T::Any),
    ("changes", &T::Arr(&T::Str)),
    ("parameters", &T::Map(&T::Str)),
    ("weights", &T::Str),
    ("threshold", &T::Opt(&T::Int)),
    ("credit", &T::Opt(&T::Str)),
    ("graph", &NET_GRAPH),
    ("mapping", &T::Opt(&NET_MAPPING)),
    (
        "rwr",
        &T::Obj(&[("kinases_walked", &T::Int), ("not_converged", &T::Int)]),
    ),
    ("counts", &NET_COUNTS),
]);
static OUTPUT_ROW: T = T::Obj(&[
    ("file", &T::Str),
    ("rows", &T::Int),
    ("bytes", &T::Int),
    ("sha256", &T::Sha),
]);
static CONTEXT_PARENT: T = T::Obj(&[
    ("manifest_sha256", &T::Sha),
    ("created", &T::Opt(&T::Ts)),
    (
        "generator",
        &T::Opt(&T::Obj(&[
            ("name", &T::Const("ptmlink")),
            ("version", &T::Str),
            ("git_commit", &T::Opt(&T::Hex(40))),
        ])),
    ),
    ("outputs", &T::Arr(&OUTPUT_ROW)),
]);
static CONTEXT: T = T::Obj(&[
    (
        "rwr",
        &T::Obj(&[
            ("restart", &T::Num),
            ("tol", &T::Num),
            ("max_iter", &T::Int),
        ]),
    ),
    ("degree_correction", &T::Str),
    (
        "networks",
        &T::Obj(&[
            ("omnipath", &T::Opt(&NETWORK)),
            ("string", &T::Opt(&NETWORK)),
        ]),
    ),
    ("parent", &T::Opt(&CONTEXT_PARENT)),
]);
static GATE: T = T::Obj(&[
    ("rule", &T::Const(crate::expression::GATE_RULE)),
    ("note", &T::Const(crate::expression::GATE_NOTE)),
    (
        "expressed",
        &T::Obj(&[
            ("file", &T::Str),
            ("sha256", &T::Sha),
            ("rows_read", &T::Int),
            ("accessions", &T::Int),
            ("duplicates", &T::Int),
            ("invalid", &T::Int),
        ]),
    ),
    (
        "links",
        &T::Obj(&[
            ("true", &T::Int),
            ("false", &T::Int),
            ("null", &T::Int),
            ("null_by_reason", &T::Map(&T::Int)),
        ]),
    ),
    (
        "kinases",
        &T::Obj(&[
            ("in_kinome", &T::Int),
            ("detected", &T::Int),
            ("not_detected", &T::Int),
            ("without_accession", &T::Int),
            ("invalid_accession", &T::Int),
        ]),
    ),
]);
static CALIBRATION: T = T::Obj(&[
    ("file", &T::Str),
    ("sha256", &T::Sha),
    (
        "format",
        &T::Const(crate::calibrate::model::CALIBRATION_FORMAT),
    ),
    ("created", &T::Ts),
    ("fitted_with", &T::Any),
    ("matrix", &T::Any),
    ("networks", &T::Any),
    ("rwr", &T::Any),
    ("features", &T::Arr(&T::Str)),
    ("isotonic", &T::Bool),
    ("score_kind", &T::Const("probability")),
    (
        "counts",
        &T::Obj(&[
            ("links", &T::Int),
            ("with_probability", &T::Int),
            ("null", &T::Int),
            ("null_by_reason", &T::Map(&T::Int)),
            ("links_with_imputation", &T::Int),
            ("imputed", &T::Map(&T::Int)),
        ]),
    ),
    ("licence", &T::Any),
]);

static MANIFEST: T = T::Obj(&[
    ("format", &T::Const(MANIFEST_FORMAT)),
    (
        "generator",
        &T::Obj(&[
            ("name", &T::Const("ptmlink")),
            ("version", &T::Str),
            ("git_commit", &T::Opt(&T::Hex(40))),
        ]),
    ),
    (
        "edges",
        &T::Obj(&[
            ("source_db", &T::Str),
            ("score_kind", &T::Enum(&["percentile", "probability"])),
            ("dedup_rule", &T::Str),
        ]),
    ),
    ("created", &T::Ts),
    ("timings_recorded", &T::Bool),
    ("timings", &T::Map(&T::Pos)),
    (
        "inputs",
        &T::Obj(&[
            ("sites", &SITES_INPUT),
            ("sequences", &T::Opt(&SEQUENCES_INPUT)),
            ("library", &LIBRARY_INPUT),
        ]),
    ),
    ("options", &OPTIONS),
    ("counts", &COUNTS),
    (
        "outputs",
        &T::Arr(&T::Obj(&[
            (
                "file",
                &T::Enum(&["links.parquet", "links.csv", "edges.parquet", "sites.csv"]),
            ),
            ("rows", &T::Int),
            ("bytes", &T::Int),
            ("sha256", &T::Sha),
        ])),
    ),
    ("licences", &LICENCES),
    ("citations", &T::Arr(&CITATION)),
]);

/// Differences between a manifest and the shape of `schema/manifest.schema.json`, as sentences with JSON paths.
/// Empty when the manifest has the shape.
pub fn manifest_errors(m: &Value) -> Vec<String> {
    let mut errs = Vec::new();
    // `context`, `gate` and `calibration` are the optional keys (additive in format 1): each is checked on its own,
    // present or not.
    let optional: [(&str, &T); 3] = [
        ("context", &CONTEXT),
        ("gate", &GATE),
        ("calibration", &CALIBRATION),
    ];
    match m.as_object() {
        Some(o) if optional.iter().any(|(k, _)| o.contains_key(*k)) => {
            let mut rest = o.clone();
            let taken: Vec<(Option<Value>, &str, &T)> = optional
                .iter()
                .map(|(k, t)| (rest.remove(*k), *k, *t))
                .collect();
            walk(&MANIFEST, &Value::Object(rest), "", &mut errs);
            for (v, k, t) in taken {
                if let Some(v) = v {
                    walk(t, &v, &format!("/{k}"), &mut errs);
                }
            }
        }
        _ => walk(&MANIFEST, m, "", &mut errs),
    }
    errs
}

fn is_hex(s: &str, n: usize) -> bool {
    s.len() == n
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn is_timestamp(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() == 20
        && b.iter().enumerate().all(|(i, c)| match i {
            4 | 7 => *c == b'-',
            10 => *c == b'T',
            13 | 16 => *c == b':',
            19 => *c == b'Z',
            _ => c.is_ascii_digit(),
        })
}

fn walk(t: &T, v: &Value, path: &str, errs: &mut Vec<String>) {
    let at = if path.is_empty() { "/" } else { path };
    let fail = |errs: &mut Vec<String>, what: &str| errs.push(format!("{at}: expected {what}"));
    match t {
        T::Int => {
            if v.as_u64().is_none() {
                fail(errs, "an integer >= 0");
            }
        }
        T::Pos => {
            if !v.as_f64().is_some_and(|x| x >= 0.0) {
                fail(errs, "a number >= 0");
            }
        }
        T::Num => {
            if !v.is_number() {
                fail(errs, "a number");
            }
        }
        T::Str => {
            if !v.is_string() {
                fail(errs, "a string");
            }
        }
        T::Bool => {
            if !v.is_boolean() {
                fail(errs, "a boolean");
            }
        }
        T::Ts => {
            if !v.as_str().is_some_and(is_timestamp) {
                fail(errs, "a UTC time YYYY-MM-DDTHH:MM:SSZ");
            }
        }
        T::Sha => {
            if !v.as_str().is_some_and(|s| is_hex(s, 64)) {
                fail(errs, "a sha256 (64 lower-case hex digits)");
            }
        }
        T::Hex(n) => {
            if !v.as_str().is_some_and(|s| is_hex(s, *n)) {
                fail(errs, &format!("{n} lower-case hex digits"));
            }
        }
        T::Const(c) => {
            if v.as_str() != Some(c) {
                fail(errs, &format!("\"{c}\""));
            }
        }
        T::Enum(opts) => {
            if !v.as_str().is_some_and(|s| opts.contains(&s)) {
                fail(errs, &format!("one of {opts:?}"));
            }
        }
        T::Opt(inner) => {
            if !v.is_null() {
                walk(inner, v, path, errs);
            }
        }
        T::Obj(fields) => match v.as_object() {
            None => fail(errs, "an object"),
            Some(o) => {
                for (k, sub) in fields.iter() {
                    match o.get(*k) {
                        None => errs.push(format!("{path}/{k}: missing")),
                        Some(x) => walk(sub, x, &format!("{path}/{k}"), errs),
                    }
                }
                for k in o.keys() {
                    if !fields.iter().any(|(f, _)| f == k) {
                        errs.push(format!("{path}/{k}: not a key of the schema"));
                    }
                }
            }
        },
        T::Map(inner) => match v.as_object() {
            None => fail(errs, "an object"),
            Some(o) => {
                for (k, x) in o {
                    walk(inner, x, &format!("{path}/{k}"), errs);
                }
            }
        },
        T::Any => {}
        T::Arr(inner) => match v.as_array() {
            None => fail(errs, "an array"),
            Some(a) => {
                for (i, x) in a.iter().enumerate() {
                    walk(inner, x, &format!("{path}/{i}"), errs);
                }
            }
        },
    }
}

#[cfg(test)]
mod tests {
    use super::parse_csv;

    #[test]
    fn csv_records_with_quotes_and_line_endings() {
        let r = parse_csv("a,\"b,c\",\"d\"\"e\"\r\n1,,\"x\ny\"\n").unwrap();
        assert_eq!(r[0], vec!["a", "b,c", "d\"e"]);
        assert_eq!(r[1], vec!["1", "", "x\ny"]);
        assert_eq!(r.len(), 2);
        assert_eq!(parse_csv("a,b").unwrap(), vec![vec!["a", "b"]]);
        assert!(parse_csv("a,\"b").is_err());
    }
}
