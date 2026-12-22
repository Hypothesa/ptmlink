//! Reading links bundles into labelled training rows (task 9.3).
//!
//! A row is one link (one matrix of a kinase at a site). Its label is **positive** when its `(enzyme_id, site_id)` is a
//! curated pair. The negatives of a site are the *other* links of the same site and the same `kin_type`: the scored
//! kinases that are not curated for it (the closed-world assumption of spec 5.4: some of them are real substrates
//! nobody has curated yet, so the probabilities are lower bounds and the metrics pessimistic). A site with no positive
//! link is **not used** and is counted, with its links.
//!
//! Nothing is dropped silently: every link that cannot be a row is counted by reason (`no_site_id`, `no_enzyme_id`,
//! `no_percentile`, `no_log2_score`), every site not used is counted, and a site that appears in a second bundle is
//! counted as `duplicate_site` and not used a second time. The curated pairs that did not become a positive are counted
//! by reason too.

use super::curated::CuratedPairs;
use crate::io::check_bundle;
use crate::pipeline::{ErrorKind, PipelineError};
use arrow_array::{Array, BooleanArray, Float64Array, RecordBatch, StringArray, UInt32Array};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::Path;

/// One training row before the features are built.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RawLink {
    /// Curated pair.
    pub label: bool,
    /// Index into [`Collected::kinases`].
    pub kinase: u32,
    /// Index into [`Collected::proteins`].
    pub protein: u32,
    /// Motif percentile.
    pub percentile: f64,
    /// Motif log2 score.
    pub log2_score: f64,
    /// `[omnipath, omnipath_dc, string, string_dc]`; null when the column is absent or null.
    pub context: [Option<f64>; 4],
    /// The gate.
    pub gate: Option<bool>,
}

/// What reading found.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct DataStats {
    /// Links in the bundles.
    pub links_read: u64,
    /// Sites with at least one link, counted once per bundle row group.
    pub sites_seen: u64,
    /// Sites that became training sites (they have a positive).
    pub sites_used: u64,
    /// Sites with links and no positive (not used).
    pub sites_without_positive: u64,
    /// Links of the sites without a positive.
    pub links_in_sites_without_positive: u64,
    /// Sites already used from an earlier bundle row (not used again).
    pub duplicate_sites: u64,
    /// Links of the duplicate sites.
    pub links_in_duplicate_sites: u64,
    /// Links that cannot be a row, by reason.
    pub skipped: BTreeMap<&'static str, u64>,
    /// Links of a used site and of another `kin_type` than its positives (not rows).
    pub other_kin_type: u64,
    /// Positive rows.
    pub positives: u64,
    /// Negative rows.
    pub negatives: u64,
}

/// The rows of all bundles.
#[derive(Debug, Default)]
pub struct Collected {
    /// The rows, in bundle, then input-row, then file order.
    pub rows: Vec<RawLink>,
    /// Kinase accessions, ascending; [`RawLink::kinase`] indexes it.
    pub kinases: Vec<String>,
    /// Substrate protein accessions, ascending.
    pub proteins: Vec<String>,
    /// Counts.
    pub stats: DataStats,
    /// Curated pairs whose link was seen at all (before any skip).
    pub curated_seen: BTreeSet<(String, String)>,
    /// Curated pairs that became a positive row.
    pub curated_used: BTreeSet<(String, String)>,
    /// Sites with a link in any bundle.
    pub sites_in_links: BTreeSet<String>,
}

#[derive(Default)]
struct State {
    rows: Vec<RawLinkRaw>,
    stats: DataStats,
    used_sites: BTreeSet<String>,
    curated_seen: BTreeSet<(String, String)>,
    curated_used: BTreeSet<(String, String)>,
    sites_in_links: BTreeSet<String>,
}

/// A row with accessions still as text.
struct RawLinkRaw {
    link: RawLink,
    kinase: String,
    protein: String,
}

struct Rec {
    site: Option<String>,
    enzyme: Option<String>,
    kin_type: String,
    pct: Option<f64>,
    log2: Option<f64>,
    ctx: [Option<f64>; 4],
    gate: Option<bool>,
}

/// Collects rows bundle by bundle.
#[derive(Default)]
pub struct Collector {
    state: State,
}

fn bundle_err(path: &Path, e: impl std::fmt::Display) -> PipelineError {
    PipelineError::new(ErrorKind::Bundle, format!("{}: {e}", path.display()))
}

impl Collector {
    /// A new, empty collector.
    pub fn new() -> Self {
        Collector::default()
    }

    /// Read `links.parquet` of the bundle `dir`. `has_context` and `has_gate` say which optional columns the manifest
    /// announces.
    ///
    /// # Errors
    /// An unreadable file or a column of an unexpected type.
    pub fn add_bundle(
        &mut self,
        dir: &Path,
        has_context: bool,
        has_gate: bool,
        curated: &CuratedPairs,
    ) -> Result<(), PipelineError> {
        let path = dir.join("links.parquet");
        let f = File::open(&path).map_err(|e| bundle_err(&path, e))?;
        let reader = ParquetRecordBatchReaderBuilder::try_new(f)
            .and_then(ParquetRecordBatchReaderBuilder::build)
            .map_err(|e| bundle_err(&path, e))?;
        let mut group: Vec<Rec> = Vec::new();
        let mut group_row: Option<u32> = None;
        for batch in reader {
            let b = batch.map_err(|e| bundle_err(&path, e))?;
            let recs = records(&b, has_context, has_gate)
                .ok_or_else(|| bundle_err(&path, "unexpected column types in links.parquet"))?;
            for (row, rec) in recs {
                if group_row.is_some_and(|g| g != row) {
                    self.flush(std::mem::take(&mut group), curated);
                }
                group_row = Some(row);
                group.push(rec);
            }
        }
        self.flush(group, curated);
        Ok(())
    }

    fn flush(&mut self, group: Vec<Rec>, curated: &CuratedPairs) {
        if group.is_empty() {
            return;
        }
        let s = &mut self.state;
        s.stats.links_read += group.len() as u64;
        s.stats.sites_seen += 1;
        let Some(site) = group.iter().find_map(|r| r.site.clone()) else {
            *s.stats.skipped.entry("no_site_id").or_default() += group.len() as u64;
            return;
        };
        s.sites_in_links.insert(site.clone());
        // Which links are curated pairs, whatever else is wrong with them.
        let is_pos = |r: &Rec| {
            r.enzyme
                .as_deref()
                .is_some_and(|e| curated.contains(e, &site))
        };
        for r in &group {
            if is_pos(r) {
                if let Some(e) = &r.enzyme {
                    s.curated_seen.insert((e.clone(), site.clone()));
                }
            }
        }
        if s.used_sites.contains(&site) {
            s.stats.duplicate_sites += 1;
            s.stats.links_in_duplicate_sites += group.len() as u64;
            return;
        }
        // A positive that is itself unusable does not make the site usable.
        let usable = |r: &Rec| {
            r.enzyme.is_some()
                && r.site.is_some()
                && r.pct.is_some_and(f64::is_finite)
                && r.log2.is_some_and(f64::is_finite)
        };
        let pos_types: BTreeSet<&str> = group
            .iter()
            .filter(|r| usable(r) && is_pos(r))
            .map(|r| r.kin_type.as_str())
            .collect();
        if pos_types.is_empty() {
            s.stats.sites_without_positive += 1;
            s.stats.links_in_sites_without_positive += group.len() as u64;
            return;
        }
        s.used_sites.insert(site.clone());
        s.stats.sites_used += 1;
        let protein = site_protein(&site);
        for r in &group {
            let Some(enzyme) = r.enzyme.clone() else {
                *s.stats.skipped.entry("no_enzyme_id").or_default() += 1;
                continue;
            };
            let (Some(pct), Some(log2)) = (
                r.pct.filter(|v| v.is_finite()),
                r.log2.filter(|v| v.is_finite()),
            ) else {
                *s.stats
                    .skipped
                    .entry(if r.pct.is_none_or(|v| !v.is_finite()) {
                        "no_percentile"
                    } else {
                        "no_log2_score"
                    })
                    .or_default() += 1;
                continue;
            };
            if r.site.is_none() {
                *s.stats.skipped.entry("no_site_id").or_default() += 1;
                continue;
            }
            if !pos_types.contains(r.kin_type.as_str()) {
                s.stats.other_kin_type += 1;
                continue;
            }
            let label = curated.contains(&enzyme, &site);
            if label {
                s.curated_used.insert((enzyme.clone(), site.clone()));
                s.stats.positives += 1;
            } else {
                s.stats.negatives += 1;
            }
            s.rows.push(RawLinkRaw {
                link: RawLink {
                    label,
                    kinase: 0,
                    protein: 0,
                    percentile: pct,
                    log2_score: log2,
                    context: r.ctx,
                    gate: r.gate,
                },
                kinase: enzyme,
                protein: protein.clone(),
            });
        }
    }

    /// Finish: numbers the kinases and proteins in ascending accession order (so the numbering, and with it the folds,
    /// do not depend on the order of the rows).
    pub fn finish(self) -> Collected {
        let s = self.state;
        let kinases: BTreeSet<&String> = s.rows.iter().map(|r| &r.kinase).collect();
        let proteins: BTreeSet<&String> = s.rows.iter().map(|r| &r.protein).collect();
        let kid: BTreeMap<&String, u32> = kinases
            .iter()
            .enumerate()
            .map(|(i, k)| (*k, i as u32))
            .collect();
        let pid: BTreeMap<&String, u32> = proteins
            .iter()
            .enumerate()
            .map(|(i, k)| (*k, i as u32))
            .collect();
        let rows: Vec<RawLink> = s
            .rows
            .iter()
            .map(|r| RawLink {
                kinase: kid[&r.kinase],
                protein: pid[&r.protein],
                ..r.link
            })
            .collect();
        let (kin_names, prot_names) = (
            kinases.into_iter().cloned().collect(),
            proteins.into_iter().cloned().collect(),
        );
        Collected {
            rows,
            kinases: kin_names,
            proteins: prot_names,
            stats: s.stats,
            curated_seen: s.curated_seen,
            curated_used: s.curated_used,
            sites_in_links: s.sites_in_links,
        }
    }
}

/// The UniProt accession of a canonical site id (`UNIPROT-S-13-phospho`).
fn site_protein(site: &str) -> String {
    site.split('-').next().unwrap_or(site).to_owned()
}

fn records(b: &RecordBatch, has_ctx: bool, has_gate: bool) -> Option<Vec<(u32, Rec)>> {
    // Columns are looked up by name, never by position: a reordered table must not mislabel a column.
    let col = |name: &str| b.column_by_name(name);
    let s = |name: &str| col(name)?.as_any().downcast_ref::<StringArray>();
    let f = |name: &str| col(name)?.as_any().downcast_ref::<Float64Array>();
    let (site, enzyme, kin, log2, pct) = (
        s("site_id")?,
        s("enzyme_id")?,
        s("kin_type")?,
        f("log2_score")?,
        f("percentile")?,
    );
    let input = col("input_row")?.as_any().downcast_ref::<UInt32Array>()?;
    let ctx: Vec<&Float64Array> = if has_ctx {
        crate::context::CONTEXT_COLUMNS
            .iter()
            .map(|c| f(c))
            .collect::<Option<Vec<_>>>()?
    } else {
        Vec::new()
    };
    let gate: Option<&BooleanArray> = if has_gate {
        Some(col("gate")?.as_any().downcast_ref::<BooleanArray>()?)
    } else {
        None
    };
    let mut out = Vec::with_capacity(b.num_rows());
    for i in 0..b.num_rows() {
        let opt_s = |a: &StringArray| (!a.is_null(i)).then(|| a.value(i).to_owned());
        let opt_f = |a: &Float64Array| (!a.is_null(i)).then(|| a.value(i));
        let mut c = [None; 4];
        for (k, a) in ctx.iter().enumerate() {
            c[k] = opt_f(a);
        }
        out.push((
            input.value(i),
            Rec {
                site: opt_s(site),
                enzyme: opt_s(enzyme),
                kin_type: kin.value(i).to_owned(),
                pct: opt_f(pct),
                log2: opt_f(log2),
                ctx: c,
                gate: gate.and_then(|g| (!g.is_null(i)).then(|| g.value(i))),
            },
        ));
    }
    Some(out)
}

/// What a links bundle says about itself, from a `check`-clean folder.
#[derive(Debug, Clone)]
pub struct BundleInfo {
    /// The folder as given.
    pub path: String,
    /// The manifest.
    pub manifest: Value,
    /// sha256 of `manifest.json`.
    pub manifest_sha256: String,
    /// The manifest has a `context` block.
    pub has_context: bool,
    /// The manifest has a `gate` block.
    pub has_gate: bool,
}

/// Open a bundle: it must pass `ptmlink check` (a calibration built on a damaged bundle would copy its damage).
///
/// # Errors
/// A bundle that fails the check or whose manifest cannot be read.
pub fn open_bundle(dir: &Path) -> Result<BundleInfo, PipelineError> {
    let report = check_bundle(dir);
    if !report.ok {
        let first = report
            .findings
            .iter()
            .find(|f| f.severity == crate::io::Severity::Error)
            .map(|f| format!("{}: {}", f.code, f.message))
            .unwrap_or_default();
        return Err(PipelineError::new(
            ErrorKind::Input,
            format!("{} does not pass `ptmlink check` ({first})", dir.display()),
        )
        .hint("run `ptmlink check` on it and fix or re-create the bundle first"));
    }
    let mp = dir.join("manifest.json");
    let text = std::fs::read_to_string(&mp).map_err(|e| bundle_err(&mp, e))?;
    let manifest: Value = serde_json::from_str(&text).map_err(|e| bundle_err(&mp, e))?;
    let mut h = Sha256::new();
    h.update(text.as_bytes());
    let non_null = |k: &str| manifest.get(k).is_some_and(|v| !v.is_null());
    Ok(BundleInfo {
        path: dir.display().to_string(),
        manifest_sha256: crate::data::cache::hex(&h.finalize()),
        has_context: non_null("context"),
        has_gate: non_null("gate"),
        manifest,
    })
}
