//! The rows of the benchmark: one per link (one matrix of a kinase at a site) of the used sites.
//!
//! The rules are those of `ptmlink calibrate` (`ptmlink::calibrate::bundles`, spec 5.4), restated here because the
//! harness also needs, for every row, its site, the kinase type and the kinase's gene name, which that collector does
//! not keep (a test compares the counts with it):
//!
//! * a link is **positive** when its `(enzyme_id, site_id)` is a curated pair;
//! * the negatives of a site are its other links of the same `kin_type` as a usable positive (the scored kinases that
//!   are not curated for it: the closed-world assumption of spec 5.4);
//! * a site with no usable positive is **not used**, and is counted with its links;
//! * a site seen again in a later bundle is counted as a duplicate and not used twice;
//! * nothing is dropped silently: a link that cannot be a row is counted by reason (`no_site_id`, `no_enzyme_id`,
//!   `no_percentile`, `no_log2_score`) and so is every curated pair that did not become a positive row.
//!
//! The Kinase Library values (percentile, log2 score) live only in memory here and are never written out.

use arrow_array::{Array, Float64Array, RecordBatch, StringArray, UInt32Array};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::calibrate::bundles::{BundleInfo, open_bundle};
use ptmlink::calibrate::curated::CuratedPairs;
use ptmlink::expression::ExpressionTable;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::Path;

/// Why the rows could not be built.
#[derive(Debug, thiserror::Error)]
pub enum TableError {
    /// An unusable input, with what to do.
    #[error("{0}")]
    Input(String),
}

fn input(m: impl Into<String>) -> TableError {
    TableError::Input(m.into())
}

/// Counts of what reading did, every reason listed.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ReadStats {
    /// Links in the bundles.
    pub links_read: u64,
    /// Sites with at least one link (one per input row of a bundle).
    pub sites_seen: u64,
    /// Sites that became benchmark sites (they have a usable positive).
    pub sites_used: u64,
    /// Sites with links and no usable positive (not used).
    pub sites_without_positive: u64,
    /// Links of those sites.
    pub links_in_sites_without_positive: u64,
    /// Sites already used from an earlier bundle (not used again).
    pub duplicate_sites: u64,
    /// Links of those sites.
    pub links_in_duplicate_sites: u64,
    /// Links that cannot be a row, by reason.
    pub skipped: BTreeMap<&'static str, u64>,
    /// Links of a used site and of another `kin_type` than its positives (not rows).
    pub other_kin_type: u64,
    /// Positive rows.
    pub positives: u64,
    /// Negative rows.
    pub negatives: u64,
    /// Curated pairs given.
    pub curated_pairs: u64,
    /// Curated pairs that are a positive row.
    pub curated_pairs_used: u64,
    /// Curated pairs whose link was seen but is not a row (the site had no usable positive or the link is unusable).
    pub curated_pairs_seen_not_used: u64,
    /// Curated pairs with no link at all in the bundles.
    pub curated_pairs_not_in_links: u64,
    /// Kinases that appear with two `kin_type` values (the first is used).
    pub kinases_mixed_type: u64,
    /// Rows whose kinase has the same (site, kinase) as an earlier row (one row per matrix of a kinase).
    pub rows_repeating_a_pair: u64,
}

/// The benchmark rows, column by column.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// Site index into [`Table::sites`].
    pub site: Vec<u32>,
    /// Kinase index into [`Table::kinases`].
    pub kinase: Vec<u32>,
    /// Substrate protein index into [`Table::proteins`].
    pub protein: Vec<u32>,
    /// Curated pair.
    pub label: Vec<bool>,
    /// Motif percentile, 0 to 100.
    pub percentile: Vec<f64>,
    /// Motif log2 score.
    pub log2_score: Vec<f64>,
    /// Site ids, ascending.
    pub sites: Vec<String>,
    /// Kinase accessions, ascending.
    pub kinases: Vec<String>,
    /// Gene name of each kinase as the bundle gives it (`enzyme_gene`), if any.
    pub kinase_gene: Vec<Option<String>>,
    /// `kin_type` of each kinase (`ser_thr` or `tyrosine`).
    pub kinase_type: Vec<String>,
    /// Substrate protein accessions, ascending.
    pub proteins: Vec<String>,
    /// The expression gate of each kinase: `Some(detected)`, or `None` when no expression list was given.
    pub kinase_gate: Option<Vec<bool>>,
    /// What reading found.
    pub stats: ReadStats,
}

impl Table {
    /// Rows.
    pub fn n(&self) -> usize {
        self.label.len()
    }

    /// Check that all columns agree and every index is in range.
    ///
    /// # Errors
    /// A description of the first inconsistency.
    pub fn validate(&self) -> Result<(), TableError> {
        let n = self.n();
        let same = [
            self.site.len(),
            self.kinase.len(),
            self.protein.len(),
            self.percentile.len(),
            self.log2_score.len(),
        ]
        .iter()
        .all(|l| *l == n);
        if !same {
            return Err(input("the columns of the table have different lengths"));
        }
        if n == 0 {
            return Err(input("the table has no rows"));
        }
        let ok = self.site.iter().all(|i| (*i as usize) < self.sites.len())
            && self
                .kinase
                .iter()
                .all(|i| (*i as usize) < self.kinases.len())
            && self
                .protein
                .iter()
                .all(|i| (*i as usize) < self.proteins.len())
            && self.kinase_gene.len() == self.kinases.len()
            && self.kinase_type.len() == self.kinases.len();
        if !ok {
            return Err(input("an index of the table is out of range"));
        }
        Ok(())
    }

    /// Set the gate of every kinase from the expression list: `true` when its accession is listed. A kinase whose id
    /// is not a canonical accession cannot be gated: that is an error here (the rows come from `enzyme_id`, which the
    /// bundle writer only fills with accessions).
    ///
    /// # Errors
    /// A kinase id that is not a canonical accession.
    pub fn set_gate(&mut self, expressed: &ExpressionTable) -> Result<(), TableError> {
        let mut gate = Vec::with_capacity(self.kinases.len());
        for k in &self.kinases {
            match expressed.gate(Some(k)) {
                Ok(g) => gate.push(g),
                Err(reason) => {
                    return Err(input(format!(
                        "kinase {k} cannot be gated: {reason}; the benchmark rows hold canonical accessions only"
                    )));
                }
            }
        }
        self.kinase_gate = Some(gate);
        Ok(())
    }

    /// The gate of row `i` (`None`: no expression list).
    pub fn gate(&self, i: usize) -> Option<bool> {
        self.kinase_gate
            .as_ref()
            .map(|g| g[self.kinase[i] as usize])
    }

    /// Read the links bundles and label them with the curated pairs.
    ///
    /// # Errors
    /// A bundle that fails `ptmlink check`, or an unreadable `links.parquet`.
    pub fn from_bundles(
        dirs: &[&Path],
        curated: &CuratedPairs,
    ) -> Result<(Table, Vec<BundleInfo>), TableError> {
        let mut c = Collector::default();
        let mut infos = Vec::new();
        for d in dirs {
            let info = open_bundle(d).map_err(|e| input(e.to_string()))?;
            c.add_bundle(d, curated)?;
            infos.push(info);
        }
        let t = c.finish(curated);
        t.validate()?;
        Ok((t, infos))
    }
}

struct Rec {
    site: Option<String>,
    enzyme: Option<String>,
    gene: Option<String>,
    kin_type: String,
    pct: Option<f64>,
    log2: Option<f64>,
}

struct Row {
    label: bool,
    kinase: String,
    gene: Option<String>,
    kin_type: String,
    site: String,
    protein: String,
    pct: f64,
    log2: f64,
}

#[derive(Default)]
struct Collector {
    rows: Vec<Row>,
    stats: ReadStats,
    used_sites: BTreeSet<String>,
    curated_seen: BTreeSet<(String, String)>,
    curated_used: BTreeSet<(String, String)>,
}

fn err_in(path: &Path, e: impl std::fmt::Display) -> TableError {
    input(format!("{}: {e}", path.display()))
}

impl Collector {
    fn add_bundle(&mut self, dir: &Path, curated: &CuratedPairs) -> Result<(), TableError> {
        let path = dir.join("links.parquet");
        let f = File::open(&path).map_err(|e| err_in(&path, e))?;
        let reader = ParquetRecordBatchReaderBuilder::try_new(f)
            .and_then(ParquetRecordBatchReaderBuilder::build)
            .map_err(|e| err_in(&path, e))?;
        let mut group: Vec<Rec> = Vec::new();
        let mut group_row: Option<u32> = None;
        for batch in reader {
            let b = batch.map_err(|e| err_in(&path, e))?;
            for (row, rec) in records(&b).map_err(|m| err_in(&path, m))? {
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
        self.stats.links_read += group.len() as u64;
        self.stats.sites_seen += 1;
        let Some(site) = group.iter().find_map(|r| r.site.clone()) else {
            *self.stats.skipped.entry("no_site_id").or_default() += group.len() as u64;
            return;
        };
        let is_pos = |r: &Rec| {
            r.enzyme
                .as_deref()
                .is_some_and(|e| curated.contains(e, &site))
        };
        for r in &group {
            if is_pos(r) {
                if let Some(e) = &r.enzyme {
                    self.curated_seen.insert((e.clone(), site.clone()));
                }
            }
        }
        if self.used_sites.contains(&site) {
            self.stats.duplicate_sites += 1;
            self.stats.links_in_duplicate_sites += group.len() as u64;
            return;
        }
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
            self.stats.sites_without_positive += 1;
            self.stats.links_in_sites_without_positive += group.len() as u64;
            return;
        }
        self.used_sites.insert(site.clone());
        self.stats.sites_used += 1;
        let protein = site.split('-').next().unwrap_or(&site).to_owned();
        for r in &group {
            let Some(enzyme) = r.enzyme.clone() else {
                *self.stats.skipped.entry("no_enzyme_id").or_default() += 1;
                continue;
            };
            let (Some(pct), Some(log2)) = (
                r.pct.filter(|v| v.is_finite()),
                r.log2.filter(|v| v.is_finite()),
            ) else {
                let why = if r.pct.is_none_or(|v| !v.is_finite()) {
                    "no_percentile"
                } else {
                    "no_log2_score"
                };
                *self.stats.skipped.entry(why).or_default() += 1;
                continue;
            };
            if r.site.is_none() {
                *self.stats.skipped.entry("no_site_id").or_default() += 1;
                continue;
            }
            if !pos_types.contains(r.kin_type.as_str()) {
                self.stats.other_kin_type += 1;
                continue;
            }
            let label = curated.contains(&enzyme, &site);
            if label {
                self.curated_used.insert((enzyme.clone(), site.clone()));
                self.stats.positives += 1;
            } else {
                self.stats.negatives += 1;
            }
            self.rows.push(Row {
                label,
                kinase: enzyme,
                gene: r.gene.clone(),
                kin_type: r.kin_type.clone(),
                site: site.clone(),
                protein: protein.clone(),
                pct,
                log2,
            });
        }
    }

    /// Number the sites, kinases and proteins in ascending order (so the numbering, and with it the folds, does not
    /// depend on the order of the rows).
    fn finish(mut self, curated: &CuratedPairs) -> Table {
        let sites: BTreeSet<&String> = self.rows.iter().map(|r| &r.site).collect();
        let kinases: BTreeSet<&String> = self.rows.iter().map(|r| &r.kinase).collect();
        let proteins: BTreeSet<&String> = self.rows.iter().map(|r| &r.protein).collect();
        let num = |s: &BTreeSet<&String>| -> BTreeMap<String, u32> {
            s.iter()
                .enumerate()
                .map(|(i, k)| ((*k).clone(), i as u32))
                .collect()
        };
        let (sid, kid, pid) = (num(&sites), num(&kinases), num(&proteins));
        let mut gene: Vec<Option<String>> = vec![None; kid.len()];
        let mut ktype: Vec<Option<String>> = vec![None; kid.len()];
        let mut mixed = BTreeSet::new();
        let mut seen_pairs = BTreeSet::new();
        let mut repeats = 0u64;
        let n = self.rows.len();
        let mut t = Table {
            site: Vec::with_capacity(n),
            kinase: Vec::with_capacity(n),
            protein: Vec::with_capacity(n),
            label: Vec::with_capacity(n),
            percentile: Vec::with_capacity(n),
            log2_score: Vec::with_capacity(n),
            sites: sid.keys().cloned().collect(),
            kinases: kid.keys().cloned().collect(),
            kinase_gene: Vec::new(),
            kinase_type: Vec::new(),
            proteins: pid.keys().cloned().collect(),
            kinase_gate: None,
            stats: ReadStats::default(),
        };
        for r in &self.rows {
            let k = kid[&r.kinase];
            if gene[k as usize].is_none() {
                gene[k as usize] = r.gene.clone();
            }
            match &ktype[k as usize] {
                None => ktype[k as usize] = Some(r.kin_type.clone()),
                Some(t0) if *t0 != r.kin_type => {
                    mixed.insert(k);
                }
                _ => {}
            }
            if !seen_pairs.insert((k, sid[&r.site])) {
                repeats += 1;
            }
            t.site.push(sid[&r.site]);
            t.kinase.push(k);
            t.protein.push(pid[&r.protein]);
            t.label.push(r.label);
            t.percentile.push(r.pct);
            t.log2_score.push(r.log2);
        }
        t.kinase_gene = gene;
        t.kinase_type = ktype.into_iter().map(|v| v.unwrap_or_default()).collect();
        self.stats.kinases_mixed_type = mixed.len() as u64;
        self.stats.rows_repeating_a_pair = repeats;
        self.stats.curated_pairs = curated.pairs.len() as u64;
        self.stats.curated_pairs_used = self.curated_used.len() as u64;
        self.stats.curated_pairs_seen_not_used =
            (self.curated_seen.len() - self.curated_used.len()) as u64;
        self.stats.curated_pairs_not_in_links =
            self.stats.curated_pairs - self.curated_seen.len() as u64;
        t.stats = self.stats;
        t
    }
}

fn records(b: &RecordBatch) -> Result<Vec<(u32, Rec)>, String> {
    let col = |name: &str| {
        b.column_by_name(name)
            .ok_or_else(|| format!("links.parquet has no column {name}"))
    };
    let s = |name: &str| -> Result<&StringArray, String> {
        col(name)?
            .as_any()
            .downcast_ref::<StringArray>()
            .ok_or_else(|| format!("column {name} is not a string column"))
    };
    let f = |name: &str| -> Result<&Float64Array, String> {
        col(name)?
            .as_any()
            .downcast_ref::<Float64Array>()
            .ok_or_else(|| format!("column {name} is not a float64 column"))
    };
    let (site, enzyme, gene, kin) = (
        s("site_id")?,
        s("enzyme_id")?,
        s("enzyme_gene")?,
        s("kin_type")?,
    );
    let (log2, pct) = (f("log2_score")?, f("percentile")?);
    let input_row = col("input_row")?
        .as_any()
        .downcast_ref::<UInt32Array>()
        .ok_or("column input_row is not a uint32 column")?;
    let mut out = Vec::with_capacity(b.num_rows());
    for i in 0..b.num_rows() {
        let opt_s = |a: &StringArray| (!a.is_null(i)).then(|| a.value(i).to_owned());
        let opt_f = |a: &Float64Array| (!a.is_null(i)).then(|| a.value(i));
        out.push((
            input_row.value(i),
            Rec {
                site: opt_s(site),
                enzyme: opt_s(enzyme),
                gene: opt_s(gene),
                kin_type: kin.value(i).to_owned(),
                pct: opt_f(pct),
                log2: opt_f(log2),
            },
        ));
    }
    Ok(out)
}
