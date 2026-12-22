//! Content checks of `ptmlink check`: what the rows of a bundle must satisfy, derived from the bundle's own data and
//! from the constants the writer uses. A bundle whose files were edited and whose manifest hashes were then
//! recomputed still fails here. (The manifest is not signed: a checker cannot prove who wrote a bundle, only that it
//! is internally consistent and has the values the writer would write for its options.)

use super::check::{Finding, Severity};
use super::dedup::DEDUP_RULE_PROBABILITY;
use super::dedup::{Cand, DEDUP_RULE, beats};
use super::manifest::{LICENCE_NOTES, citations_value};
use super::{EDGE_SCORE_KIND, EDGE_SCORE_KIND_PROBABILITY, EDGE_SOURCE_DB, KL_LICENCE};
use crate::ids::{Accession, SiteId};
use crate::percentile::{ScoringMode, round_half_even};
use arrow_array::{
    Array, BooleanArray, Float64Array, Int8Array, RecordBatch, StringArray, UInt32Array,
    cast::AsArray,
};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};

/// Findings of one kind are reported once, with the first example and the count.
#[derive(Default)]
pub(super) struct Issues {
    items: BTreeMap<(&'static str, &'static str), (u64, String)>,
}

impl Issues {
    pub(super) fn add(
        &mut self,
        code: &'static str,
        kind: &'static str,
        message: impl FnOnce() -> String,
    ) {
        let e = self.items.entry((code, kind)).or_insert((0, String::new()));
        if e.0 == 0 {
            e.1 = message();
        }
        e.0 += 1;
    }

    pub(super) fn into_findings(self) -> Vec<Finding> {
        self.items
            .into_iter()
            .map(|((code, _), (n, first))| Finding {
                severity: Severity::Error,
                code,
                message: if n > 1 {
                    format!("{first} (and {} more of this kind)", n - 1)
                } else {
                    first
                },
            })
            .collect()
    }
}

/// One row of `sites.csv`, as far as the content checks need it.
pub(super) struct SiteRow {
    pub site_id: String,
    pub residue: Option<char>,
    pub used: bool,
    pub links: Option<u64>,
}

/// Options and facts from the manifest that the row checks use. Anything missing or of the wrong type is `None` and
/// the check that needs it is skipped (the schema check has already reported it).
#[derive(Default, Clone)]
pub(super) struct Facts {
    pub parity: Option<bool>,
    pub score_decimals: Option<u32>,
    pub percentile_decimals: Option<u32>,
    pub min_percentile: Option<f64>,
    pub top_k: Option<u64>,
    pub db_version: Option<String>,
    pub db_version_known: bool,
    /// The manifest has a `calibration` block: the edge score is the probability.
    pub calibrated: bool,
}

impl Facts {
    pub(super) fn from_manifest(m: &Value) -> Facts {
        let u32_at = |p: &str| {
            m.pointer(p)
                .and_then(Value::as_u64)
                .and_then(|n| u32::try_from(n).ok())
        };
        let version = m.pointer("/inputs/library/version");
        Facts {
            parity: m.pointer("/options/parity").and_then(Value::as_bool),
            score_decimals: u32_at("/options/score_decimals"),
            percentile_decimals: u32_at("/options/percentile_decimals"),
            min_percentile: m.pointer("/options/min_percentile").and_then(Value::as_f64),
            top_k: m.pointer("/options/top_k").and_then(Value::as_u64),
            db_version: version.and_then(Value::as_str).map(str::to_owned),
            db_version_known: version.is_some(),
            calibrated: m.get("calibration").is_some_and(|c| !c.is_null()),
        }
    }
}

fn str_col(b: &RecordBatch, i: usize) -> Option<&StringArray> {
    b.columns().get(i)?.as_string_opt::<i32>()
}

fn cell(a: &StringArray, i: usize) -> Option<&str> {
    (!a.is_null(i)).then(|| a.value(i))
}

fn feed(h: &mut Sha256, enzyme: &str, site: &str, score: Option<f64>) {
    h.update(enzyme.as_bytes());
    h.update([0]);
    h.update(site.as_bytes());
    h.update([0]);
    match score {
        Some(s) => {
            h.update([1]);
            h.update(s.to_bits().to_le_bytes());
        }
        None => h.update([0]),
    }
}

fn canonical_site(text: &str) -> bool {
    SiteId::parse(text).is_ok_and(|s| s.to_string() == text)
}

fn canonical_accession(text: &str) -> bool {
    Accession::parse(text).is_ok_and(|a| a.as_str() == text)
}

/// A link row kept while its site's group is open.
struct Kept {
    enzyme: Option<String>,
    matrix: String,
    site: Option<String>,
    log2: Option<f64>,
    pct: Option<f64>,
    /// The edge score of the run: the percentile, or the probability when a calibration was applied.
    score: Option<f64>,
    rank_score: Option<u32>,
    rank_pct: Option<u32>,
}

/// Visitor for the batches of `links.parquet`.
pub(super) struct LinksAcc<'a> {
    sites: &'a [SiteRow],
    facts: Facts,
    pub issues: Issues,
    /// Links per input row (index = input_row - 1).
    pub per_site: Vec<u64>,
    matrix_kind: BTreeMap<String, String>,
    /// Distinct matrices per `kin_type`.
    pub matrices: BTreeMap<String, BTreeSet<String>>,
    hash: Sha256,
    /// Links that have both ids (and so an edge, or lose to a better link of the same pair).
    pub edgeable: u64,
    /// Edges the deduplicated links give: the winners of each (enzyme, site).
    pub winners: u64,
    /// Links that have both ids and lose to the winner of their (enzyme, site).
    pub collapsed: u64,
    prev_row: u32,
    group_row: u32,
    group: Vec<Kept>,
    /// Rows of `links.csv` (without the header), compared cell by cell with the parquet rows.
    csv: Option<&'a [Vec<String>]>,
    /// Parquet rows seen.
    pub rows: usize,
    /// The manifest has a `context` block, so the four context columns are expected.
    context: bool,
    /// The manifest has a `gate` block, so the `gate` column is expected (last).
    gate: bool,
    /// What the `gate` column holds, counted from the rows.
    pub gate_seen: GateSeen,
    /// Null probabilities whose percentile is null (calibrated runs).
    pub prob_null_no_percentile: u64,
    /// Null probabilities with a percentile and no log2 score.
    pub prob_null_no_log2: u64,
    /// For the links that have a probability: how many have each pattern of null context columns (bits 0 to 3, in
    /// the order of `CONTEXT_COLUMNS`) and a null gate (bit 4). The imputed counts of the `calibration` block are
    /// recomputed from it.
    pub prob_null_patterns: [u64; 32],
}

/// The `gate` column as read from `links.parquet`: counts by value, nulls by the reason the row's enzyme gives, and
/// the value per distinct enzyme accession (a kinase has one gate: a second value is a finding).
#[derive(Default)]
pub(super) struct GateSeen {
    pub true_links: u64,
    pub false_links: u64,
    pub null_by_reason: BTreeMap<&'static str, u64>,
    pub true_enzymes: BTreeSet<String>,
    pub false_enzymes: BTreeSet<String>,
}

impl<'a> LinksAcc<'a> {
    pub(super) fn new(
        sites: &'a [SiteRow],
        facts: Facts,
        csv: Option<&'a [Vec<String>]>,
        context: bool,
        gate: bool,
    ) -> Self {
        LinksAcc {
            context,
            gate,
            gate_seen: GateSeen::default(),
            prob_null_no_percentile: 0,
            prob_null_no_log2: 0,
            prob_null_patterns: [0; 32],
            csv,
            rows: 0,
            sites,
            facts,
            issues: Issues::default(),
            per_site: vec![0; sites.len()],
            matrix_kind: BTreeMap::new(),
            matrices: BTreeMap::new(),
            hash: Sha256::new(),
            edgeable: 0,
            winners: 0,
            collapsed: 0,
            prev_row: 0,
            group_row: 0,
            group: Vec::new(),
        }
    }

    /// The digest of the (enzyme, site, percentile) stream of links that have an edge, and its length.
    pub(super) fn finish(&mut self) -> Vec<u8> {
        self.flush_group();
        std::mem::take(&mut self.hash).finalize().to_vec()
    }

    /// One row of the `gate` column: null exactly when the row's enzyme has no canonical accession, and one value per
    /// enzyme.
    fn gate_row(&mut self, g: &BooleanArray, i: usize, enzyme: Option<&str>, row: u32) {
        let canonical = enzyme.filter(|e| canonical_accession(e));
        let value = (!g.is_null(i)).then(|| g.value(i));
        match (value, canonical, enzyme) {
            (Some(v), Some(e), _) => {
                if v {
                    self.gate_seen.true_links += 1;
                    self.gate_seen.true_enzymes.insert(e.to_string());
                } else {
                    self.gate_seen.false_links += 1;
                    self.gate_seen.false_enzymes.insert(e.to_string());
                }
                let other = if v {
                    &self.gate_seen.false_enzymes
                } else {
                    &self.gate_seen.true_enzymes
                };
                if other.contains(e) {
                    self.issues.add("links.values", "gate_enzyme", || {
                        format!("enzyme {e} has both gate true and gate false (input_row {row})")
                    });
                }
            }
            (None, None, enzyme) => {
                let reason = if enzyme.is_none() {
                    "no_enzyme_id"
                } else {
                    "enzyme_id_not_accession"
                };
                *self.gate_seen.null_by_reason.entry(reason).or_insert(0) += 1;
            }
            (Some(_), None, _) => self.issues.add("links.values", "gate_null_rule", || {
                format!("gate has a value for a link without an enzyme accession (input_row {row})")
            }),
            (None, Some(e), _) => self.issues.add("links.values", "gate_null_rule", || {
                format!("gate is null for enzyme {e}, which has an accession (input_row {row})")
            }),
        }
    }

    pub(super) fn batch(&mut self, b: &RecordBatch) {
        let (Some(site), Some(enzyme), Some(gene), Some(matrix), Some(kin)) = (
            str_col(b, 0),
            str_col(b, 1),
            str_col(b, 2),
            str_col(b, 3),
            str_col(b, 4),
        ) else {
            return;
        };
        let f64s = |i: usize| {
            b.columns()
                .get(i)
                .and_then(|c| c.as_any().downcast_ref::<Float64Array>())
        };
        let u32s = |i: usize| {
            b.columns()
                .get(i)
                .and_then(|c| c.as_any().downcast_ref::<UInt32Array>())
        };
        let (Some(log2), Some(pct), Some(rank_p), Some(rank_s), Some(input)) =
            (f64s(5), f64s(6), u32s(7), u32s(8), u32s(9))
        else {
            return;
        };
        let gate_col: Option<&BooleanArray> = if self.gate {
            b.columns()
                .get(if self.context { 14 } else { 10 })
                .and_then(|c| c.as_any().downcast_ref::<BooleanArray>())
        } else {
            None
        };
        let prob_col: Option<&Float64Array> = if self.facts.calibrated {
            f64s(10 + if self.context { 4 } else { 0 } + usize::from(self.gate))
        } else {
            None
        };
        let ctx_cols: Option<Vec<&Float64Array>> = if self.context {
            let cols: Vec<&Float64Array> = (10..14).filter_map(f64s).collect();
            (cols.len() == 4).then_some(cols)
        } else {
            None
        };
        for i in 0..b.num_rows() {
            let row = input.value(i);
            let sid = cell(site, i);
            let eid = cell(enzyme, i);
            let l2 = (!log2.is_null(i)).then(|| log2.value(i));
            let p = (!pct.is_null(i)).then(|| pct.value(i));
            let rp = (!rank_p.is_null(i)).then(|| rank_p.value(i));
            let rs = (!rank_s.is_null(i)).then(|| rank_s.value(i));
            let kin_type = kin.value(i);
            let matrix_name = matrix.value(i);

            if let Some(csv) = self.csv {
                let text = |v: Option<String>| v.unwrap_or_default();
                let mut want = vec![
                    sid.unwrap_or("").to_string(),
                    eid.unwrap_or("").to_string(),
                    cell(gene, i).unwrap_or("").to_string(),
                    matrix_name.to_string(),
                    kin_type.to_string(),
                    text(l2.map(|x| x.to_string())),
                    text(p.map(|x| x.to_string())),
                    text(rp.map(|x| x.to_string())),
                    text(rs.map(|x| x.to_string())),
                    row.to_string(),
                ];
                if let Some(cols) = &ctx_cols {
                    want.extend((0..4).map(|c| {
                        text((!cols[c].is_null(i)).then(|| cols[c].value(i).to_string()))
                    }));
                }
                if let Some(g) = gate_col {
                    want.push(text((!g.is_null(i)).then(|| g.value(i).to_string())));
                }
                if let Some(pc) = prob_col {
                    want.push(text((!pc.is_null(i)).then(|| pc.value(i).to_string())));
                }
                if csv.get(self.rows).is_none_or(|r| r.as_slice() != want) {
                    let at = self.rows + 1;
                    self.issues.add("links.csv", "differs", || {
                        format!("links.csv row {at} is not the same as row {at} of links.parquet")
                    });
                }
            }
            if let Some(cols) = &ctx_cols {
                let v: Vec<Option<f64>> = (0..4)
                    .map(|c| (!cols[c].is_null(i)).then(|| cols[c].value(i)))
                    .collect();
                for (c, x) in v.iter().enumerate() {
                    let raw = c % 2 == 0;
                    if let Some(x) = x {
                        let bad = !x.is_finite() || *x < 0.0 || (raw && *x > 1.0);
                        if bad {
                            self.issues.add("links.values", "context_range", || {
                                format!(
                                    "{} is {x} for input_row {row}; a raw context is a probability in 0 to 1 and a degree-corrected one is >= 0",
                                    crate::context::CONTEXT_COLUMNS[c]
                                )
                            });
                        }
                    }
                }
                for n in [0, 2] {
                    if v[n].is_none() && v[n + 1].is_some() {
                        self.issues
                            .add("links.values", "context_dc_without_raw", || {
                                format!(
                                    "{} has a value but {} is null (input_row {row})",
                                    crate::context::CONTEXT_COLUMNS[n + 1],
                                    crate::context::CONTEXT_COLUMNS[n]
                                )
                            });
                    }
                }
            }
            if let Some(g) = gate_col {
                self.gate_row(g, i, eid, row);
            }
            let prob = prob_col.and_then(|pc| (!pc.is_null(i)).then(|| pc.value(i)));
            if prob.is_some() {
                let mut bits = 0usize;
                if let Some(cols) = &ctx_cols {
                    for (c, col) in cols.iter().enumerate() {
                        if col.is_null(i) {
                            bits |= 1 << c;
                        }
                    }
                } else {
                    bits |= 0b1111;
                }
                if gate_col.is_none_or(|g| g.is_null(i)) {
                    bits |= 1 << 4;
                }
                self.prob_null_patterns[bits] += 1;
            }
            if let Some(pc) = prob_col {
                let _ = pc;
                if prob.is_some_and(|v| !v.is_finite() || !(0.0..=1.0).contains(&v)) {
                    self.issues.add("links.values", "probability_range", || {
                        format!(
                            "probability {prob:?} for input_row {row} is not a number from 0 to 1"
                        )
                    });
                }
                // Null exactly when the percentile or the log2 score is null.
                match (prob, p, l2) {
                    (None, None, _) => self.prob_null_no_percentile += 1,
                    (None, Some(_), None) => self.prob_null_no_log2 += 1,
                    (None, Some(_), Some(_)) => {
                        self.issues.add("links.values", "probability_null", || {
                            format!("probability is null for input_row {row}, which has a percentile and a log2 score")
                        });
                    }
                    (Some(_), None, _) | (Some(_), _, None) => {
                        self.issues.add("links.values", "probability_null", || {
                            format!("probability has a value for input_row {row}, which has no percentile or no log2 score")
                        });
                    }
                    (Some(_), Some(_), Some(_)) => {}
                }
            }
            self.rows += 1;
            // The row's place in sites.csv.
            let n = self.sites.len();
            let site_row = (row >= 1 && (row as usize) <= n).then(|| &self.sites[row as usize - 1]);
            match site_row {
                None => self.issues.add("links.sites", "input_row", || {
                    format!(
                        "links.parquet has input_row {row}, but sites.csv has {n} rows (1 to {n})"
                    )
                }),
                Some(s) => {
                    self.per_site[row as usize - 1] += 1;
                    if sid.unwrap_or("") != s.site_id {
                        self.issues.add("links.sites", "site_id", || {
                            format!(
                                "link for input_row {row} has site_id {:?}, sites.csv says {:?}",
                                sid.unwrap_or(""),
                                s.site_id
                            )
                        });
                    }
                    if !s.used {
                        self.issues.add("links.sites", "unused", || {
                            format!("input_row {row} is unused in sites.csv but has a link")
                        });
                    }
                    let want = match s.residue {
                        Some('Y') => Some("tyrosine"),
                        Some('S' | 'T') => Some("ser_thr"),
                        _ => None,
                    };
                    if want.is_some_and(|w| w != kin_type) {
                        self.issues.add("links.values", "kin_residue", || {
                            format!(
                                "kin_type {kin_type} for input_row {row} does not fit residue {:?}",
                                s.residue
                            )
                        });
                    }
                }
            }
            if let Some(s) = sid {
                if !canonical_site(s) {
                    self.issues.add("links.values", "site_id_form", || {
                        format!("site_id {s:?} is not a canonical site id")
                    });
                }
            }
            if let Some(e) = eid {
                if !canonical_accession(e) {
                    self.issues.add("links.values", "enzyme_form", || {
                        format!("enzyme_id {e:?} is not a canonical UniProt accession")
                    });
                }
            }

            // Values.
            if kin_type != "ser_thr" && kin_type != "tyrosine" {
                self.issues.add("links.values", "kin_type", || {
                    format!("kin_type {kin_type:?} is neither ser_thr nor tyrosine")
                });
            } else {
                let prev = self
                    .matrix_kind
                    .entry(matrix_name.to_string())
                    .or_insert_with(|| kin_type.to_string());
                if prev != kin_type {
                    self.issues.add("links.values", "matrix_kind", || {
                        format!("matrix {matrix_name} is both {prev} and {kin_type}")
                    });
                }
                self.matrices
                    .entry(kin_type.to_string())
                    .or_default()
                    .insert(matrix_name.to_string());
            }
            if let Some(p) = p {
                if !(0.0..=100.0).contains(&p) {
                    self.issues.add("links.values", "percentile", || {
                        format!("percentile {p} is outside 0 to 100")
                    });
                }
                if self.facts.min_percentile.is_some_and(|min| p < min) {
                    self.issues.add("links.values", "min_percentile", || {
                        format!(
                            "percentile {p} is below the recorded min_percentile {:?}",
                            self.facts.min_percentile
                        )
                    });
                }
            }
            if l2.is_some_and(|v| !v.is_finite()) || p.is_some_and(|v| !v.is_finite()) {
                self.issues.add("links.values", "finite", || {
                    "a score or percentile is not a finite number".to_string()
                });
            }
            if self.facts.parity == Some(true) {
                let rounded = |v: Option<f64>, d: Option<u32>| match (v, d) {
                    (Some(v), Some(d)) => round_half_even(v, d) != v,
                    _ => false,
                };
                if rounded(l2, self.facts.score_decimals)
                    || rounded(p, self.facts.percentile_decimals)
                {
                    self.issues.add("links.values", "rounding", || {
                        "a score or percentile has more decimals than the recorded parity mode"
                            .to_string()
                    });
                }
            }
            for (name, rank, value) in [("rank_score", rs, l2), ("rank_percentile", rp, p)] {
                if rank == Some(0) || (rank.is_some() && value.is_none()) {
                    self.issues.add("links.values", "rank", || {
                        format!("{name} is 0 or is given for a value that is null")
                    });
                }
            }

            // Order: input-site order, then rank order.
            if row < self.prev_row {
                self.issues.add("links.order", "input_row", || {
                    format!(
                        "links.parquet is not in input-row order (row {row} after {})",
                        self.prev_row
                    )
                });
            }
            self.prev_row = row;
            if row != self.group_row {
                self.flush_group();
                self.group_row = row;
            }
            self.group.push(Kept {
                enzyme: eid.map(str::to_owned),
                matrix: matrix_name.to_string(),
                site: sid.map(str::to_owned),
                log2: l2,
                pct: p,
                score: if self.facts.calibrated { prob } else { p },
                rank_score: rs,
                rank_pct: rp,
            });

            if sid.is_some() && eid.is_some() {
                self.edgeable += 1;
            }
        }
    }

    /// Checks that need the rows of one site together: ranks agree with the values, and `top_k`.
    fn flush_group(&mut self) {
        let group = std::mem::take(&mut self.group);
        if group.is_empty() {
            return;
        }
        if self.facts.top_k.is_some_and(|k| group.len() as u64 > k) {
            self.issues.add("links.values", "top_k", || {
                format!(
                    "input_row {} has {} links, more than the recorded top_k {:?}",
                    self.group_row,
                    group.len(),
                    self.facts.top_k
                )
            });
        }
        // The edges of the site: the best link of each enzyme, in the order of the links.
        {
            let mut best: BTreeMap<&str, usize> = BTreeMap::new();
            fn cand(k: &Kept) -> Cand<'_> {
                Cand {
                    percentile: k.score,
                    log2: k.log2,
                    matrix: k.matrix.as_str(),
                }
            }
            for (i, k) in group.iter().enumerate() {
                if let (Some(e), Some(_)) = (k.enzyme.as_deref(), k.site.as_deref()) {
                    match best.get(e) {
                        Some(&w) if !beats(&cand(k), &cand(&group[w])) => self.collapsed += 1,
                        Some(_) => {
                            self.collapsed += 1;
                            best.insert(e, i);
                        }
                        None => {
                            best.insert(e, i);
                        }
                    }
                }
            }
            let mut idx: Vec<usize> = best.into_values().collect();
            idx.sort_unstable();
            self.winners += idx.len() as u64;
            for i in idx {
                let k = &group[i];
                if let (Some(e), Some(s)) = (k.enzyme.as_deref(), k.site.as_deref()) {
                    feed(&mut self.hash, e, s, k.score);
                }
            }
        }
        let row = self.group_row;
        let mut check = |what: &'static str, kind: &'static str, mut v: Vec<(f64, u32)>| {
            // Higher value, better (smaller) rank; equal values share a rank (method="min").
            v.sort_by(|a, b| b.0.total_cmp(&a.0));
            for w in v.windows(2) {
                let ok = if w[0].0 == w[1].0 {
                    w[0].1 == w[1].1
                } else {
                    w[0].1 < w[1].1
                };
                if !ok {
                    self.issues.add("links.values", kind, || {
                        format!("input_row {row}: {what} does not follow the values (ranks {} and {} for {} and {})", w[0].1, w[1].1, w[0].0, w[1].0)
                    });
                    return;
                }
            }
        };
        check(
            "rank_score",
            "rank_score_order",
            group
                .iter()
                .filter_map(|k| k.log2.zip(k.rank_score))
                .collect(),
        );
        check(
            "rank_percentile",
            "rank_percentile_order",
            group.iter().filter_map(|k| k.pct.zip(k.rank_pct)).collect(),
        );
    }
}

/// Visitor for the batches of `edges.parquet`.
pub(super) struct EdgesAcc {
    reference: String,
    facts: Facts,
    pub issues: Issues,
    hash: Sha256,
    pub rows: u64,
}

impl EdgesAcc {
    pub(super) fn new(facts: Facts) -> Self {
        EdgesAcc {
            reference: super::manifest::edge_reference(),
            facts,
            issues: Issues::default(),
            hash: Sha256::new(),
            rows: 0,
        }
    }

    pub(super) fn finish(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.hash).finalize().to_vec()
    }

    pub(super) fn batch(&mut self, b: &RecordBatch) {
        let cols: Vec<Option<&StringArray>> = (0..11).map(|i| str_col(b, i)).collect();
        let (
            Some(src),
            Some(tgt),
            Some(ty),
            Some(class),
            Some(db),
            Some(ver),
            Some(reference),
            Some(lic),
            Some(kind),
        ) = (
            cols[0], cols[1], cols[2], cols[5], cols[6], cols[7], cols[8], cols[9], cols[10],
        )
        else {
            return;
        };
        let (Some(sign), Some(score)) = (
            b.columns()
                .get(3)
                .and_then(|c| c.as_any().downcast_ref::<Int8Array>()),
            b.columns()
                .get(4)
                .and_then(|c| c.as_any().downcast_ref::<Float64Array>()),
        ) else {
            return;
        };
        for i in 0..b.num_rows() {
            self.rows += 1;
            let p = (!score.is_null(i)).then(|| score.value(i));
            let source = cell(src, i).unwrap_or("");
            let target = cell(tgt, i).unwrap_or("");
            if !canonical_site(target) {
                self.issues.add("edges.values", "target_id", || {
                    format!("target_id {target:?} is not a canonical site id")
                });
            }
            if !canonical_accession(source) {
                self.issues.add("edges.values", "source_id", || {
                    format!("source_id {source:?} is not a UniProt accession")
                });
            }
            let mut constant = |name: &'static str, got: Option<&str>, want: Option<&str>| {
                if got != want {
                    self.issues.add("edges.values", name, || {
                        format!("edges.parquet {name} is {got:?}, ptmlink writes {want:?}")
                    });
                }
            };
            constant("edge_type", cell(ty, i), Some("enzyme->site"));
            constant("evidence_class", cell(class, i), Some("predicted"));
            constant("source_db", cell(db, i), Some(EDGE_SOURCE_DB));
            constant("licence", cell(lic, i), Some(KL_LICENCE));
            constant(
                "score_kind",
                cell(kind, i),
                Some(if self.facts.calibrated {
                    EDGE_SCORE_KIND_PROBABILITY
                } else {
                    EDGE_SCORE_KIND
                }),
            );
            constant(
                "reference",
                cell(reference, i),
                Some(self.reference.as_str()),
            );
            if self.facts.db_version_known {
                constant("db_version", cell(ver, i), self.facts.db_version.as_deref());
            }
            if sign.value(i) != 1 {
                self.issues.add("edges.values", "sign", || {
                    format!(
                        "sign {} is not +1 (ptmlink v0.1 writes only +1)",
                        sign.value(i)
                    )
                });
            }
            let top = if self.facts.calibrated { 1.0 } else { 100.0 };
            if p.is_some_and(|v| !v.is_finite() || !(0.0..=top).contains(&v)) {
                self.issues.add("edges.values", "score", || {
                    format!(
                        "score {p:?} is outside 0 to {top} ({})",
                        if self.facts.calibrated {
                            "the probability of a calibrated run"
                        } else {
                            "v0.1: the percentile"
                        }
                    )
                });
            }
            feed(&mut self.hash, source, target, p);
        }
    }
}

/// Rows of `sites.csv` as [`SiteRow`]s, and the input-row column check.
pub(super) fn site_rows(rows: &[Vec<String>], issues: &mut Issues) -> Vec<SiteRow> {
    rows.iter()
        .enumerate()
        .map(|(i, r)| {
            if r[0] != (i + 1).to_string() {
                issues.add("sites.rows", "input_row", || {
                    format!(
                        "sites.csv row {} has input_row {:?}, expected {}",
                        i + 1,
                        r[0],
                        i + 1
                    )
                });
            }
            SiteRow {
                site_id: r[1].clone(),
                residue: r[3].chars().next(),
                used: r[6] == "used",
                links: r[9].parse().ok(),
            }
        })
        .collect()
}

/// The constants of the manifest: values that the writer fixes for given options, and facts that the rows decide.
pub(super) fn manifest_constants(m: &Value, has_scores: bool) -> Vec<String> {
    let mut out = Vec::new();
    let mut want = |path: &str, expected: Value| {
        if m.pointer(path).is_some_and(|v| *v != expected) {
            out.push(format!(
                "{path} is {}, ptmlink writes {expected}",
                m.pointer(path).unwrap_or(&Value::Null)
            ));
        }
    };
    want("/citations", citations_value());
    want("/edges/source_db", Value::String(EDGE_SOURCE_DB.into()));
    let calibrated = m.get("calibration").is_some_and(|c| !c.is_null());
    want(
        "/edges/score_kind",
        Value::String(
            if calibrated {
                EDGE_SCORE_KIND_PROBABILITY
            } else {
                EDGE_SCORE_KIND
            }
            .into(),
        ),
    );
    want(
        "/edges/dedup_rule",
        Value::String(
            if calibrated {
                DEDUP_RULE_PROBABILITY
            } else {
                DEDUP_RULE
            }
            .into(),
        ),
    );
    want("/generator/name", Value::String("ptmlink".into()));
    want("/licences/notes", serde_json::json!(LICENCE_NOTES));
    // No redistribution: false, unless a network input says otherwise (or states no licence at all).
    let network_forbids = m
        .pointer("/context/networks")
        .and_then(Value::as_object)
        .is_some_and(|nets| {
            nets.values().filter(|n| !n.is_null()).any(|n| {
                n.get("kind").and_then(Value::as_str) == Some("omnipath")
                    && match n.get("licences_block") {
                        Some(Value::Object(b)) => {
                            b.get("no_redistribution").and_then(Value::as_bool) == Some(true)
                                || b.get("licences")
                                    .and_then(Value::as_array)
                                    .is_none_or(Vec::is_empty)
                        }
                        _ => true,
                    }
            })
        });
    // ... or a curated resource of the calibration has an unknown licence
    let curated_unknown = m
        .pointer("/calibration/licence")
        .is_some_and(crate::calibrate::model::curated_licence_unknown);
    want(
        "/licences/no_redistribution",
        Value::Bool(network_forbids || curated_unknown),
    );
    want("/inputs/library/licence", Value::String(KL_LICENCE.into()));
    if has_scores {
        want("/licences/non_commercial", Value::Bool(true));
    }
    // The scoring mode text is the one ptmlink writes for the recorded options.
    if let (Some(parity), Some(sd), Some(pd)) = (
        m.pointer("/options/parity").and_then(Value::as_bool),
        m.pointer("/options/score_decimals").and_then(Value::as_u64),
        m.pointer("/options/percentile_decimals")
            .and_then(Value::as_u64),
    ) {
        let options = crate::score::Options {
            parity,
            score_decimals: sd as u32,
            percentile_decimals: pd as u32,
            ..crate::score::Options::default()
        };
        want(
            "/options/scoring_mode",
            Value::String(ScoringMode::from_options(&options).description()),
        );
    }
    want(
        "/options/known_limits",
        serde_json::json!(crate::percentile::KNOWN_LIMITS),
    );
    // Parity with the target version is claimed only for a library known to be that version.
    if let Some(parity) = m.pointer("/options/parity").and_then(Value::as_bool) {
        let version = m.pointer("/inputs/library/version").and_then(Value::as_str);
        let options = crate::score::Options {
            parity,
            ..crate::score::Options::default()
        };
        want(
            "/options/parity_library_verified",
            Value::Bool(crate::percentile::parity_library_verified(
                &options, version,
            )),
        );
    }
    // The licence list is the Kinase Library's, then the other inputs' in order, without repeats.
    if let Some(inputs) = m.pointer("/licences/inputs").and_then(Value::as_array) {
        let mut list = vec![KL_LICENCE.to_string()];
        for l in inputs
            .iter()
            .filter_map(|i| i.get("licence").and_then(Value::as_str))
        {
            if !list.iter().any(|x| x == l) {
                list.push(l.to_string());
            }
        }
        want("/licences/licences", serde_json::json!(list));
    }
    // A version number, not free text.
    if let Some(v) = m.pointer("/generator/version").and_then(Value::as_str) {
        let core = v.split(['-', '+']).next().unwrap_or("");
        let parts: Vec<&str> = core.split('.').collect();
        if parts.len() != 3
            || parts
                .iter()
                .any(|p| p.is_empty() || !p.bytes().all(|b| b.is_ascii_digit()))
        {
            out.push(format!(
                "/generator/version {v:?} is not a version number (MAJOR.MINOR.PATCH)"
            ));
        }
    }
    // Input hashes cannot be checked without the inputs; a placeholder is refused.
    for path in ["/inputs/sites/sha256", "/inputs/sequences/sha256"] {
        if m.pointer(path)
            .and_then(Value::as_str)
            .is_some_and(|s| s.bytes().all(|b| b == b'0'))
        {
            out.push(format!("{path} is all zeros, not the hash of a file"));
        }
    }
    // Matrix counts agree with each other and with the options.
    let include = m
        .pointer("/options/include_noncanonical")
        .and_then(Value::as_bool);
    if let Some(o) = m.pointer("/counts/matrices").and_then(Value::as_object) {
        for (kind, v) in o {
            let g = |k: &str| v.get(k).and_then(Value::as_u64);
            if let (Some(t), Some(c), Some(n), Some(s)) =
                (g("total"), g("canonical"), g("non_canonical"), g("scored"))
            {
                if t != c + n {
                    out.push(format!(
                        "counts.matrices.{kind}: total {t} is not canonical {c} + non_canonical {n}"
                    ));
                }
                if let Some(inc) = include {
                    let expected = if inc { t } else { c };
                    if s != expected {
                        out.push(format!(
                            "counts.matrices.{kind}: scored is {s}, the options say {expected}"
                        ));
                    }
                }
            }
        }
    }
    out
}
