//! Network context of the rows: the random walk with restart of `ptmlink::context`, for the walk parameters and the
//! STRING threshold the selection tries.
//!
//! The context of a row is computed exactly as `ptmlink score` computes it (`ContextTable::link`, a test compares
//! them): the raw value `c(kinase, substrate)` capped at 1 and its degree-corrected form `c / pi(substrate)`. A kinase
//! or substrate that is not a node of the network has **no** value (null, never zero); a null degree correction (an
//! isolated substrate) too. Values are stored with NaN for null in this module only, and every null is counted by
//! reason.

use crate::table::Table;
use ptmlink::context::{
    Graph, RwrParams, StringOptions, degree_corrected, read_string, rwr_many, stationary_no_restart,
};
use ptmlink::ids::Accession;
use ptmlink::progress::NoProgress;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::path::PathBuf;
use std::sync::{Arc, Mutex, OnceLock};

/// Where the STRING graph of a threshold comes from.
pub enum StringSource {
    /// The STRING v12 files as downloaded; read once per threshold. `known` is the set of accessions that disambiguates
    /// STRING ids with several accessions (the kinases and the substrates of the rows).
    Files {
        /// `9606.protein.links.v12.0.txt[.gz]`.
        links: PathBuf,
        /// `9606.protein.aliases.v12.0.txt[.gz]`.
        aliases: PathBuf,
        /// A strict one-column (`uniprot`) list of accessions that also chooses between the accessions of an id with
        /// several (`--string-known`), read by the caller with `ExpressionTable`.
        known: BTreeSet<Accession>,
    },
    /// A graph for each threshold, made by the caller (tests with invented graphs).
    Provider(Box<dyn Fn(u32) -> Result<Graph, String> + Send + Sync>),
}

impl StringSource {
    /// The graph for `combined_score >= threshold`.
    ///
    /// # Errors
    /// An unreadable file, or the provider's error.
    pub fn graph(&self, threshold: u32, table: &Table) -> Result<Graph, String> {
        match self {
            StringSource::Files {
                links,
                aliases,
                known: extra,
            } => {
                let mut known: BTreeSet<Accession> = extra.clone();
                for a in table.kinases.iter().chain(&table.proteins) {
                    if let Ok(a) = Accession::parse(a) {
                        known.insert(a);
                    }
                }
                read_string(
                    links,
                    aliases,
                    &StringOptions {
                        threshold: Some(threshold),
                        known: Some(known),
                        version: None,
                        ..StringOptions::default()
                    },
                )
                .map_err(|e| e.to_string())
            }
            StringSource::Provider(f) => f(threshold),
        }
    }
}

/// The two networks. Either may be absent; the arms that need an absent network are not run (and say so).
#[derive(Default)]
pub struct Networks {
    /// The OmniPath network (a ptmweave network folder read by `read_ptmweave_network`).
    pub omnipath: Option<Graph>,
    /// STRING.
    pub string: Option<StringSource>,
}

/// Context of every row for one (network, walk parameters, threshold).
#[derive(Debug, Clone, PartialEq)]
pub struct RowContext {
    /// Raw context; NaN when null.
    pub raw: Vec<f64>,
    /// Degree-corrected context; NaN when null.
    pub dc: Vec<f64>,
    /// What was counted.
    pub counts: ContextCounts,
}

/// Counts of one context computation.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ContextCounts {
    /// Distinct kinases that are nodes of the network (walked).
    pub kinases_present: usize,
    /// Distinct kinases that are not (their rows have no context).
    pub kinases_missing: usize,
    /// Walks that did not converge within the iteration limit (their values are kept and counted).
    pub walks_not_converged: usize,
    /// Rows with no context, by reason.
    pub rows_null_kinase_not_in_network: u64,
    /// Rows whose substrate is not a node.
    pub rows_null_substrate_not_in_network: u64,
    /// Rows with a raw value but no degree-corrected one (an isolated substrate).
    pub rows_null_dc_only: u64,
    /// Rows with a value.
    pub rows_with_context: u64,
}

/// Walk from every kinase of the rows over `graph` and look every row up.
pub fn row_context(graph: &Graph, table: &Table, params: &RwrParams) -> RowContext {
    let kin_node: Vec<Option<usize>> = table
        .kinases
        .iter()
        .map(|k| Accession::parse(k).ok().and_then(|a| graph.index_of(&a)))
        .collect();
    let prot_node: Vec<Option<usize>> = table
        .proteins
        .iter()
        .map(|p| Accession::parse(p).ok().and_then(|a| graph.index_of(&a)))
        .collect();
    let mut sources: Vec<usize> = kin_node.iter().flatten().copied().collect();
    sources.sort_unstable();
    sources.dedup();
    let walks = rwr_many(graph, &sources, params, &NoProgress);
    let pi = stationary_no_restart(graph);
    let n = table.n();
    let mut raw = vec![f64::NAN; n];
    let mut dc = vec![f64::NAN; n];
    let mut c = ContextCounts {
        kinases_present: kin_node.iter().flatten().count(),
        kinases_missing: kin_node.iter().filter(|k| k.is_none()).count(),
        walks_not_converged: walks.not_converged(),
        ..ContextCounts::default()
    };
    for i in 0..n {
        let Some(k) = kin_node[table.kinase[i] as usize] else {
            c.rows_null_kinase_not_in_network += 1;
            continue;
        };
        let Some(s) = prot_node[table.protein[i] as usize] else {
            c.rows_null_substrate_not_in_network += 1;
            continue;
        };
        let Some(v) = walks.get(k, s).map(|v| v.min(1.0)) else {
            c.rows_null_kinase_not_in_network += 1;
            continue;
        };
        raw[i] = v;
        c.rows_with_context += 1;
        match degree_corrected(v, pi[s]) {
            Some(d) => dc[i] = d,
            None => c.rows_null_dc_only += 1,
        }
    }
    RowContext { raw, dc, counts: c }
}

/// The undirected edges (node-index pairs) of `graph` between the kinase and the protein of every positive row among
/// `rows`, and how many distinct `(kinase, protein)` pairs those rows name. Pairs with an end that is not a node have
/// no edge to remove.
pub fn curated_drop(
    graph: &Graph,
    table: &Table,
    rows: impl Iterator<Item = usize>,
) -> (HashSet<(u32, u32)>, usize) {
    let mut pairs: BTreeSet<(u32, u32)> = BTreeSet::new();
    for i in rows {
        if table.label[i] {
            pairs.insert((table.kinase[i], table.protein[i]));
        }
    }
    let mut drop = HashSet::new();
    for (k, p) in &pairs {
        let node = |t: &str| Accession::parse(t).ok().and_then(|a| graph.index_of(&a));
        if let (Some(a), Some(b)) = (
            node(&table.kinases[*k as usize]),
            node(&table.proteins[*p as usize]),
        ) {
            if a != b {
                drop.insert((a.min(b) as u32, a.max(b) as u32));
            }
        }
    }
    (drop, pairs.len())
}

/// `(raw, degree-corrected)` of the `rows` of the table on `graph` without the edges of the positives among `rows`
/// (the held-out curated pairs). NaN is null.
pub fn masked_values(
    graph: &Graph,
    table: &Table,
    params: &RwrParams,
    rows: &[usize],
) -> Vec<(f64, f64)> {
    let pairs: Vec<(&str, &str)> = rows
        .iter()
        .map(|&i| {
            (
                table.kinases[table.kinase[i] as usize].as_str(),
                table.proteins[table.protein[i] as usize].as_str(),
            )
        })
        .collect();
    let remove: Vec<(&str, &str)> = rows
        .iter()
        .zip(&pairs)
        .filter(|(i, _)| table.label[**i])
        .map(|(_, p)| *p)
        .collect();
    ptmlink::context::masked_context(graph, &pairs, &remove, params)
        .values
        .into_iter()
        .map(|(a, b)| (a.unwrap_or(f64::NAN), b.unwrap_or(f64::NAN)))
        .collect()
}

/// Masked values computed once per key and shared by the candidates that need them (they differ only in the
/// variant, which is a column of the same values).
#[derive(Default)]
pub struct MaskCache {
    #[allow(clippy::type_complexity)]
    map: Mutex<HashMap<Key, Arc<OnceLock<Arc<Vec<(f64, f64)>>>>>>,
}

/// `(network, threshold, index of r)`, split, fold.
pub type Key = ((u8, Option<u32>, usize), u8, usize);

impl MaskCache {
    /// The values of `key`, computed by `make` on first use (concurrent callers wait for the one that computes).
    pub fn get(&self, key: Key, make: impl FnOnce() -> Vec<(f64, f64)>) -> Arc<Vec<(f64, f64)>> {
        let cell = {
            let mut m = self.map.lock().expect("mask cache lock");
            m.entry(key).or_default().clone()
        };
        cell.get_or_init(|| Arc::new(make())).clone()
    }
}

/// `Some(v)` for a finite value, `None` for the NaN that stands for null.
pub fn opt(v: f64) -> Option<f64> {
    v.is_finite().then_some(v)
}

/// The log transform of a context column (issue #17, item 5): `ln(c + eps)` for a value, null (`NaN`) stays null.
///
/// `eps` must be positive and finite, so that a context of exactly 0 (a node the walk does not reach) maps to
/// `ln(eps)`, not to minus infinity.
pub fn log_context(values: &[f64], eps: f64) -> Vec<f64> {
    values
        .iter()
        .map(|v| if v.is_nan() { *v } else { (v + eps).ln() })
        .collect()
}

#[cfg(test)]
mod log_tests {
    use super::log_context;

    #[test]
    fn ln_of_the_value_plus_eps_and_null_stays_null() {
        let out = log_context(&[0.0, 1.0, f64::NAN, 1e-9], 1e-9);
        assert!((out[0] - 1e-9f64.ln()).abs() < 1e-12);
        assert!((out[1] - (1.0f64 + 1e-9).ln()).abs() < 1e-15);
        assert!(out[2].is_nan());
        assert!((out[3] - (2e-9f64).ln()).abs() < 1e-12);
        assert!(out.iter().filter(|v| !v.is_nan()).all(|v| v.is_finite()));
    }
}
