//! Context values with some edges taken out of the network: the guard against label leakage (`--mask-curated`).
//!
//! A curated kinase-substrate pair often has a direct edge in the very network that gives the context (OmniPath, and
//! STRING through its database and text-mining channels), so `context(kinase, substrate)` can encode the label.
//! [`masked_context`] computes the context of rows as [`ContextTable`](super::ContextTable) does (the walk of the
//! kinase over the graph, the raw value capped at 1, the degree-corrected value `c / pi(substrate)`), on a copy of the
//! graph from which the given kinase-protein edges are removed. The cost is one pass over the CSR arrays plus the walks
//! of the distinct kinases of the rows (the same walks as an unmasked run, restricted to those kinases): no network
//! file is read again.
//!
//! Null rules are those of the unmasked context: a kinase or substrate that is not a node of the network has no value
//! (null, never zero), and the degree-corrected value of an isolated substrate (`pi = 0`) is null. Masking never makes
//! a value zero by itself: a substrate that loses its only edge becomes isolated and its dc value is null.

use super::{Graph, RwrParams, degree_corrected, rwr_many, stationary_no_restart};
use crate::ids::Accession;
use crate::progress::NoProgress;
use std::collections::{BTreeSet, HashSet};

/// The result of [`masked_context`].
#[derive(Debug, Clone, PartialEq)]
pub struct MaskedContext {
    /// `(raw, degree-corrected)` of each requested row, in order; `None` is null.
    pub values: Vec<(Option<f64>, Option<f64>)>,
    /// Pairs asked to be removed (distinct, as given).
    pub pairs_requested: usize,
    /// Of those, pairs with both ends in the network and a direct edge, so that an edge was removed.
    pub edges_removed: usize,
    /// Pairs for which no edge was removed (an end is not a node, or there is no direct edge).
    pub pairs_without_edge: usize,
}

fn node(graph: &Graph, text: &str) -> Option<usize> {
    Accession::parse_protein(text)
        .ok()
        .and_then(|a| graph.index_of(&a))
}

/// Context of `rows` (each `(kinase accession, substrate protein accession)`) on `graph` without the undirected edges
/// `remove` (each `(kinase accession, protein accession)`; an edge is removed in either direction).
pub fn masked_context(
    graph: &Graph,
    rows: &[(&str, &str)],
    remove: &[(&str, &str)],
    params: &RwrParams,
) -> MaskedContext {
    let distinct: BTreeSet<(&str, &str)> = remove.iter().copied().collect();
    let mut drop: HashSet<(u32, u32)> = HashSet::new();
    for (k, p) in &distinct {
        if let (Some(a), Some(b)) = (node(graph, k), node(graph, p)) {
            if a != b {
                drop.insert((a.min(b) as u32, a.max(b) as u32));
            }
        }
    }
    let (masked, edges_removed) = if drop.is_empty() {
        (None, 0)
    } else {
        let (g, n) = graph.without_edges(&drop);
        (Some(g), n)
    };
    let g = masked.as_ref().unwrap_or(graph);
    let kin: Vec<Option<usize>> = rows.iter().map(|r| node(g, r.0)).collect();
    let mut sources: Vec<usize> = kin.iter().flatten().copied().collect();
    sources.sort_unstable();
    sources.dedup();
    let table = rwr_many(g, &sources, params, &NoProgress);
    let pi = stationary_no_restart(g);
    let values = rows
        .iter()
        .zip(&kin)
        .map(|(r, k)| {
            let (Some(k), Some(s)) = (*k, node(g, r.1)) else {
                return (None, None);
            };
            let raw = table.get(k, s).map(|v| v.min(1.0));
            let dc = raw.and_then(|c| degree_corrected(c, pi[s]));
            (raw, dc)
        })
        .collect();
    MaskedContext {
        values,
        pairs_requested: distinct.len(),
        edges_removed,
        pairs_without_edge: distinct.len().saturating_sub(edges_removed),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::{GraphBuilder, GraphReport, NetworkKind, Provenance};

    fn acc(i: usize) -> Accession {
        Accession::parse(&format!("P0{i:03}1")).unwrap()
    }
    fn name(i: usize) -> String {
        format!("P0{i:03}1")
    }

    fn graph(n: usize, edges: &[(usize, usize, f64)]) -> Graph {
        let mut b = GraphBuilder::new();
        for i in 0..n {
            b.node(&acc(i));
        }
        for &(a, c, w) in edges {
            b.edge(&acc(a), &acc(c), w);
        }
        b.build(
            GraphReport::default(),
            NetworkKind::EdgeList,
            Provenance::new(NetworkKind::EdgeList),
        )
    }

    fn params() -> RwrParams {
        RwrParams::new(0.3, 1e-12, 100_000).unwrap()
    }

    #[test]
    fn no_removal_equals_the_unmasked_walk() {
        let g = graph(4, &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0)]);
        let (k, s) = (name(0), name(1));
        let m = masked_context(&g, &[(&k, &s)], &[], &params());
        let t = rwr_many(&g, &[0], &params(), &NoProgress);
        assert_eq!(m.values[0].0, t.get(0, 1).map(|v| v.min(1.0)));
        assert_eq!(
            (m.pairs_requested, m.edges_removed, m.pairs_without_edge),
            (0, 0, 0)
        );
    }

    #[test]
    fn removing_the_direct_edge_lowers_the_context_and_is_counted() {
        let g = graph(4, &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)]);
        let (k, s) = (name(0), name(1));
        let before = masked_context(&g, &[(&k, &s)], &[], &params()).values[0]
            .0
            .unwrap();
        let m = masked_context(
            &g,
            &[(&k, &s)],
            &[(&k, &s), (&s, &k), (&k, "P99999")],
            &params(),
        );
        let after = m.values[0].0.unwrap();
        assert!(after < before, "{after} < {before}");
        assert_eq!(
            m.edges_removed, 1,
            "k-s once, whatever the direction it was given in"
        );
        assert_eq!(m.pairs_requested, 3);
        assert_eq!(m.pairs_without_edge, 2);
    }

    #[test]
    fn a_substrate_that_loses_its_only_edge_has_a_null_dc_and_a_real_zero_raw() {
        // 0-1 alone in one component, 2-3 in another; mask 0-1: node 1 is isolated.
        let g = graph(4, &[(0, 1, 1.0), (2, 3, 1.0)]);
        let (k, s) = (name(0), name(1));
        let m = masked_context(&g, &[(&k, &s)], &[(&k, &s)], &params());
        // an isolated source: p = e_k, so the walk never reaches the isolated substrate: a real 0; pi(s) = 0: dc null
        assert_eq!(m.values[0], (Some(0.0), None));
    }

    #[test]
    fn an_unknown_kinase_or_substrate_is_null() {
        let g = graph(2, &[(0, 1, 1.0)]);
        let (k, s) = (name(0), name(1));
        let m = masked_context(&g, &[("P99999", &s), (&k, "P99998")], &[], &params());
        assert_eq!(m.values, vec![(None, None), (None, None)]);
    }
}
