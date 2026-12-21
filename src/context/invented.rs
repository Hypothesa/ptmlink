//! INVENTED networks for the speed benchmark (`benches/context.rs`, `examples/speed_context.rs`). No network file is read
//! and no real protein network is modelled: the edges come from a seeded generator and only the size and the degree
//! shape matter for timing.
//!
//! [`invented_edges`] is a Barabasi-Albert preferential-attachment graph (each new node attaches to `edges / nodes`
//! earlier nodes with probability proportional to their degree, so a few hubs appear), topped up with uniformly
//! random distinct pairs until the edge count is exactly the requested one. Weights are seeded uniform draws in
//! (0, 1]. The same seed gives the same edges in any build and on any machine (xorshift64*, no platform state).
//!
//! Doc-hidden: a benchmark helper, not part of the stable API (the same convention as `Cache::invented_for_benches`).

use super::{Graph, GraphBuilder, GraphReport, NetworkKind, Provenance};
use crate::ids::Accession;
use std::collections::HashSet;

/// Seeded xorshift64* generator; no dependency, no platform state.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Rng {
        // Mix the seed so that small seeds differ, and keep the state non-zero.
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// Uniform in `0..n` (the bias of the modulo is far below anything the benchmark can see).
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }

    /// Uniform in (0, 1].
    fn weight(&mut self) -> f64 {
        1.0 - (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Canonical accession of node `i`: `P0` + three base-36 characters + `1` (valid for `i < 36^3`).
fn name(i: usize) -> Accession {
    const DIGITS: &[u8; 36] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    assert!(i < 36 * 36 * 36, "node {i} has no invented accession");
    let text = [
        b'P',
        b'0',
        DIGITS[i / 1296],
        DIGITS[(i / 36) % 36],
        DIGITS[i % 36],
        b'1',
    ];
    Accession::parse(std::str::from_utf8(&text).expect("ASCII")).expect("canonical by construction")
}

/// Invented undirected weighted edges `(i, j, w)` with `i < j` over the nodes `0..nodes`: exactly `edges` distinct
/// pairs, no self-loops, weights in (0, 1]. Deterministic in `(nodes, edges, seed)`.
///
/// Panics when `nodes < 2`, when `edges` is larger than the pairs that exist, or when the preferential-attachment part
/// would already exceed `edges` (it adds `C(k+1, 2) + k (nodes - k - 1)` edges with `k = edges / nodes`).
#[doc(hidden)]
pub fn invented_edges(nodes: usize, edges: usize, seed: u64) -> Vec<(usize, usize, f64)> {
    assert!(nodes >= 2, "need at least 2 nodes");
    assert!(
        edges <= nodes * (nodes - 1) / 2,
        "{edges} edges do not fit {nodes} nodes"
    );
    let k = (edges / nodes).max(1);
    let attached = (k + 1) * k / 2 + k * (nodes - k - 1);
    assert!(
        attached <= edges,
        "preferential attachment alone gives {attached} edges, above {edges}"
    );
    let mut rng = Rng::new(seed);
    let mut out: Vec<(usize, usize, f64)> = Vec::with_capacity(edges);
    let mut seen: HashSet<(usize, usize)> = HashSet::with_capacity(edges * 2);
    // Urn of edge endpoints: a uniform draw from it is a degree-proportional draw of a node.
    let mut urn: Vec<usize> = Vec::with_capacity(2 * edges);
    let mut state = State {
        out: &mut out,
        seen: &mut seen,
        urn: &mut urn,
        rng: &mut rng,
    };
    // Seed clique on k + 1 nodes.
    for i in 0..=k {
        for j in i + 1..=k {
            state.push(i, j);
        }
    }
    // Each further node attaches to k distinct earlier nodes, chosen by degree.
    for v in k + 1..nodes {
        let mut chosen: Vec<usize> = Vec::with_capacity(k);
        while chosen.len() < k {
            let t = state.urn[state.rng.below(state.urn.len())];
            if !chosen.contains(&t) {
                chosen.push(t);
            }
        }
        for t in chosen {
            state.push(t, v);
        }
    }
    // Top up with uniform random distinct pairs to the exact count.
    while state.out.len() < edges {
        let (a, b) = (state.rng.below(nodes), state.rng.below(nodes));
        if a != b && !state.seen.contains(&(a.min(b), a.max(b))) {
            state.push(a, b);
        }
    }
    out
}

/// Mutable state of the generator, so that [`State::push`] can record an edge.
struct State<'a> {
    out: &'a mut Vec<(usize, usize, f64)>,
    seen: &'a mut HashSet<(usize, usize)>,
    urn: &'a mut Vec<usize>,
    rng: &'a mut Rng,
}

impl State<'_> {
    fn push(&mut self, a: usize, b: usize) {
        let (i, j) = (a.min(b), a.max(b));
        self.seen.insert((i, j));
        self.out.push((i, j, self.rng.weight()));
        self.urn.push(i);
        self.urn.push(j);
    }
}

/// The [`Graph`] of the given invented edges over `nodes` nodes, built with the same [`GraphBuilder`] the file readers
/// use (accessions, sorting, symmetric CSR). The timed part of the benchmark: the edges are generated outside it.
#[doc(hidden)]
pub fn graph_from_invented_edges(nodes: usize, edges: &[(usize, usize, f64)]) -> Graph {
    let names: Vec<Accession> = (0..nodes).map(name).collect();
    let mut b = GraphBuilder::new();
    for a in &names {
        b.node(a);
    }
    for &(i, j, w) in edges {
        b.edge(&names[i], &names[j], w);
    }
    b.build(
        GraphReport::default(),
        NetworkKind::EdgeList,
        Provenance::new(NetworkKind::EdgeList),
    )
}

/// [`invented_edges`] then [`graph_from_invented_edges`].
#[doc(hidden)]
pub fn invented_graph(nodes: usize, edges: usize, seed: u64) -> Graph {
    graph_from_invented_edges(nodes, &invented_edges(nodes, edges, seed))
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODES: usize = 20_000;
    const EDGES: usize = 500_000;

    #[test]
    fn the_generator_is_deterministic_and_the_seed_matters() {
        let a = invented_edges(2_000, 40_000, 7);
        let b = invented_edges(2_000, 40_000, 7);
        let c = invented_edges(2_000, 40_000, 8);
        assert_eq!(a, b, "same seed, same edges");
        assert_ne!(a, c, "another seed gives other edges");
    }

    #[test]
    fn the_full_size_has_the_intended_edges_pairs_and_weights() {
        let edges = invented_edges(NODES, EDGES, 1);
        assert_eq!(edges.len(), EDGES);
        let mut pairs = HashSet::new();
        let mut degree = vec![0usize; NODES];
        for &(i, j, w) in &edges {
            assert!(
                i < j && j < NODES,
                "pair ({i}, {j}) out of range or not ordered"
            );
            assert!(pairs.insert((i, j)), "pair ({i}, {j}) repeated");
            assert!(w > 0.0 && w <= 1.0, "weight {w} not in (0, 1]");
            degree[i] += 1;
            degree[j] += 1;
        }
        // Preferential attachment makes hubs: the largest degree is many times the mean (2m / n = 50).
        let max = *degree.iter().max().unwrap();
        assert!(max >= 500, "largest degree {max}: no hubs");
        assert!(degree.iter().all(|&d| d >= 1), "every node has an edge");
    }

    #[test]
    fn the_graph_has_the_intended_size_and_edge_count() {
        let g = invented_graph(NODES, EDGES, 1);
        assert_eq!(g.n_nodes(), NODES);
        assert_eq!(g.n_edges(), EDGES);
        assert_eq!(g.report().edges, EDGES);
        assert_eq!(g.report().duplicates_merged, 0);
        assert_eq!(g.report().isolated_nodes, 0);
        let m = g.column_stochastic();
        assert!(m.dangling().is_empty());
        assert!(m.column_sums().iter().all(|s| (s - 1.0).abs() < 1e-12));
    }
}
