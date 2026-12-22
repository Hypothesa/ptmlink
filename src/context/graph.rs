//! The sparse protein graph: nodes are UniProt accessions, edges are undirected with a weight in (0, 1].
//!
//! [`GraphBuilder`] collects edges in any order and [`GraphBuilder::build`] makes the [`Graph`]: nodes sorted by
//! accession, one undirected edge per pair (a pair seen several times, in either direction, keeps the **largest**
//! weight; each repeat is counted in [`GraphReport::duplicates_merged`]), adjacency as symmetric CSR with `f64` weights
//! and neighbours sorted. The result does not depend on the order of the input rows.
//!
//! [`Graph::column_stochastic`] gives `M = W D^-1` (each column of the weight matrix `W` divided by its sum), the
//! matrix a random walk with restart iterates. A node with no edge (an *isolated* node: a protein that the network
//! file lists but that has no usable edge) has a zero column: it is *dangling*. It is counted
//! ([`GraphReport::isolated_nodes`], [`ColumnStochastic::dangling`]) and left to the walk to handle (the walk of task
//! 8.2 returns the mass of a dangling node to its restart vector, so the result stays a probability distribution).

use super::{NetworkKind, Provenance};
use crate::ids::Accession;
use std::collections::BTreeMap;

/// What a reader did with its input. Invariant for the edge rows:
/// `rows_read = edges + duplicates_merged + sum(skipped)`.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct GraphReport {
    /// Edge rows read from the edge file (data rows, header excluded).
    pub rows_read: usize,
    /// Edge rows not used, by stable reason code, with counts, sorted by reason.
    pub skipped: Vec<(String, usize)>,
    /// Edge rows that repeat a pair already seen (either direction) and were merged into it with the largest weight.
    pub duplicates_merged: usize,
    /// Rows used but changed, by stable reason code, sorted: `weight_1_no_score` (no weight given, weight 1) and
    /// `weight_1_score_above_1` (a score above 1 is not a weight in (0, 1], weight 1).
    pub adjusted: Vec<(String, usize)>,
    /// Distinct undirected edges in the graph.
    pub edges: usize,
    /// Nodes in the graph.
    pub nodes: usize,
    /// Nodes with no edge (listed by the network's node table, no usable edge), counted, not removed.
    pub isolated_nodes: usize,
    /// Rows read from a node table (ptmweave directory), else 0.
    pub node_rows_read: usize,
    /// Node rows not used, by reason, sorted. `node_rows_read = nodes added from the table + sum(node_skipped)`.
    pub node_skipped: Vec<(String, usize)>,
    /// The STRING id to UniProt mapping, for a STRING network.
    pub mapping: Option<MappingReport>,
}

/// The STRING protein id to UniProt accession mapping, from the aliases file alone (source `UniProt_AC`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct MappingReport {
    /// Data rows of the aliases file.
    pub alias_rows_read: usize,
    /// Rows of the aliases file with a wrong number of cells.
    pub alias_rows_bad: usize,
    /// Rows whose source is `UniProt_AC`.
    pub alias_rows_uniprot_ac: usize,
    /// `UniProt_AC` rows whose alias is not a canonical accession (counted, ignored).
    pub alias_rows_not_accession: usize,
    /// STRING ids with at least one valid `UniProt_AC` accession.
    pub string_ids_with_uniprot_ac: usize,
    /// STRING ids mapped to exactly one accession (after the known-set filter, when given).
    pub ids_mapped: usize,
    /// STRING ids with several accessions and no way to choose: not mapped.
    pub ids_ambiguous: usize,
    /// STRING ids none of whose accessions is in the caller's known set: not mapped.
    pub ids_not_in_known_set: usize,
    /// Mapped STRING ids whose accession is also the accession of another mapped id (their nodes are merged).
    pub ids_sharing_accession: usize,
    /// Of `ids_mapped`: ids with exactly one valid accession, mapped whatever the known set holds.
    pub ids_single_accession: usize,
    /// Of `ids_mapped`: ids with several valid accessions of which exactly one is in the known set.
    pub ids_resolved_by_known: usize,
    /// Where the known set came from and its size; `None` when the caller gave none.
    pub known_set: Option<KnownSetRecord>,
}

/// The set of accessions that chooses between the accessions of a STRING id with several, as recorded in the manifest.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct KnownSetRecord {
    /// Words: where the set comes from (`kinome and the accessions of the sequence file`, `the --string-known file and
    /// the kinome`, ...).
    pub source: String,
    /// Accessions in the set.
    pub size: usize,
    /// A file the set was read from, as given.
    pub file: Option<String>,
    /// Its sha256.
    pub sha256: Option<String>,
}

/// Count `reason` once in a sorted tally.
pub(crate) fn tally(map: &mut BTreeMap<String, usize>, reason: impl Into<String>) {
    *map.entry(reason.into()).or_insert(0) += 1;
}

pub(crate) fn tally_vec(map: BTreeMap<String, usize>) -> Vec<(String, usize)> {
    map.into_iter().collect()
}

/// Collects nodes and edges; see the module documentation.
#[derive(Debug, Default)]
pub struct GraphBuilder {
    index: BTreeMap<Accession, u32>,
    names: Vec<Accession>,
    edges: Vec<(u32, u32, f64)>,
}

impl GraphBuilder {
    /// An empty builder.
    pub fn new() -> GraphBuilder {
        GraphBuilder::default()
    }

    /// Add a node (no edge needed) and return its temporary index.
    pub fn node(&mut self, accession: &Accession) -> u32 {
        if let Some(&i) = self.index.get(accession) {
            return i;
        }
        let i = u32::try_from(self.names.len()).expect("fewer than 2^32 nodes");
        self.index.insert(accession.clone(), i);
        self.names.push(accession.clone());
        i
    }

    /// Add an undirected edge by temporary index. The caller refuses self-loops and bad weights before this.
    pub(crate) fn edge_by_index(&mut self, a: u32, b: u32, weight: f64) {
        debug_assert!(a != b && weight > 0.0 && weight <= 1.0);
        self.edges.push((a.min(b), a.max(b), weight));
    }

    /// Add an undirected edge; adds the nodes. Panics on a self-loop or a weight outside (0, 1] (the readers check
    /// and count those before calling).
    pub fn edge(&mut self, a: &Accession, b: &Accession, weight: f64) {
        assert!(a != b, "self-loop");
        assert!(
            weight > 0.0 && weight <= 1.0,
            "weight {weight} not in (0, 1]"
        );
        let (i, j) = (self.node(a), self.node(b));
        self.edge_by_index(i, j, weight);
    }

    /// Number of edge rows added so far (repeats included).
    pub fn rows(&self) -> usize {
        self.edges.len()
    }

    /// Build the graph. `report` carries what the reader counted; `edges`, `nodes`, `isolated_nodes` and `duplicates_merged`
    /// are filled in here; the reader sets `rows_read`.
    pub(crate) fn build(
        self,
        mut report: GraphReport,
        kind: NetworkKind,
        provenance: Provenance,
    ) -> Graph {
        let n = self.names.len();
        // Sort nodes by accession; `rank[temp] = final index`.
        let mut order: Vec<u32> = (0..n as u32).collect();
        order.sort_unstable_by(|&a, &b| self.names[a as usize].cmp(&self.names[b as usize]));
        let mut rank = vec![0u32; n];
        for (final_i, &temp) in order.iter().enumerate() {
            rank[temp as usize] = final_i as u32;
        }
        let accessions: Vec<Accession> = order
            .iter()
            .map(|&t| self.names[t as usize].clone())
            .collect();
        let mut edges: Vec<(u32, u32, f64)> = self
            .edges
            .iter()
            .map(|&(a, b, w)| {
                let (a, b) = (rank[a as usize], rank[b as usize]);
                (a.min(b), a.max(b), w)
            })
            .collect();
        let rows = edges.len();
        edges.sort_unstable_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)).then(x.2.total_cmp(&y.2)));
        // Equal pairs are adjacent, the largest weight last: keep it.
        let mut unique: Vec<(u32, u32, f64)> = Vec::with_capacity(edges.len());
        for e in edges {
            match unique.last_mut() {
                Some(last) if (last.0, last.1) == (e.0, e.1) => last.2 = e.2,
                _ => unique.push(e),
            }
        }
        let mut deg = vec![0usize; n + 1];
        for &(a, b, _) in &unique {
            deg[a as usize] += 1;
            deg[b as usize] += 1;
        }
        let mut row_ptr = vec![0usize; n + 1];
        for i in 0..n {
            row_ptr[i + 1] = row_ptr[i] + deg[i];
        }
        let mut fill = row_ptr.clone();
        let mut col_idx = vec![0u32; row_ptr[n]];
        let mut values = vec![0f64; row_ptr[n]];
        // Edges are sorted by (a, b): row x receives its lower neighbours (as `b`, in order of `a`) before its
        // higher ones (as `a`, in order of `b`), so every row ends up sorted.
        for &(a, b, w) in &unique {
            for (x, y) in [(a, b), (b, a)] {
                let p = fill[x as usize];
                col_idx[p] = y;
                values[p] = w;
                fill[x as usize] += 1;
            }
        }
        report.duplicates_merged = rows - unique.len();
        report.edges = unique.len();
        report.nodes = n;
        report.isolated_nodes = (0..n).filter(|&i| row_ptr[i] == row_ptr[i + 1]).count();
        Graph {
            accessions,
            row_ptr,
            col_idx,
            values,
            report,
            provenance: Provenance { kind, ..provenance },
        }
    }
}

/// An undirected weighted protein graph in symmetric CSR form (see the module documentation).
#[derive(Debug, Clone, PartialEq)]
pub struct Graph {
    accessions: Vec<Accession>,
    row_ptr: Vec<usize>,
    col_idx: Vec<u32>,
    values: Vec<f64>,
    report: GraphReport,
    provenance: Provenance,
}

impl Graph {
    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.accessions.len()
    }

    /// Number of distinct undirected edges.
    pub fn n_edges(&self) -> usize {
        self.col_idx.len() / 2
    }

    /// The accessions, sorted; node `i` is `accessions()[i]`.
    pub fn accessions(&self) -> &[Accession] {
        &self.accessions
    }

    /// Node index of `accession`, or `None` when the network does not have it (its context is null).
    pub fn index_of(&self, accession: &Accession) -> Option<usize> {
        self.accessions.binary_search(accession).ok()
    }

    /// Neighbours of node `i` (sorted indices) and the edge weights, in the same order.
    pub fn neighbours(&self, i: usize) -> (&[u32], &[f64]) {
        let r = self.row_ptr[i]..self.row_ptr[i + 1];
        (&self.col_idx[r.clone()], &self.values[r])
    }

    /// Number of edges at node `i`.
    pub fn degree(&self, i: usize) -> usize {
        self.row_ptr[i + 1] - self.row_ptr[i]
    }

    /// Sum of the edge weights at node `i`.
    pub fn weighted_degree(&self, i: usize) -> f64 {
        self.neighbours(i).1.iter().sum()
    }

    /// Every edge once, as `(i, j, weight)` with `i < j`, in index order.
    pub fn edges(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        (0..self.n_nodes()).flat_map(move |i| {
            let (cols, vals) = self.neighbours(i);
            cols.iter()
                .zip(vals)
                .filter(move |(c, _)| (**c as usize) > i)
                .map(move |(c, w)| (i, *c as usize, *w))
        })
    }

    /// What the reader counted.
    pub fn report(&self) -> &GraphReport {
        &self.report
    }

    /// Where the graph came from: files with sha256, version, licence and changes.
    pub fn provenance(&self) -> &Provenance {
        &self.provenance
    }

    /// A copy without the given undirected edges, and how many of them the graph had. Each pair is a pair of node
    /// indices in either order; a pair that is not an edge is ignored (and not counted). The nodes stay (a node that
    /// loses its last edge becomes isolated, it is not removed), so node indices are those of `self`. Cost: one pass
    /// over the CSR arrays, `O(nodes + edges)`; the column normalisation happens afterwards in
    /// [`Graph::column_stochastic`], so the weights of the remaining edges are re-normalised there and nowhere else.
    ///
    /// Used to take a curated kinase-substrate edge out of a context network (`--mask-curated`).
    pub fn without_edges(&self, drop: &std::collections::HashSet<(u32, u32)>) -> (Graph, usize) {
        let n = self.n_nodes();
        let mut row_ptr = Vec::with_capacity(n + 1);
        let mut col_idx = Vec::with_capacity(self.col_idx.len());
        let mut values = Vec::with_capacity(self.values.len());
        row_ptr.push(0);
        let mut removed_half = 0usize;
        for i in 0..n {
            let (cols, vals) = self.neighbours(i);
            for (&j, &w) in cols.iter().zip(vals) {
                let key = ((i as u32).min(j), (i as u32).max(j));
                if drop.contains(&key) {
                    removed_half += 1;
                } else {
                    col_idx.push(j);
                    values.push(w);
                }
            }
            row_ptr.push(col_idx.len());
        }
        let removed = removed_half / 2;
        let mut report = self.report.clone();
        report.edges = col_idx.len() / 2;
        if removed > 0 {
            // keeps `rows_read = edges + duplicates_merged + sum(skipped)`
            report.skipped.push(("masked_curated_pair".into(), removed));
            report.skipped.sort();
        }
        report.isolated_nodes = (0..n).filter(|&i| row_ptr[i] == row_ptr[i + 1]).count();
        let mut provenance = self.provenance.clone();
        provenance
            .changes
            .push(format!("{removed} edges removed (curated pairs masked)"));
        (
            Graph {
                accessions: self.accessions.clone(),
                row_ptr,
                col_idx,
                values,
                report,
                provenance,
            },
            removed,
        )
    }

    /// The column-normalised matrix `M = W D^-1` for a random walk with restart.
    pub fn column_stochastic(&self) -> ColumnStochastic {
        let n = self.n_nodes();
        let degree: Vec<f64> = (0..n).map(|i| self.weighted_degree(i)).collect();
        let mut values = Vec::with_capacity(self.values.len());
        for i in 0..n {
            let (cols, vals) = self.neighbours(i);
            // M[i][j] = W[i][j] / d_j, W symmetric.
            values.extend(cols.iter().zip(vals).map(|(&j, &w)| w / degree[j as usize]));
        }
        let dangling = (0..n).filter(|&i| self.degree(i) == 0).collect();
        ColumnStochastic {
            row_ptr: self.row_ptr.clone(),
            col_idx: self.col_idx.clone(),
            values,
            dangling,
        }
    }
}

/// The column-stochastic matrix `M = W D^-1` of a [`Graph`] in CSR form. Every column of a node with at least one edge
/// sums to 1; the column of an isolated node is zero (listed in [`ColumnStochastic::dangling`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ColumnStochastic {
    row_ptr: Vec<usize>,
    col_idx: Vec<u32>,
    values: Vec<f64>,
    dangling: Vec<usize>,
}

impl ColumnStochastic {
    /// Matrix dimension.
    pub fn n(&self) -> usize {
        self.row_ptr.len() - 1
    }

    /// Nodes with a zero column (no edge), sorted.
    pub fn dangling(&self) -> &[usize] {
        &self.dangling
    }

    /// Row `i`: column indices and values.
    pub fn row(&self, i: usize) -> (&[u32], &[f64]) {
        let r = self.row_ptr[i]..self.row_ptr[i + 1];
        (&self.col_idx[r.clone()], &self.values[r])
    }

    /// `y = M x`. Panics if the lengths are not `n()`.
    pub fn mul_vec(&self, x: &[f64], y: &mut [f64]) {
        assert!(x.len() == self.n() && y.len() == self.n());
        for (i, out) in y.iter_mut().enumerate() {
            let (cols, vals) = self.row(i);
            *out = cols
                .iter()
                .zip(vals)
                .map(|(&j, &v)| v * x[j as usize])
                .sum();
        }
    }

    /// Column sums (1 for a node with an edge, 0 for a dangling node).
    pub fn column_sums(&self) -> Vec<f64> {
        let mut sums = vec![0.0; self.n()];
        for (&j, &v) in self.col_idx.iter().zip(&self.values) {
            sums[j as usize] += v;
        }
        sums
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn acc(i: usize) -> Accession {
        Accession::parse(&format!("Q0GRA{}", i % 10)).unwrap()
    }

    fn build(edges: &[(usize, usize, f64)], extra_nodes: &[usize]) -> Graph {
        let mut b = GraphBuilder::new();
        for &n in extra_nodes {
            b.node(&acc(n));
        }
        for &(i, j, w) in edges {
            if i % 10 != j % 10 {
                b.edge(&acc(i), &acc(j), w);
            }
        }
        b.build(
            GraphReport::default(),
            NetworkKind::EdgeList,
            Provenance::new(NetworkKind::EdgeList),
        )
    }

    #[test]
    fn duplicates_in_either_direction_keep_the_largest_weight() {
        let g = build(&[(1, 2, 0.3), (2, 1, 0.7), (1, 2, 0.5)], &[]);
        assert_eq!(g.n_edges(), 1);
        assert_eq!(g.report().duplicates_merged, 2);
        assert_eq!(g.neighbours(0).1, &[0.7]);
        assert_eq!(g.neighbours(1).1, &[0.7]);
    }

    proptest! {
        #[test]
        fn csr_is_symmetric_sorted_and_columns_sum_to_one(
            edges in prop::collection::vec((0usize..10, 0usize..10, 0.01f64..=1.0), 0..40),
            extra in prop::collection::vec(0usize..10, 0..4),
        ) {
            let g = build(&edges, &extra);
            let n = g.n_nodes();
            for i in 0..n {
                let (cols, vals) = g.neighbours(i);
                prop_assert!(cols.windows(2).all(|w| w[0] < w[1]));
                for (&j, &w) in cols.iter().zip(vals) {
                    prop_assert_ne!(j as usize, i);
                    let (back, bw) = g.neighbours(j as usize);
                    let p = back.iter().position(|&c| c as usize == i);
                    prop_assert!(p.is_some());
                    prop_assert_eq!(bw[p.unwrap()], w);
                }
            }
            let m = g.column_stochastic();
            let sums = m.column_sums();
            for (j, s) in sums.iter().enumerate() {
                if g.degree(j) == 0 {
                    prop_assert_eq!(*s, 0.0);
                    prop_assert!(m.dangling().contains(&j));
                } else {
                    prop_assert!((s - 1.0).abs() < 1e-12);
                }
            }
            prop_assert_eq!(m.dangling().len(), g.report().isolated_nodes);
            // M x for the uniform vector over non-dangling nodes conserves mass
            let x = vec![1.0 / n.max(1) as f64; n];
            let mut y = vec![0.0; n];
            m.mul_vec(&x, &mut y);
            let mass: f64 = y.iter().sum();
            let expected: f64 = (0..n).filter(|&j| g.degree(j) > 0).map(|_| x[0]).sum();
            prop_assert!((mass - expected).abs() < 1e-12);
        }

        #[test]
        fn build_does_not_depend_on_row_order(
            edges in prop::collection::vec((0usize..10, 0usize..10, 0.01f64..=1.0), 0..40),
        ) {
            let a = build(&edges, &[]);
            let mut rev = edges.clone();
            rev.reverse();
            let b = build(&rev, &[]);
            prop_assert_eq!(a.accessions(), b.accessions());
            prop_assert_eq!(a.edges().collect::<Vec<_>>(), b.edges().collect::<Vec<_>>());
        }
    }
}
