//! Random walk with restart (personalised PageRank) over a [`Graph`], in parallel over kinases (spec 5.2).
//!
//! ## The walk
//!
//! Let `W` be the symmetric weight matrix of the graph, `d_j = sum_i W_ij` the weighted degree and
//! `M = W D^-1` the column-stochastic matrix of [`Graph::column_stochastic`] (`M_ij = W_ij / d_j`). A walker at node
//! `j` moves to `i` with probability `M_ij`; with probability `r` (the restart probability) it jumps back to the
//! source `k` instead. The distribution `p = p_k` after infinitely many steps is the unique solution of
//!
//! ```text
//! p = r e_k + (1 - r) M' p,        M' = M + e_k z^T
//! ```
//!
//! where `z_j = 1` if node `j` is *dangling* (isolated: `d_j = 0`, a zero column of `M`) and `0` otherwise. `M'`
//! is column-stochastic. The raw context `c(k, s)` of the spec is `p_k(s)`.
//!
//! **Dangling convention.** A walker on an isolated node has no edge to follow, so its mass is returned to the
//! restart vector `e_k` (it restarts at once). This keeps `sum(p) = 1` exactly as a distribution. An isolated source
//! `k` gives `p = e_k`. An isolated node cannot be reached from any other node, so the convention only matters for
//! an isolated source; isolated nodes are counted in the graph report, not here.
//!
//! ## Power iteration
//!
//! Start `p^0 = e_k` and iterate
//!
//! ```text
//! p^(t+1) = (1 - r) M p^t + (r + (1 - r) sum_{j dangling} p^t_j) e_k
//! ```
//!
//! until the L1 change `||p^(t+1) - p^t||_1` is below `tol` (`converged = true`) or `max_iter` steps were made
//! (`converged = false`, reported per source in [`RwrResult`] and counted in [`RwrTable::not_converged`], never
//! hidden). The map is a contraction in L1 with factor `1 - r`, so for `r > 0` it converges, and the error of the
//! last iterate is at most `(1 - r)/r` times the final change. With `r = 1` the first step gives `e_k` exactly.
//! The sum of `p` is preserved by every step, up to rounding.
//!
//! `r` must be in `(0, 1]`; `r = 0` has no unique stationary distribution on a graph with several components and is
//! refused. **`r`, `tol` and `max_iter` have no default** ([`RwrParams`] has no `Default`): the defaults of the
//! context come from the training folds of the benchmark (spec 5.2, hard rule 5), not from here.
//!
//! ## The baseline and the degree-corrected context
//!
//! Raw RWR favours hubs. The baseline is the stationary distribution of the walk **without restart**. For an
//! undirected weighted graph that walk is reversible and its stationary distribution on a connected component `C` is
//! proportional to the weighted degree: `pi(s) = d_s / vol(C)`, `vol(C) = sum_{j in C} d_j`
//! ([`stationary_no_restart`]). As `r -> 0` the walk from `k` tends to `pi` of the component of `k`.
//!
//! **Convention for several components and isolated nodes.** `pi` is normalised *within each component* (each
//! component sums to 1), because the walk from `k` never leaves the component of `k`; a global normalisation would
//! make the baseline depend on how many other components the network has. An isolated node has `pi = 0` (no walk
//! without restart stays on it as a stationary state of a *distribution over the component*: its component has no
//! edges). The degree-corrected context is
//!
//! ```text
//! c_dc(k, s) = c(k, s) / pi(s)
//! ```
//!
//! and is `None` when `pi(s) = 0` (isolated `s`) or `s` is not a node of the network; it is never `0` for a missing
//! value ([`degree_corrected`], [`RwrTable::get_dc`]). A node of another component than `k` has `c(k, s) = 0`
//! exactly: that is a real zero probability ("unreachable"), distinct from missing; [`components`] gives the
//! component labels so a caller can tell the two apart.
//!
//! ## An identity used in the tests
//!
//! For an undirected graph without isolated nodes between `k` and `s`, `(M^t)_{sk} / d_s = (M^t)_{ks} / d_k` for every
//! `t` (because `D^-1 W = D^-1 (W D^-1) D`), hence by summing the series `p_k = r sum (1-r)^t M^t e_k`:
//! `p_k(s) / d_s = p_s(k) / d_k`. The tests check it at `1e-9`.
//!
//! ## Parallelism and determinism
//!
//! [`rwr_many`] runs one independent sequential power iteration per source on the rayon pool. Every source's result
//! depends only on the graph, the source and the parameters, so the table is bit-identical for any number of
//! threads. Progress ([`crate::progress::Stage::Context`], `done` counting kinases) is reported on the calling
//! thread after every chunk of sources. Memory is `8 * n_nodes` bytes per source (20 000 nodes and 300 kinases:
//! 48 MB).

use super::{ColumnStochastic, Graph};
use crate::ids::Accession;
use crate::progress::{Progress, ProgressUpdate, Stage};
use rayon::prelude::*;

/// Sources per parallel chunk (progress is reported after each chunk). Does not change any result.
const CHUNK: usize = 32;

/// Parameters of the walk were not valid.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum RwrError {
    /// The restart probability is not in (0, 1].
    #[error("restart probability {0} is not in (0, 1]")]
    Restart(f64),
    /// The tolerance is not a positive finite number.
    #[error("tolerance {0} is not a positive finite number")]
    Tolerance(f64),
    /// `max_iter` is 0.
    #[error("max_iter must be at least 1")]
    MaxIter,
}

/// Parameters of the walk. There is **no default**: the values come from the training folds of the benchmark.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RwrParams {
    r: f64,
    tol: f64,
    max_iter: usize,
}

impl RwrParams {
    /// Restart probability `r` in (0, 1], L1 tolerance `tol` > 0 and the largest number of iterations
    /// `max_iter` >= 1. Any other value is an error.
    pub fn new(r: f64, tol: f64, max_iter: usize) -> Result<RwrParams, RwrError> {
        if !(r.is_finite() && r > 0.0 && r <= 1.0) {
            return Err(RwrError::Restart(r));
        }
        if !(tol.is_finite() && tol > 0.0) {
            return Err(RwrError::Tolerance(tol));
        }
        if max_iter == 0 {
            return Err(RwrError::MaxIter);
        }
        Ok(RwrParams { r, tol, max_iter })
    }

    /// Restart probability.
    pub fn r(&self) -> f64 {
        self.r
    }

    /// L1 tolerance.
    pub fn tol(&self) -> f64 {
        self.tol
    }

    /// Largest number of iterations.
    pub fn max_iter(&self) -> usize {
        self.max_iter
    }
}

/// The walk from one source.
#[derive(Debug, Clone, PartialEq)]
pub struct RwrResult {
    /// The stationary distribution `p` over the nodes (sums to 1, all >= 0).
    pub prob: Vec<f64>,
    /// Iterations made.
    pub iterations: usize,
    /// True when the L1 change fell below `tol`; false when `max_iter` was reached first.
    pub converged: bool,
    /// The L1 change of the last iteration.
    pub l1_residual: f64,
}

/// Walk from `source` with an already built matrix. `None` when `source` is not a node.
pub fn rwr_from_matrix(
    m: &ColumnStochastic,
    source: usize,
    params: &RwrParams,
) -> Option<RwrResult> {
    if source >= m.n() {
        return None;
    }
    let n = m.n();
    let (r, damp) = (params.r, 1.0 - params.r);
    let mut p = vec![0.0; n];
    p[source] = 1.0;
    let mut next = vec![0.0; n];
    let mut iterations = 0;
    let mut converged = false;
    let mut residual = f64::INFINITY;
    while iterations < params.max_iter {
        m.mul_vec(&p, &mut next);
        let dangling_mass: f64 = m.dangling().iter().map(|&j| p[j]).sum();
        for v in next.iter_mut() {
            *v *= damp;
        }
        next[source] += r + damp * dangling_mass;
        residual = p.iter().zip(&next).map(|(a, b)| (a - b).abs()).sum();
        std::mem::swap(&mut p, &mut next);
        iterations += 1;
        if residual < params.tol {
            converged = true;
            break;
        }
    }
    Some(RwrResult {
        prob: p,
        iterations,
        converged,
        l1_residual: residual,
    })
}

/// Walk from node `source` of `graph`. `None` when `source` is not a node of the graph. Builds the matrix on every
/// call; use [`rwr_many`] for several sources.
pub fn rwr_from(graph: &Graph, source: usize, params: &RwrParams) -> Option<RwrResult> {
    rwr_from_matrix(&graph.column_stochastic(), source, params)
}

/// Per-source outcome kept in a [`RwrTable`].
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stats {
    iterations: usize,
    converged: bool,
    l1_residual: f64,
}

/// The walks of many sources: full `f64` rows, one per source, contiguous (row-major by source).
#[derive(Debug, Clone, PartialEq)]
pub struct RwrTable {
    n_nodes: usize,
    /// Distinct sources found in the graph, ascending node index.
    sources: Vec<usize>,
    /// `sources.len() * n_nodes` values; row `i` is the walk from `sources[i]`.
    data: Vec<f64>,
    stats: Vec<Stats>,
    requested: usize,
    missing: usize,
    duplicates: usize,
    not_converged: usize,
}

impl RwrTable {
    /// Number of nodes of the graph (the length of a row).
    pub fn n_nodes(&self) -> usize {
        self.n_nodes
    }

    /// The distinct source nodes that were walked, ascending.
    pub fn sources(&self) -> &[usize] {
        &self.sources
    }

    /// Sources asked for (repeats and missing ones included).
    pub fn requested(&self) -> usize {
        self.requested
    }

    /// Requested sources that are not a node of the graph (no row; their context is null), counted.
    pub fn missing_sources(&self) -> usize {
        self.missing
    }

    /// Requested sources that repeat an earlier one (walked once), counted.
    pub fn duplicate_sources(&self) -> usize {
        self.duplicates
    }

    /// Sources whose walk stopped at `max_iter` without reaching `tol`, counted, never hidden.
    pub fn not_converged(&self) -> usize {
        self.not_converged
    }

    fn slot(&self, source: usize) -> Option<usize> {
        self.sources.binary_search(&source).ok()
    }

    /// The row of `source` (node index): `p_source` over all nodes. `None` when that source was not walked.
    pub fn row(&self, source: usize) -> Option<&[f64]> {
        let i = self.slot(source)?;
        Some(&self.data[i * self.n_nodes..(i + 1) * self.n_nodes])
    }

    /// Raw context `c(source, node)`. `None` when the source was not walked or `node` is not a node.
    pub fn get(&self, source: usize, node: usize) -> Option<f64> {
        self.row(source)?.get(node).copied()
    }

    /// Degree-corrected context `c(source, node) / pi[node]`; `None` when the source was not walked, the node is
    /// missing, or `pi[node] == 0`. Never zero for a missing value.
    pub fn get_dc(&self, source: usize, node: usize, pi: &[f64]) -> Option<f64> {
        degree_corrected(self.get(source, node)?, *pi.get(node)?)
    }

    /// `(iterations, converged, l1_residual)` of the walk of `source`, `None` when not walked.
    pub fn convergence(&self, source: usize) -> Option<(usize, bool, f64)> {
        let s = self.stats[self.slot(source)?];
        Some((s.iterations, s.converged, s.l1_residual))
    }
}

fn table(
    graph: &Graph,
    requested: &[Option<usize>],
    params: &RwrParams,
    progress: &dyn Progress,
) -> RwrTable {
    let n = graph.n_nodes();
    let mut found: Vec<usize> = requested
        .iter()
        .flatten()
        .copied()
        .filter(|&s| s < n)
        .collect();
    let missing = requested.len() - found.len();
    found.sort_unstable();
    found.dedup();
    let duplicates = requested.len() - missing - found.len();
    let m = graph.column_stochastic();
    let total = found.len() as u64;
    let report = |done: u64| {
        progress.update(&ProgressUpdate {
            stage: Stage::Context,
            done,
            total: Some(total),
        })
    };
    report(0);
    // One parallel pass over all sources (no barrier between groups of sources): every source writes its own row of
    // `data` and its own entry of `stats`, so the table is the same for any number of threads. The progress report is
    // made by whichever worker finishes every `CHUNK`-th source.
    let mut data = vec![0.0; found.len() * n];
    let finished = std::sync::atomic::AtomicU64::new(0);
    let stats: Vec<Stats> = if n == 0 {
        Vec::new()
    } else {
        data.par_chunks_mut(n)
            .zip(found.par_iter())
            .map(|(row, &s)| {
                let r = rwr_from_matrix(&m, s, params).expect("source checked in range");
                row.copy_from_slice(&r.prob);
                let done = finished.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                if done % CHUNK as u64 == 0 || done == total {
                    report(done);
                }
                Stats {
                    iterations: r.iterations,
                    converged: r.converged,
                    l1_residual: r.l1_residual,
                }
            })
            .collect()
    };
    let not_converged = stats.iter().filter(|s| !s.converged).count();
    RwrTable {
        n_nodes: n,
        sources: found,
        data,
        stats,
        requested: requested.len(),
        missing,
        duplicates,
        not_converged,
    }
}

/// Walks from the given node indices, parallel over sources. An index that is not a node is counted as missing (no
/// row); a repeated index is walked once. The table does not depend on the number of threads.
pub fn rwr_many(
    graph: &Graph,
    sources: &[usize],
    params: &RwrParams,
    progress: &dyn Progress,
) -> RwrTable {
    let requested: Vec<Option<usize>> = sources.iter().map(|&s| Some(s)).collect();
    table(graph, &requested, params, progress)
}

/// As [`rwr_many`] for accessions: an accession the network does not have is counted as missing.
pub fn rwr_many_by_accession(
    graph: &Graph,
    sources: &[Accession],
    params: &RwrParams,
    progress: &dyn Progress,
) -> RwrTable {
    let requested: Vec<Option<usize>> = sources.iter().map(|a| graph.index_of(a)).collect();
    table(graph, &requested, params, progress)
}

/// Connected component label of every node: the smallest node index in its component. An isolated node is its own
/// component.
pub fn components(graph: &Graph) -> Vec<usize> {
    let n = graph.n_nodes();
    let mut label = vec![usize::MAX; n];
    let mut stack = Vec::new();
    for start in 0..n {
        if label[start] != usize::MAX {
            continue;
        }
        label[start] = start;
        stack.push(start);
        while let Some(i) = stack.pop() {
            for &j in graph.neighbours(i).0 {
                let j = j as usize;
                if label[j] == usize::MAX {
                    label[j] = start;
                    stack.push(j);
                }
            }
        }
    }
    label
}

/// The stationary distribution of the walk without restart: `pi(s) = d_s / vol(component of s)`, normalised within
/// each component; `0` for an isolated node. See the module documentation for the convention.
pub fn stationary_no_restart(graph: &Graph) -> Vec<f64> {
    let n = graph.n_nodes();
    let label = components(graph);
    let degree: Vec<f64> = (0..n).map(|i| graph.weighted_degree(i)).collect();
    let mut volume = vec![0.0; n];
    for i in 0..n {
        volume[label[i]] += degree[i];
    }
    (0..n)
        .map(|i| {
            if degree[i] > 0.0 {
                degree[i] / volume[label[i]]
            } else {
                0.0
            }
        })
        .collect()
}

/// `c / pi`; `None` when `pi` is not positive. A missing value is never turned into zero.
pub fn degree_corrected(c: f64, pi: f64) -> Option<f64> {
    (pi > 0.0).then_some(c / pi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::{GraphBuilder, GraphReport, NetworkKind, Provenance};
    use crate::progress::NoProgress;

    fn acc(i: usize) -> Accession {
        Accession::parse(&format!("P0{i:03}1")).unwrap()
    }

    /// Node `i` of the graph is `acc(i)` because the names ascend with `i`.
    fn graph(n: usize, edges: &[(usize, usize, f64)]) -> Graph {
        let mut b = GraphBuilder::new();
        for i in 0..n {
            b.node(&acc(i));
        }
        for &(i, j, w) in edges {
            b.edge(&acc(i), &acc(j), w);
        }
        b.build(
            GraphReport::default(),
            NetworkKind::EdgeList,
            Provenance::new(NetworkKind::EdgeList),
        )
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
        }
    }

    fn random_graph(rng: &mut Lcg) -> Graph {
        let n = 2 + (rng.next() * 29.0) as usize; // 2..=30
        let density = 0.05 + 0.4 * rng.next();
        let mut edges = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if rng.next() < density {
                    edges.push((i, j, 0.05 + 0.95 * rng.next()));
                }
            }
        }
        graph(n, &edges)
    }

    fn params(r: f64) -> RwrParams {
        RwrParams::new(r, 1e-14, 100_000).unwrap()
    }

    /// Dense solve of `p = r (I - (1-r) M')^-1 e_k` by Gaussian elimination with partial pivoting; M' built from the
    /// weights directly (not from `column_stochastic`).
    fn dense_solve(g: &Graph, k: usize, r: f64) -> Vec<f64> {
        let n = g.n_nodes();
        let mut mp = vec![vec![0.0; n]; n]; // mp[i][j]
        for j in 0..n {
            let d = g.weighted_degree(j);
            if d == 0.0 {
                mp[k][j] = 1.0;
            } else {
                let (cols, vals) = g.neighbours(j);
                for (&i, &w) in cols.iter().zip(vals) {
                    mp[i as usize][j] = w / d;
                }
            }
        }
        let mut a = vec![vec![0.0; n + 1]; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = if i == j { 1.0 } else { 0.0 } - (1.0 - r) * mp[i][j];
            }
            a[i][n] = if i == k { r } else { 0.0 };
        }
        for c in 0..n {
            let piv = (c..n)
                .max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs()))
                .unwrap();
            a.swap(c, piv);
            for i in c + 1..n {
                let f = a[i][c] / a[c][c];
                for j in c..=n {
                    a[i][j] -= f * a[c][j];
                }
            }
        }
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let s: f64 = (i + 1..n).map(|j| a[i][j] * x[j]).sum();
            x[i] = (a[i][n] - s) / a[i][i];
        }
        x
    }

    #[test]
    fn equals_the_dense_solve_on_50_random_graphs() {
        let mut rng = Lcg(20261221);
        let mut with_isolated = 0;
        for case in 0..50 {
            let g = random_graph(&mut rng);
            if g.report().isolated_nodes > 0 {
                with_isolated += 1;
            }
            let r = 0.05 + 0.9 * rng.next();
            let k = (rng.next() * g.n_nodes() as f64) as usize % g.n_nodes();
            let res = rwr_from(&g, k, &params(r)).unwrap();
            assert!(res.converged, "case {case}");
            let exact = dense_solve(&g, k, r);
            for (s, (a, b)) in res.prob.iter().zip(&exact).enumerate() {
                assert!((a - b).abs() < 1e-9, "case {case} node {s}: {a} vs {b}");
            }
        }
        assert!(
            with_isolated > 0,
            "the random graphs must include isolated nodes"
        );
    }

    #[test]
    fn probabilities_sum_to_one_and_are_not_negative() {
        let mut rng = Lcg(7);
        for _ in 0..50 {
            let g = random_graph(&mut rng);
            let k = (rng.next() * g.n_nodes() as f64) as usize % g.n_nodes();
            let res = rwr_from(&g, k, &params(0.05 + 0.9 * rng.next())).unwrap();
            let sum: f64 = res.prob.iter().sum();
            assert!((sum - 1.0).abs() < 1e-12, "sum {sum}");
            assert!(res.prob.iter().all(|&v| v >= 0.0));
        }
    }

    #[test]
    fn restart_one_gives_the_indicator_exactly() {
        let g = graph(4, &[(0, 1, 0.5), (1, 2, 1.0)]);
        for k in 0..4 {
            let res = rwr_from(&g, k, &RwrParams::new(1.0, 1e-12, 10).unwrap()).unwrap();
            assert!(res.converged);
            assert_eq!(res.iterations, 1);
            for (i, &v) in res.prob.iter().enumerate() {
                assert_eq!(v, if i == k { 1.0 } else { 0.0 });
            }
        }
    }

    #[test]
    fn small_restart_approaches_the_degree_distribution_on_a_connected_graph() {
        // A connected, non-bipartite graph.
        let g = graph(
            5,
            &[
                (0, 1, 0.5),
                (1, 2, 1.0),
                (2, 0, 0.25),
                (2, 3, 0.75),
                (3, 4, 0.5),
            ],
        );
        let pi = stationary_no_restart(&g);
        let total: f64 = (0..5).map(|i| g.weighted_degree(i)).sum();
        for (i, &pi_i) in pi.iter().enumerate() {
            assert!((pi_i - g.weighted_degree(i) / total).abs() < 1e-15);
        }
        let res = rwr_from(&g, 4, &RwrParams::new(1e-6, 1e-15, 10_000_000).unwrap()).unwrap();
        assert!(res.converged);
        for i in 0..5 {
            assert!(
                (res.prob[i] - pi[i]).abs() < 1e-5,
                "{i}: {} vs {}",
                res.prob[i],
                pi[i]
            );
        }
    }

    #[test]
    fn symmetry_identity_p_k_of_s_over_d_s_equals_p_s_of_k_over_d_k() {
        let mut rng = Lcg(99);
        let mut checked = 0;
        for _ in 0..30 {
            let g = random_graph(&mut rng);
            let r = 0.05 + 0.9 * rng.next();
            let p = params(r);
            let n = g.n_nodes();
            for k in 0..n {
                for s in 0..n {
                    let (dk, ds) = (g.weighted_degree(k), g.weighted_degree(s));
                    if k == s || dk == 0.0 || ds == 0.0 {
                        continue;
                    }
                    let a = rwr_from(&g, k, &p).unwrap().prob[s] / ds;
                    let b = rwr_from(&g, s, &p).unwrap().prob[k] / dk;
                    assert!((a - b).abs() < 1e-9, "{a} vs {b}");
                    checked += 1;
                }
            }
        }
        assert!(checked > 1000);
    }

    #[test]
    fn disconnected_components_and_isolated_nodes() {
        // components {0,1,2}, {3,4}, isolated 5.
        let g = graph(6, &[(0, 1, 1.0), (1, 2, 0.5), (3, 4, 0.8)]);
        assert_eq!(components(&g), vec![0, 0, 0, 3, 3, 5]);
        let pi = stationary_no_restart(&g);
        assert!((pi[0] + pi[1] + pi[2] - 1.0).abs() < 1e-15);
        assert!((pi[3] + pi[4] - 1.0).abs() < 1e-15);
        assert_eq!(pi[5], 0.0);
        assert!((pi[1] - 1.5 / 3.0).abs() < 1e-15);

        let p = params(0.3);
        let res = rwr_from(&g, 0, &p).unwrap();
        assert!(
            res.prob[3..].iter().all(|&v| v == 0.0),
            "unreachable is exactly 0"
        );
        assert!((res.prob.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        // an isolated source keeps all its mass
        let iso = rwr_from(&g, 5, &p).unwrap();
        assert_eq!(iso.prob, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
        assert!(iso.converged);
        // degree-corrected: None for the isolated node, a number elsewhere, 0 (real) when unreachable
        let t = rwr_many(&g, &[0, 5], &p, &NoProgress);
        assert_eq!(t.get_dc(0, 5, &pi), None);
        assert!(t.get_dc(0, 1, &pi).unwrap() > 0.0);
        assert_eq!(t.get_dc(0, 3, &pi), Some(0.0));
        assert_eq!(t.get_dc(5, 5, &pi), None);
        assert_eq!(degree_corrected(0.2, 0.0), None);
    }

    #[test]
    fn missing_source_is_none_and_counted() {
        let g = graph(3, &[(0, 1, 1.0)]);
        let p = params(0.5);
        assert!(rwr_from(&g, 3, &p).is_none());
        let t = rwr_many(&g, &[1, 7, 1, 0], &p, &NoProgress);
        assert_eq!(t.requested(), 4);
        assert_eq!(t.missing_sources(), 1);
        assert_eq!(t.duplicate_sources(), 1);
        assert_eq!(t.sources(), &[0, 1]);
        assert!(t.row(7).is_none());
        assert_eq!(t.get(7, 0), None);
        assert_eq!(t.get(0, 9), None);
        assert!(t.get(0, 0).unwrap() > 0.0);
        let by = rwr_many_by_accession(
            &g,
            &[acc(1), Accession::parse("Q9ZZZ9").unwrap()],
            &p,
            &NoProgress,
        );
        assert_eq!(by.sources(), &[1]);
        assert_eq!(by.missing_sources(), 1);
        assert_eq!(by.row(1).unwrap(), t.row(1).unwrap());
    }

    #[test]
    fn non_convergence_is_reported_and_counted() {
        let g = graph(5, &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0)]);
        let p = RwrParams::new(0.01, 1e-15, 3).unwrap();
        let res = rwr_from(&g, 0, &p).unwrap();
        assert!(!res.converged);
        assert_eq!(res.iterations, 3);
        assert!(res.l1_residual >= 1e-15);
        let t = rwr_many(&g, &[0, 1], &p, &NoProgress);
        assert_eq!(t.not_converged(), 2);
        assert_eq!(t.convergence(0).map(|c| c.1), Some(false));
    }

    #[test]
    fn invalid_parameters_are_refused() {
        assert!(matches!(
            RwrParams::new(0.0, 1e-9, 10),
            Err(RwrError::Restart(_))
        ));
        assert!(matches!(
            RwrParams::new(1.5, 1e-9, 10),
            Err(RwrError::Restart(_))
        ));
        assert!(matches!(
            RwrParams::new(f64::NAN, 1e-9, 10),
            Err(RwrError::Restart(_))
        ));
        assert!(matches!(
            RwrParams::new(0.5, 0.0, 10),
            Err(RwrError::Tolerance(_))
        ));
        assert!(matches!(
            RwrParams::new(0.5, 1e-9, 0),
            Err(RwrError::MaxIter)
        ));
        let p = RwrParams::new(0.5, 1e-9, 10).unwrap();
        assert_eq!((p.r(), p.tol(), p.max_iter()), (0.5, 1e-9, 10));
    }

    #[test]
    fn identical_on_1_and_8_threads_and_progress_is_monotone() {
        let mut rng = Lcg(5);
        let n = 60;
        let mut edges = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if rng.next() < 0.1 {
                    edges.push((i, j, 0.1 + 0.9 * rng.next()));
                }
            }
        }
        let g = graph(n, &edges);
        let sources: Vec<usize> = (0..n).collect();
        let p = RwrParams::new(0.2, 1e-12, 10_000).unwrap();
        let run = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| rwr_many(&g, &sources, &p, &NoProgress))
        };
        let (a, b) = (run(1), run(8));
        assert_eq!(a, b);
        assert!(
            a.data
                .iter()
                .zip(&b.data)
                .all(|(x, y)| x.to_bits() == y.to_bits())
        );

        let seen = std::sync::Mutex::new(Vec::new());
        let rep = |u: &ProgressUpdate| seen.lock().unwrap().push((u.stage, u.done, u.total));
        rwr_many(&g, &sources, &p, &rep);
        let seen = seen.into_inner().unwrap();
        assert_eq!(seen.first(), Some(&(Stage::Context, 0, Some(60))));
        assert_eq!(seen.last(), Some(&(Stage::Context, 60, Some(60))));
        assert!(seen.windows(2).all(|w| w[0].1 <= w[1].1));
    }
}
