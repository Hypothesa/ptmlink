//! Speed of network context (criterion). `cargo bench --bench context`.
//!
//! The graph is INVENTED: 2 x 10^4 nodes and 5 x 10^5 undirected edges from the seeded generator in
//! `ptmlink::context::invented` (preferential attachment plus uniform top-up, weights in (0, 1]); no network file is
//! read. Groups:
//!
//! * `build`: the graph (CSR, accessions, sorting) from the edge list, and the column-stochastic matrix `W D^-1`.
//! * `rwr_single`: one walk from one source on the prebuilt matrix, for `r` = 0.1, 0.3, 0.5, `tol` = 1e-9,
//!   `max_iter` = 1000. These walk parameters are for the benchmark only; they are not defaults of the context
//!   (`RwrParams` has none). Iterations and the last L1 change are printed once before the timings.
//! * `rwr_many`: 300 sources, `r` = 0.3, on 1, 4, 16 and all rayon threads. Each call builds the matrix inside.
//!
//! Peak memory is measured by `examples/speed_context.rs` (one stage per process), not here. The report with the
//! numbers, the machine and the caveats is `benchmarks/reports/SPEED_CONTEXT.md`.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use ptmlink::context::invented::{graph_from_invented_edges, invented_edges};
use ptmlink::context::{RwrParams, rwr_from_matrix, rwr_many};
use ptmlink::progress::NoProgress;
use std::hint::black_box;
use std::time::Duration;

const NODES: usize = 20_000;
const EDGES: usize = 500_000;
const SEED: u64 = 84;
const SOURCES: usize = 300;
const TOL: f64 = 1e-9;
const MAX_ITER: usize = 1000;
const SINGLE_R: [f64; 3] = [0.1, 0.3, 0.5];
const MANY_R: f64 = 0.3;

/// The same 300 kinase-like sources as the example.
fn sources() -> Vec<usize> {
    (0..SOURCES).map(|i| (i * 7919 + 13) % NODES).collect()
}

fn bench(c: &mut Criterion) {
    let edges = invented_edges(NODES, EDGES, SEED);
    let graph = graph_from_invented_edges(NODES, &edges);
    let matrix = graph.column_stochastic();
    let src = sources();

    let mut build = c.benchmark_group("build");
    build
        .sample_size(10)
        .measurement_time(Duration::from_secs(20));
    build.throughput(Throughput::Elements(EDGES as u64));
    build.bench_function("graph_csr", |b| {
        b.iter(|| black_box(graph_from_invented_edges(NODES, black_box(&edges))))
    });
    build.bench_function("column_stochastic", |b| {
        b.iter(|| black_box(graph.column_stochastic()))
    });
    build.finish();

    let mut single = c.benchmark_group("rwr_single");
    single
        .sample_size(20)
        .measurement_time(Duration::from_secs(20));
    for r in SINGLE_R {
        let params = RwrParams::new(r, TOL, MAX_ITER).expect("valid parameters");
        let once = rwr_from_matrix(&matrix, src[0], &params).expect("source in range");
        eprintln!(
            "rwr_single r = {r}: iterations {}, converged {}, last L1 change {:.3e}",
            once.iterations, once.converged, once.l1_residual
        );
        single.bench_with_input(BenchmarkId::new("r", r), &params, |b, p| {
            b.iter(|| black_box(rwr_from_matrix(&matrix, src[0], p)))
        });
    }
    single.finish();

    let params = RwrParams::new(MANY_R, TOL, MAX_ITER).expect("valid parameters");
    let mut many = c.benchmark_group("rwr_many");
    many.sample_size(10)
        .measurement_time(Duration::from_secs(60));
    many.throughput(Throughput::Elements(SOURCES as u64));
    let all = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut counts = vec![1, 4, 16];
    counts.retain(|&t| t < all);
    counts.push(all);
    for threads in counts {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("thread pool");
        many.bench_with_input(BenchmarkId::new("threads", threads), &threads, |b, _| {
            b.iter(|| pool.install(|| black_box(rwr_many(&graph, &src, &params, &NoProgress))))
        });
    }
    many.finish();
}

criterion_group!(benches, bench);
criterion_main!(benches);
