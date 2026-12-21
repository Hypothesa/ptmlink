//! Speed and peak memory of network context on an INVENTED graph of 2 x 10^4 nodes and 5 x 10^5 edges (task 8.4).
//!
//! Run one stage per process so that each peak is its own (the resident peak is reset at the start of the stage with
//! `/proc/self/clear_refs`, Linux 4.0 and later, and read back from `VmHWM`):
//!
//! ```text
//! cargo run --release --example speed_context -- build           # graph (CSR) and column-stochastic matrix
//! cargo run --release --example speed_context -- single 0.1      # one walk, restart r (0.1, 0.3 or 0.5)
//! cargo run --release --example speed_context -- many 1          # rwr_many, 300 sources, r = 0.3, 1 thread
//! cargo run --release --example speed_context -- many all        # ... all rayon threads (rayon default)
//! ```
//!
//! Every graph is invented (`ptmlink::context::invented`, a seeded generator); no network file is read. The walk
//! parameters `r`, `tol = 1e-9` and `max_iter = 1000` are for the benchmark only, not the defaults of the context.
//! Prints times (median of the repeats, plus the range), iterations and residuals, and the peak resident memory.
//! Results: `benchmarks/reports/SPEED_CONTEXT.md`.

use ptmlink::context::invented::{graph_from_invented_edges, invented_edges};
use ptmlink::context::{Graph, RwrParams, RwrTable, rwr_from_matrix, rwr_many};
use ptmlink::progress::NoProgress;
use std::time::Instant;

const NODES: usize = 20_000;
const EDGES: usize = 500_000;
const SEED: u64 = 84;
const SOURCES: usize = 300;
const TOL: f64 = 1e-9;
const MAX_ITER: usize = 1000;
/// Restart probability of the `many` stage (the three `single` values are 0.1, 0.3 and 0.5).
const MANY_R: f64 = 0.3;
const SINGLE_R: [f64; 3] = [0.1, 0.3, 0.5];
const REPEATS: usize = 5;
/// Repeats of the `many` stage (one run takes seconds to minutes).
const MANY_REPEATS: usize = 3;

/// Kinase-like sources: 300 distinct nodes spread over the graph (`7919` is prime, so the map is a bijection).
fn sources() -> Vec<usize> {
    (0..SOURCES).map(|i| (i * 7919 + 13) % NODES).collect()
}

/// Peak resident memory of this process so far, in MiB, from `VmHWM`.
fn vm_hwm_mib() -> f64 {
    status_kib("VmHWM") / 1024.0
}

fn status_kib(key: &str) -> f64 {
    let text = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    text.lines()
        .find_map(|l| l.strip_prefix(key)?.strip_prefix(':'))
        .and_then(|v| v.split_whitespace().next()?.parse::<f64>().ok())
        .unwrap_or(f64::NAN)
}

/// Reset the peak to the current resident size, so that the next `vm_hwm_mib` is the peak of the stage.
fn reset_peak() -> bool {
    std::fs::write("/proc/self/clear_refs", "5").is_ok()
}

/// Median, minimum and maximum of a list of seconds.
fn summary(mut v: Vec<f64>) -> (f64, f64, f64) {
    v.sort_by(f64::total_cmp);
    (v[v.len() / 2], v[0], v[v.len() - 1])
}

fn ms(s: f64) -> String {
    if s < 1.0 {
        format!("{:.1} ms", s * 1e3)
    } else {
        format!("{s:.2} s")
    }
}

fn timed<T>(f: impl FnOnce() -> T) -> (T, f64) {
    let t = Instant::now();
    let out = f();
    (out, t.elapsed().as_secs_f64())
}

fn report_time(label: &str, times: Vec<f64>) {
    let (med, lo, hi) = summary(times.clone());
    println!(
        "{label}: median {} (min {}, max {}, n = {})",
        ms(med),
        ms(lo),
        ms(hi),
        times.len()
    );
}

fn stage_build(edges: &[(usize, usize, f64)]) {
    reset_peak();
    let mut graph_t = Vec::new();
    let mut graph = None;
    for _ in 0..REPEATS {
        let (g, s) = timed(|| graph_from_invented_edges(NODES, edges));
        graph_t.push(s);
        graph = Some(g);
    }
    let graph = graph.expect("at least one repeat");
    report_time("build graph (CSR, accessions, sorting)", graph_t);
    let mut matrix_t = Vec::new();
    for _ in 0..REPEATS {
        let (_, s) = timed(|| graph.column_stochastic());
        matrix_t.push(s);
    }
    report_time("column-stochastic matrix M = W D^-1", matrix_t);
    print_graph(&graph);
    println!("peak resident (VmHWM): {:.1} MiB", vm_hwm_mib());
}

fn print_graph(graph: &Graph) {
    let n = graph.n_nodes();
    let nnz = 2 * graph.n_edges();
    let degrees: Vec<usize> = (0..n).map(|i| graph.degree(i)).collect();
    println!(
        "graph: nodes {n}, edges {}, CSR entries {nnz}, degree min {}, median {}, max {}, isolated {}",
        graph.n_edges(),
        degrees.iter().min().unwrap(),
        {
            let mut d = degrees.clone();
            d.sort_unstable();
            d[d.len() / 2]
        },
        degrees.iter().max().unwrap(),
        graph.report().isolated_nodes
    );
    // Stored arrays: col_idx u32 and values f64 per entry (in the graph and again in the matrix), row_ptr usize.
    let csr_mib = (nnz * (4 + 8) + (n + 1) * 8) as f64 / (1 << 20) as f64;
    println!("CSR arrays per copy (col_idx u32, values f64, row_ptr usize): {csr_mib:.1} MiB");
}

fn stage_single(graph: &Graph, r: f64) {
    let matrix = graph.column_stochastic();
    let src = sources()[0];
    let params = RwrParams::new(r, TOL, MAX_ITER).expect("valid parameters");
    reset_peak();
    let mut times = Vec::new();
    let mut last = None;
    for _ in 0..REPEATS {
        let (res, s) = timed(|| rwr_from_matrix(&matrix, src, &params).expect("source in range"));
        times.push(s);
        last = Some(res);
    }
    let res = last.expect("at least one repeat");
    report_time(
        &format!("one walk, r = {r}, tol = {TOL}, max_iter = {MAX_ITER}"),
        times,
    );
    println!(
        "  iterations {}, converged {}, last L1 change {:.3e}, sum of p {:.12}",
        res.iterations,
        res.converged,
        res.l1_residual,
        res.prob.iter().sum::<f64>()
    );
    println!("  peak resident (VmHWM): {:.1} MiB", vm_hwm_mib());
}

fn stage_many(graph: &Graph, threads: Option<usize>) {
    let mut builder = rayon::ThreadPoolBuilder::new();
    if let Some(t) = threads {
        builder = builder.num_threads(t);
    }
    let pool = builder.build().expect("thread pool");
    let params = RwrParams::new(MANY_R, TOL, MAX_ITER).expect("valid parameters");
    let src = sources();
    let used = pool.install(rayon::current_num_threads);
    reset_peak();
    let mut times = Vec::new();
    let mut table: Option<RwrTable> = None;
    for _ in 0..MANY_REPEATS {
        // Free the previous table first, so the peak holds one table and not two.
        drop(table.take());
        let (t, s) = timed(|| pool.install(|| rwr_many(graph, &src, &params, &NoProgress)));
        times.push(s);
        table = Some(t);
    }
    let table = table.expect("at least one repeat");
    report_time(
        &format!("rwr_many, {SOURCES} sources, r = {MANY_R}, {used} threads (matrix built inside)"),
        times.clone(),
    );
    let iters: Vec<usize> = src
        .iter()
        .map(|&s| table.convergence(s).expect("walked").0)
        .collect();
    let mut sorted = iters.clone();
    sorted.sort_unstable();
    let resid_max = src
        .iter()
        .map(|&s| table.convergence(s).expect("walked").2)
        .fold(0.0f64, f64::max);
    println!(
        "  iterations min {}, median {}, max {}; not converged {}; largest last L1 change {:.3e}",
        sorted[0],
        sorted[sorted.len() / 2],
        sorted[sorted.len() - 1],
        table.not_converged(),
        resid_max
    );
    let table_bytes = 8 * SOURCES * graph.n_nodes();
    println!(
        "  table (8 B x sources x nodes): {} MiB ({} bytes)",
        table_bytes / (1 << 20),
        table_bytes
    );
    println!("  peak resident (VmHWM): {:.1} MiB", vm_hwm_mib());
    println!(
        "  threads used {used}; time per source (median total / sources) {}",
        ms(summary(times).0 / SOURCES as f64)
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let stage = args.first().map(String::as_str).unwrap_or("");
    let edges = invented_edges(NODES, EDGES, SEED);
    println!(
        "invented graph: {NODES} nodes, {EDGES} edges, seed {SEED}; stage `{}`; peak before the stage {:.1} MiB; \
         {} threads available",
        args.join(" "),
        vm_hwm_mib(),
        rayon::current_num_threads()
    );
    match stage {
        "build" => stage_build(&edges),
        "single" => {
            let graph = graph_from_invented_edges(NODES, &edges);
            let r: f64 = args
                .get(1)
                .and_then(|v| v.parse().ok())
                .filter(|r| SINGLE_R.contains(r))
                .expect("single <r>: r is one of 0.1, 0.3, 0.5");
            stage_single(&graph, r);
        }
        "many" => {
            let graph = graph_from_invented_edges(NODES, &edges);
            let threads = match args.get(1).map(String::as_str) {
                Some("all") | None => None,
                Some(t) => Some(t.parse::<usize>().expect("many <threads|all>")),
            };
            stage_many(&graph, threads);
        }
        _ => {
            eprintln!("usage: speed_context build | single <r> | many <threads|all>");
            std::process::exit(2);
        }
    }
}
