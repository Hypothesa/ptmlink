# Speed of network context

Measured 2026-12-22 on commit `e081460` (the merge of `feat/v0.1` into `feat/v0.2`) plus the uncommitted task 8.4 files
(`benches/context.rs`, `examples/speed_context.rs`, `src/context/invented.rs`). Times and memory only. The graph is
invented: no network file (OmniPath, STRING) and no Kinase Library value is read or written by the benchmark.

## Machine

| | |
|---|---|
| CPU | 2 x Intel Xeon E5-2687W v4 @ 3.00 GHz (12 cores per socket, 2 threads per core), 48 hardware threads, 2 NUMA nodes, 60 MiB L3 in total |
| Memory | 251 GiB |
| OS | Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic (x86_64) |
| Rust | rustc 1.100.1 (20ddd0171 2026-11-25), `--release` (`codegen-units = 1`, thin LTO) |
| Threads | as named in each row; "all" = rayon default = 48 |
| Other load | nothing from this project during a run (the criterion bench ran alone, then the example stages one after the other); the machine is not isolated (an IDE and a shell were open, load average 3 to 4 before the runs) |

## Commands

```
cargo bench --bench context                                  # criterion: build, rwr_single, rwr_many
cargo run --release --example speed_context -- build         # one stage per process
cargo run --release --example speed_context -- single 0.1    # also 0.3 and 0.5
cargo run --release --example speed_context -- many 1        # also 4, 16 and all
cargo test --lib --all-features invented                     # size and determinism of the invented graph
```

## The invented graph

20 000 nodes and 500 000 undirected edges (10^6 CSR entries, both directions stored), seed 84, from the seeded
generator in `src/context/invented.rs` (xorshift64*, no platform state): a Barabasi-Albert preferential-attachment graph
(25 earlier nodes per new node) topped up with uniform random distinct pairs to exactly 5 x 10^5 edges; weights are
uniform in (0, 1]. Degree min 25, median 35, max 1149, no isolated node, no duplicate. A real protein network has its own
degree distribution and components, so these times show the order of magnitude, not a prediction for OmniPath or STRING. Unit tests check the size, that every pair is distinct and ordered, that weights are in
(0, 1], that there are hubs, and that the same seed gives the same edges and another seed does not.

## Parameters of the walk

`r` in {0.1, 0.3, 0.5}, `tol = 1e-9`, `max_iter = 1000` are **parameters of this benchmark only**. They are not defaults
of ptmlink (`RwrParams` has none); the defaults will come from the training folds of the calibration phase. The walk
`p <- (1 - r) M p + r e_s` (the module documents the dangling-node rule) stops when the L1 change is below `tol`.

## Results

Criterion medians (`cargo bench --bench context`), consistent with the example's medians:

| What | Time | Notes |
|---|---|---|
| (a) build the graph from the edge list (CSR, accessions, sorting) | 246 ms | 2.0 M edges/s; example: 241 ms |
| (a) column-stochastic matrix `M = W D^-1` | 2.75 ms | example: 2.7 ms |
| (b) one walk, r = 0.1 | 21.9 ms | 19 iterations, last L1 change 3.2e-10 |
| (b) one walk, r = 0.3 | 18.2 ms | 16 iterations, last L1 change 2.7e-10 |
| (b) one walk, r = 0.5 | 15.0 ms | 13 iterations, last L1 change 3.6e-10 |

All single walks converged and sum to 1 to 12 decimals.

(c) `rwr_many`, 300 sources, r = 0.3 (the matrix is built inside the call):

| Threads | Time (criterion) | Time (example, median of 3) | Sources per second | Peak resident (VmHWM) |
|---:|---:|---:|---:|---:|
| 1 | 5.84 s | 5.84 s | 51 | 104 MiB |
| 4 | 1.54 s | 1.55 s | 195 | 118 MiB |
| 16 | 0.442 s | 0.435 s | 679 | 121 MiB |
| 48 (all) | 0.540 s | 0.539 s | 555 | 117 MiB |

300 walks of 16 to 17 iterations each (median 17); none stopped at `max_iter`; the largest last L1 change was 9.99e-10.
One walk of 1 thread inside `rwr_many` costs 19.5 ms, equal to the single-walk time, so the parallel loop adds no
visible overhead. Speed-up over 1 thread: 3.8x at 4 threads (95 % efficiency) and 13.4x at 16 threads (84 %).

**All threads is slower than 16.** On this two-socket machine the 48 rayon threads are 24 cores with hyperthreads on
two NUMA nodes; the walk is memory-bound (a sparse product over 10^6 entries per iteration), and the matrix and the
table are shared, so the extra threads wait for memory. This was not investigated further (no pinning, no `numactl`);
other machines will differ.

### Memory

The table of an `rwr_many` call holds `8 B x sources x nodes` = 8 x 300 x 20 000 = 48 000 000 bytes (45.8 MiB). The CSR
arrays of the graph (col_idx u32, values f64, row_ptr) are 11.6 MiB per copy (graph and matrix each). Peak resident
memory, per process and stage, from `VmHWM` after resetting the peak at the start of the stage
(`/proc/self/clear_refs`): `build` 70 MiB, a single walk 47 MiB, `many` 104 MiB (1 thread) to 121 MiB (16 threads). The
process holds the invented edge list (about 55 MiB resident before any stage, from generating the edges and keeping
them), so the part due to the stage itself is smaller than these peaks; the `many` stages add about 50 to 65 MiB over
that baseline: the table (45.8 MiB), the matrix (11.6 MiB) and one probability vector per thread. Memory grows with the
number of sources and nodes, not with the edges: for 3 x 10^2 kinases on a 2 x 10^4-node network the table is 46 MiB,
for 10^4 sources on 2 x 10^4 nodes it would be 1.6 GB.

## Caveats

- Invented graph, one machine, one seed. The degree shape matters for the speed (hubs make some columns heavy); a real
  network may be faster or slower per iteration. A real-network run needs a licensed file and is not part of this
  report.
- Iteration counts depend on `r` and `tol` (benchmark-only values) and on the graph's spectral gap; an invented
  random-like graph mixes fast. A sparse real network with long paths would need more iterations.
- The criterion run printed one warning: the 4-thread `rwr_many` could not complete 10 samples in the 60 s target time
  (it finished with the minimum; the interval is still narrow). The example's three-repeat medians agree with criterion
  within 1 %.
- The `change:` lines in the criterion output compare with an earlier partial run of the same bench in this checkout
  (stored under `target/criterion`, not in git); ignore them.
- Peak memory comes from `VmHWM`, Linux only (the example prints NaN elsewhere). The "peak before the stage" line shows
  the baseline.
- No `numactl`, no frequency pinning, no isolation; repeated runs differed by 1 to 4 %.
- Not measured: reading OmniPath or STRING files, `ptmlink context` end to end, the Python route.
