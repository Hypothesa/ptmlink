# Speed of scoring

Measured 2026-12-21. The first measurement ("before") is on commit `1a87b2a` (task 3.5), the second ("after the
percentile and rank speed-up") on commit `fea9e12` plus the uncommitted phase 3 fix wave item I4; the commit that adds
those numbers is the one that follows `fea9e12`. Times only; no Kinase Library value appears in this file or anywhere in
git. The output is bit-identical before and after (parity gate: 0 mismatches, both tests; see "What changed").

## Machine

| | |
|---|---|
| CPU | 2 x Intel Xeon E5-2687W v4 @ 3.00 GHz (12 cores per socket, 2 threads per core), 48 hardware threads, 60 MiB L3 in total |
| Memory | 251 GiB |
| OS | Linux 7.0.0-48-generic (x86_64) |
| Rust | rustc 1.100.1 (20ddd0171 2026-11-25), `--release` (`codegen-units = 1`, thin LTO) |
| Threads | 48 (rayon default) unless a row says otherwise (`RAYON_NUM_THREADS`) |
| Other load | none from this project; the machine was otherwise idle but is not isolated |

## Commands

```
cargo bench --bench score                      # synthetic library, criterion, all groups
cargo run --release --example speed_real -- \
    <kinase_library/databases> <parity windows.tsv> 100000      # real library, timings only
RAYON_NUM_THREADS=<t> cargo run --release --example speed_real -- <databases> <windows.tsv> <sites>
python tools/parity/make_reference.py ...      # the package's own timing (see "Comparison")
```

## Benchmark setup (`benches/score.rs`)

- The library is **invented** (`Cache::invented_for_benches`, a `#[doc(hidden)]` builder with a seeded xorshift
  generator): 311 Ser/Thr matrices (9 positions x 23 residues, plus favorability) and 93 Tyr matrices
  (10 positions x 23 residues). It is built in memory, so reading and cache building are not in these numbers (they
  are measured on the real library below). Chosen over writing a fake library on disk and reading it back because the
  scorer only sees a `Cache`, and a disk round trip would add a generator for the 23-column TSVs and the parquet
  reference without changing what is timed.
- Reference scores: **20 000 per kinase**, sorted (the real library has more per kinase, so the binary search of the
  percentile lookup is a little shallower here; the real-library rows below are the honest figure).
- Windows: seeded random 15-mers over the 20 amino acids and `_`, centre S, T or Y with equal chance (two thirds
  Ser/Thr, one third Tyr). Invented; same windows for every group.
- Groups: `links_all` is the whole pipeline (`links::score_stream`) with no selection, every (site, kinase) link kept,
  into a sink that only counts (so 10^6 sites do not hold 2.5 x 10^8 links); `links_top5` is `links::score` with
  `top_k = 5`; `gather_sum` is the scorer alone (`score::score_windows` on the Ser/Thr family, 666 377 of the 10^6
  windows, so its largest size reads 666377).
- criterion 0.5.1, 10 samples per size. criterion 0.8.2 needs rustc 1.86, above the MSRV of 1.85, so it is not used.
  Intervals below are criterion's `[low, median, high]` of the time per iteration.

## Results: invented library of real size, 48 threads

After the speed-up (criterion, `cargo bench --bench score -- 'links_(all|top5)/(10000|100000)$'`, same machine;
10^6 sites and `gather_sum` were not re-run, the scorer is unchanged):

| Group | Sites | Time (low, median, high) | Throughput (sites/s, median) | Change vs before (criterion) |
|---|---:|---|---:|---:|
| links_all | 10^4 | 158.1 ms, 158.6 ms, 158.9 ms | 63 000 | -67 % |
| links_all | 10^5 | 1.562 s, 1.567 s, 1.572 s | 63 800 | -66 % |
| links_top5 | 10^4 | 57.6 ms, 58.0 ms, 58.2 ms | 172 500 | -84 % |
| links_top5 | 10^5 | 511.9 ms, 515.6 ms, 520.0 ms | 193 900 | -85 % |

Before (task 3.5, commit `1a87b2a`):

| Group | Sites | Time (low, median, high) | Throughput (sites/s, median) |
|---|---:|---|---:|
| links_all | 10^4 | 471.6 ms, 475.5 ms, 478.8 ms | 21 000 |
| links_all | 10^5 | 4.528 s, 4.550 s, 4.572 s | 22 000 |
| links_all | 10^6 | 43.02 s, 43.14 s, 43.26 s | 23 200 |
| links_top5 | 10^4 | 353.0 ms, 356.3 ms, 361.0 ms | 28 100 |
| links_top5 | 10^5 | 3.351 s, 3.374 s, 3.399 s | 29 600 |
| links_top5 | 10^6 | 33.36 s, 33.40 s, 33.45 s | 29 900 |
| gather_sum | 10^4 | 2.464 ms, 2.475 ms, 2.494 ms | 4 040 000 |
| gather_sum | 10^5 | 30.89 ms, 31.93 ms, 32.51 ms | 3 130 000 |
| gather_sum | 666 377 | 196.98 ms, 200.29 ms, 205.13 ms | 3 330 000 |

Reading (before): the matrix gather-sum was about 100 times faster than the whole pipeline; the pipeline time was
the rounding, percentile lookup and the two rank computations over the 311 or 93 kinases of every site (the
`percentile+rank` stage was 95 percent of the pipeline time in the real-library run). The speed-up below targets
that stage.

## What changed in the percentile and rank stage (phase 3 review I4)

Bit-identical output, same arithmetic; only the order of the work and the allocation changed:

- Percentile lookups run kinase by kinase inside a task of 64 sites (the reference column of one kinase, about
  700 KB, is searched for 64 sites in a row) instead of site by site across 311 reference columns (217 MB).
- Only the canonical columns are rounded and looked up (not all 93 Tyr columns, 15 of which were then discarded).
- The score is rounded once per cell and the scales `10^d` are computed once per batch (before: the score was
  rounded twice and `10f64.powi` called twice per cell).
- The ranks were computed serially over the whole chunk (one allocation per row, twice); they now run in parallel in
  tasks of 64 rows with one reused buffer, one sort per row and one scan. This, not the lookup, is where most of the
  multi-thread gain comes from (1 thread: 5 220 to 6 020 sites/s, about 15 percent).
- `top_k` selects with `select_nth_unstable_by` and sorts only the k kept.

## Results: real library (timings only)

`examples/speed_real.rs` on the installed `kinase-library==1.8.0` databases and the `ok`, non-primed rows of the
parity `windows.tsv` (3 271 distinct windows), repeated to the number of sites. Nothing but times and counts is
printed.

| Step | Time |
|---|---:|
| Cold cache build (read all sources, write the cache file) | 2.47 s |
| Warm load (cache file present, sidecar digest) | 0.21 s |

Agrees with the 2.5 s and 0.2 s of the phase 1 reports (re-measured here, same machine).

Scoring 100 000 sites, 48 threads. Rounds 0 to 2 are reported (the first is the slowest; the range is the
honest figure, not only the last round):

| Run | Before (commit `1a87b2a`, remeasured) | After | Speed-up | Links kept |
|---|---|---|---:|---:|
| `top_k = 5` (`links::score`) | 4.67, 4.21, 4.20 s = 21 400, 23 800, 23 800 sites/s | 0.947, 0.886, 0.855 s = 105 600, 112 800, 117 000 sites/s | 4.9 x (rounds 2) | 499 070 |
| every link kept (`score_stream`, counting sink) | 5.14, 5.03, 5.08 s = 19 400, 19 900, 19 700 sites/s | 1.85, 1.74, 1.77 s = 54 100, 57 500, 56 400 sites/s | 2.9 x (rounds 2) | 26 294 779 |

(The earlier task 3.5 run gave 24 100 and 19 900 sites/s, within the range of the "before" rounds.)

Re-run on 2026-12-21 after the retarget to the batch route (task R1: the matrix sum is rounded before the favorability
term is added; 3 251 distinct reference windows, 100 000 sites): `top_k = 5` 0.943, 0.914, 0.859 s = 106 000, 109 400,
116 400 sites/s; every link kept 1.90, 1.76, 1.75 s = 52 500, 56 900, 57 000 sites/s (26 335 321 links). No measurable
change from the figures above, which are kept.

Stage times of the `top_k = 5` run, round 2 (summed over chunks), before to after: encode 0.011 to 0.011 s, score
0.035 to 0.037 s, percentile and rank 4.009 to 0.720 s, select 0.098 to 0.034 s.

## Command line on the real library (task 7.1, 2026-12-21)

`ptmlink score --top-k 10 --progress none` (release build, same machine) on 1 000 invented Ser/Thr/Tyr sites of 200
invented 500-residue proteins (681 Ser/Thr and 319 Tyr sites), real `kinase-library==1.8.0` databases; times and counts
only, nothing from the library is printed or kept. The whole process, from start to the bundle written and checked by
`ptmlink check`:

| Run | Wall time | Peak resident memory | Links evaluated, kept |
|---|---:|---:|---:|
| cold: the compact cache is built first (`load_cache` 2.41 s) | 2.47 s | 493 MB | 236 673, 10 000 |
| warm: the cache exists (`load_cache` 0.22 s) | 0.27 s | 314 MB | 236 673, 10 000 |

`ptmlink fetch kinase-library` (PyPI download, sha256 check, extraction) took 1.3 s wall once, on this machine and
network. One run of each; resident memory from `/usr/bin/time`.

## Threads scaling (real library, `top_k = 5`, 10 000 sites; 3 000 for one thread), round 2

| Threads | Before, sites/s | Before, speed-up | After, sites/s | After, speed-up over 1 thread |
|---:|---:|---:|---:|---:|
| 1 | 5 220 | 1.0 | 6 020 | 1.0 |
| 4 | 13 500 | 2.6 | 25 200 | 4.2 |
| 16 | 21 700 | 4.2 | 75 800 | 12.6 |
| 48 | 21 800 | 4.2 | 111 400 | 18.5 |

At 10 000 sites the work is three chunks of 4 096 sites; the 100 000-site run above (117 000 sites/s at 48 threads)
is the better figure for the full machine. The earlier flattening after about 16 threads was the serial rank stage
(and the cache-hostile lookup order), not memory bandwidth alone; after the change the stage scales to 48 threads
(48 hardware threads are 24 cores with hyper-threading, so 18.5 x is not 48 x).

## Comparison with `kinase-library` 1.8.0 (time only, not gated)

The package's own calls (`Substrate(...)`, score, percentile and both ranks, also over all matrices; the same code
as the parity reference) on the first 200 `ok` windows of the same `windows.tsv`, serially in one process, after the
reference data are loaded: 78.6 s and 78.0 s in two passes, **0.39 s per window**. The reference run's own figures
(`meta.json`): 0.409 s per window serially on 100 windows, and 121 s for 4 000 windows on 16 worker processes.

| | Per window | Ratio to the package, serial |
|---|---:|---:|
| `kinase-library`, 1 process | 0.39 s | 1 |
| ptmlink, 1 thread (after the speed-up, `top_k = 5`) | 166 us | about 2 400 |
| ptmlink, 48 threads (100 000 sites, after, round 2) | 8.6 us | about 46 000 |
| (before the speed-up: 1 thread / 48 threads) | 192 us / 41.5 us | about 2 000 / 9 400 |

Caveats: the package does more per window than ptmlink's `top_k = 5` run (it builds a `Substrate` object and ranks
all matrices, canonical and not), and the package's batch path (`PhosphoProteomics`) is faster per site than its
single-site path but does not give the same numbers (see `docs/method.md`). The comparison above is with the
single-site path, measured before the parity target was changed; ptmlink now targets the **batch** route (owner
decision, 2026-12-21), whose own time on the 3 951 windows was 10.6 s in one process (`docs/method.md`, "Speed").

## Caveats

- One machine, one run of each figure after one warm-up; not a benchmark across hardware.
- The library of the criterion run is invented and its reference is 20 000 per kinase; use the real-library rows for
  claims about real data.
- Wall time depends on core count; after the speed-up the pipeline scales to 48 hardware threads (18.5 x over one
  thread at 10 000 sites).
- 10^6 sites and `gather_sum` were not re-run after the speed-up; their rows are the "before" figures.
- No memory measurement was made. `links_all` at 10^6 sites streams; `links::score` with no `top_k` would hold about
  2.5 x 10^8 links (36 bytes each, about 9 GB), so it stops with `ScoreError::TooManyLinks` above 50 000 000 links
  unless `ScoreControl::max_collected_links` is raised; use `score_stream` or `top_k`.
