# Benchmarks

This page holds what was measured for **v0.1**: the agreement with `kinase-library` 1.8.0 and the speed of scoring.
The **v0.2 benchmark** (motif only against motif plus context plus gate, on curated kinase-substrate pairs with held-out
kinases) is **not part of this release**; its reports and results are written with v0.2. Nothing here measures how
often a predicted link is real: v0.1 has no such benchmark.

All numbers are aggregates (counts and times). No Kinase Library value appears on this page.

## Agreement with the package (the parity gate)

The gate compares ptmlink with `kinase-library==1.8.0` (Python 3.12.10, numpy 1.26.4, pandas 2.2.3), on the package's
**batch route**, over 4 000 windows (2 000 invented, 2 000 sampled from the package's own reference phosphoproteome)
and every matrix, with no tolerance. It runs as the `parity` job of CI on every pull request that changes code. The
rules and the design of the gate are in [Method](method.md).

| quantity | result, 2026-12-21, release build |
|---|---:|
| windows | 4 000 |
| windows the package drops, and ptmlink refuses | 49 and 49 (the same set) |
| odd-length windows (not 15) ptmlink refuses by design, not compared | 6 |
| windows compared | 3 945 |
| matrices compared | 311 Ser/Thr, 93 Tyr |
| comparisons, mismatches (first test) | 9 590 994, **0** |
| comparisons through the full pipeline (`links::score`, `score_stream`, five option sets), mismatches | 9 201 175, **0** |

What "0 mismatches" covers: the dropped set; the score on every cell that is not half-way at the third decimal; at
half-way cells, each value is one of the two rounded neighbours; the percentile of the package's own score; the ranks of
the package's own scores and percentiles. It does not cover half-way cells being equal, see below.

*Source: `docs/method.md` ("The parity gate"), from the run of `tests/parity.rs` of 2026-12-21; the test prints the
`PARITY RESULT:` line.*

### End to end, from the window (informational, not asserted)

| quantity | cells | equal to the package |
|---|---:|---:|
| score | 1 069 281 | 99.88 % |
| percentile | 1 069 281 | 99.90 % |
| rank by percentile (canonical) | 1 058 436 | 99.99 % |
| rank by score (canonical) | 1 058 436 | 99.99 % |

The cells that differ are the half-way ones and their consequences. Of 1 069 281 cells, 106 834 (9.99 %) are half-way at
the third decimal; there ptmlink equals one evaluation of the package in 105 549 (98.80 %). Against the package's stored
reference file, ptmlink's scores are equal in 97.99 % of 563 717 cells, and all 11 328 differing cells are half-way
cells (by 0.001). *Source: `docs/method.md` ("The parity gate", "Half-way cells").*

### The package's two routes

| family | cells | scores differing between the routes | percentiles differing |
|---|---:|---:|---:|
| Ser/Thr | 1 003 908 | 90.2 % | 38.7 % |
| Tyr | 67 239 | 89.9 % | 28.1 % |

The per-site route (`Substrate`) is not the target; it differs from the batch route in these shares of cells. *Source:
`docs/method.md` ("The two routes"); one seeded reference, 2026-12-21.*

## Speed of scoring

Measured 2026-12-21 on one machine: 2 x Intel Xeon E5-2687W v4 at 3.00 GHz (24 cores, 48 hardware threads), 251 GiB,
Linux 7.0.0-48-generic, rustc 1.100.1, release build (`codegen-units = 1`, thin LTO), 48 threads unless stated. The
machine was otherwise idle, not isolated. One run of each figure after a warm-up.

Real library (`kinase-library==1.8.0` databases), 100 000 sites, three rounds (the range is the honest figure):

| run | time (rounds 0 to 2) | sites per second | links kept |
|---|---|---:|---:|
| `top_k = 5` | 0.947, 0.886, 0.855 s | 105 600 to 117 000 | 499 070 |
| every link kept, into a counting sink | 1.85, 1.74, 1.77 s | 54 100 to 57 500 | 26 294 779 |

| step | time |
|---|---:|
| build the compact cache from the package's files (once) | 2.47 s |
| load the cache | 0.21 s |

| threads (`top_k = 5`, 10 000 sites) | sites per second | speed-up over 1 thread |
|---:|---:|---:|
| 1 | 6 020 | 1.0 |
| 4 | 25 200 | 4.2 |
| 16 | 75 800 | 12.6 |
| 48 | 111 400 | 18.5 |

The command line, whole process, 1 000 sites with `--top-k 10`: 2.47 s with a cold cache (493 MB resident) and 0.27 s
with a warm one (314 MB).

Against the package: its per-site route took 0.39 s per window serially; ptmlink took 166 microseconds per window on
one thread and 8.6 microseconds per window on 48 threads (`top_k = 5`). The package's batch route, which is the parity
target, scored 3 951 windows over every matrix in 10.6 s in one process, including loading its reference; ptmlink did
the same in 0.08 s after its 2.47 s cache build. The package does more per window than ptmlink's `top_k` run (it ranks
all matrices), and the timings are not gated.

*Source: `benchmarks/reports/SPEED.md` and `docs/method.md` ("Speed"), same machine and day.*

### Caveats

- One machine, one run of each figure. Not a benchmark across hardware; Windows and macOS were not measured.
- 48 hardware threads are 24 cores with hyper-threading, so 18.5 times is not 48 times.
- The criterion benchmarks use an **invented** library of real size (and 20 000 reference scores per kinase); the rows
  above are the real-library ones.
- The scorer-alone and 10^6-site figures were not re-run after the last speed-up; no systematic memory measurement was
  made.

## Reproduce

```bash
# parity: needs kinase-library==1.8.0 in a Python 3.12 environment (see tools/parity/README.md)
python tools/parity/make_reference.py && cargo test --release --test parity -- --include-ignored
cargo bench --bench score                                   # synthetic library, no data needed
cargo run --release --example speed_real -- <kinase_library/databases> <windows.tsv> 100000
```

## The v0.2 benchmark on real data

Run on 2026-12-22 with the harness described below, on public data only (curated pairs from OmniPath's `enzsub` table,
the OmniPath `protein-protein` layer, STRING v12.0), held-out whole kinases as the primary split. Every number below is
copied from `benchmarks/results/*/results.json`; the full report, with the settings chosen in every fold, the per-family
table and the limits, is `benchmarks/reports/BENCHMARK_v0.2.md`. Headline label set: SIGNOR (CC BY 4.0), 6,465
positives, 1,172,082 negatives, 4,293 sites, 389 kinases; the direct kinase-protein edge of the held-out pairs is masked
(`--mask-curated held-out`). The grids were fixed before the run and every setting was chosen on training folds only.

| arm (held-out kinases) | AUPRC pooled, masked | AUROC pooled, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked |
|---|---:|---:|---:|---:|
| A1 motif only | 0.0305 | 0.8131 | 0.0305 | 0.8131 |
| A2 + OmniPath | 0.0308 | 0.8088 | 0.0504 | 0.8329 |
| A3 + STRING | 0.0348 | 0.8316 | 0.0369 | 0.8361 |
| A4 + both | 0.0308 | 0.8157 | 0.0975 | 0.8574 |

Fold-wise (five folds, mean +/- sd): A1 AUPRC 0.0360 +/- 0.0198, A3 0.0390 +/- 0.0194; A3 beats A1 in 5 of 5 folds
(mean change 0.0030 +/- 0.0018), A2 in 1 of 5 and A4 in 2 of 5. Prevalence of a positive is 0.0055.

What it shows: **only STRING context helps, by a little; OmniPath context does not help once its own labels are masked;
without the mask the OmniPath arms look 1.6 (A2) to 3.2 (A4) times better in AUPRC, which is label leakage** (the
OmniPath network had a direct edge for 3,779 of 3,794 masked curated pairs). The arm with the expression gate (A5) was
not run (no defensible public expression list). pynetworkin (A6) reports 0.19 percent of the benchmark rows and is not a
clean comparison (its motif data and STRING v9 context are not masked); see the report. The restart probability chosen
in every fold was 0.1, the lower edge of the grid {0.1, 0.3, 0.5, 0.7}, and a post-hoc extended grid and a different
masking mode chose other values: the walk parameters are weakly determined, so the candidate defaults in the report
(STRING threshold 900, r 0.1, raw context for the STRING arm) are candidates, not tuned defaults. The calibrated
probabilities cover few sites at 0.5 (A3: 0.35 percent).

### The harness

`benchmarks/harness/` is the binary `ptmlink-bench` (development material: not published, not in the crate or the
wheels). It runs the arms of the v0.2 benchmark on a links bundle and a table of curated kinase-site pairs:
motif only, plus OmniPath, plus STRING, plus both, plus the expression gate, and pynetworkin's own output when given.
The restart probability, the STRING threshold, the raw or degree-corrected variant of each network and the penalty are
chosen **inside each outer fold, on its training groups only**, from grids you give (there is no default grid), and the
choice of every fold is recorded. The held-out groups are whole kinases (the primary split) or whole substrate proteins.
Metrics are AUPRC and AUROC (pooled, per fold, per kinase family), precision at 1, 3 and 10 per site, Brier score,
reliability curve and coverage. `results.json` holds aggregates only; the Markdown report is generated from it.

```bash
cargo run --release -p ptmlink-bench -- --help
```

Its tests use invented data only (a planted signal and noise, to show that it can tell them apart). The real-data run
is above; the choice of curated-pair resources is in `benchmarks/reports/CURATED_SOURCES.md`. The curated pairs are a closed world (a negative may be an
uncurated true substrate).

**Label leakage.** The OmniPath network (and STRING, through its database and text-mining channels) may contain the
held-out pairs' own kinase-protein edges, so `context_*` can encode the label: **until the mask is used, the AUROC and
AUPRC of every arm with context are not clean estimates**, and a gain over motif only may be that leak. The harness has
an opt-in, off-by-default `--mask-curated held-out|all` that removes the direct kinase-protein edge of the curated pairs
being evaluated (`held-out`, per outer fold: the walks of the fold's kinases are recomputed on a masked copy of the
graph) or of every curated pair (`all`, in training too); `results.json` and the report say which mode was used
(`mask_curated`) and carry the leakage statement whatever the mode. On the invented data of the tests, where the
planted signal is exactly that edge, the gain over motif only is large without the mask and gone with either mode.
The headline of the real run is the `held-out` mask (owner decision of 2026-12-22); the unmasked run is reported beside it. Cost of a masked run: one pass over the graph arrays per fold and network, plus the walks of the held-out
rows' kinases, for each (r, threshold) of the grids.
