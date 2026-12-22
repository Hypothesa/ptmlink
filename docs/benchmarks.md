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

## The v0.2 harness (not yet run on real data)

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

Its tests use invented data only (a planted signal and noise, to show that it can tell them apart). **No result is
published here**: the run on real data is task 10.2 and needs the owner's choice of datasets and of curated-pair
resources (`benchmarks/reports/CURATED_SOURCES.md`). The curated pairs are a closed world (a negative may be an
uncurated true substrate).

**Label leakage.** The OmniPath network (and STRING, through its database and text-mining channels) may contain the
held-out pairs' own kinase-protein edges, so `context_*` can encode the label: **until the mask is used, the AUROC and
AUPRC of every arm with context are not clean estimates**, and a gain over motif only may be that leak. The harness has
an opt-in, off-by-default `--mask-curated held-out|all` that removes the direct kinase-protein edge of the curated pairs
being evaluated (`held-out`, per outer fold: the walks of the fold's kinases are recomputed on a masked copy of the
graph) or of every curated pair (`all`, in training too); `results.json` and the report say which mode was used
(`mask_curated`) and carry the leakage statement whatever the mode. On the invented data of the tests, where the
planted signal is exactly that edge, the gain over motif only is large without the mask and gone with either mode.
Which mode is the headline of the real run is the owner's decision (`benchmarks/reports/CURATED_SOURCES.md`,
question 7). Cost of a masked run: one pass over the graph arrays per fold and network, plus the walks of the held-out
rows' kinases, for each (r, threshold) of the grids.
