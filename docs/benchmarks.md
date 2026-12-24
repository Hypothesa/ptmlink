# Benchmarks

This page holds what was measured for **v0.1** (the agreement with `kinase-library` 1.8.0 and the speed of scoring) and
the results of the **v0.2 benchmark** (motif only against motif plus network context, on curated
kinase-substrate pairs with held-out kinases; the expression gate was not run). v0.1 has no benchmark of how often a
predicted link is real; the v0.2 one measures that on a closed-world label set and says what it does not show.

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

The v0.2 run needs the real Kinase Library, the OmniPath and STRING files and the curated pairs, none of which is in the
repository. Its steps and the data-preparation scripts are in `benchmarks/prep/README.md` and
`benchmarks/harness/README.md`; `python3 benchmarks/prep/make_report.py --results benchmarks/results --report
benchmarks/reports/BENCHMARK_v0.2.md` regenerates the tables of the report from the `results.json` files (run on
2026-12-22 against a copy: the output is identical to the committed report).

## The v0.2 benchmark

**Status: v0.2.** These are the results of one run of the harness on public data, made on 2026-12-22. Every
number below is copied from `benchmarks/results/*/results.json` (aggregates only; the tables between the markers of
`benchmarks/reports/BENCHMARK_v0.2.md` are written by `benchmarks/prep/make_report.py` from those files, and the
tables here are copies of them). The full report, with the per-family table and every per-fold record, is
[`BENCHMARK_v0.2.md`](https://github.com/bibymaths/ptmlink/blob/main/benchmarks/reports/BENCHMARK_v0.2.md); the
resources and their terms are in
[`CURATED_SOURCES.md`](https://github.com/bibymaths/ptmlink/blob/main/benchmarks/reports/CURATED_SOURCES.md).
The two files are in the repository, on `main`. **This benchmark chose no default**: the walk
parameters and the STRING threshold have none in 0.2.0 (see "Candidate values, not defaults" below).

### What was run

- **Sites and links.** Every phospho-S/T/Y site with at least one curated pair in any label set (11,414 sites from
  3,386 proteins), scored against all kinases of the real Kinase Library 1.8.0 with no `--min-percentile` and no
  `--top-k`: 3,131,519 links. A run uses the sites that have a positive in its own label set; the other kinases of those
  sites are its negatives (a closed world, see "Limits").
- **Curated pairs** (OmniPath `enzsub`, human, server `omnipath-server 0.1.5`, read 2026-12-22). Headline label set:
  **SIGNOR** (CC BY 4.0, verified at source). Additional: **dbPTM** (licence unresolved; never merged into the headline).
  Sensitivity only: the **ProtMapper family and KEA** (text-mined or INDRA-derived pairs). phosphoELM, HPRD, EPSD and
  every dephosphorylation (sign -1) are excluded everywhere and counted. Of 41,506 `enzsub` rows, 1,072 are
  dephosphorylation, 1,397 are not phosphorylation, 8 are not S/T/Y, 135 lie beyond the sequence and 3,342 do not match
  the residue at that position (never moved), leaving 35,552 usable rows.
- **Networks.** OmniPath: the whole `protein-protein` layer (ptmweave 0.2.1 `build`, commercial licence mode, dataset
  `omnipath`; 20,429 reviewed human proteins as entities), 55,436 edges. STRING v12.0 human links and aliases
  (CC BY 4.0), with the reviewed proteome as `--string-known`.
- **Splits.** Primary: five folds that hold out whole kinases. Secondary: five folds that hold out whole substrate
  proteins. The inner choice uses three grouped folds on the training groups of each outer fold.
- **Grids, fixed before any outer-fold result** (`benchmarks/results/GRIDS.toml`, commit `eb862aef`): restart probability
  r in {0.1, 0.3, 0.5, 0.7}; STRING `combined_score` threshold in {400, 700, 900}; tol 1e-9; max_iter 1000; raw or
  degree-corrected variant of each network; lambda 7 values log-spaced from 1e-3 to 1e3; percentile clip 0.001. Everything
  except tol and max_iter is chosen inside each outer fold on its training groups only (hard rule 5); no walk reached
  max_iter.
- **Masking.** `--mask-curated held-out` in every headline and every reported run (owner decision of 2026-12-22): the
  held-out pairs' own kinase-protein edge is removed from the network. The unmasked runs are reported beside them to
  measure the leakage.
- **Arms.** A1 motif only; A2 plus OmniPath context; A3 plus STRING context; A4 plus both; A5 plus the expression gate
  (**not run**); A6 pynetworkin's own output.

| run | label set | mask | rows | positives | sites | kinases | fit seconds | wall seconds |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `v02-dbptm-masked` | dbptm | held-out | 282282 | 1205 | 1056 | 389 | 293 | 294 |
| `v02-dbptm-unmasked` | dbptm | off | 282282 | 1205 | 1056 | 389 | 248 | 249 |
| `v02-sensitivity-masked` | sensitivity | held-out | 2853741 | 19682 | 10356 | 389 | 2606 | 2621 |
| `v02-sensitivity-unmasked` | sensitivity | off | 2853741 | 19682 | 10356 | 389 | 2530 | 2544 |
| `v02-signor-maskall` | signor | all | 1178547 | 6465 | 4293 | 389 | 654 | 660 |
| `v02-signor-masked` | signor | held-out | 1178547 | 6465 | 4293 | 389 | 1037 | 1042 |
| `v02-signor-masked-a6` | signor | held-out | 1178547 | 6465 | 4293 | 389 | 1029 | 1036 |
| `v02-signor-masked-rext` | signor | held-out | 1178547 | 6465 | 4293 | 389 | 1559 | 1564 |
| `v02-signor-unmasked` | signor | off | 1178547 | 6465 | 4293 | 389 | 1005 | 1010 |

Time and memory of the runs (`/usr/bin/time -v`, 48 threads, 251 GiB machine; from the run logs, not from `results.json`):
SIGNOR masked 17 min 37 s, 10.4 GB peak; SIGNOR unmasked 17 min 5 s, 8.5 GB; dbPTM masked 5 min 5 s, 2.5 GB; dbPTM
unmasked 4 min 21 s, 2.1 GB; sensitivity masked 44 min 1 s, 19.6 GB; sensitivity unmasked 42 min 45 s, 17.0 GB; SIGNOR
masked with A6 17 min 31 s, 10.3 GB; `all` mask 11 min 15 s, 9.4 GB; extended r grid 26 min 19 s, 11.2 GB.
`ptmlink score` of the 11,414 sites: 8.3 s, 0.86 GB. One machine, one run each.

### Headline: SIGNOR, held-out kinases, masked and unmasked

Prevalence of a positive among the rows is 0.0055 (6,465 of 1,178,547), so an AUPRC of 0.03 is about 5.6 times chance.
The fold-wise interval is mean +/- sample sd (min to max) over five outer folds: a rough spread, **not a confidence
interval**. "Masked" is the headline; "unmasked" is the leaked result and is not performance.

| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0305 | 0.0360 +/- 0.0198 (0.0131 to 0.0607) | 0.8131 | 0.8185 +/- 0.0250 (0.7806 to 0.8394) | 0.0305 | 0.8131 | +0.0000 |
| A2 | 0.0308 | 0.0340 +/- 0.0181 (0.0125 to 0.0559) | 0.8088 | 0.8180 +/- 0.0259 (0.7787 to 0.8428) | 0.0504 | 0.8329 | +0.0195 |
| A3 | 0.0348 | 0.0390 +/- 0.0194 (0.0157 to 0.0612) | 0.8316 | 0.8359 +/- 0.0220 (0.8020 to 0.8571) | 0.0369 | 0.8361 | +0.0021 |
| A4 | 0.0308 | 0.0345 +/- 0.0173 (0.0124 to 0.0531) | 0.8157 | 0.8194 +/- 0.0280 (0.7770 to 0.8462) | 0.0975 | 0.8574 | +0.0667 |

Held-out substrate proteins (secondary split):

| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0341 | 0.0338 +/- 0.0037 (0.0306 to 0.0400) | 0.8199 | 0.8212 +/- 0.0121 (0.8100 to 0.8352) | 0.0341 | 0.8199 | +0.0000 |
| A2 | 0.0336 | 0.0334 +/- 0.0039 (0.0302 to 0.0401) | 0.8219 | 0.8228 +/- 0.0122 (0.8118 to 0.8370) | 0.0499 | 0.8424 | +0.0164 |
| A3 | 0.0386 | 0.0383 +/- 0.0043 (0.0347 to 0.0458) | 0.8369 | 0.8378 +/- 0.0122 (0.8267 to 0.8521) | 0.0411 | 0.8414 | +0.0026 |
| A4 | 0.0340 | 0.0340 +/- 0.0041 (0.0303 to 0.0404) | 0.8237 | 0.8244 +/- 0.0115 (0.8129 to 0.8374) | 0.1022 | 0.8635 | +0.0682 |

Other metrics, masked run, held-out kinases:

| arm | Brier | log-loss | P@1 | P@3 | P@10 | coverage at 0.5 | prevalence |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1 | 0.0054 | 0.0300 | 0.2021 | 0.1486 | 0.0782 | 0.0005 | 0.0055 |
| A2 | 0.0054 | 0.0302 | 0.1999 | 0.1493 | 0.0786 | 0.0075 | 0.0055 |
| A3 | 0.0054 | 0.0294 | 0.2203 | 0.1579 | 0.0819 | 0.0035 | 0.0055 |
| A4 | 0.0055 | 0.0303 | 0.2030 | 0.1513 | 0.0788 | 0.0305 | 0.0055 |

Change against motif only (A1), masked run (the headline), then the unmasked run for comparison:

| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | +0.0003 | -0.0043 | -0.0020 +/- 0.0020 (-0.0048 to 0.0002) | 1 of 5 |
| kinase | A3 | +0.0042 | +0.0185 | 0.0030 +/- 0.0018 (0.0005 to 0.0054) | 5 of 5 |
| kinase | A4 | +0.0002 | +0.0026 | -0.0015 +/- 0.0038 (-0.0076 to 0.0025) | 2 of 5 |
| protein | A2 | -0.0005 | +0.0020 | -0.0004 +/- 0.0009 (-0.0014 to 0.0004) | 3 of 5 |
| protein | A3 | +0.0045 | +0.0171 | 0.0045 +/- 0.0012 (0.0031 to 0.0058) | 5 of 5 |
| protein | A4 | -0.0000 | +0.0038 | 0.0002 +/- 0.0010 (-0.0014 to 0.0015) | 4 of 5 |

| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | +0.0198 | +0.0198 | 0.0189 +/- 0.0108 (0.0102 to 0.0363) | 5 of 5 |
| kinase | A3 | +0.0063 | +0.0231 | 0.0055 +/- 0.0011 (0.0043 to 0.0072) | 5 of 5 |
| kinase | A4 | +0.0669 | +0.0443 | 0.0713 +/- 0.0321 (0.0521 to 0.1280) | 5 of 5 |
| protein | A2 | +0.0159 | +0.0225 | 0.0155 +/- 0.0078 (0.0043 to 0.0230) | 5 of 5 |
| protein | A3 | +0.0071 | +0.0215 | 0.0070 +/- 0.0014 (0.0054 to 0.0087) | 5 of 5 |
| protein | A4 | +0.0682 | +0.0436 | 0.0669 +/- 0.0093 (0.0528 to 0.0756) | 5 of 5 |

**What the headline shows.**

- **Motif only (A1) is a useful ranker** (AUROC 0.81 pooled) and a low-precision one in absolute terms (AUPRC 0.03): most
  rows are closed-world negatives, many probably true substrates nobody curated.
- **Adding STRING (A3) is the one arm that helps, and by a little:** AUPRC +0.0042 and AUROC +0.0185 pooled, better than
  motif only in 5 of 5 folds in both splits. The gain is small against the fold spread of A1 itself (sd 0.02 in the
  kinase split): consistent in direction, not large.
- **Adding OmniPath (A2) does not help** once the held-out pairs' own edges are masked: AUPRC +0.0003 pooled, better than
  motif only in 1 of 5 folds. **Both networks (A4) do not beat STRING alone** (better than A1 in 2 of 5 folds).
- **Leakage is the main finding.** Without the mask, A2 looks 1.6 times better in AUPRC than with it (0.0504 against
  0.0308) and A4 3.2 times better (0.0975 against 0.0308; AUROC 0.857 against 0.816), and both beat motif only in 5 of 5
  folds. In the masked run OmniPath held a direct kinase-protein edge for 3,779 of the 3,794 curated pairs it masked
  (`edges_of_curated_pairs_in_network` and `curated_pairs_masked` in `results.json`): the OmniPath `protein-protein`
  layer and the SIGNOR pairs share their source. STRING is much less affected (A3 +0.0021 AUPRC unmasked against masked).
  **Any published gain of a context arm over motif only that was not measured with this mask should be read as at least
  partly this leak.** The mask removes only the direct edge: indirect paths through other edges of the same literature
  remain.
- **Masking mode matters.** With `held-out` the stored model is fitted on unmasked training context and applied to masked
  test rows, a train/test mismatch that can only hurt the context arms. With `all` (training masked too, a labelled extra
  run) A4 rises to AUPRC 0.0377 and A3 to 0.0379, and the choice of r changes. This is a measured sensitivity, not the
  headline.

| run | A1 AUPRC | A2 AUPRC | A3 AUPRC | A4 AUPRC | A1 AUROC | A2 AUROC | A3 AUROC | A4 AUROC | chosen r (A2/A3/A4, majority) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| headline: held-out masked (`v02-signor-masked`) | 0.0305 | 0.0308 | 0.0348 | 0.0308 | 0.8131 | 0.8088 | 0.8316 | 0.8157 | 0.1, 0.1, 0.1 |
| unmasked (`v02-signor-unmasked`) | 0.0305 | 0.0504 | 0.0369 | 0.0975 | 0.8131 | 0.8329 | 0.8361 | 0.8574 | 0.1, 0.1, 0.1 |
| `all` masked (training too) (`v02-signor-maskall`) | 0.0305 | 0.0307 | 0.0379 | 0.0377 | 0.8131 | 0.8136 | 0.8303 | 0.8299 | 0.7, 0.3, 0.3 |
| held-out masked, r grid extended (`v02-signor-masked-rext`) | 0.0305 | 0.0311 | 0.0362 | 0.0321 | 0.8131 | 0.8102 | 0.8337 | 0.8205 | 0.01, 0.03, 0.01 |

The last two rows were added after the headline was seen (post hoc): they are sensitivities, not selections, and nothing
in the headline depends on them.

### Settings chosen on the training folds

Per outer fold of the primary split, headline run (the choice of every fold is recorded in `results.json` and, for a
calibration you fit, in `calibration.json`):

| arm | fold | restart r | STRING threshold | OmniPath variant | STRING variant | lambda | isotonic |
|---|---:|---:|---:|---|---|---:|---|
| A1 | 0 | - | - | - | - | 1 | false |
| A1 | 1 | - | - | - | - | 10 | true |
| A1 | 2 | - | - | - | - | 10 | false |
| A1 | 3 | - | - | - | - | 100 | false |
| A1 | 4 | - | - | - | - | 100 | false |
| A2 | 0 | 0.1 | - | dc | - | 1 | true |
| A2 | 1 | 0.1 | - | dc | - | 10 | true |
| A2 | 2 | 0.1 | - | dc | - | 10 | true |
| A2 | 3 | 0.1 | - | dc | - | 100 | true |
| A2 | 4 | 0.1 | - | dc | - | 100 | false |
| A3 | 0 | 0.1 | 900 | - | raw | 10 | true |
| A3 | 1 | 0.1 | 900 | - | raw | 10 | true |
| A3 | 2 | 0.1 | 900 | - | raw | 10 | false |
| A3 | 3 | 0.1 | 900 | - | raw | 100 | false |
| A3 | 4 | 0.1 | 900 | - | raw | 100 | false |
| A4 | 0 | 0.1 | 400 | dc | dc | 0.001 | true |
| A4 | 1 | 0.1 | 400 | dc | dc | 10 | true |
| A4 | 2 | 0.1 | 400 | dc | dc | 1 | true |
| A4 | 3 | 0.1 | 400 | dc | dc | 100 | false |
| A4 | 4 | 0.1 | 400 | dc | dc | 0.001 | true |

Majority rule (kinase split, outer folds):
- A1: lambda = 10.0 / 100.0 (2 of 5 folds, TIE)
- A2: r = 0.1 (5 of 5 folds); omnipath_variant = dc (5 of 5 folds); lambda = 10.0 / 100.0 (2 of 5 folds, TIE)
- A3: r = 0.1 (5 of 5 folds); string_threshold = 900 (5 of 5 folds); string_variant = raw (5 of 5 folds); lambda = 10.0 (3 of 5 folds)
- A4: r = 0.1 (5 of 5 folds); string_threshold = 400 (5 of 5 folds); omnipath_variant = dc (5 of 5 folds); string_variant = dc (5 of 5 folds); lambda = 0.001 (2 of 5 folds)

### Candidate values, not defaults

The rule for **candidate** values was fixed before the run: for each setting, the value chosen in the majority of the five
outer folds of the kinase split of the headline run, ties reported as ties and never broken by hand. By that rule
(SIGNOR, masked, kinase split):

| setting | motif + STRING (A3, the arm that helped) | motif + OmniPath (A2) | both (A4) |
|---|---|---|---|
| restart r | 0.1 (5 of 5 folds) | 0.1 (5 of 5) | 0.1 (5 of 5) |
| STRING threshold | 900 (5 of 5) | n/a | 400 (5 of 5) |
| OmniPath variant | n/a | dc (5 of 5) | dc (5 of 5) |
| STRING variant | raw (5 of 5) | n/a | dc (5 of 5) |
| lambda | 10 (3 of 5) | 10 and 100 tie (2 of 5 each) | 0.001 (2 of 5), no majority |
| tol, max_iter | 1e-9, 1000 (fixed, not chosen; no walk reached max_iter) | | |

**These are not defaults, and 0.2.0 has none** for the walk parameters or the STRING threshold: the owner has not
published defaults, and the benchmark does not support publishing these without a caution:

1. **r = 0.1 is the lower edge of the pre-fixed grid in every fold of every context arm.** The optimum may lie lower. A
   post-hoc run with the grid extended downward (labelled as such; the grid was not extended before seeing results)
   chose r = 0.01, 0.03 and 0.01 for A2, A3 and A4 and changed AUPRC by +0.0003, +0.0014 and +0.0013 (the extras table
   above). The `all` mask run chose r = 0.7, 0.3 and 0.3. A walk parameter that moves from 0.01 to 0.7 with the masking mode
   is **weakly determined**, not a stable default.
2. **The inner scores are nearly flat:** in fold 0 of A4 the 48 candidates' inner log-loss ranges only from 0.02968 to
   0.03115 (5 percent relative). The winner is chosen by tiny differences, which is also why lambda has no majority.
3. The thresholds 400 (A4) and 900 (A3) differ between arms and are likewise weakly determined.
4. The one defensible reading, from the report: if a caller (ptmweave) uses context, STRING at threshold 900 with r = 0.1
   and raw context is the setting chosen unanimously for the one arm that improved, and OmniPath context adds nothing
   measurable once its own labels are masked. **Nothing here supports a default for the expression gate** (arm A5 was not
   run).

### What did not help

- **OmniPath context (A2)**, once its own labels are masked: +0.0003 AUPRC pooled, 1 of 5 folds better, in the kinase
  split; in the protein split -0.0005 AUPRC pooled (3 of 5 folds better); on dbPTM, held-out kinases, -0.0027 (0 of 5
  folds better).
- **Both networks together (A4)** against STRING alone: 0.0308 against 0.0348 AUPRC pooled (masked, held-out kinases).
- **The expression gate (A5): not run.** No defensible public expression list exists in this setting: the reviewed proteome
  is not an expression list, and the proteins of the inputs are not one. Nothing was fabricated.
- **Several kinase families**: the A3 gain is largest for CMGC, CAMK and STE and absent or negative for several tyrosine
  families; a family's AUROC is below 0.5 for EPHR, FGFR, FRK and PDGFR, where the motif ranking is worse than chance on
  that family's held-out rows, and about 0.52 for SRC and ABL. Families with few positives have unstable values (the full
  table is in the report).

### pynetworkin (A6)

A6 was run once on the 11,414 sites (`bibymaths/pynetworkin` 39f012f, pynetphorest 0.1.3, 13.7 minutes on 8 threads) and
compared on the SIGNOR headline run, by treating its NetworKIN score as a ranking score. **It is not a clean comparison.**

pynetworkin rows read: 7460; mapped to benchmark rows: 2294; rows of the benchmark it did not report: 1176253 (ranked below every reported row, not scored 0); not mapped, by reason: {"kinase_name_not_in_rows": 1432, "pair_not_a_row": 16, "site_not_in_rows": 3458, "tree_not_kin": 260}.

| ranking | AUPRC pooled | AUROC pooled | AUPRC over folds | AUROC over folds |
|---|---:|---:|---|---|
| A6 on all 1178547 rows (held-out kinases) | 0.0583 | 0.5523 | 0.0549 +/- 0.0234 (0.0333 to 0.0910) | 0.5519 +/- 0.0192 (0.5333 to 0.5828) |
| A1 on all rows | 0.0305 | 0.8131 | 0.0360 +/- 0.0198 (0.0131 to 0.0607) | 0.8185 +/- 0.0250 (0.7806 to 0.8394) |
| A2 on all rows | 0.0308 | 0.8088 | 0.0340 +/- 0.0181 (0.0125 to 0.0559) | 0.8180 +/- 0.0259 (0.7787 to 0.8428) |
| A3 on all rows | 0.0348 | 0.8316 | 0.0390 +/- 0.0194 (0.0157 to 0.0612) | 0.8359 +/- 0.0220 (0.8020 to 0.8571) |
| A4 on all rows | 0.0308 | 0.8157 | 0.0345 +/- 0.0173 (0.0124 to 0.0531) | 0.8194 +/- 0.0280 (0.7770 to 0.8462) |

On the rows pynetworkin reported (held-out kinases):

| ranking | rows | positives | AUPRC pooled | AUROC pooled |
|---|---:|---:|---:|---:|
| A1 | 2294 | 685 | 0.3561 | 0.6103 |
| A2 | 2294 | 685 | 0.3467 | 0.5977 |
| A3 | 2294 | 685 | 0.3434 | 0.6046 |
| A4 | 2294 | 685 | 0.3377 | 0.5972 |
| A6 | 2294 | 685 | 0.5043 | 0.6783 |

Pairs found (A4 out-of-fold probability >= 0.5 against NetworKIN score >= 0.02), (pairs, of which curated): both 4 (0); neither 1176105 (5776); only_ptmlink 148 (4); only_pynetworkin 2290 (685)

How to read this (from the report). pynetworkin reports a pair only above its own floor (NetworKIN score 0.02): it
reported 2,294 of the 1,178,547 benchmark rows (0.19 percent), and the rest are ranked below every reported row, which is
why its pooled AUROC is near chance (0.55) while its AUPRC (0.058) is higher than any ptmlink arm: its few reported pairs are
mostly positives (685 of 2,294). Its motif classifiers were trained on curated phosphosites (the same literature as the
labels), its STRING best-path file is the older v9 data and is not masked, and the run is on its own coverage. Within the
rows it reported, A6 ranks better than the ptmlink arms (AUPRC 0.504 against 0.34 to 0.36), but those arms were not fitted on
that subset. The two tools find almost disjoint pairs. **Do not read this as pynetworkin being better:** read it as a
high-precision, very low-coverage tool whose training overlap with the labels cannot be excluded.

### Label sets other than the headline

dbPTM (additional; its licence is unresolved), held-out kinases:

| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0233 | 0.0252 +/- 0.0078 (0.0188 to 0.0354) | 0.8171 | 0.8197 +/- 0.0267 (0.7887 to 0.8501) | 0.0233 | 0.8171 | +0.0000 |
| A2 | 0.0205 | 0.0214 +/- 0.0075 (0.0113 to 0.0305) | 0.8177 | 0.8196 +/- 0.0255 (0.7893 to 0.8492) | 0.0246 | 0.8367 | +0.0041 |
| A3 | 0.0247 | 0.0267 +/- 0.0092 (0.0153 to 0.0377) | 0.8323 | 0.8353 +/- 0.0216 (0.8109 to 0.8579) | 0.0270 | 0.8378 | +0.0023 |
| A4 | 0.0224 | 0.0234 +/- 0.0081 (0.0123 to 0.0319) | 0.8149 | 0.8180 +/- 0.0316 (0.7779 to 0.8560) | 0.0565 | 0.8475 | +0.0341 |

| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | -0.0027 | +0.0006 | -0.0038 +/- 0.0029 (-0.0075 to -0.0007) | 0 of 5 |
| kinase | A3 | +0.0015 | +0.0152 | 0.0014 +/- 0.0028 (-0.0035 to 0.0035) | 4 of 5 |
| kinase | A4 | -0.0009 | -0.0022 | -0.0018 +/- 0.0033 (-0.0066 to 0.0017) | 2 of 5 |
| protein | A2 | -0.0005 | +0.0019 | -0.0006 +/- 0.0012 (-0.0021 to 0.0012) | 1 of 5 |
| protein | A3 | +0.0032 | +0.0144 | 0.0031 +/- 0.0014 (0.0023 to 0.0056) | 5 of 5 |
| protein | A4 | -0.0002 | +0.0005 | 0.0002 +/- 0.0016 (-0.0013 to 0.0028) | 2 of 5 |

Text-mined (ProtMapper family) and KEA pairs, sensitivity analysis only, held-out kinases:

| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0312 | 0.0354 +/- 0.0155 (0.0182 to 0.0539) | 0.7901 | 0.7943 +/- 0.0149 (0.7785 to 0.8112) | 0.0312 | 0.7901 | +0.0000 |
| A2 | 0.0305 | 0.0343 +/- 0.0147 (0.0184 to 0.0524) | 0.7914 | 0.7963 +/- 0.0147 (0.7808 to 0.8129) | 0.0329 | 0.8014 | +0.0025 |
| A3 | 0.0351 | 0.0394 +/- 0.0179 (0.0216 to 0.0634) | 0.8092 | 0.8129 +/- 0.0130 (0.7952 to 0.8284) | 0.0362 | 0.8126 | +0.0011 |
| A4 | 0.0352 | 0.0389 +/- 0.0182 (0.0214 to 0.0632) | 0.8085 | 0.8116 +/- 0.0142 (0.7918 to 0.8281) | 0.0383 | 0.8177 | +0.0031 |

| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | -0.0007 | +0.0013 | -0.0011 +/- 0.0010 (-0.0023 to 0.0002) | 1 of 5 |
| kinase | A3 | +0.0039 | +0.0191 | 0.0040 +/- 0.0033 (0.0006 to 0.0095) | 5 of 5 |
| kinase | A4 | +0.0040 | +0.0184 | 0.0035 +/- 0.0035 (-0.0003 to 0.0093) | 4 of 5 |
| protein | A2 | -0.0006 | +0.0018 | -0.0005 +/- 0.0004 (-0.0008 to -0.0001) | 0 of 5 |
| protein | A3 | +0.0047 | +0.0183 | 0.0046 +/- 0.0008 (0.0036 to 0.0056) | 5 of 5 |
| protein | A4 | +0.0039 | +0.0174 | 0.0039 +/- 0.0006 (0.0032 to 0.0047) | 5 of 5 |

The pattern repeats on both: STRING (A3) helps in masked runs, OmniPath (A2) does not, and the unmasked A4 is inflated
(dbPTM 0.0565 against 0.0224; sensitivity 0.0383 against 0.0352). The sensitivity set is the only one where A4 equals A3
once masked; its labels (text mining of the same literature) are weaker and its unmasked inflation is small (the reason was
not investigated). The three sets have different sites, positives and negatives, so their numbers are not comparable with
each other. The choices of the folds for these two sets are in the report.

### Speed and memory of the context step

Measured 2026-12-22 on the machine named above, on an **invented** graph of 20,000 nodes and 500,000 undirected edges
(seed 84), release build, from `benchmarks/reports/SPEED_CONTEXT.md`. No network file and no Kinase Library value was read.
A real network has its own degrees and components, so these times show the order of magnitude, not a prediction for
OmniPath or STRING. The walk parameters in that report are the benchmark's own, not defaults.

| what | time |
|---|---|
| build the graph from the edge list | 246 ms (2.0 M edges per second) |
| one walk, r = 0.1 / 0.3 / 0.5 | 21.9 / 18.2 / 15.0 ms (19 / 16 / 13 iterations) |
| 300 walks (`rwr_many`), 1 / 4 / 16 / 48 threads | 5.84 s / 1.54 s / 0.442 s / 0.540 s (peak resident 104 / 118 / 121 / 117 MiB) |

The 48-thread run is slower than 16 on this two-socket machine; this was not investigated. The table of an `rwr_many`
call holds 8 bytes x sources x nodes (45.8 MiB here). `ptmlink context` end to end, reading OmniPath or STRING files, and
the Python route were not measured in that report. The real-data runs above give the end-to-end figures for the
harness, not for `ptmlink score`; the only `ptmlink score` figure on the real sites of that run is 8.3 s and 0.86 GB for the
11,414 sites without network context.

**End to end on the command line, 2026-12-24** (`benchmarks/reports/SPEED_CLI.md`; an AMD EPYC 7451 machine with 96 threads and
503 GiB, not the machine above; one run each; real inputs: 11,414 sites, 3,131,519 links, OmniPath 20,429 nodes and STRING v12.0
at 900):

| command | threads | wall | max RSS |
|---|---:|---:|---:|
| `ptmlink score` | 96 (default) / 48 / 1 | 11.4 s / 7.7 s / 11.4 s | 0.80 / 0.82 / 0.79 GiB |
| `ptmlink context`, both networks | 96 / 48 / 1 | 22.7 s / 23.3 s / 48.4 s | 132 MiB |
| `ptmlink calibrate`, SIGNOR 1.18 million rows, both networks, no mask | 96 | 286 s | 3.6 GiB |
| `ptmlink calibrate`, STRING, `--mask-curated all` | 96 / 48 / 1 | 83 s / 83 s / 340 s | 2.7 / 2.8 GiB / 620 MiB |

### Follow-ups (2026-12-24)

The questions left open by the first benchmark, run on the same inputs rebuilt that day (every count and every input checksum
recorded in the results was the same; seed 1 reproduced the headline exactly). The runs were fixed in advance
(`benchmarks/results/GRIDS_FOLLOWUPS.toml`); the tables and the reading are in `benchmarks/reports/BENCHMARK_v0.2.md`
("Follow-ups (2026-12-24)"). Held-out kinases, pooled, SIGNOR, held-out masking:

| arm | AUPRC over 5 seeds (mean +/- sd, min to max) | change against motif only (A1), AUPRC | seed 1: change and its bootstrap 95 % interval (whole kinases resampled) |
|---|---|---|---|
| A1 motif only | 0.0321 +/- 0.0018 (0.0304 to 0.0345) | - | - |
| A2 + OmniPath | 0.0313 +/- 0.0008 (0.0306 to 0.0326) | -0.0008 +/- 0.0013 | +0.0003 (-0.0016 to +0.0046) |
| A3 + STRING | 0.0362 +/- 0.0018 (0.0341 to 0.0385) | +0.0041 +/- 0.0004 (+0.0036 to +0.0047; 25 of 25 folds better) | +0.0042 (+0.0020 to +0.0076) |
| A4 + both | 0.0321 +/- 0.0009 (0.0308 to 0.0331) | -0.0000 +/- 0.0015 | +0.0002 (-0.0026 to +0.0054) |

- **Seeds and bootstrap:** the level of every arm moves with the seed more than the effect of STRING does, but the paired gain
  of STRING is steady, and the bootstrap interval of it excludes zero; OmniPath and both networks do not beat motif only.
  The bootstrap resamples the held-out predictions (kinases for the primary split, substrate proteins for the second); it does
  not cover the variance of the fit.
- **`--mask-curated all` on dbPTM and the text-mined set:** the same pattern as on SIGNOR (STRING +0.0026 and +0.0045 AUPRC,
  better than motif only in 5 of 5 folds; OmniPath about zero; both networks no better than STRING alone).
- **Log-transformed context** `ln(c + eps)` (eps 1e-9 and 1e-6, fixed in advance; harness only, not a ptmlink feature):
  AUROC of the arms with context rises (OmniPath 0.809 to 0.871, both 0.816 to 0.877, STRING 0.832 to 0.854), AUPRC does not
  clearly (STRING falls to 0.0297, below motif only; OmniPath and both networks +0.003 and +0.007, intervals at or around
  zero), and the probabilities are worse (Brier 0.0054 to 0.0061, log-loss 0.030 to 0.038). Why was not investigated.
- **Not run:** arm A5 (needs an expression list from the owner) and a comparable pynetworkin run (it needs its motif data and
  STRING v9 context masked against the labels, which means changing pynetworkin).

### Limits

- **Closed-world negatives.** A negative is a scored kinase that no label set lists for the site. Many are real
  substrates, so AUPRC is far below what a perfect ranker would show; in this design the negatives of a SIGNOR run include
  pairs that PhosphoSitePlus, dbPTM or text mining list, which were excluded from the labels.
- **Study bias.** Curated pairs over-represent well-studied kinases and sites, and hub kinases dominate the positives.
  The results hold for well-studied sites, not for unexplored ones.
- **Hubs and heavy tails.** Context values are heavy-tailed and hubs get high walk mass. The degree-corrected variant is
  the only guard; it was chosen for OmniPath in every headline fold. A log transform `ln(c + eps)` of the context was evaluated on 2026-12-24 (see "Follow-ups" below): better AUROC, no clear AUPRC gain, worse probabilities.
- **One headline label set of SIGNOR size** (6,465 usable positives, 4,293 sites, 389 kinases; 1,096 of 7,561 SIGNOR pairs
  have a kinase that has no Kinase Library matrix).
- **Leakage is only partly removed:** the direct kinase-protein edge, not indirect paths, and not any overlap between the
  motif data's own validation sets and the labels (not investigated).
- **Five folds** give a rough spread (sd of fold AUPRC for A1 is 0.02 in the kinase split).
- **Few sites have a confident link.** Coverage at 0.5 is the share of sites with at least one link of probability 0.5 or
  more: 0.0005 for A1, 0.0035 for A3 and 0.0305 for A4 in the masked headline run (metrics table above). The Brier scores
  are 0.0054 to 0.0055 against a prevalence of 0.0055.
- **Not run:** arm A5 (expression gate); a comparable pynetworkin run; a second dataset; the `all` mask and the log context
  together; `cargo deny` advisories; the parity gate on this run. Nothing was run on Windows or macOS. (Run on 2026-12-24, see
  below: `all` on dbPTM and the text-mined set, five seeds, a group bootstrap, the log context on SIGNOR.)

### The harness

`benchmarks/harness/` is the binary `ptmlink-bench` (development material: not published, not in the crate or the
wheels). It runs the arms of the v0.2 benchmark on a links bundle and a table of curated kinase-site pairs: motif only,
plus OmniPath, plus STRING, plus both, plus the expression gate, and pynetworkin's own output when given. The restart
probability, the STRING threshold, the raw or degree-corrected variant of each network and the penalty are chosen
**inside each outer fold, on its training groups only**, from grids you give (there is no default grid), and the choice of
every fold is recorded. The held-out groups are whole kinases (the primary split) or whole substrate proteins. Metrics are
AUPRC and AUROC (pooled, per fold, per kinase family), precision at 1, 3 and 10 per site, Brier score, reliability curve
and coverage. `results.json` holds aggregates only; the Markdown report is generated from it.

```bash
cargo run --release -p ptmlink-bench -- --help
```

Its tests use invented data only (a planted signal and noise, to show that it can tell them apart).

**Label leakage and the mask.** The OmniPath network (and STRING, through its database and text-mining channels) may
contain the held-out pairs' own kinase-protein edges, so `context_*` can encode the label: **without the mask, the AUROC
and AUPRC of every arm with context are not clean estimates**, and a gain over motif only may be that leak. The harness
and `ptmlink calibrate` have an opt-in, off-by-default `--mask-curated held-out|all` that removes the direct
kinase-protein edge of the curated pairs being evaluated (`held-out`, per outer fold: the walks of the fold's kinases
are recomputed on a masked copy of the graph) or of every curated pair (`all`, in training too); `results.json` carries
the mode (`mask_curated`) and the leakage statement whatever the mode. On the invented data of the tests, where the planted
signal is exactly that edge, the gain over motif only is large without the mask and gone with either mode. Cost of a
masked run: one pass over the graph arrays per fold and network, plus the walks of the held-out rows' kinases, for each
(r, threshold) of the grids.
