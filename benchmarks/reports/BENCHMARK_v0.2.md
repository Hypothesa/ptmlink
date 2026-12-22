# Benchmark v0.2: motif only against motif plus network context, on curated kinase-site pairs

Run on 2026-12-22 with `ptmlink-bench` (benchmarks/harness) on public data, curated pairs alone (no dataset was named by
the owner). The blocks between `GENERATED` markers are written by `benchmarks/prep/make_report.py` from the
`results.json` of each run in `benchmarks/results/`: **numbers are copied, not computed**. The text around them is hand
written and says what the numbers do and do not show. Aggregates only; no Kinase Library value, per-link or per-site
number is in this file or in `results/`.

## What was run

- **Sites and links.** Every phospho-S/T/Y site that has at least one curated pair in any label set (11,414 sites from
  3,386 proteins), scored against all kinases of the real Kinase Library 1.8.0 (`ptmlink score`, no `--min-percentile`,
  no `--top-k`): 3,131,519 links. A run uses the sites that have a positive in *its* label set; the other kinases of
  those sites are the negatives.
- **Curated pairs** (OmniPath `enzsub`, human, server omnipath-server 0.1.5, read 2026-12-22; owner decisions of
  2026-12-22). Headline: **SIGNOR** (CC BY 4.0, verified at source). Additional: **dbPTM** (licence unresolved; never
  merged into the headline). Sensitivity: the **ProtMapper family and KEA** (text-mined / INDRA-derived), reported
  separately. phosphoELM, HPRD, EPSD and every dephosphorylation (sign -1) are excluded everywhere and counted.
  Rows are phosphorylation of S/T/Y whose residue matches the UniProt reviewed sequence at the stated position: of
  41,506 `enzsub` rows, 1,072 are dephosphorylation, 1,397 are not phosphorylation, 8 are not S/T/Y, 135 lie beyond
  the sequence and 3,342 do not match the residue at that position (never moved), leaving 35,552 usable rows
  (`benchmarks/prep/make_pairs.py`).
- **Networks.** OmniPath: the whole `protein-protein` layer (ptmweave 0.2.1 `build`, commercial licence mode, dataset
  `omnipath`, 20,429 reviewed human proteins as entities): 55,436 edges. STRING v12.0 human links and aliases (CC BY
  4.0), with the reviewed proteome as `--string-known`.
- **Splits.** Primary: five folds that hold out whole kinases; secondary: five folds that hold out whole substrate
  proteins. Inner choice: three grouped folds on the training groups of each outer fold.
- **Grids, fixed before any outer-fold result** (`benchmarks/results/GRIDS.toml`, commit eb862aef): restart r in
  {0.1, 0.3, 0.5, 0.7}; STRING `combined_score` threshold in {400, 700, 900}; tol 1e-9; max_iter 1000; raw or
  degree-corrected variant of each network; lambda 7 values log-spaced from 1e-3 to 1e3; percentile clip 0.001. All of
  them except tol and max_iter are chosen inside each outer fold on its training groups only; no walk hit max_iter.
- **Masking.** `--mask-curated held-out` in every headline and every reported run (owner decision). The unmasked runs
  are reported next to them to measure the leakage.
- **Arm A5 (expression gate) was not run:** no defensible public expression list exists in this setting (the reviewed
  proteome is not an expression list, and the proteins of the inputs are not one). It is not fabricated.
- **A6 (pynetworkin)** was run once on the 11,414 sites (bibymaths/pynetworkin 39f012f, pynetphorest 0.1.3, 13.7 min
  on 8 threads) and compared on the SIGNOR headline run.

<!-- BEGIN GENERATED runs -->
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
<!-- END GENERATED runs -->

Time and memory (`/usr/bin/time -v`, 48 threads, 251 GiB machine; these are from the run logs, not from results.json):
SIGNOR masked 17 min 37 s, 10.4 GB peak; SIGNOR unmasked 17 min 5 s, 8.5 GB; dbPTM masked 5 min 5 s, 2.5 GB; dbPTM
unmasked 4 min 21 s, 2.1 GB; sensitivity masked 44 min 1 s, 19.6 GB; sensitivity unmasked 42 min 45 s, 17.0 GB;
SIGNOR masked with A6 17 min 31 s, 10.3 GB; `all` mask 11 min 15 s, 9.4 GB; extended r grid 26 min 19 s, 11.2 GB.
`ptmlink score` of the 11,414 sites: 8.3 s, 0.86 GB.

## Headline: SIGNOR, held-out kinases (primary split), masked and unmasked

Prevalence of a positive among the rows is 0.0055 (6,465 of 1,178,547), so an AUPRC of 0.03 is about 5.6 times chance.
The fold-wise interval is mean +/- sample sd (min to max) over five outer folds: a rough spread, not a confidence interval.

<!-- BEGIN GENERATED headline_signor_kinase -->
| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0305 | 0.0360 +/- 0.0198 (0.0131 to 0.0607) | 0.8131 | 0.8185 +/- 0.0250 (0.7806 to 0.8394) | 0.0305 | 0.8131 | +0.0000 |
| A2 | 0.0308 | 0.0340 +/- 0.0181 (0.0125 to 0.0559) | 0.8088 | 0.8180 +/- 0.0259 (0.7787 to 0.8428) | 0.0504 | 0.8329 | +0.0195 |
| A3 | 0.0348 | 0.0390 +/- 0.0194 (0.0157 to 0.0612) | 0.8316 | 0.8359 +/- 0.0220 (0.8020 to 0.8571) | 0.0369 | 0.8361 | +0.0021 |
| A4 | 0.0308 | 0.0345 +/- 0.0173 (0.0124 to 0.0531) | 0.8157 | 0.8194 +/- 0.0280 (0.7770 to 0.8462) | 0.0975 | 0.8574 | +0.0667 |
<!-- END GENERATED headline_signor_kinase -->

Held-out substrate proteins (secondary split):

<!-- BEGIN GENERATED headline_signor_protein -->
| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0341 | 0.0338 +/- 0.0037 (0.0306 to 0.0400) | 0.8199 | 0.8212 +/- 0.0121 (0.8100 to 0.8352) | 0.0341 | 0.8199 | +0.0000 |
| A2 | 0.0336 | 0.0334 +/- 0.0039 (0.0302 to 0.0401) | 0.8219 | 0.8228 +/- 0.0122 (0.8118 to 0.8370) | 0.0499 | 0.8424 | +0.0164 |
| A3 | 0.0386 | 0.0383 +/- 0.0043 (0.0347 to 0.0458) | 0.8369 | 0.8378 +/- 0.0122 (0.8267 to 0.8521) | 0.0411 | 0.8414 | +0.0026 |
| A4 | 0.0340 | 0.0340 +/- 0.0041 (0.0303 to 0.0404) | 0.8237 | 0.8244 +/- 0.0115 (0.8129 to 0.8374) | 0.1022 | 0.8635 | +0.0682 |
<!-- END GENERATED headline_signor_protein -->

Other metrics, masked run, held-out kinases:

<!-- BEGIN GENERATED metrics_signor_kinase_masked -->
| arm | Brier | log-loss | P@1 | P@3 | P@10 | coverage at 0.5 | prevalence |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1 | 0.0054 | 0.0300 | 0.2021 | 0.1486 | 0.0782 | 0.0005 | 0.0055 |
| A2 | 0.0054 | 0.0302 | 0.1999 | 0.1493 | 0.0786 | 0.0075 | 0.0055 |
| A3 | 0.0054 | 0.0294 | 0.2203 | 0.1579 | 0.0819 | 0.0035 | 0.0055 |
| A4 | 0.0055 | 0.0303 | 0.2030 | 0.1513 | 0.0788 | 0.0305 | 0.0055 |
<!-- END GENERATED metrics_signor_kinase_masked -->

Change against motif only (A1), masked run (the headline):

<!-- BEGIN GENERATED paired_signor_masked -->
| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | +0.0003 | -0.0043 | -0.0020 +/- 0.0020 (-0.0048 to 0.0002) | 1 of 5 |
| kinase | A3 | +0.0042 | +0.0185 | 0.0030 +/- 0.0018 (0.0005 to 0.0054) | 5 of 5 |
| kinase | A4 | +0.0002 | +0.0026 | -0.0015 +/- 0.0038 (-0.0076 to 0.0025) | 2 of 5 |
| protein | A2 | -0.0005 | +0.0020 | -0.0004 +/- 0.0009 (-0.0014 to 0.0004) | 3 of 5 |
| protein | A3 | +0.0045 | +0.0171 | 0.0045 +/- 0.0012 (0.0031 to 0.0058) | 5 of 5 |
| protein | A4 | -0.0000 | +0.0038 | 0.0002 +/- 0.0010 (-0.0014 to 0.0015) | 4 of 5 |
<!-- END GENERATED paired_signor_masked -->

Unmasked run, for comparison (the leaked result; do not read it as performance):

<!-- BEGIN GENERATED paired_signor_unmasked -->
| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | +0.0198 | +0.0198 | 0.0189 +/- 0.0108 (0.0102 to 0.0363) | 5 of 5 |
| kinase | A3 | +0.0063 | +0.0231 | 0.0055 +/- 0.0011 (0.0043 to 0.0072) | 5 of 5 |
| kinase | A4 | +0.0669 | +0.0443 | 0.0713 +/- 0.0321 (0.0521 to 0.1280) | 5 of 5 |
| protein | A2 | +0.0159 | +0.0225 | 0.0155 +/- 0.0078 (0.0043 to 0.0230) | 5 of 5 |
| protein | A3 | +0.0071 | +0.0215 | 0.0070 +/- 0.0014 (0.0054 to 0.0087) | 5 of 5 |
| protein | A4 | +0.0682 | +0.0436 | 0.0669 +/- 0.0093 (0.0528 to 0.0756) | 5 of 5 |
<!-- END GENERATED paired_signor_unmasked -->

### What the headline shows

- **Motif only (A1) is already a useful ranker** (AUROC 0.81 pooled) and a poorly calibrated, low-precision one in
  absolute terms (AUPRC 0.03): most rows are closed-world negatives, many of them probably true substrates nobody curated.
- **Adding STRING (A3) is the one arm that helps, and it helps a little:** AUPRC +0.0042 and AUROC +0.0185 pooled, better
  than motif only in 5 of 5 folds in both splits. The gain is small against the fold spread of A1 itself (sd 0.02 in the
  kinase split), so it is consistent in direction, not large.
- **Adding OmniPath (A2) does not help** once the held-out pairs' own edges are masked: AUPRC +0.0003 pooled and worse
  in 4 of 5 folds by fold mean. **Both networks (A4) do not beat STRING alone.** These arms are reported as they are.
- **Leakage is the main finding.** Without masking, A2 looks 1.6 times better in AUPRC than with it (0.0504 against
  0.0308) and A4 3.2 times better (0.0975 against 0.0308, AUROC 0.857 against 0.816), and both beat motif only in 5 of
  5 folds. With the direct kinase-protein edge of the held-out pairs removed, that gain is gone. In the masked run
  OmniPath reports a direct edge for 3,779 of the 3,794 curated pairs it masked (the file's
  `edges_of_curated_pairs_in_network` and `curated_pairs_masked`): the OmniPath protein-protein layer and the SIGNOR
  pairs share their source. STRING is much less affected (A3 +0.0021 AUPRC unmasked against masked). **Any published
  gain of a context arm over motif only that was not measured with this mask should be read as at least partly this
  leak.** The mask removes only the direct edge: indirect paths through other edges of the same literature remain.
- **Masking mode matters.** With `held-out` (the owner's choice) the stored model is fitted on unmasked training context
  and applied to masked test rows, a train/test mismatch that can only hurt the context arms. With `all` (training
  masked too, a labelled extra run) A4 rises to AUPRC 0.0377 and A3 to 0.0379, and the choice of r changes (see below).
  This is a measured sensitivity, not the headline.

<!-- BEGIN GENERATED extras -->
| run | A1 AUPRC | A2 AUPRC | A3 AUPRC | A4 AUPRC | A1 AUROC | A2 AUROC | A3 AUROC | A4 AUROC | chosen r (A2/A3/A4, majority) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| headline: held-out masked (`v02-signor-masked`) | 0.0305 | 0.0308 | 0.0348 | 0.0308 | 0.8131 | 0.8088 | 0.8316 | 0.8157 | 0.1, 0.1, 0.1 |
| unmasked (`v02-signor-unmasked`) | 0.0305 | 0.0504 | 0.0369 | 0.0975 | 0.8131 | 0.8329 | 0.8361 | 0.8574 | 0.1, 0.1, 0.1 |
| `all` masked (training too) (`v02-signor-maskall`) | 0.0305 | 0.0307 | 0.0379 | 0.0377 | 0.8131 | 0.8136 | 0.8303 | 0.8299 | 0.7, 0.3, 0.3 |
| held-out masked, r grid extended (`v02-signor-masked-rext`) | 0.0305 | 0.0311 | 0.0362 | 0.0321 | 0.8131 | 0.8102 | 0.8337 | 0.8205 | 0.01, 0.03, 0.01 |
<!-- END GENERATED extras -->

## Settings chosen on the training folds and candidate defaults

Per outer fold of the primary split, headline run. The selection rule for **candidate defaults** was fixed before the
run: for each setting, the value chosen in the majority of the five outer folds of the kinase split of the headline run,
ties reported as ties and never broken by hand. These are candidates for ptmweave to call with, not tuned defaults, and
see the cautions below.

<!-- BEGIN GENERATED choices_signor_masked -->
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
<!-- END GENERATED choices_signor_masked -->

Candidate defaults, by that rule (SIGNOR, masked, kinase split):

| setting | motif + STRING (A3, the arm that helped) | motif + OmniPath (A2) | both (A4) |
|---|---|---|---|
| restart r | 0.1 (5 of 5 folds) | 0.1 (5 of 5) | 0.1 (5 of 5) |
| STRING threshold | 900 (5 of 5) | n/a | 400 (5 of 5) |
| OmniPath variant | n/a | dc (5 of 5) | dc (5 of 5) |
| STRING variant | raw (5 of 5) | n/a | dc (5 of 5) |
| lambda | 10 (3 of 5) | 10 and 100 tie (2 of 5 each) | 0.001 (2 of 5), no majority |
| tol, max_iter | 1e-9, 1000 (fixed, not chosen; no walk reached max_iter) | | |

Cautions that matter more than the table:

1. **r = 0.1 is the lower edge of the pre-fixed grid in every fold of every context arm.** The optimum may lie lower. A
   post-hoc run with the grid extended to {0.01, 0.03, 0.1, ...} (labelled as such; the grid was not extended before
   seeing results) chose r = 0.01 / 0.03 / 0.01 for A2 / A3 / A4 and changed AUPRC by +0.0003, +0.0014 and +0.0013
   (see the extras table), so the choice of r is **weakly determined**. The `all` mask run chose r = 0.7, 0.3, 0.3. A
   walk parameter that moves from 0.01 to 0.7 with the masking mode is not a stable default.
2. **The inner scores are nearly flat:** in fold 0 of A4 the 48 candidates' inner log-loss ranges only from 0.02968 to
   0.03115 (5 percent relative). The winner is chosen by tiny differences, which is also why lambda has no majority.
3. The thresholds 400 / 900 differ between A3 and A4 and are likewise weakly determined.
4. The one defensible reading: **if ptmweave calls ptmlink with context, STRING at threshold 900 with r = 0.1 and raw
   context is the setting that was chosen unanimously for the one arm that improved**, and OmniPath context adds nothing
   measurable once its own labels are masked. Nothing here supports a default for the expression gate.

## Per kinase family (SIGNOR, masked, held-out kinases, pooled)

<!-- BEGIN GENERATED family_signor_masked -->
| family | positives | A1 AUROC | A1 AUPRC | A2 AUROC | A2 AUPRC | A3 AUROC | A3 AUPRC | A4 AUROC | A4 AUPRC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ABL | 99 | 0.5258 | 0.0939 | 0.5162 | 0.0918 | 0.5163 | 0.0868 | 0.5127 | 0.0769 |
| ACK | 1 | 0.6500 | 0.0021 | 0.6616 | 0.0020 | 0.7789 | 0.0031 | 0.7063 | 0.0021 |
| AGC | 1559 | 0.8011 | 0.0371 | 0.7981 | 0.0361 | 0.8039 | 0.0369 | 0.7970 | 0.0345 |
| Alpha | 2 | 0.8175 | 0.0006 | 0.8663 | 0.0007 | 0.8661 | 0.0007 | 0.8834 | 0.0008 |
| CAMK | 610 | 0.8012 | 0.0146 | 0.7978 | 0.0147 | 0.8315 | 0.0179 | 0.8003 | 0.0175 |
| CK1 | 113 | 0.6239 | 0.0070 | 0.6149 | 0.0063 | 0.6955 | 0.0086 | 0.6320 | 0.0059 |
| CMGC | 1897 | 0.8234 | 0.0356 | 0.8181 | 0.0348 | 0.8514 | 0.0437 | 0.8160 | 0.0340 |
| CSK | 2 | 0.5600 | 0.0050 | 0.5292 | 0.0044 | 0.5779 | 0.0048 | 0.5771 | 0.0033 |
| DDR | 0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| EPHR | 6 | 0.3513 | 0.0011 | 0.3212 | 0.0012 | 0.2544 | 0.0006 | 0.3313 | 0.0029 |
| ErbB | 58 | 0.5718 | 0.0451 | 0.5824 | 0.0439 | 0.5401 | 0.0402 | 0.5926 | 0.0528 |
| FAK | 18 | 0.6197 | 0.0309 | 0.5889 | 0.0261 | 0.6203 | 0.0245 | 0.6094 | 0.0269 |
| FAM20 | 1 | 0.9820 | 0.0152 | 0.9820 | 0.0143 | 0.9831 | 0.0161 | 0.9812 | 0.0128 |
| FES | 11 | 0.6355 | 0.0149 | 0.5982 | 0.0114 | 0.6264 | 0.0118 | 0.6413 | 0.0127 |
| FGFR | 20 | 0.4084 | 0.0073 | 0.4399 | 0.0069 | 0.4526 | 0.0071 | 0.4198 | 0.0066 |
| FRK | 12 | 0.3384 | 0.0046 | 0.3244 | 0.0045 | 0.5940 | 0.0079 | 0.4044 | 0.0050 |
| HGFR | 11 | 0.7906 | 0.0698 | 0.8009 | 0.0388 | 0.8167 | 0.0918 | 0.7918 | 0.0336 |
| INSR | 52 | 0.6475 | 0.0846 | 0.6425 | 0.0738 | 0.6599 | 0.0791 | 0.6496 | 0.0786 |
| JAK | 52 | 0.7340 | 0.0564 | 0.7433 | 0.0567 | 0.7451 | 0.0634 | 0.7475 | 0.0678 |
| LTKR | 2 | 0.6554 | 0.0032 | 0.6755 | 0.0029 | 0.6833 | 0.0035 | 0.6785 | 0.0030 |
| MuSK | 0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| NGFR | 5 | 0.6219 | 0.0039 | 0.5467 | 0.0032 | 0.6322 | 0.0040 | 0.5287 | 0.0034 |
| Other | 867 | 0.8064 | 0.0803 | 0.8018 | 0.0912 | 0.8242 | 0.0969 | 0.8060 | 0.0898 |
| PDGFR | 18 | 0.4059 | 0.0044 | 0.4001 | 0.0045 | 0.4445 | 0.0047 | 0.4169 | 0.0047 |
| PDHK | 11 | 0.8295 | 0.0099 | 0.8115 | 0.0087 | 0.8377 | 0.0455 | 0.6644 | 0.0049 |
| PIKK | 235 | 0.8606 | 0.1621 | 0.8581 | 0.1558 | 0.8597 | 0.1464 | 0.8738 | 0.1351 |
| RETR | 9 | 0.5719 | 0.0167 | 0.5795 | 0.0171 | 0.5103 | 0.0147 | 0.5784 | 0.0165 |
| ROSR | 0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| SRC | 448 | 0.5217 | 0.0955 | 0.5200 | 0.0963 | 0.5131 | 0.0928 | 0.5246 | 0.0934 |
| STE | 182 | 0.7922 | 0.0069 | 0.7872 | 0.0068 | 0.8223 | 0.0074 | 0.7857 | 0.0077 |
| SYK | 49 | 0.7663 | 0.2365 | 0.7606 | 0.1724 | 0.7539 | 0.1696 | 0.7745 | 0.2111 |
| TAMR | 0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TEC | 34 | 0.5535 | 0.0122 | 0.5577 | 0.0140 | 0.5698 | 0.0126 | 0.5458 | 0.0120 |
| TIER | 0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TKL | 77 | 0.6050 | 0.0011 | 0.6215 | 0.0012 | 0.6300 | 0.0012 | 0.6387 | 0.0018 |
| VEGFR | 4 | 0.5867 | 0.0033 | 0.6034 | 0.0032 | 0.6292 | 0.0037 | 0.5682 | 0.0030 |
<!-- END GENERATED family_signor_masked -->

Families with few positives (columns `positives`) have unstable values; a family with one class has no AUROC. Where
a family's AUROC is below 0.5 (for example EPHR, FGFR, FRK, PDGFR) the motif ranking is worse than chance on that family's held-out rows; on SRC and ABL it is about 0.52. The gain of A3 is
not uniform: it is largest for CMGC, CAMK and STE and absent or negative for several tyrosine families.

## pynetworkin (A6)

<!-- BEGIN GENERATED a6 -->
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
<!-- END GENERATED a6 -->

How to read this. pynetworkin reports a pair only above its own floor (NetworKIN score 0.02): it reported 2,294 of the
1,178,547 benchmark rows (0.19 percent) and the rest are ranked below every reported row, which is why its pooled AUROC
is near chance (0.55) while its AUPRC (0.058) is higher than any ptmlink arm: its few reported pairs are mostly
positives (685 of 2,294), because **it is not a clean comparison**: its motif classifiers were trained on curated
phosphosites (the same literature as the labels), its STRING best-path file is the older v9 data and is not masked, and
the run is on its own coverage. Within the rows it reported, A6 ranks better than the ptmlink arms (AUPRC 0.504
against 0.34 to 0.36) but those arms were not fitted on that subset. The two tools find almost disjoint pairs
(`only_pynetworkin` 2,290, `only_ptmlink` 148, both 4 at A4 probability >= 0.5). **Do not read this as pynetworkin being
better:** read it as pynetworkin being a high-precision, very low-coverage tool whose training overlap with the labels
cannot be excluded.

## Label sets other than the headline

dbPTM (additional; its licence is unresolved, question 6 of CURATED_SOURCES.md), held-out kinases:

<!-- BEGIN GENERATED headline_dbptm_kinase -->
| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0233 | 0.0252 +/- 0.0078 (0.0188 to 0.0354) | 0.8171 | 0.8197 +/- 0.0267 (0.7887 to 0.8501) | 0.0233 | 0.8171 | +0.0000 |
| A2 | 0.0205 | 0.0214 +/- 0.0075 (0.0113 to 0.0305) | 0.8177 | 0.8196 +/- 0.0255 (0.7893 to 0.8492) | 0.0246 | 0.8367 | +0.0041 |
| A3 | 0.0247 | 0.0267 +/- 0.0092 (0.0153 to 0.0377) | 0.8323 | 0.8353 +/- 0.0216 (0.8109 to 0.8579) | 0.0270 | 0.8378 | +0.0023 |
| A4 | 0.0224 | 0.0234 +/- 0.0081 (0.0123 to 0.0319) | 0.8149 | 0.8180 +/- 0.0316 (0.7779 to 0.8560) | 0.0565 | 0.8475 | +0.0341 |
<!-- END GENERATED headline_dbptm_kinase -->

<!-- BEGIN GENERATED paired_dbptm_masked -->
| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | -0.0027 | +0.0006 | -0.0038 +/- 0.0029 (-0.0075 to -0.0007) | 0 of 5 |
| kinase | A3 | +0.0015 | +0.0152 | 0.0014 +/- 0.0028 (-0.0035 to 0.0035) | 4 of 5 |
| kinase | A4 | -0.0009 | -0.0022 | -0.0018 +/- 0.0033 (-0.0066 to 0.0017) | 2 of 5 |
| protein | A2 | -0.0005 | +0.0019 | -0.0006 +/- 0.0012 (-0.0021 to 0.0012) | 1 of 5 |
| protein | A3 | +0.0032 | +0.0144 | 0.0031 +/- 0.0014 (0.0023 to 0.0056) | 5 of 5 |
| protein | A4 | -0.0002 | +0.0005 | 0.0002 +/- 0.0016 (-0.0013 to 0.0028) | 2 of 5 |
<!-- END GENERATED paired_dbptm_masked -->

Text-mined (ProtMapper family) and KEA pairs, sensitivity analysis only, held-out kinases:

<!-- BEGIN GENERATED headline_sensitivity_kinase -->
| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |
|---|---:|---|---:|---|---:|---:|---:|
| A1 | 0.0312 | 0.0354 +/- 0.0155 (0.0182 to 0.0539) | 0.7901 | 0.7943 +/- 0.0149 (0.7785 to 0.8112) | 0.0312 | 0.7901 | +0.0000 |
| A2 | 0.0305 | 0.0343 +/- 0.0147 (0.0184 to 0.0524) | 0.7914 | 0.7963 +/- 0.0147 (0.7808 to 0.8129) | 0.0329 | 0.8014 | +0.0025 |
| A3 | 0.0351 | 0.0394 +/- 0.0179 (0.0216 to 0.0634) | 0.8092 | 0.8129 +/- 0.0130 (0.7952 to 0.8284) | 0.0362 | 0.8126 | +0.0011 |
| A4 | 0.0352 | 0.0389 +/- 0.0182 (0.0214 to 0.0632) | 0.8085 | 0.8116 +/- 0.0142 (0.7918 to 0.8281) | 0.0383 | 0.8177 | +0.0031 |
<!-- END GENERATED headline_sensitivity_kinase -->

<!-- BEGIN GENERATED paired_sensitivity_masked -->
| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |
|---|---|---:|---:|---|---:|
| kinase | A2 | -0.0007 | +0.0013 | -0.0011 +/- 0.0010 (-0.0023 to 0.0002) | 1 of 5 |
| kinase | A3 | +0.0039 | +0.0191 | 0.0040 +/- 0.0033 (0.0006 to 0.0095) | 5 of 5 |
| kinase | A4 | +0.0040 | +0.0184 | 0.0035 +/- 0.0035 (-0.0003 to 0.0093) | 4 of 5 |
| protein | A2 | -0.0006 | +0.0018 | -0.0005 +/- 0.0004 (-0.0008 to -0.0001) | 0 of 5 |
| protein | A3 | +0.0047 | +0.0183 | 0.0046 +/- 0.0008 (0.0036 to 0.0056) | 5 of 5 |
| protein | A4 | +0.0039 | +0.0174 | 0.0039 +/- 0.0006 (0.0032 to 0.0047) | 5 of 5 |
<!-- END GENERATED paired_sensitivity_masked -->

Choices of the fold (dbPTM masked, then sensitivity masked):

<!-- BEGIN GENERATED choices_dbptm_masked -->
| arm | fold | restart r | STRING threshold | OmniPath variant | STRING variant | lambda | isotonic |
|---|---:|---:|---:|---|---|---:|---|
| A1 | 0 | - | - | - | - | 10 | false |
| A1 | 1 | - | - | - | - | 0.001 | false |
| A1 | 2 | - | - | - | - | 100 | false |
| A1 | 3 | - | - | - | - | 1 | true |
| A1 | 4 | - | - | - | - | 10 | true |
| A2 | 0 | 0.1 | - | raw | - | 10 | true |
| A2 | 1 | 0.1 | - | raw | - | 0.001 | true |
| A2 | 2 | 0.1 | - | raw | - | 100 | true |
| A2 | 3 | 0.1 | - | raw | - | 1 | true |
| A2 | 4 | 0.1 | - | raw | - | 10 | true |
| A3 | 0 | 0.1 | 900 | - | raw | 10 | false |
| A3 | 1 | 0.1 | 900 | - | raw | 1 | true |
| A3 | 2 | 0.1 | 900 | - | raw | 100 | false |
| A3 | 3 | 0.1 | 900 | - | raw | 1 | true |
| A3 | 4 | 0.1 | 900 | - | raw | 10 | false |
| A4 | 0 | 0.1 | 400 | dc | dc | 10 | false |
| A4 | 1 | 0.1 | 400 | dc | dc | 10 | true |
| A4 | 2 | 0.1 | 400 | dc | dc | 10 | true |
| A4 | 3 | 0.1 | 400 | dc | dc | 1 | false |
| A4 | 4 | 0.1 | 400 | dc | dc | 100 | true |

Majority rule (kinase split, outer folds):

- A1: lambda = 10.0 (2 of 5 folds)
- A2: r = 0.1 (5 of 5 folds); omnipath_variant = raw (5 of 5 folds); lambda = 10.0 (2 of 5 folds)
- A3: r = 0.1 (5 of 5 folds); string_threshold = 900 (5 of 5 folds); string_variant = raw (5 of 5 folds); lambda = 10.0 / 1.0 (2 of 5 folds, TIE)
- A4: r = 0.1 (5 of 5 folds); string_threshold = 400 (5 of 5 folds); omnipath_variant = dc (5 of 5 folds); string_variant = dc (5 of 5 folds); lambda = 10.0 (3 of 5 folds)
<!-- END GENERATED choices_dbptm_masked -->

<!-- BEGIN GENERATED choices_sensitivity_masked -->
| arm | fold | restart r | STRING threshold | OmniPath variant | STRING variant | lambda | isotonic |
|---|---:|---:|---:|---|---|---:|---|
| A1 | 0 | - | - | - | - | 0.001 | false |
| A1 | 1 | - | - | - | - | 10 | true |
| A1 | 2 | - | - | - | - | 0.001 | false |
| A1 | 3 | - | - | - | - | 100 | false |
| A1 | 4 | - | - | - | - | 100 | false |
| A2 | 0 | 0.1 | - | raw | - | 0.001 | true |
| A2 | 1 | 0.1 | - | raw | - | 10 | true |
| A2 | 2 | 0.1 | - | raw | - | 0.001 | true |
| A2 | 3 | 0.1 | - | raw | - | 100 | true |
| A2 | 4 | 0.1 | - | raw | - | 100 | true |
| A3 | 0 | 0.1 | 900 | - | raw | 10 | true |
| A3 | 1 | 0.1 | 900 | - | raw | 100 | true |
| A3 | 2 | 0.1 | 900 | - | raw | 0.001 | true |
| A3 | 3 | 0.1 | 900 | - | raw | 100 | true |
| A3 | 4 | 0.1 | 900 | - | raw | 100 | false |
| A4 | 0 | 0.1 | 900 | raw | raw | 10 | true |
| A4 | 1 | 0.1 | 900 | raw | dc | 100 | true |
| A4 | 2 | 0.1 | 900 | raw | raw | 0.001 | true |
| A4 | 3 | 0.1 | 900 | raw | dc | 100 | true |
| A4 | 4 | 0.1 | 900 | raw | dc | 100 | true |

Majority rule (kinase split, outer folds):

- A1: lambda = 0.001 / 100.0 (2 of 5 folds, TIE)
- A2: r = 0.1 (5 of 5 folds); omnipath_variant = raw (5 of 5 folds); lambda = 0.001 / 100.0 (2 of 5 folds, TIE)
- A3: r = 0.1 (5 of 5 folds); string_threshold = 900 (5 of 5 folds); string_variant = raw (5 of 5 folds); lambda = 100.0 (3 of 5 folds)
- A4: r = 0.1 (5 of 5 folds); string_threshold = 900 (5 of 5 folds); omnipath_variant = raw (5 of 5 folds); string_variant = dc (3 of 5 folds); lambda = 100.0 (3 of 5 folds)
<!-- END GENERATED choices_sensitivity_masked -->

The pattern repeats on both: STRING (A3) helps in masked runs, OmniPath (A2) does not, and the unmasked A4 is inflated
(dbPTM 0.0565 against 0.0224, sensitivity 0.0383 against 0.0352). The sensitivity set is the only one where A4 equals
A3 once masked; its labels (text mining of the same literature) are weaker and its unmasked inflation is small (the reason was not investigated). The numbers of the three sets are not
comparable with each other: they have different sites, positives and negatives.

## Limits, stated plainly

- **Closed-world negatives.** A negative is a scored kinase that no label set lists for the site. Many are real
  substrates, so AUPRC is far below what a perfect ranker would show, and in this design the negatives of a SIGNOR run
  include pairs that PhosphoSitePlus, dbPTM or text mining list, which the owner excluded from the labels.
- **Study bias.** Curated pairs over-represent well-studied kinases and sites; hub kinases dominate positives.
  Results hold for well-studied sites, not for unexplored ones.
- **Hubs and heavy tails.** Context values are heavy-tailed and hubs get high walk mass; the degree-corrected variant
  is the only guard, and it was chosen for OmniPath in every headline fold.
- **One headline label set of SIGNOR size** (6,465 usable positives, 4,293 sites, 389 kinases; 1,096 of 7,561 SIGNOR
  pairs have a kinase that has no Kinase Library matrix).
- **Leakage is only partly removed:** the direct kinase-protein edge, not indirect paths, and not any overlap between
  the motif data's own validation sets and the labels (not investigated).
- **Five folds** give a rough spread (sd of fold AUPRC for A1 is 0.02 in the kinase split).
- **Not run:** arm A5 (expression gate; no defensible list), the other `--mask-curated all` combinations (only SIGNOR
  was run with `all`), dbPTM and sensitivity with `all`, repeated seeds, bootstrap intervals, a second dataset, the
  `cargo deny` advisory check, and parity.
- Post-hoc runs (`v02-signor-maskall`, `v02-signor-masked-rext`) were added after the headline was seen; they are
  sensitivities, not selections, and nothing in the headline depends on them.
