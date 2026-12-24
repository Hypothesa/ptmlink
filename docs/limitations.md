# Limitations

What ptmlink is, and is not. The parts marked **(v0.2)** (network context, the expression gate, the calibration and the
benchmark) are new in 0.2.0; without them ptmlink is the sequence-only scorer of 0.1.0. The list is drawn from the reports of the implementation, the review of
each phase and the v0.2 benchmark; what was not run is listed at the end.

## What the scores mean

- **Sequence only (v0.1).** v0.1 scores the 15 residues around a site against the Kinase Library's specificity matrices. It
  knows nothing about the cell, the tissue, which kinases are expressed or active, localisation, scaffolds,
  structure, or the interaction network. A high percentile says the sequence fits the kinase's motif better than most
  of the reference phosphoproteome does; it does **not** say the kinase modifies the site. Network context, an
  expression gate and a calibrated probability are added by v0.2, with the limits below.
- **The expression gate is a flag from a list you bring, not a measurement of the kinase.** `gate` says whether the
  kinase's accession is in a list of proteins you give. Detected phosphosites are not evidence that the kinase is
  expressed, so the list must be proteins detected in the study (for example a total proteome); a list of the proteins
  of the sites table would say nothing about the kinases. A kinase without a UniProt accession has a null gate.
- **A percentile is a rank against a reference, not a probability.** It is taken against the package's scored
  reference phosphoproteome of the kinase's type. Different reference sets would give different percentiles.
- **Kinases only.** The data model says `enzyme`, but v0.1 has the 311 Ser/Thr and 93 tyrosine matrices of the
  Kinase Library (78 of the tyrosine ones are canonical, scored by default). No phosphatases and no other enzymes.
- **Phosphorylation of Ser, Thr and Tyr only.** Other residues and other modifications are counted as unused rows.
## Network context, calibration and the benchmark (v0.2)

What the first benchmark ([Benchmarks](benchmarks.md), 2026-12-22, curated SIGNOR pairs, whole kinases held out, the
held-out pairs' own network edges masked) supports, in one place: **motif only is already a useful ranker** (AUROC 0.8131
pooled, AUPRC 0.0305 against a prevalence of 0.0055); **STRING context helped by a little** (AUPRC 0.0348, AUROC 0.8316,
better than motif only in 5 of 5 folds); **OmniPath context did not help** (AUPRC 0.0308, 1 of 5 folds better); **both
networks did not beat STRING alone** (0.0308). Nothing else is claimed. The limits:

- **Closed-world negatives.** `ptmlink calibrate` and the benchmark treat every scored kinase that is not curated for a
  site as a non-substrate. Many are real substrates nobody curated, and in the benchmark's SIGNOR run the negatives include
  pairs that other resources (PhosphoSitePlus, dbPTM, text mining) list and the owner excluded from the labels. So the
  probabilities are **lower bounds**, the AUPRC is far below what a perfect ranker would show, and the metrics on held-out
  groups are pessimistic.
- **Study bias of the curated pairs.** The literature over-represents well-studied kinases, sites and proteins, and hub
  kinases dominate the positives. A model fitted on them rewards what has been studied; holding out whole kinases tests
  a kinase the model has not seen, it does not remove the bias. The results hold for well-studied sites, not for
  unexplored ones.
- **Hubs.** Network context favours hubs. The degree-corrected column is a candidate in the selection, not a cure, and a
  well-connected protein is also better studied, so context and curation are entangled. The degree-corrected variant was
  chosen for OmniPath in every headline fold of the benchmark.
- **The context is heavy-tailed.** The raw context spans many decades and the degree-corrected one is unbounded for hubs,
  so a linear term can be dominated by a few rows. A log-transformed variant `ln(c + eps)` is **not implemented** in ptmlink. The
  benchmark harness evaluated it on 2026-12-24 (SIGNOR, held-out masking, eps 1e-9 and 1e-6, fixed in advance): it raised
  the AUROC of the arms with context a lot (OmniPath arm 0.809 to 0.871, both networks 0.816 to 0.877, STRING 0.832 to
  0.854) but not clearly their AUPRC (the STRING arm fell from 0.0348 to 0.0297, below motif only), and it made the
  probabilities worse (Brier 0.0054 to 0.0061, log-loss 0.030 to 0.038 for the OmniPath and both-network arms); the restart
  probability moved to 0.7, the upper edge of its grid. Why was not investigated. It is a benchmark evaluation, not a
  feature, and nothing in it is a default ([Benchmarks](benchmarks.md), BENCHMARK_v0.2.md "Follow-ups").
- **Label leakage and masking.** The OmniPath and STRING networks can contain the very kinase-substrate edges that are the
  curated positives of `ptmlink calibrate` and of the benchmark. In the benchmark, OmniPath held a direct kinase-protein
  edge for 3,779 of the 3,794 curated pairs it masked, and without the mask the OmniPath arm looked 1.6 times and the
  both-networks arm 3.2 times better in AUPRC (0.0504 and 0.0975 against 0.0308 masked) while the gain was gone with it.
  Holding out whole kinases does not help: the held-out kinase's edges are in the graph. `--mask-curated held-out|all`
  (opt-in, **off by default**; `ptmlink calibrate --mask-curated`, or `ptmlink.calibrate(mask_curated=...)` in Python) removes the direct kinase-protein edge only; paths through other edges of
  the same literature remain, and so does any overlap between the motif data's own validation sets and the labels (not
  investigated). Without the mask, the AUROC and AUPRC of a model with context are **not clean estimates**, the context
  coefficient is inflated, and a novel pair with no edge is scored too low. Any gain of a context arm over motif only that
  was not measured with this mask should be read as at least partly this leak. With `held-out` the stored model is still
  fitted on unmasked context.
- **The walk parameters are weakly determined, and have no default.** The restart probability chosen in every fold of every
  context arm was 0.1, the lower edge of the pre-fixed grid; an extended grid chose 0.01 to 0.03 and the `all` mask chose
  0.3 to 0.7; the inner scores of the candidates differ by about 5 percent; the STRING threshold was 900 for one arm and 400
  for another. The benchmark's values are **candidates, not defaults**; ptmlink 0.2.0 has none for the restart probability,
  the tolerance, the iteration limit or the STRING threshold, and the owner has not published any.
- **The expression gate was not benchmarked.** No defensible public expression list exists in this setting (the reviewed
  proteome is not an expression list, and the proteins of the inputs are not one), so arm A5 was not run and nothing
  supports a default for the gate. The gate is a flag from a list you bring: see above.
- **No calibration is published.** None has been fitted for release, no asset exists and the pin table of
  `ptmlink fetch calibration` is empty. When one is, its curated pairs are limited to resources whose licence was verified
  at the source: **only one set, SIGNOR (CC BY 4.0), is verified** so far; dbPTM's licence is read differently by OmniPath and
  by ptmweave, and most other resources could not be read (PhosphoSitePlus, HPRD, DEPOD, EPSD, KEA, Reactome: see
  `benchmarks/reports/CURATED_SOURCES.md`). Whether a fitted model is an adaptation of the resources it was trained on is a
  legal question this project has not answered. This is not legal advice.
- **Text-mined pairs are a sensitivity analysis only.** The ProtMapper family and KEA are INDRA-derived or text-mined and
  are weaker labels; they are reported separately in the benchmark and never merged into the headline. phosphoELM, HPRD,
  EPSD and every dephosphorylation (sign -1) pair are excluded.
- **One headline label set, five folds.** SIGNOR gives 6,465 usable positives, 4,293 sites and 389 kinases (1,096 of its
  7,561 pairs have a kinase with no Kinase Library matrix); the fold spread of A1's AUPRC is 0.02 (sd) in the kinase split.
  The spread is not a confidence interval. Five seeds of the headline (2026-12-24) moved A1's AUPRC from 0.0304 to 0.0345
  but the gain of STRING over motif only stayed between +0.0036 and +0.0047 and was positive in 25 of 25 folds; a group
  bootstrap over whole kinases gave +0.0042 AUPRC with a 95 percent interval of +0.0020 to +0.0076 (benchmarks report,
  "Follow-ups"). No second dataset was run, and the three
  label sets (SIGNOR, dbPTM, text-mined) are not comparable with each other.
- **Per kinase family the picture is uneven.** The motif ranking is below chance on some tyrosine families (AUROC below 0.5
  for EPHR, FGFR, FRK, PDGFR) and the STRING gain is absent or negative for several of them; families with few positives
  have unstable values.
- **Few sites get a confident probability.** In the masked headline run, the share of sites with a link at probability 0.5
  or more is 0.0005 (motif only), 0.0035 (with STRING) and 0.0305 (both networks).
- **pynetworkin is not a clean comparison.** It reports 0.19 percent of the benchmark rows and its training data overlaps
  the labels; do not read the benchmark as a ranking of the two tools.
- **One model for both kinase types.** Ser/Thr and Tyr links are pooled in one model (the percentile is within type).
- **A probability for your data only if your data look like the training data.** The calibration records the library, the
  networks and the scoring mode so that a mismatch is refused; it cannot know that your sites differ in other ways. A
  link of a kinase that has no network node gets a null context, counted, with an imputed feature in the probability.
- **Autophosphorylation.** A kinase that is its own substrate has a raw context of at least the restart probability by
  construction; it is not special-cased ([Method](method.md)).

## Inputs

- **Canonical sequences only.** A site on a numbered isoform, `ACC-1` included, is refused
  (`isoform_not_canonical`), never moved or guessed. `-1` is not assumed to be canonical because UniProt's canonical
  isoform can carry another number, so the position of a `-1` site is not confirmed on the canonical sequence (in
  PXD054441, 98 of 184 `-1` sites point at a wrong or unconfirmed position). This is v0.2.0 behaviour: v0.1.0 accepted
  `-1` for a site and stripped it. It applies to sites only (a `uniprot` cell `ACC-1`, a site id `ACC-1-S-15-phospho`,
  a `site_id` column, an entities table). A protein id in a list (the expression list, the ids of a ptmweave network
  or edge list, a curated pair's kinase) follows ptmweave's id rules: `ACC-n`, whatever `n`, is the protein `ACC`. A
  sequence record (FASTA, a sequence table) that is a non-`-1` isoform is not read, because its sequence is not the
  canonical one. A site whose
  residue does not match the sequence, or lies beyond it, is refused with its reason.
- **Windows have 15 residues.** The package pads or trims odd-length windows around the middle; ptmlink refuses them as
  `window_length` (cut the window from the sequence instead, which pads with `_` the same way). Even lengths are refused
  by both. A window's alphabet is case-sensitive (see [Method](method.md)).
- **Phospho-priming is not exposed.** The Rust library can read lower-case `s`, `t`, `y` flanks as phosphorylated
  residues; the command line and Python of v0.1 always run with priming off.
- **Parquet compression.** Only uncompressed and Snappy parquet are read (for the sites table, sequences tables and the
  library's reference). A table written with zstd (the default of some tools, polars among them) or gzip fails with a
  codec error; write it as CSV or re-save with Snappy.
- **Blank lines** (also lines of tabs only) in a sequence mapping table are skipped without a count; they hold no
  record. Every other line that is not a record is counted with its reason.
- **Library version.** Parity is claimed only for `kinase-library` 1.8.0, and only when ptmlink can read that version
  (`options.parity_library_verified`). Another version, or a folder without its metadata, runs with a warning and no
  parity claim.

## Agreement with the package

- **The target is the package's batch route** (`PhosphoProteomics.score` and `.percentile`), not its per-site route
  (`Substrate`), which rounds differently and gives different scores in about 90 percent of cells (see
  [Method](method.md), "The two routes"). Someone who compares ptmlink with the per-site route will see those
  differences.
- **About one cell in ten is half-way at the third decimal**, where the package's own score depends on floating-point
  noise in its linear-algebra library and is not a function of the window. There ptmlink agrees with one evaluation of
  the package in 98.8 percent of cells; elsewhere exactly. Expect about 2 percent of cells to differ by 0.001 from the
  package's stored reference file or a fresh run of the package, and the percentile and ranks that follow. This is an
  upstream property; ptmlink does not hide it and does not tune for it.
- **Summation order** is fixed (ascending position, favorability last) so results do not depend on the thread count;
  the gate does not confirm it, because away from half-way cells the order cannot change a result.
- **Parity mode off** (`--no-parity`) compares unrounded scores with a 3-decimal reference; it is not the package's
  result.

## Outputs

- **Edges are one per (kinase accession, site)**: the best link of the pair wins (percentile, then log2 score, then
  matrix name), and the links that lost are counted (`counts.edges.collapsed`); edges are not sorted by ptmweave's key.
  A link without a kinase accession or without a site id has no edge (counted in the manifest); ptmlink does not resolve
  a kinase by gene name.
- **The manifest is not signed.** `check` shows intactness and consistency, not authorship.
- **Licence.** Everything computed from the Kinase Library is CC BY-NC-SA 3.0 (non-commercial, share-alike,
  attribution). If you cannot meet that, you cannot use v0.1's outputs.
- **Python hints say `--library` and `--out`**, the command-line wording.

## Speed and memory

- One machine, one run of each figure: a 2 x 12-core Xeon with 48 hardware threads ([Benchmarks](benchmarks.md)).
  Other hardware, and **Windows and macOS, were not benchmarked**.
- **End to end on real data (2026-12-24, one run each, one AMD EPYC 7451 machine with 96 threads and 503 GiB, not the machine
  of the 2026-12-22 benchmark; `benchmarks/reports/SPEED_CLI.md`).** Inputs: 11,414 sites, 3,131,519 links, the OmniPath
  network (20,429 nodes, 55,436 edge rows) and STRING v12.0 at threshold 900 (13.7 million link rows read, 96,935 edges kept).
  `ptmlink score` of the 11,414 sites: 11.4 s and 0.80 GiB at the default thread count (7.7 s at 48 threads, 11.4 s at 1).
  `ptmlink context` with both networks: 22.7 s and 132 MiB at the default (48.4 s on 1 thread; 23.3 s on 48).
  `ptmlink calibrate` on the 1.18 million SIGNOR rows: 286 s and 3.6 GiB with both networks and no mask (default threads);
  83 s and 2.7 GiB with STRING only and `--mask-curated all` (340 s and 620 MiB on 1 thread, 83 s and 2.8 GiB on 48). More threads
  buy time with memory; 96 threads were no faster than 48 for `calibrate`. Other hardware, larger site tables and **Windows
  and macOS were not measured**, and the Python route was not timed.
- **Other CPU and memory figures of v0.2 come from the reports only** (`benchmarks/reports/SPEED_CONTEXT.md`: an invented
  20,000-node graph, 300 walks in 5.84 s on 1 thread and 0.442 s on 16 threads, 104 to 121 MiB peak; `BENCHMARK_v0.2.md`:
  the harness runs, 4 to 44 minutes and 2.1 to 19.6 GB peak on the earlier machine; the 2026-12-24 harness runs took 5 to 45
  minutes and up to 17.6 GiB with two running at once). A real network may be faster or slower per iteration, and 48 threads
  were slower than 16 for the walks on the earlier machine. The table of walks holds 8 bytes times kinases times nodes per
  network, so memory grows with both.
- **The benchmark harness needs about three times the memory of `ptmlink calibrate`** on the same SIGNOR rows (10 GB against
  2.7 to 3.6 GiB), because it evaluates every candidate setting of every arm.
- The memory of a run was measured once (about 0.3 GB resident with a warm cache for 1 000 sites and `--top-k 10`),
  not systematically. With no `top-k` a site has about 311 (Ser/Thr) or 78 (Tyr) links, 36 bytes each in memory, so a
  million sites without a limit hold gigabytes; use `--top-k` or `--min-percentile`.
- A Python call with `out=None` writes a temporary bundle and loads the whole table.

## What was not run

For the release this documentation belongs to, see the pull request and the release notes; at the time of writing:

- **v0.2 benchmark:** arm A5 (the expression gate); a comparable pynetworkin run; a second dataset; the `all` mask with the log
  context and the log context on dbPTM and the text-mined set (the other `all` runs, repeated seeds, a group bootstrap and the log
  context on SIGNOR were run on 2026-12-24); `cargo deny` advisories and the parity gate on that run. `--mask-curated`,
  `--string-known` and `ptmlink-bench` were run on real data in that benchmark. The command `ptmlink calibrate` (with
  `--mask-curated all`) was run on the real SIGNOR labels on 2026-12-24, for the CLI timings
  (`benchmarks/reports/SPEED_CLI.md`) and a **candidate** fit with the owner's settings, kept outside the repository for
  the owner's review. **No calibration is published**, and the Python `ptmlink.calibrate` was run on invented inputs
  only.
- **`ptmlink score --calibration` with a published calibration:** none exists, so nothing was run with one.
- **Windows and macOS**: nothing was run on them (the CI matrix covers them once the branch is on GitHub). The
  aarch64 and macOS x86_64 wheels are cross-built only, not smoke-tested.
- **The GitHub workflows** (CI, wheels, release, docs deploy) were validated as YAML and with `actionlint`, not run.
- **`cargo deny check advisories`**: the advisory database could not be locked on the development machine; licences,
  bans and sources were checked.
- **A real terminal** for the progress bars; the bars were tested through their non-terminal behaviour only.
- **`pyarrow` older than the current release** (the declared lower bound is 14).
- **Speed of the benchmark at 10^6 sites and of the scorer alone** after the last speed-up (the figures are the earlier
  ones, and say so).
