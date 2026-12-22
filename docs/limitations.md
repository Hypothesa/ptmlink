# Limitations

What v0.1 is, and is not. The list is drawn from the reports of the implementation and the review of each phase; what
was not run is listed at the end. The limits of v0.2 (context, calibration) are added when it is written.

## What the scores mean

- **Sequence only.** v0.1 scores the 15 residues around a site against the Kinase Library's specificity matrices. It
  knows nothing about the cell, the tissue, which kinases are expressed or active, localisation, scaffolds,
  structure, or the interaction network. A high percentile says the sequence fits the kinase's motif better than most
  of the reference phosphoproteome does; it does **not** say the kinase modifies the site. Network context, an
  expression gate and a calibrated probability are planned for v0.2.
- **The expression gate is a flag from a list you bring, not a measurement of the kinase.** `gate` says whether the
  kinase's accession is in a list of proteins you give. Detected phosphosites are not evidence that the kinase is
  expressed, so the list must be proteins detected in the study (for example a total proteome); a list of the proteins
  of the sites table would say nothing about the kinases. A kinase without a UniProt accession has a null gate.
- **A percentile is a rank against a reference, not a probability.** It is taken against the package's scored
  reference phosphoproteome of the kinase's type. Different reference sets would give different percentiles.
- **Kinases only.** The data model says `enzyme`, but v0.1 has the 311 Ser/Thr and 93 tyrosine matrices of the
  Kinase Library (78 of the tyrosine ones are canonical, scored by default). No phosphatases and no other enzymes.
- **Phosphorylation of Ser, Thr and Tyr only.** Other residues and other modifications are counted as unused rows.
- **Calibration (v0.2) assumes a closed world.** Nothing in v0.1 treats a kinase that is not listed as a non-substrate.
  `ptmlink calibrate` does: the negatives of a site are the scored kinases not curated for it, although some are true
  substrates nobody has curated, so its probabilities are lower bounds and its metrics pessimistic; the curated pairs
  are study-biased and hubs are favoured by network context (see [Method](method.md)).

- **The context can encode the label (v0.2).** The OmniPath and STRING networks that give the context can contain the very
  kinase-substrate edges that are the curated positives of `ptmlink calibrate` and of the benchmark. Until a mask is
  used (`--mask-curated held-out` or `all`, opt-in, off by default), **AUROC and AUPRC of a model or an arm with
  context are not clean estimates**, the context coefficient is inflated, and a novel pair with no edge is scored too
  low. Holding out whole kinases does not help: the held-out kinase's edges are in the graph. The mask removes the
  direct kinase-protein edge only; paths through other edges of the same literature remain. See
  [Method](method.md).
- **The context is heavy-tailed (v0.2).** The raw context spans many decades and the degree-corrected one is
  unbounded for hubs, so a linear term can be dominated by a few rows. A log-transformed variant is a candidate for the
  benchmark to evaluate, not implemented.

## Inputs

- **Canonical sequences only.** A site on a numbered isoform, `ACC-1` included, is refused
  (`isoform_not_canonical`), never moved or guessed. `-1` is not assumed to be canonical because UniProt's canonical
  isoform can carry another number, so the position of a `-1` site is not confirmed on the canonical sequence (in
  PXD054441, 98 of 184 `-1` sites point at a wrong or unconfirmed position). This is v0.2.0 behaviour: v0.1.0 accepted
  `-1` for a site and stripped it. It applies to sites only (a `uniprot` cell `ACC-1`, a site id `ACC-1-S-15-phospho`,
  a `site_id` column, an entities table); protein accessions elsewhere (the expression list, network nodes, enzymes,
  FASTA records) keep their rule, see [Method](method.md). A sequence record that is a non-`-1` isoform is not read. A site whose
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
  Other hardware, and Windows and macOS, were not measured.
- The memory of a run was measured once (about 0.3 GB resident with a warm cache for 1 000 sites and `--top-k 10`),
  not systematically. With no `top-k` a site has about 311 (Ser/Thr) or 78 (Tyr) links, 36 bytes each in memory, so a
  million sites without a limit hold gigabytes; use `--top-k` or `--min-percentile`.
- A Python call with `out=None` writes a temporary bundle and loads the whole table.

## What was not run

For the release this documentation belongs to, see the pull request and the release notes; at the time of writing:

- **Windows and macOS**: nothing was run on them (the CI matrix covers them once the branch is on GitHub). The
  aarch64 and macOS x86_64 wheels are cross-built only, not smoke-tested.
- **The GitHub workflows** (CI, wheels, release, docs deploy) were validated as YAML and with `actionlint`, not run.
- **`cargo deny check advisories`**: the advisory database could not be locked on the development machine; licences,
  bans and sources were checked.
- **A real terminal** for the progress bars; the bars were tested through their non-terminal behaviour only.
- **`pyarrow` older than the current release** (the declared lower bound is 14).
- **Speed of the benchmark at 10^6 sites and of the scorer alone** after the last speed-up (the figures are the earlier
  ones, and say so).
