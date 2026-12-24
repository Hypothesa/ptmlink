# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.3.1] - 2026-12-24

A patch release: protein ids on numbered isoforms are read as ptmweave reads them, and the id rules are tested against
ptmweave's. Scores, percentiles, ranks, site rules and the bundle format are unchanged.

### Changed

- **A protein id on a numbered isoform is its protein** in lists, as ptmweave's id rules say (owner decision
  2026-12-24): `ACC-n`, whatever `n`, is read as `ACC` in an expression list (`--expressed`, `--string-known`), the
  node and edge ids of a ptmweave network, a generic edge list, and a curated pair's kinase. ptmlink 0.3.0 stripped
  `-1` and refused any other isoform there (an expression list with `P12345-2` was refused as a whole). New
  `Accession::parse_protein`. Unchanged: sites on any isoform are refused (`isoform_not_canonical`), and a sequence
  record (FASTA, a sequence table) on an isoform other than `-1` is not read; STRING's alias file keeps its rule
  (`Accession::parse`).

### Added

- `tests/id_rules.rs` checks `src/ids.rs` against a copy of ptmweave's `schema/id-rules-v1.json` (ptmweave 0.4.0,
  in `tests/fixtures/ptmweave/` with its BSD-3-Clause licence): residues, PTM names and spellings, and the accession,
  isoform and site id patterns on generated ids (#21).

### Documentation

- `docs/INTEGRATION.md`: P-curated-resources is superseded by ptmweave 0.4.0's opt-in `edge_resources.parquet`
  (format 1 unchanged), and I-2's question 3 is recorded as decided (ptmweave network format 2, written only for
  builds with context; ptmlink's reader needs no change). `CURATED_SOURCES.md` question 8 answered (#10).

## [0.3.0] - 2026-12-24

A minor release: one changed reason code (isoform `-2` and higher site ids), `mask_curated` in the Python `calibrate`,
the owner's decisions for a published calibration and the benchmark follow-ups. Scores, percentiles, ranks, the default
edges and the bundle formats are those of 0.2.1. The notes of this release, with what was and was not run:
`release-notes/v0.3.0.md`.

### Added

- Python: `ptmlink.calibrate(..., mask_curated="held-out" | "all")`, the form of `ptmlink calibrate --mask-curated`, with
  the network keywords of `score` that it needs (`omnipath`, `string_links`, `string_aliases`, `string_threshold`, `rwr`,
  `string_known`). Additive; the default (`None`) is unchanged: nothing is masked.

### Changed

- Changed reason code: site ids on isoform `-2` and higher (`ACC-2-S-15-phospho`) now report `isoform_not_canonical`
  instead of `site_format`; counts by reason in a manifest change accordingly (ptmweave already maps that code). The
  same ids in a curated-pairs table are counted as `target_id_isoform_not_canonical` instead of
  `target_id_site_format`. Protein accessions are read as before.
- Reason texts no longer name a version: the `detail` of `not_phospho` and `residue_not_STY` rows in `sites.csv`, the
  note of `not_phospho` in `ptmlink inspect` and two `ptmlink check` messages. Reason codes are unchanged, and bundles
  written by 0.2.x pass `ptmlink check` as before.
- Citation: the Zenodo concept DOI 10.5281/zenodo.25507884 and the version DOIs of 0.1.0, 0.2.0 and 0.2.1 are in
  `CITATION.cff` and the README (read from Zenodo on 2026-12-24).

## [0.2.1] - 2026-12-24

A patch release: four read-only methods on the Python result bundle. Scores, models, defaults, ids, formats and
outputs are those of 0.2.0. The notes of this release, with what was and was not run: `release-notes/v0.2.1.md`.

### Added

- Python: `LinksBundle.scores()`, `.unmapped()`, `.licences()` and `.context()` return the contents of a bundle read by
  `ptmlink.read` as `pandas.DataFrame` (scores per link, unused input rows with their reason, the terms and citations of
  the manifest, the network context columns). Read-only: no score, default, id, file or output changes. pandas stays an
  optional extra (`ptmlink[pandas]`); the methods raise `PtmlinkError` without it.

## [0.2.0] - 2026-12-22

Network context (OmniPath, STRING v12), an expression gate, a calibration you fit yourself (`ptmlink calibrate`) and a first
benchmark, on top of the 0.1.0 motif scores. Additive for the 0.1 Python and file API, with one deliberate break (`-1` sites are
refused). No calibration is published: a published calibration is a separate asset (see `docs/calibration-release.md`).
The notes of this release, with what was and was not run: `release-notes/v0.2.0.md`.

### Added

- `docs/INTEGRATION.md` refreshed (task 11.2, 2026-12-22; every proposal marked proposal only, not applied, for the owner of
  that repository): I-1 against ptmweave 0.3.0 (applied there, with the differences listed; `-1` sites refused) and I-2
  against `feat/v0.2` as it is now: Q1 and Q2 answered (expression list = `expressed=`, one strict `uniprot` column; the whole
  `protein-protein` layer), Q3 left to the owner with the note that format v1 has no context columns and that phoskintime
  reads only `enzyme->site` edges with sign +1, weight 1, so no context reaches it; `score_kind` is `percentile` without a
  calibration and `probability` only with `score --calibration`, and ptmweave must not enable calibrated scoring while it
  refuses `probability`; the v0.2 benchmark facts (STRING helps slightly, OmniPath adds nothing once masked, unmasked numbers
  are leaked and not to be quoted, walk parameters weakly determined and not defaults, none published: ptmweave passes them
  explicitly); per-resource names for the calibration's curated pairs kept as a proposal. API statements were run on the
  invented fixtures with a build of this tree. Not run: the real `ptmlink.fetch` download, anything on real data, ptmweave's
  tests against this ptmlink.
- Documentation for v0.2 (task 11.1; unreleased, written 2026-12-22): quick start (context, `--string-known`, the gate,
  `calibrate`, `--mask-curated`, `fetch calibration`, and a walk-through on the invented fixtures, run with a build of this
  tree), method (the calibration model's folds, the imputation before standardisation, the measured effect of the mask, the
  status of the defaults), formats (`mask`, `allow_truncated`, `truncated_bundles` and `no_redistribution` of
  `calibration.json`, `edges.parquet` with a calibration, exit codes), Python (`expressed`, `calibration`, `string_known`,
  `check(calibration=)`, what is command line only), limitations (closed-world negatives, study bias, hubs, heavy-tailed
  context, label leakage and masking, weakly determined walk parameters with no default, one verified licence set,
  text-mined pairs as sensitivity only, no expression list, numbers from the reports only, Windows and macOS not
  benchmarked), benchmarks (the v0.2 results with masked and unmasked tables, fold intervals, the per-fold choices, the
  candidate values as candidates, what did not help, A5 not run and A6 as reported; every number copied from
  `benchmarks/results/*/results.json` through `BENCHMARK_v0.2.md`, which `make_report.py` regenerates identically), the
  calibration-release page (resource and masking decisions, nothing published) and the README (0.1.0 released, 0.2.0
  planned and unreleased). No defaults are claimed for the walk parameters or the STRING threshold, and no calibration is
  claimed to be published. Not run: the documentation build on Windows or macOS; the external links were not checked.
- First real-data benchmark (task 10.2, 2026-12-22): `benchmarks/reports/BENCHMARK_v0.2.md`, aggregate `results.json` of nine
  runs in `benchmarks/results/`, the pre-fixed grids (`GRIDS.toml`) and the data-preparation scripts in `benchmarks/prep/`
  (no data committed). On SIGNOR pairs with the held-out pairs' own network edges masked, only STRING context helps
  (AUPRC 0.0305 to 0.0348, better than motif only in 5 of 5 folds); OmniPath context does not; unmasked, motif + both
  networks looks 3.2 times better (label leakage). Not run: arm A5 (no public expression list), repeated seeds, bootstrap
  intervals, the `all` mask on dbPTM and the text-mined set; pynetworkin (A6) ran on its own coverage only and is not a
  clean comparison.
- Label-leakage guard (review F89 C2): opt-in, off by default `--mask-curated held-out|all` for `ptmlink calibrate` and
  `ptmlink-bench`. It removes the direct edge between a curated pair's kinase and its protein from the context networks
  for the pairs being evaluated in each outer fold (`held-out`) or for every curated pair, training too (`all`), and walks
  again on the masked copy of the graph (one pass over the CSR arrays per fold; the networks and walk parameters must be
  given again and are checked against the bundles). The mode, the edges removed and the leakage statement are recorded in
  `calibration.json` (`mask`, optional in the schema, always written) and in `results.json`. New library items:
  `Graph::without_edges`, `masked_context`, `EvalFeatures`, `cross_validate_with`, `cross_validate_select_with`,
  `calibrate::mask`. The risk is documented in method, limitations and benchmarks; the masking policy of the headline
  benchmark stays the owner's decision (CURATED_SOURCES.md question 7). Not run: the mask on real data.
- Deterministic parallelism (review F89, M6): the inner cross-validation of `ptmlink calibrate` runs its (lambda, inner
  fold) fits in parallel (at most 16 at a time, so memory stays bounded) and `rwr_many` makes one parallel pass over all
  sources instead of groups with a barrier. Results are put back by index, so `calibration.json` is byte-identical (except
  `created`) for any number of threads (a test compares 1 and 4). On the invented 1.05 M-link smoke with the real library
  (4 500 invented sites, one invented network and gate, 5 folds, 7 lambdas, 48 threads): 88.3 s before, 21.7 s after
  (4 threads 34.8 s, 1 thread 88.8 s; 1.5 GB peak at 48 threads against 0.25 GB serial). Outer folds and candidates stay
  sequential (memory, and the per-fold progress and cancel).
- Calibration guards (review F89): `ptmlink calibrate` refuses bundles scored with `--min-percentile` or `--top-k` unless
  `--allow-truncated` (recorded in `calibration.json`); an unknown curated licence sets `licence.no_redistribution` in the
  calibration and `licences.no_redistribution` in the bundles scored with it (`check` expects it; the release tools fail
  on it); `ptmlink check` now catches a tampered `calibration.counts.imputed`, `calibration.features`, `context.rwr` (and
  the network hashes and STRING threshold) of a calibrated bundle, and `ptmlink check --calibration FILE` (Python
  `check(dir, calibration=...)`) compares the block with the file, sha256 included.
- Minor fixes (review F89): the isotonic step bounds its block values by `1/(n+2)` and `1-1/(n+2)` (never exactly 0 or 1;
  recorded in `model.isotonic.value_bounds`); a calibration is no longer refused for another walk tolerance or iteration
  limit (the restart probability and the STRING threshold still must match); `links.parquet` columns are read by name in
  `ptmlink calibrate`; `tools/check_public_safe.py`, `check_dist.py` and `check_package.py` also refuse a fitted
  calibration by content (top-level `format: ptmlink-calibration/1`) under any name; docs on autophosphorylation, the
  L1 convergence bound and what lambda means.
- STRING mapping (review F89 I1): `--string-known FILE` (Python `string_known=`) on `score`, `context`, `calibrate
  --mask-curated` and `ptmlink-bench`: a strict one-column `uniprot` list that resolves STRING ids with several accessions.
  **Changed:** a STRING id with a single accession is now always mapped (the known set no longer removes it; before, the
  graph was the subgraph induced on the user's proteins); the known set only chooses between several accessions. The
  manifest `mapping` gains `ids_single_accession`, `ids_resolved_by_known` and `known_set` (source, size, file, sha256), and
  a run warns when more than half of the ids with a UniProt alias stay unresolved.
- CI job `features` and `tools/check_features.sh`: `cargo check -p ptmlink --lib` for no features and each single feature,
  plus clippy and doc without default features (review F89 C1).

- Benchmark harness (task 10.1): the binary crate `ptmlink-bench` in `benchmarks/harness/` (workspace member, `publish =
  false`, excluded from the crate package and the wheels), `ptmlink-bench --links DIR --curated FILE [--omnipath DIR]
  [--string-links F --string-aliases F] [--expression F] [--pynetworkin F ...] --r-grid ... --lambda-min ... --out DIR
  --report FILE`. Arms: A1 motif only, A2 + OmniPath, A3 + STRING, A4 + both, A5 + both + expression gate, A6 pynetworkin
  (the NetworKIN score as a ranking score; strict reader of pynetworkin's 18-column result file, verified against
  `bibymaths/pynetworkin` commit `39f012f`). For every arm with context the restart probability, the STRING threshold, the
  raw or degree-corrected variant of each network and lambda are **chosen inside each outer fold by an inner grouped
  cross-validation on its training groups only**, from caller-supplied grids (no default grid), and recorded per fold; the
  choice on all rows is recorded too. Splits grouped by kinase (primary) and by substrate protein. Metrics: AUPRC, AUROC
  (pooled, per fold, per kinase family), precision at 1, 3 and 10 per site, Brier, reliability curve, coverage, counts and
  the closed-world caveat; intervals are fold-wise. `results.json` and `run.log` hold aggregates only (a check refuses a
  document with a per-row key, a long array or a site id); the Markdown report is generated from the JSON. With pynetworkin,
  the pairs only it finds are written to a local, git-ignored list (`benchmarks/local/`), with only counts in the report.
  `benchmarks/reports/CURATED_SOURCES.md` lists the curated-pair resources that can appear in ptmweave's curated edges, their
  licences and the source of each statement, for the owner's open decision. Tests use invented data only (a planted signal
  and noise). Not run: the harness on real data (task 10.2).

- Calibration release procedure (task 9.4): `docs/calibration-release.md` (linked from `RELEASING.md` and the site): the
  owner-run steps to fit locally, review `report.md`, write the licence and attribution files, `sha256sum`, upload the
  three assets (`calibration-<version>.json`, `LICENSE-calibration.txt`, `ATTRIBUTION-calibration.md`) with `gh release
  upload`, pin the hash in `src/fetch.rs` by pull request, make a separate Zenodo record with its own licence and DOI, and
  the release-notes sentence. `tools/make_calibration_attribution.py` writes the two text files from the licence block of
  a calibration (Kinase Library papers and DOIs, STRING credit and changes, OmniPath licences, each curated resource and
  its licence, "unknown" flagged); `tools/check_calibration_assets.py` checks the assets against the pin table. The
  read-only workflow `.github/workflows/calibration-assets.yml` (`workflow_dispatch`, input `tag`, `contents: read`)
  downloads the three assets of a release, fails if one is missing, compares the sha256 with `CALIBRATION_PINS`, checks
  the licence block and files and validates the asset with a built `ptmlink fetch calibration --from-file`; it never
  uploads or edits a release. No workflow builds or attaches a calibration, and a test shows the crate's package list
  holds the pin table and no calibration asset. Not run: the workflow itself (it needs a published calibration).

- `ptmlink fetch calibration [--version V] [--cache DIR] [--sha256 HEX] [--from-file PATH] [--force]` and Python
  `ptmlink.fetch_calibration(...)` (task 9.4, code in `src/fetch.rs`, the only module that uses the network). It
  downloads `calibration-<version>.json` from the GitHub release `v<version>` of `bibymaths/ptmlink`
  (`https://github.com/bibymaths/ptmlink/releases/download/v<version>/calibration-<version>.json`; the URL form was
  checked on the v0.1.0 assets: a 302 to an https host), follows redirects with the same https-only rules as the Kinase
  Library fetch, bounds the size, hashes the bytes and compares them with a **pinned sha256** before anything is cached,
  then validates the file (calibration loader, the schema's required keys, `generator.version`) and refuses it unless
  its licence block names CC BY-NC-SA 3.0. It is stored as `<cache>/calibration/<version>/calibration.json` with a
  `provenance.json` (URL, sha256, retrieval date, licence, generator version); `ptmlink score --calibration` takes that
  path. The pin table `CALIBRATION_PINS` is a constant array in `src/fetch.rs` and is **empty**: no calibration is
  published, so a fetch fails with "no calibration is published for this ptmlink version; fit your own with `ptmlink
  calibrate` or pass --sha256 <hex> for a file you trust" unless `--sha256` is given. `--from-file` installs a local file
  after the same validation, with no network. The CC BY-NC-SA 3.0 notice (non-commercial, attribution, share-alike) is
  printed on every fetch (a `PtmlinkWarning` in Python). Not run: a download of a real calibration (none exists).
- Calibration file, `ptmlink calibrate` and `ptmlink score --calibration` (task 9.3). `ptmlink calibrate --links DIR
  [--links DIR ...] --curated FILE --out DIR --lambda-min L --lambda-max L --lambda-n N --percentile-clip C [--folds N
  --inner-folds N --seed S ...]` builds the training rows from links bundles that carry the context (and gate) columns
  (positives: links whose (enzyme, site) is a curated pair; negatives: the other links of the same site and kinase type,
  a closed-world assumption; sites without a positive are counted and not used), chooses lambda, the raw or
  degree-corrected context of each network and the isotonic step by inner grouped folds on the training groups only,
  holds out whole kinases (primary) and whole substrate proteins (second) and reports both, and writes
  `calibration.json` (format `ptmlink-calibration/1`, JSON Schema `schema/calibration.schema.json`: coefficients on
  standardised features with means and sds, imputation convention, per-fold choices, fold assignments, per-fold and pooled
  AUROC / AUPRC / Brier / log-loss / reliability for both splits, matrix and network versions and file sha256s, input
  sha256s, closed-world statement and a licence block: CC BY-NC-SA 3.0, both Nature papers, the STRING credit and
  changes, every curated resource with its licence or "unknown", and the note that it is not for the BSD crate) and
  `report.md` (aggregates only). The lambda grid and the percentile clip have no defaults; the walk parameters and the
  STRING threshold are recorded as given by the user (`source: "user"`), not tuned. `ptmlink score --calibration FILE`
  (Python `score(..., calibration=...)`) adds a nullable `probability` column, writes the probability as the edge `score`
  with `score_kind = probability` (the edge of a pair is the link with the highest probability), adds the manifest's
  `calibration` block, and **refuses** a calibration whose links format, Kinase Library version or sdist sha256, scoring
  mode, network file sha256s, STRING threshold, walk parameters or feature set differ from the run, listing every
  difference; a link with no percentile or log2 score has a null probability and a missing context or gate uses the
  recorded imputation, both counted. `ptmlink check` verifies the probability column, its nulls and counts, and
  `edges == dedupe(links)` under the probability. The curated pairs file is read strictly (exactly `source_id`,
  `target_id`, `evidence_class`, `source_db`, `reference`, optionally `licence`; rows counted by reason; each pair once).
  Python: `ptmlink.calibrate(...)` and `score(..., calibration=...)`, additive. A fitted calibration is never part of the
  crate, the wheels or the repository: `tools/check_public_safe.py` (also in history), `tools/check_package.py` and the
  new `tools/check_dist.py` (run by `wheels.yml`) fail on a `calibration*.json` (only the schema ships). Fixtures: invented
  (`tests/fixtures/calibration/`, `make_calibration_fixtures.py`). Not run: any fit on real Kinase Library scores or real
  curated pairs; the real-library smoke test of this task was a timing run on invented sites and pairs, nothing committed.

- Calibration core (task 9.2), library only (`ptmlink::calibrate`; the CLI and `calibration.json` are task 9.3):
  L2-regularised logistic regression by Newton / IRLS with the exact gradient and Hessian (penalty on the coefficients,
  not the intercept; step halving; a convergence report with iterations, gradient norm and a `converged` flag that is
  false for an unpenalised fit on separable data), deterministic grouped k-fold by kinase or by substrate protein
  (seeded balanced greedy, the assignment is returned for storage), nested selection of lambda from a caller-given grid
  (`LambdaGrid::log_spaced`; no default grid) by inner grouped folds on the training groups only, an isotonic step
  (pool-adjacent-violators, linear interpolation, clamped outside the training range) used only when the inner folds
  show a lower held-out Brier score, and the metrics AUROC (tie-aware, exact), AUPRC (average precision), Brier,
  log-loss, reliability curve and a per-group breakdown. A missing context is imputed 0 **plus** a per-network missing
  indicator, a null gate is 0 plus an indicator; standardisation comes from training rows only. Tested against closed
  forms (intercept only, two-group logit), stationarity at 1e-9, an independent gradient-descent solution, brute-force
  isotonic and Mann-Whitney counts, and a leakage test (changing held-out labels leaves the fitted model unchanged).
  Not run: any fit on real Kinase Library scores or curated pairs.

- API stability test (`ptmlink-py/tests/test_ptmweave_contract.py`) pins the Python API that ptmweave 0.2.0 uses (built
  against 604dc15); it passes on 604dc15 and on feat/v0.2. "API stability" sections in `docs/python.md` and `RELEASING.md`:
  for 0.1.x the signatures are frozen, later versions only add. I-2 written in `docs/INTEGRATION.md` (task 11.2 stays open).

- Expression gate (task 9.1): `ptmlink score --expressed FILE` (Python `score(..., expressed=...)`, a path or accessions in
  memory) adds the nullable boolean column `gate` to the links: true when the link's kinase is in the list of proteins
  detected in the study, false when it is not, null when the link has no kinase accession (counted by reason). A flag,
  not a filter: no link is dropped, and the edges are unchanged. The input is strict: one column `uniprot` (exactly that
  header) of canonical UniProt accessions, as `.csv`, `.tsv`, `.txt` or `.parquet`; another column, an invalid accession
  (the error lists the lines) or an empty list is an error, duplicates are merged and counted. **Detected phosphosites are
  not evidence of expression of the kinase**; the list must be proteins detected in the study (a warning is given when no
  kinase of the kinome is in it). Manifest `gate` block (file and sha256, rows, accessions, duplicates, links true, false
  and null, kinases of the kinome detected and not); `ptmlink check` verifies the column, the block, the counts and one
  value per kinase; links and manifest schemas additive, format stays `ptmlink-links/1`. `ptmlink context` keeps the
  `gate` column of its parent bundle (the context columns go in before it); it does not take an expression list.

- Speed of network context (task 8.4): `benches/context.rs` (criterion), `examples/speed_context.rs` (peak memory) and the
  doc-hidden seeded generator `ptmlink::context::invented` for an invented 2 x 10^4-node, 5 x 10^5-edge graph, with the
  report `benchmarks/reports/SPEED_CONTEXT.md` (graph build 246 ms, one walk 15 to 22 ms, 300 walks 5.8 s on 1 thread and
  0.44 s on 16). The walk parameters used there are for the benchmark only, not defaults. Invented data; no network file.
- `ptmlink::context`: network readers and the sparse graph for v0.2 network context (task 8.1). Readers for a ptmweave
  network directory (`ptmweave-network/1`, the OmniPath network), the STRING v12 human links and aliases files (names
  and columns checked against the real files on 2026-12-21; STRING ids mapped to UniProt through the `UniProt_AC`
  aliases, with unmapped and ambiguous ids counted and never guessed; no default `combined_score` threshold until the
  calibration phase chooses one) and a generic `a, b[, weight]` edge list. Symmetric CSR graph, column-normalised
  matrix, isolated nodes counted, every row not used counted with its reason, input hashes and licence provenance
  (STRING: CC BY 4.0, changes stated). Network files are never downloaded by ptmlink.
- `ptmlink::context::rwr_from`, `rwr_many`: random walk with restart by power iteration (L1 stopping), parallel over
  kinases and bit-identical for any thread count (task 8.2). `r`, `tol` and `max_iter` are required (`RwrParams::new`,
  no default: they come from training folds). Mass of isolated nodes returns to the restart vector (documented);
  non-convergence, missing and repeated sources are counted. `stationary_no_restart` (degree-proportional, normalised
  per component) and `degree_corrected` (null when the baseline is 0). Checked against a dense linear solve to 1e-9.
- Progress stage `context`.
- Network context columns on the links (task 8.3): `context_omnipath`, `context_omnipath_dc`, `context_string`,
  `context_string_dc` (random walk with restart from the kinase to the site's protein, raw and degree-corrected; null,
  never zero, where the kinase or the protein is not in the network or the site has no accession, counted per network
  and reason; a network not given has null columns). Optional and additive: format stays `ptmlink-links/1`; the schema
  lists them under `x-context-columns` and the manifest gains an optional `context` block (walk parameters, per
  network: files with sha256, version, licence, STRING credit and changes, graph and mapping reports, counts of
  kinases, substrates and null links). `ptmlink score` takes `--omnipath`, `--string-links`, `--string-aliases`,
  `--string-threshold`, `--rwr-restart`, `--rwr-tol`, `--rwr-max-iter` (no defaults: the walk parameters and the STRING
  threshold must be given); new `ptmlink context --links DIR` adds the columns to an existing bundle and writes a new
  one whose manifest records the parent's sha256 values; `ptmlink check` validates both. Python: `score(...,
  omnipath=, string_links=, string_aliases=, string_threshold=, rwr=)` and `context(bundle, ...)`. STRING ids with
  several UniProt accessions are mapped through the kinome and sequence accessions.
- Cargo feature `gzip` (default on) for reading `.gz` network files; `fetch` enables it.

### Changed

- **Breaking: sites on numbered isoform `-1` are refused** (owner decision 2026-12-22; v0.2.0 behaviour; 0.1.0 accepted `-1` and
  stripped it). A site id `ACC-1-RES-POS-PTM`, a `uniprot` cell `ACC-1` in the sites-table shapes
  (`uniprot, residue, position[, ptm]`) and the ptmweave entities shape, and the `site_id` column are unused rows with
  reason `isoform_not_canonical`, counted in `sites.csv` and the manifest, like other isoforms. `-1` is not assumed
  canonical because UniProt's canonical isoform can carry another number, so its position is not confirmed on the
  canonical sequence (in PXD054441, 98 of 184 `-1` sites point at a wrong or unconfirmed position). **Breaking for
  callers who relied on `-1` being accepted and stripped.** Sites only: protein accessions (expression list, network
  nodes, enzyme accessions, FASTA records) keep the existing rule (`ACC-1` is `ACC`). New `Accession::parse_site` and
  `IdError::IsoformOneNotAssumed` (same reason code). Docs: `limitations.md`, `formats.md`, `method.md`, `INTEGRATION.md`.

## [0.1.0] - 2026-12-21

First release. ptmlink v0.1 links each PTM site to the kinases likely to modify it, from Kinase Library motif scores
(Johnson et al. 2023; Yaron-Barir et al. 2024). It reproduces the batch route of `kinase-library==1.8.0`, verified by a
parity gate. Network context, the expression gate and the calibrated probability are v0.2 and are not in this
release. The data are not shipped: the user installs `kinase-library==1.8.0` or lets `ptmlink fetch` download it.

### Added

- `edges.parquet` has an eleventh column, `score_kind` (`percentile` in v0.1, `probability` in v0.2), recorded in the
  manifest as `edges.score_kind` and verified by `ptmlink check`. ptmweave's `check` reads it as an extra column and drops
  it silently (see `docs/INTEGRATION.md`).
- `edges.parquet` has **one row per (`enzyme_id`, `site_id`)**: the link with the highest percentile wins (ties: higher
  log2 score, then the smaller matrix name). The rule is the manifest's `edges.dedup_rule`; `counts.edges` has
  `links_with_ids`, `written` and `collapsed`; `check` verifies `edges == dedupe(links)` exactly. `links.parquet` keeps
  one row per matrix. The score summary and the Python result dict report the collapsed links.
- Edge `source_db` is `kinase_library` (the data source, the key ptmweave uses for `sources=` and `min_score=`); the
  manifest key `ptmlink` is now `generator` (`name`, `version`, `git_commit`).
- Docs: the half-way-cell classification of the parity gate is stated as a property of the package, not a tolerance of
  ptmlink (owner-accepted 2026-12-21); `docs/INTEGRATION.md` reports the `predict` and `get_kinase_list` checks and the
  proposals for ptmweave, KinOpt and phoskintime.
- The `score` summary line says what each filter removed ("removed: by min-percentile N, by no percentile N, by top-k N").
- CI: an always-on `checks.yml` (public-safe, release check, tools tests, strict docs build); releases wait for `ci.yml` and `checks.yml` on the tag.
- Crate, wheel and Zenodo metadata describe v0.1 (motif scores, percentiles, ranks); `ptmlink-py/LICENSE` ships in the wheel.
- **Scoring.** Per (site, kinase) links: the Kinase Library log2 score (position-wise matrix sum, plus the favorability
  term for Ser/Thr acceptors), the percentile of that score among the kinase's scored reference sites, and the rank of
  the kinase by score and by percentile within the site. 311 Ser/Thr and 93 Tyr matrices; the default kinase set is the
  78 canonical Tyr matrices and 311 Ser/Thr (`--include-noncanonical` adds the 15 others; ranks are then over the set
  scored). Selection by `--min-percentile` and `--top-k`, with every removed link counted by reason. Output is identical
  for any thread count and chunk size. Streaming (`score_stream`) keeps memory bounded; `links::score` stops above 50
  million links (`ScoreControl::max_collected_links`).
- **Sites.** Three input shapes (`uniprot, residue, position[, ptm]`; `site_id`; `window` with an optional `site_id`)
  and a ptmweave entities table. Positions are never moved or guessed. Every input row is either used or unused with a
  reason, and the counts sum to the input rows (`sites.csv`, manifest).
- **Sequences.** UniProt FASTA (`sp|`, `tr|`, bare accessions; isoforms other than the canonical one refused), the
  UniProt download and ptmweave's mapping table; refused records counted with a reason; a conflicting duplicate is an
  error.
- **Identifiers.** `Accession`, `SiteId` (`UNIPROT-RESIDUE-POSITION-PTM`) and the 19 PTM spellings of ptmweave's
  `PTM_ALIASES`, checked against ptmweave's `docs/identifiers.md` and `ids.py` (2026-12-21).
- **Library data.** Reads the installed `kinase-library==1.8.0` databases, or downloads the sdist from PyPI with a
  sha256 check and extracts only its `databases/` folder (`ptmlink fetch kinase-library`; `src/fetch.rs` is the only
  network code). A compact cache is built once (cold 2.47 s, warm 0.21 to 0.27 s on the measured machine), with a
  CRC-32 trailer, keyed by a digest of the source files. A version that cannot be read is null and claims no parity.
- **Result bundle** (`--out DIR`): `links.parquet` (and `links.csv` with `--csv`), `edges.parquet` in the columns,
  order and enumerations of ptmweave network format v1 (`enzyme->site`, sign +1, `score` = percentile, `predicted`,
  `kinase_library`, the two Nature DOIs, `CC BY-NC-SA 3.0`) plus a `score_kind` column (`percentile`), one edge per
  (kinase accession, site), `sites.csv`, and `manifest.json` (format
  `ptmlink-links/1`: `generator` (name, version, git commit), input and output sha256, library provenance, options, counts with sum
  identities, timings, licence block, citations). JSON Schemas `schema/{links,edges,manifest}.schema.json` (the packaged
  copies are byte-identical). Missing values are null, never zero. `links.parquet` carries one column beyond spec 6,
  `input_row`, which joins to `sites.csv`.
- **Check.** `ptmlink check DIR` verifies a bundle's hashes, counts, schemas, derivations of the edges, the ranks and
  the constants of the writer, and the manifest's citations and licence text. Limit: the manifest is not signed, so a
  consistent forgery of data, manifest and input hashes cannot be detected.
- **Command line** (`ptmlink`, feature `cli`): `fetch`, `inspect` (counts every row that would not be scored, with its
  reason, and writes nothing), `score`, `check`; `--progress terminal|json|none`, `--quiet`, `-v`/`-vv`; exit codes 0
  ok, 1 input, output or bundle problem, 2 usage. Help snapshots in `tests/cli_snapshots/`.
- **Python bindings** (`ptmlink-py`, PyO3 0.30.1, abi3-py311, maturin): `ptmlink.score(...)` returns a pyarrow `Table`
  with the `links` schema (`.to_pandas()` for a DataFrame); inputs may be paths, pandas DataFrames, pyarrow tables,
  dicts or Series. Also `ptmlink.fetch`, `ptmlink.read` (a `LinksBundle`) and `ptmlink.check` (a `CheckReport`). Errors
  are `PtmlinkError` and subclasses with a `.hint`; a Rust panic becomes a `PtmlinkError`. The GIL is released while
  scoring; a progress callable can stop a run by raising. Type stubs and `py.typed` ship. Runtime dependency
  `pyarrow>=14`; extras `pandas` and `test`.
- **Progress.** `ptmlink::progress::Progress` (`update`, `cancelled`, `Sync`), with terminal bars, JSON lines and quiet
  renderers (`ptmlink::render`, feature `cli`); the stages are the manifest's timing keys plus the two setup stages.
- **Tests and checks.** Rust tests on the invented fake library, the CLI end to end, the bundle writer and `check` (one
  test per kind of damage), and a no-panic sweep over malformed bundles. Python suite (69 tests) on Python 3.11 and 3.14.
  `tools/check_public_safe.py` (no Kinase Library data in git or its history), `tools/check_release.py` (versions and
  release metadata agree; `--strict-release` before tagging), `tools/check_package.py` (the crate's file list).
- **Parity gate** (spec section 9, `tests/parity.rs`, `#[ignore]`, run in CI job `parity` on Python 3.12, and by hand
  with `PTMLINK_PARITY_REQUIRE=1`). It compares ptmlink with `kinase-library==1.8.0` on 4 000 seeded windows (2 000
  invented, 2 000 from the package's reference phosphoproteome), every matrix. Result on 2026-12-21: 9 590 994
  comparisons, 0 mismatches (details in `docs/method.md`).
- **Speed** (`benches/score.rs`, `examples/speed_real.rs`, `benchmarks/reports/SPEED.md`): on the real library, 100 000
  sites, 48 threads: `top_k = 5` about 0.86 to 0.95 s (105 000 to 117 000 sites/s), every link kept 1.75 to 1.9 s
  (52 500 to 57 000 sites/s). The package's own batch route took 10.6 s for the 3 951 parity windows in one process.
- **Documentation.** README, quick start (CLI and Python), method, data and licences, formats, Python API, benchmarks,
  limitations, integration proposals (`docs/INTEGRATION.md`: a proposal for ptmweave's `kinase_library` connector to call
  `ptmlink.score`; nothing is applied to other repositories). Zensical site with the brand assets (`tools/build_brand.py`).
- **Release infrastructure.** CI (fmt, clippy with `-D warnings` for no features, default and all features, tests on
  Linux, macOS and Windows, docs with `-D warnings`, MSRV 1.85, cargo-deny, the package job, the Python job on 3.11 and
  3.14, the public-safe check, the tools tests, the parity job); `wheels.yml` (one abi3-py311 wheel per platform and the
  sdist, smoke tests where the runner is native); `release.yml` (on a published release: tag check, wheels, GitHub
  assets, PyPI by trusted publishing); `publish.yml` (crates.io on a published release: tag check, tests, `cargo publish
  -p ptmlink`); `docs-deploy.yml`. Nothing of this has run on GitHub yet (see the release notes).
- **Invented fixtures.** `tests/fixtures/` holds only invented data: a fake Kinase Library (3 Ser/Thr and 2 Tyr matrices,
  favorability, kinome table, 400 + 120 reference sites), sequences and site tables. It is generated by the seeded
  `tests/fixtures/make_fake_kl.py`, and `tests/fixtures/README.md` says so for every file.

### Changed

- **Parity target: the batch route.** ptmlink reproduces `PhosphoProteomics.score` and `.percentile` of
  `kinase-library==1.8.0` (the route ptmweave calls), not the single-site `Substrate` route. Owner decision of
  2026-12-21. The two routes disagree on 90 percent of score cells and 39 percent (Ser/Thr) and 28 percent (Tyr)
  of percentile cells (`docs/method.md`, "The two routes").
- **Rounding of the batch route.** The matrix sum is rounded to 3 decimals before the favorability term is added and the
  sum is rounded again to 3 decimals (`Options::score_decimals` is 3; it was 4 in the per-site route). Percentiles are
  rounded to 2 decimals, ranks use `method="min"`. Rounding is numpy's ties-to-even on the binary value (checked equal to
  `numpy.round` on 2 300 000 values).
- **Deviation: half-way cells.** About one cell in ten (a matrix sum half-way at the third decimal) is not a function of
  the window in the package itself: its batch score depends on the floating-point noise of its BLAS call (the same window
  in a different batch size differs by 0.001 in 0.15 to 0.4 percent of cells). The parity gate therefore classifies these
  cells: at a half-way cell the package's score and ptmlink's score must each be one of the two rounded neighbours, and the
  rate of equality is printed (ptmlink equals the package in 98.80 percent of half-way cells, a fixed rule's best).
  Everywhere else the comparison is exact. The package's own stored reference file differs from its live batch scores in
  about 2 percent of cells for the same reason. No tolerance was widened; the cause was found after the first, strict,
  attempt failed on 1 285 half-way cells.
- **Deviation: matrices are `f64`.** `f32` storage changed the rounded score in about 1 of 7 000 real (site, kinase) pairs,
  so it could not pass the gate (spec 5.1).
- **Deviation: case-sensitive window alphabet.** As the batch route: the 20 upper-case residues and `s t y x`; another
  lower-case letter makes a window invalid (`window_invalid_char`). The per-site route upper-cased such windows; the
  gate found 20 of them. A window given in a table is not case-folded. Lower-case `s`, `t`, `y` next to the site is
  phospho-priming only when priming is on (off by default in the CLI and the Python bindings).
- **Deviation: odd-length windows.** A window that is not 15 residues long is refused (`window_length`); the package pads or
  trims such windows. Cut the window from the sequence instead (padding with `_`).
- **Ranks and the non-canonical tyrosine matrices.** The package scores 78 of its 93 tyrosine matrices by default. ptmlink
  follows, and ranks are taken over the kinases scored, so adding the 15 others changes most tyrosine ranks. A rank does
  not change with `--top-k` or `--min-percentile`.
- **The score wiring is in the library.** `ptmlink::pipeline::run_score` (feature `parquet`) runs a score for the CLI
  and the Python bindings alike and returns a `ScoreOutcome` or a `PipelineError { kind, message, hint }`.
  `ScoreControl::on_chunk` (a placeholder) is replaced by the `Progress` trait (`progress: &dyn Progress`).
- **Percentile and rank stage.** Kinase-major lookups in chunks of 64 sites, only canonical columns, one rounding per cell,
  ranks in parallel with a reused buffer (one sort and one scan per row); bit-identical output. Real library, 100 000 sites,
  48 threads: `top_k = 5` from 4.2 s to 0.86 s, every link kept from 5.1 s to 1.8 s. The stage scales only to about 16
  threads (not optimised further).

### Fixed

- **Selection.** A used site whose window fails to encode is counted once, under its own reason. A link without a
  percentile under `--min-percentile` is counted (`dropped_no_percentile`), so the identity evaluated = kept +
  dropped_min_percentile + dropped_no_percentile + dropped_top_k holds. A `top_k` cut inside a tie group keeps the earlier
  matrix (documented and tested). `ScoreMatrix::from_parts` checks its shape in release builds.
- **Tables.** A table `window` is no longer upper-cased (the batch route's rule decides). A window given with a sequence is
  compared case-insensitively. A `window` with `uniprot, residue, position` columns is checked against the sequence
  (`window_sequence_mismatch`, `window_site_mismatch`, `id_columns_disagree`). A TSV line of only tabs is a counted
  `empty` row, not dropped. Parquet float columns (pandas writes missing integers as float64) are read; a fractional
  position is a row refusal, not a file refusal.
- **Bundles.** `ptmlink check` verifies content, not only hashes: edge rows derive from their link rows, ranks agree with
  values, the manifest's citations, licence text and counts are the writer's. `--overwrite` removes exactly the five
  bundle files and refuses an output folder that holds an input, or that is not a ptmlink bundle. The manifest records
  `parity_library_verified` only for a known library version equal to 1.8.0, read from the installed distribution, and
  the route and the half-way caveat in `known_limits`.
- **Command line.** A closed stdout (`ptmlink inspect f | head`) is a clean stop; a full disk is exit 1, not a panic. The
  thread count is limited to 1 to 1024. Warnings stay on stderr under `--quiet`.
- **Fetch.** Redirects are followed by hand (at most 10), and every target must be https (`FetchError::InsecureUrl`).
- **Cache.** Reference scores are stored as scaled integers when every value of a family is exactly `k / 1e4` (true for all
  26 235 668 real values), halving the cache (210 MB to 106 MB) and the warm start (1.9 s to 0.22 s).
- **Tooling.** `check_release.py` reports a malformed `.zenodo.json` or TOML file as a failure, not a traceback. The
  crate builds on the MSRV (1.85); its `links.rs` no longer uses `if let ... &&` chains (Rust 1.88).
