# ptmlink: design

Status: **approved for implementation** (owner, 2026-12-21). Written from a design discussion and from reading the
repositories named below on 2026-12-21. Where a fact comes from another project's source, the file is named; where it
is still to be checked, it says so.

## 1. Purpose

ptmlink links each PTM site to the enzymes likely to modify it, with a calibrated probability per link. It is the
prediction engine behind ptmweave's predicted edges and the successor of two retired packages:

- **pynetphorest** (NetPhorest motif models in Python): superseded by the Kinase Library's measured specificity
  matrices.
- **pynetworkin** (NetworKIN 3.0: motif likelihood × STRING best-path likelihood): its idea, motif plus network
  context, is kept; its data (STRING v9 best paths, calibration tables from about 2013) and its "recovery" step are not.

ptmlink is fast (Rust, batch scoring of every site against every matrix), reproducible (every input, matrix and
parameter recorded with its sha256) and honest about what it is: sequence and network evidence, not measured
interactions.

### Place in the ecosystem

| repository | role | how ptmlink relates |
|---|---|---|
| chronosptm | curated PTM time series | none directly |
| ptmcurve | smooth sparse series | none (sibling Rust crate; same conventions) |
| **ptmlink** | **enzyme → site predictions** | |
| ptmweave | builds the prior network | calls ptmlink for predicted `enzyme->site` edges (proposal, docs/INTEGRATION.md) |
| KinOpt / TFOpt | fit α, β weights on the network | read the network ptmweave writes |
| PhosKinTime | ODE models | reads KinOpt/TFOpt results and network edge sets |

ptmlink depends on no ecosystem repository and none imports it. It shares two things with ptmweave: the identifiers
(`docs/identifiers.md` in ptmweave: protein = UniProt accession, site = `UNIPROT-RESIDUE-POSITION-PTM`, e.g.
`P04637-S-15-phospho`) and the edge columns of ptmweave network format v1 (`source_id, target_id, edge_type, sign,
score, evidence_class, source_db, db_version, reference, licence`; ptmweave `src/ptmweave/network.py`).

## 2. Scope

### v0.1.0: motif engine (Kinase Library parity)

1. Read Kinase Library data (matrices, S/T favorability, scored reference phosphoproteome, kinome table) from a
   `kinase-library` source distribution or an installed copy of the package. **Nothing is bundled.**
2. Score every input site against every matrix of its type (Ser/Thr or Tyr): the log2 score, the percentile against
   the reference phosphoproteome, and the ranks, **numerically identical** to `kinase-library` 1.8.0.
3. Library (Rust), command line (`ptmlink`), Python bindings (`import ptmlink`, PyO3 + maturin, abi3, any Python
   ≥ 3.11 including 3.14). The bindings remove the Python ≤ 3.13 limit of the `kinase-library` package.
4. Outputs as a long table plus a manifest (section 6), with progress reporting (section 8).

### v0.2.0: context, calibration, benchmark

5. Network context from **two networks, both used**: OmniPath interactions (ptmweave's `protein-protein` edges) and
   STRING v12. Random walk with restart from each kinase on each network gives two context features per link
   (section 5.2).
6. Expression gate: optional table of proteins detected or expressed in the sample.
7. Calibration: one logistic model on motif and context features, fitted on curated kinase–substrate pairs with whole
   kinases held out, giving a probability per link.
8. Benchmark against curated pairs: motif only, motif + context, + gate, and pynetworkin as the old baseline if its
   output is supplied.

### Not in scope

- Re-implementing NetPhorest models or NetworKIN's STRING v9 best paths. (pynetworkin output may be read for the
  benchmark only.)
- Downloading networks, UniProt or OmniPath: ptmweave's connectors do that, and STRING files are downloaded by the
  user from the STRING download page (a ptmweave STRING connector is a proposal in docs/INTEGRATION.md). ptmlink's
  only network access is `ptmlink fetch kinase-library` and `ptmlink fetch calibration` (sections 4 and 5.4), both
  skippable by pointing at local files.
- Kinase activity inference, ODE modelling, time series: other repositories.
- Non-kinase enzymes in v0.x. The data model names them `enzyme` so that other matrix sets can be added later.

## 3. Licences (read before writing code)

- **ptmlink code: BSD-3-Clause.**
- **Kinase Library data and code: CC BY-NC-SA 3.0** (PyPI metadata and `LICENSE` of the 1.8.0 sdist, as recorded in
  ptmweave `docs/sources/kinase_library.md`, read 2026-12-20). Therefore:
  - no Kinase Library file, matrix value, score, percentile or anything derived from them is committed, packaged,
    embedded in a binary or uploaded: not in `src/`, not in `tests/fixtures/`, not in docs or benchmark reports
    beyond aggregate metrics;
  - ptmlink is written **from the published method** (Johnson et al. 2023, Nature 613:759–766,
    doi:10.1038/s41586-022-05575-3; Yaron-Barir et al. 2024, Nature 629:1174–1181, doi:10.1038/s41586-024-07407-y)
    and verified against the package's output by parity tests. Read the package source to learn its conventions
    (file layout, rounding, padding), but do **not** translate its code line by line;
  - every output that contains Kinase Library scores carries `licence = "CC BY-NC-SA 3.0"` per edge and in the
    manifest's licence summary, as ptmweave does;
  - this is not legal advice; the owner decides anything unclear.
- Networks and curated pairs keep their own source terms; ptmlink copies the licence block of a ptmweave manifest when
  one is given. **STRING: CC BY 4.0**, with the request to credit STRING and indicate changes (string-db.org/cgi/access,
  read 2026-12-21). OmniPath: per resource, as recorded by ptmweave.

## 4. Kinase Library data

### What the 1.8.0 sdist contains (checked 2026-12-21 by unpacking `kinase_library-1.8.0.tar.gz` from PyPI, 70 MB)

Under `src/kinase_library/databases/`:

| path | content |
|---|---|
| `matrices/ser_thr/{raw,norm,log2,densitometry}/<KINASE>.tsv` | 311 Ser/Thr matrices per type |
| `matrices/ser_thr/ser_thr_all_{raw,norm,log2}_matrices.tsv` | the same, concatenated |
| `matrices/ser_thr/st_favorability.tsv` | per kinase, favorability of S and T as central acceptor (columns `s`, `t`) |
| `matrices/tyrosine/{raw,norm,log2,densitometry}/<KINASE>.tsv` | 93 Tyr matrices per type (78 canonical + 15 non-canonical, per ptmweave's reading of `kinome_information.tsv`; note 2026-12-21, review-phase1: in the real 1.8.0 table `KL_LIBRARY` of the 93 `TYPE` tyrosine rows is `tyr` 74 and `ser_thr_tyr` 19, which does not reproduce 78 + 15; what the column means in the package is still to be checked before the split is relied on) |
| `matrices/tyrosine/tyrosine_all_{raw,norm,log2}_matrices.tsv` | concatenated |
| `kinase_data/kinome_information.tsv` | one row per matrix: `MATRIX_NAME, KINASE, GENE_NAME, TYPE, SUBTYPE, FAMILY, UNIPROT_ID, …` |
| `substrates/ochoa/scored_phosprots/{ser_thr,tyrosine}_phosphoproteome_scored.parquet` | reference phosphoproteome scored by every kinase (62.9 MB and 2.3 MB) |
| `substrates/ochoa/phosphoproteome*.txt` | the reference sites |

A Ser/Thr matrix has rows `-5 -4 -3 -2 -1 1 2 3 4` (position 0, the acceptor, is absent) and 23 columns: the 20 amino
acids plus `s t y` (phosphorylated residues, used for phospho-priming). A Tyr matrix has the same 23 columns and rows
`-5 … -1 1 … 5` (ten positions). Read the positions from each file; never hard-code them.

### The score (from `objects/phosphoproteomics.py` and `objects/core.py` of 1.8.0, and a measurement; see below)

For a 15-mer window centred on the acceptor (7 residues each side, `_` past the termini):

- `dot(site, kinase) = Σ_positions log2_matrix[kinase][position, residue_at(position)]`, i.e. the dot product of the
  window's one-hot encoding with the kinase's log2 matrix;
- for Ser/Thr kinases, plus `log2(st_favorability[kinase][acceptor])` (default `st_fav=True`);
- `percentile(site, kinase) = 100 · #{reference sites with score ≤ site score} / #reference sites`, against the scored
  reference phosphoproteome of the kinase's type, rounded to 2 decimals;
- ranks: `rank(method="min", ascending=False)` across kinases, per site.

**The package has two routes, and they round differently.**

| | batch: `PhosphoProteomics.score / .percentile` | per site: `Substrate.score / .percentile` |
|---|---|---|
| log2 score | `round(round(dot, 3) + log2(st_fav), 3)` (default `round_digits=3`; the docstring says 4) | `round(dot + log2(st_fav), 4)` |
| percentile | `searchsorted(sorted_reference, score, side="right")`, rounded to 2 | count of `reference ≤ score`, rounded to 2 |
| speed (this run: 4 000 windows, every matrix, score + percentile + ranks) | 10.6 s in one process | 151 s on 24 worker processes |

**Parity target: the batch route** (owner decision, 2026-12-21, after the measurement below; ptmweave, ptmlink's
intended caller, uses it: `PhosphoProteomics(...).predict(metric="percentile")`, ptmweave
`src/ptmweave/connectors/kinase_library.py`). Measured on 2026-12-21 with `kinase-library` 1.8.0 (Python 3.12), on
2 000 windows sampled from the package's own reference phosphoproteome (1 889 have a unique row in the stored file;
aggregate numbers only):

- The stored reference scores are at **3 decimals** (all 26 235 668 equal `numpy.round(v, 3)`). The batch route
  reproduces 98.0 % of the cells of those windows; the per-site route 9.8 % (Ser/Thr) and 9.4 % (Tyr), because it
  keeps a 4th decimal and compares a 4-decimal score with 3-decimal reference values.
- On the 3 951 windows both routes score (1 071 147 cells), the per-site route's scores differ from the batch
  route's in 90 % of cells, its percentiles in 39 % (Ser/Thr) and 28 % (Tyr) of cells (by up to 0.13 and 0.5
  points), its canonical ranks by percentile in 3.4 % and 1.8 %, and the set of top-percentile kinases in 0.5 % and
  0.4 % of sites.

**Half-way cells (an upstream property, to report and not to absorb).** The package's matrices are written with 4
decimals, so a sum of matrix terms is an exact multiple of 0.0001 and about one cell in ten is half-way at the third
decimal. There `np.round` depends on the last bit of a floating-point sum, and the package sums with `np.dot` on an
`int64` window matrix through OpenBLAS, whose order depends on the CPU kernel and on the number of windows in the
call: the same window scored in a batch of 64 and in a batch of 653 differs by 0.001 in about 0.4 % of its cells,
all half-way ones. So the batch route's score is **not a function of the window** at half-way cells and no
deterministic implementation can equal it there. This also explains the package's stored reference file: the 2 % of
cells the live batch route misses are all half-way cells (11 328 of 11 328 in ptmlink's comparison), all by 0.001. ptmlink's rule is
deterministic (matrix terms summed in ascending position order, then rounded as below) and equals the package in
98.8 % of half-way cells; the gate holds every other cell to exact equality (section 9).

Rounding must reproduce numpy's `np.round` (`rint(x · 10^d) / 10^d`, ties to even on the binary value), e.g.
`(x * 1000.0).round_ties_even() / 1000.0` in Rust, applied in the same order as the batch route (checked equal to
`numpy.round` on 2 300 000 values at 3 and 2 decimals).

Settled by the parity gate (details in `docs/method.md`): the batch route drops a window with
`drop_invalid_subs=True` when its alphabet (case-sensitive: the 20 upper-case residues, `s t y x X - _ *`), odd
length or centre is invalid, and ptmlink drops exactly the same set (49 of 4 000 windows, among them 20 all-lower-case
windows that the per-site route accepted); non-canonical Tyr matrices are not scored by default (ptmweave does not use
them; ranks are taken over the canonical set, and over all matrices with `include_noncanonical`); phospho-priming
reads lower-case `s t y` only with `pp=True`.

### Getting the data

- `ptmlink fetch kinase-library [--version 1.8.0]` downloads the sdist from PyPI (the URL and sha256 taken from PyPI's
  JSON API for that version, both recorded), checks the sha256, extracts only `databases/` into the user cache
  (`directories`-style platform cache dir, overridable by `PTMLINK_CACHE`), and writes `provenance.json` (package,
  version, URL, sha256, licence, date).
- `--from-installed <site-packages>/kinase_library` uses an installed package instead; no network.
- At first use, ptmlink converts the files it needs into its own compact cache (matrices as `f64` arrays in a
  kinase-major or position-major layout, reference scores sorted per kinase) keyed by the source sha256, so later runs
  start in milliseconds. The converted cache is derived data: it stays in the user cache, never in git.

## 5. Algorithms

### 5.1 Motif scoring (v0.1)

- Encode each window once as 15 residue indices (`u8`). Scoring is a gather-sum, not a one-hot product: for a site,
  `score[k] = Σ_p M[p][residue_p][k]` with the matrix stored position-major and kinase-contiguous, so the inner loop
  runs over kinases and vectorises.
- Sites are scored in parallel chunks (rayon). Memory is O(sites × kinases) only if all scores are kept; streaming
  mode writes per chunk and keeps the top-k or the above-threshold links.
- Percentiles: binary search (`partition_point`, i.e. `side="right"`) in each kinase's sorted reference scores,
  after the batch route's rounding (section 4) in `--parity` mode (default on). Without parity mode the unrounded
  score is used and the manifest says so; the docs explain that this compares unrounded scores with a 3-decimal
  reference.
- Ranks: per site, rank of each kinase by percentile and by score (the package's `rank(method="min")`).
- **Ruling (measured 2026-12-21, review-phase1): matrix cells are `f64`, not `f32`.** An earlier draft of this
  section and of section 4 named `f32` as a convention. On the real Ser/Thr matrices, summing `f32`-rounded cells
  and adding `log2(favorability)` in `f64`, then rounding to 4 decimals (the rounding of the per-site route, the
  target at the time; the argument is unchanged for the batch route's 3 decimals), differed from the all-`f64` result in 899 of
  6 220 000 (site, kinase) pairs (about 1 in 7 000; 20 000 random windows x 311 kinases); with no favorability term
  there were 0 differences, so the failures sit where `log2(fav)` lands near a rounding boundary. Because the
  parity gate (section 9) compares rounded scores and percentiles, `f32` storage cannot pass it. The cache stores
  `f64` (Ser/Thr: 9 x 23 x 311 x 8 = 515 KB). This deviates from the earlier text; it is reported in the PR.

### 5.2 Network context (v0.2)

Both networks are used, side by side; neither replaces the other. OmniPath is curated and literature-based (smaller,
directed, signed where known); STRING combines many evidence channels, including text mining and co-expression
(larger, undirected, scored). Their biases differ, which is the reason to keep both.

- Inputs:
  - **OmniPath**: a ptmweave network directory; its `protein-protein` edges (UniProt ids already), treated as
    undirected, weight 1 unless ptmweave gives a score.
  - **STRING v12**: the human protein links file and the aliases file as downloaded from STRING (read the exact file
    names and columns from the STRING download page and the files; do not assume them). Edges filtered by
    `combined_score` ≥ a threshold (a parameter, default chosen on training folds), weight = combined_score / 1000.
    STRING protein ids are mapped to UniProt accessions through the aliases file; unmapped or ambiguous ids are counted
    by reason, never guessed. The STRING version and file sha256s are recorded.
- Per network, an undirected weighted protein–protein network (edge list with UniProt accessions and a weight in
  (0, 1]).
- For each kinase k present in the network: random walk with restart (personalised PageRank) with restart probability
  `r` from k, by power iteration on the column-normalised sparse matrix until the L1 change is below `tol`; the
  stationary probability at substrate protein s is the raw context `c(k, s)`.
- Report `c` and a degree-corrected version (`c / stationary probability of s without restart`), because raw RWR
  favours hubs. Which enters the model is chosen on training folds (5.4) and recorded.
- `r`, `tol` and the maximum number of iterations are parameters with defaults chosen on the training folds of the
  benchmark, never by hand on test data; the chosen values and the fold they came from are recorded.
- A kinase or substrate missing from a network gets no context value for that network (null), never zero, and is
  counted per network.
- Output columns: `context_omnipath, context_omnipath_dc, context_string, context_string_dc` (`_dc` =
  degree-corrected). Either network may be omitted at run time; its columns are then null and the manifest says so.

### 5.3 Expression gate (v0.2)

- Optional table `uniprot[, detected | abundance]`. A link whose kinase is not detected is flagged `gate = false`;
  it is kept in the output and the model sees the flag as a feature. Nothing is dropped silently.

### 5.4 Calibration (v0.2)

- Positives: curated kinase–site pairs supplied by the user (for example ptmweave edges with `evidence_class =
  curated`, OmniPath resources that allow commercial use by default). Negatives: for each positive site, the scored
  kinases of the same type that are not curated for that site (the usual closed-world assumption; stated in the docs as
  a limitation).
- Features: logit of the motif percentile, motif log2 score, context from OmniPath and from STRING (5.2, raw or
  degree-corrected as chosen on folds), a missing-context indicator per network, gate flag.
- Model: L2-regularised logistic regression (Newton / IRLS, exact gradients), fitted with **whole kinases held out**
  (grouped k-fold by kinase; a second split grouped by substrate protein is reported too). Optional isotonic step on
  out-of-fold predictions, chosen by the folds.
- Output: probability per link, and the fitted model as `calibration.json` (coefficients, features, folds, metrics,
  network and matrix versions, sha256 of every input).
- **Publication (owner decision 2026-12-21): published, separately from the code.** The fitted `calibration.json` is
  derived from CC BY-NC-SA 3.0 material (Kinase Library scores) and from the curated pairs' own licences, so:
  - it is released under **CC BY-NC-SA 3.0** (or stricter if an input requires it), with attribution to the Kinase
    Library papers, STRING ("changes: thresholded, mapped to UniProt, used as RWR features") and every curated-pair
    resource used;
  - it is **never** inside the crate, the wheels or the git repository, all of which stay BSD-3-Clause and free of
    non-commercial data; it is a separate asset on each GitHub release and its own Zenodo record (own DOI);
  - its curated-pair training set uses only resources whose terms allow redistribution of derived models; any resource
    that does not is listed and left out, and the release notes say which;
  - `ptmlink fetch calibration [--version]` downloads it with a pinned sha256; `ptmlink score --calibration <file>`
    refuses a calibration whose recorded matrix version, network versions or feature set do not match the run, and
    says which;
  - users can always fit their own with `ptmlink calibrate`.

### 5.5 Benchmark (v0.2)

- Metrics on held-out kinases: AUPRC and AUROC (overall and per kinase family), precision at 1, 3, 10 per site,
  Brier score and reliability curve, coverage (sites with ≥ 1 link above threshold).
- Arms: motif only; motif + context; motif + context + gate; pynetworkin output if supplied (`--baseline
  networkin.tsv`), mapped to the same sites.
- Speed: sites per second for scoring, time for context per kinase, peak memory; criterion benches plus a harness on
  synthetic sites (random windows, invented, so committable).
- Reports go to `benchmarks/reports/*.md` with aggregate numbers only (no per-link Kinase Library values).

## 6. Inputs and outputs

### Inputs

- Sites: CSV/TSV/parquet with either `uniprot, residue, position[, ptm]` or `site_id` (ptmweave id) or `window`
  (15-mer) plus an optional `site_id`; a ptmweave entities table is accepted as is.
- Sequences: a FASTA of canonical UniProt sequences (header parsed as UniProt `sp|ACC|NAME`), or the `sequence`
  column of ptmweave's UniProt mapping table. A site whose residue does not match the sequence, lies beyond it, or is
  on a non-canonical isoform is reported with its reason (ptmweave's reasons and wording), never moved or guessed.
- v0.2: network edge list (`a, b, weight`), expression table, curated pairs, optional pynetworkin TSV.

### Outputs (`--out <dir>`)

| file | content |
|---|---|
| `links.parquet` (and `links.csv` with `--csv`) | one row per site × enzyme kept: `site_id, enzyme_id` (UniProt), `enzyme_gene, matrix, kin_type, log2_score, percentile, rank_percentile, rank_score`; v0.2 adds `context, context_degree_corrected, gate, probability` |
| `edges.parquet` | the same links as ptmweave format v1 edge rows (`edge_type = "enzyme->site"`, `sign = +1`, `evidence_class = "predicted"`, `source_db = "ptmlink:kinase_library"`, `db_version`, `licence`, `score` = probability in v0.2, percentile in v0.1) |
| `sites.csv` | every input site: used or not, and why |
| `manifest.json` | `format: "ptmlink-links/1"`, ptmlink version and git commit, inputs with sha256, Kinase Library version and sha256, options (threshold, top-k, parity mode, r, …), counts, rows not used by reason, licence summary, timings |

**Note, 2026-12-22 (what shipped differs from the table above; the table is left as written).** Checked against the
released 0.1.0 and `feat/v0.2` (`docs/formats.md` is the authority for the formats):

- `source_db` is `kinase_library`, not `ptmlink:kinase_library` (owner change in v0.1; `edges.parquet`, and the name
  ptmweave's connector expects).
- `edges.parquet` has an eleventh column, `score_kind` (`percentile`, or `probability` when a calibration is applied),
  after ptmweave format v1's ten columns. The manifest names its writer `generator` (name, version, git commit), not `ptmlink`.
- `edges.parquet` has **one edge per (enzyme, site)**: the best link of the pair (manifest `edges.dedup_rule`); a kinase
  with several matrices has several rows in `links.parquet` and one edge. Kinases without a UniProt accession keep a null
  `enzyme_id` and have no edge (counted).
- The v0.2 links columns are `context_omnipath`, `context_omnipath_dc`, `context_string`, `context_string_dc` (raw and
  degree-corrected walk values per network), `gate` (true, false or null) and `probability`, not `context`,
  `context_degree_corrected`; all are optional and null, never zero, where they cannot be computed.
- A site on any numbered isoform, `ACC-1` included, is not used (`isoform_not_canonical`; v0.2.0, owner decision
  2026-12-22); v0.1.0 accepted `-1` and stripped it.

Which links are kept: `--min-percentile` (default none: keep all) and/or `--top-k` per site. The defaults are a
convenience, not a recommendation, and the manifest records them.

A JSON schema for `manifest.json` and for the links table lives in `schema/` and is checked in tests.

## 7. Interfaces

- **Rust library** `ptmlink`: `data::KinaseLibrary::open(path)`, `sites::read`, `score::score(&lib, &sites,
  &Options) -> Links`, `context::rwr`, `calibrate::fit / predict`, `io::write_bundle`. Errors via `thiserror`, never
  panics on user input.
- **CLI** (feature `cli`): `ptmlink fetch kinase-library`, `ptmlink inspect <sites>`, `ptmlink score`, `ptmlink
  context`, `ptmlink calibrate`, `ptmlink benchmark`, `ptmlink check <dir>` (validates a bundle against the schema and
  sha256s).
- **Python** (`ptmlink-py`, maturin, abi3-py311): `ptmlink.score(sites, sequences, library=None, **options) ->
  pandas.DataFrame` (or pyarrow Table), `ptmlink.fetch()`, `ptmlink.read(dir)`. Wheels for Linux (manylinux x86_64,
  aarch64), macOS (x86_64, arm64), Windows (x86_64).

## 8. Progress, logging, monitoring

As in ptmcurve: `tracing` for logs, a `Progress` trait in the library (`smooth_with_progress`-style
`score_with_progress`), the CLI shows spinners while loading and a bar with ETA over site chunks on a terminal,
nothing when not a terminal, `--progress json` for one JSON object per line, `--quiet`. Timings per stage go into the
manifest. The Python binding forwards progress to an optional callback and releases the GIL while scoring.

## 9. Verification

- **Unit and property tests** (proptest): window extraction and padding, encoding, gather-sum = naive one-hot dot
  product, percentile monotonicity, RWR rows sum to 1 and match a dense solve on small graphs, logistic fit matches a
  closed-form or reference implementation on synthetic data.
- **Parity (v0.1 gate)**: a CI job installs `kinase-library==1.8.0` in Python 3.12 (its pinned matplotlib 3.8.4 has
  no Python 3.13 wheel and its source build needs network hosts CI may not reach), generates reference scores,
  percentiles and ranks **with the batch route** (`PhosphoProteomics(..., pad=False, pp=False,
  drop_invalid_subs=True).score(values_only=True)` and `.percentile(values_only=True)`, as ptmweave calls it) for a
  fixed set of **invented** windows plus a sample of reference phosphoproteome windows into a temporary directory
  (never committed), and runs `cargo test --test parity` against them. Pass: the same set of dropped windows; log2
  scores exactly equal on every cell that is not half-way at the third decimal (section 4); at half-way cells the
  package's value and ptmlink's are both one of the two rounded neighbours, and the rate of equality is printed;
  percentiles of the package's own scores and ranks of the package's own scores and percentiles exactly equal, for every
  matrix. A second, informational check reports how often ptmlink's scores equal the package's stored reference
  file (about 98 %, and every difference is a half-way cell) and the end-to-end agreement. Any other mismatch is a
  finding to report, not a tolerance to widen.
- **Python binding tests** (pytest, Python 3.11 and 3.14) on invented data and a small fake library in the same file
  format with invented values.
- **Benchmark gate (v0.2)**: section 5.5 runs, reports are regenerated, and numbers in README and docs come from them.
- **What was not run** is listed in each release's notes.

## 10. Quality, release and docs

Mirror ptmcurve (Cargo workspace, edition 2024, MSRV in `Cargo.toml`, `cargo deny`, `git cliff`, Conventional Commits,
CI on Linux/macOS/Windows, release-triggered publish) and ptmweave (Zensical docs site, brand assets, community files,
release notes per version):

- CI: fmt, clippy (no features / default / all), tests on 3 OSes, docs with `-D warnings`, MSRV, cargo-deny, package
  dry-run, parity job, Python wheels build and pytest.
- Release on a published GitHub release `v<version>`: crates.io (`CARGO_REGISTRY_TOKEN`), PyPI via maturin-action and
  trusted publishing, Zenodo through the GitHub integration (`.zenodo.json`, `CITATION.cff` kept in step).
- Docs: docs.rs for the API; a Zensical site on GitHub Pages (`https://bibymaths.github.io/ptmlink/`) with quick start,
  method, data and licences, formats, Python guide, benchmark results, limitations, changelog.
- Brand: wordmark and favicon generated by `tools/build_brand.py` in the same style as ptmweave/ptmcurve.

## 11. Decisions recorded

| date | decision |
|---|---|
| 2026-12-21 | pynetphorest and pynetworkin retired; ptmlink + ptmweave replace them (owner). |
| 2026-12-21 | Name `ptmlink`; Rust core, CLI, Python bindings (owner). |
| 2026-12-21 | Kinase Library is the motif model; NetPhorest models not ported (owner). |
| 2026-12-21 | No Kinase Library data in the repository or packages; fetched by the user (licence). |
| 2026-12-21 | Parity target is `kinase-library`'s batch route (`PhosphoProteomics.score/.percentile`), not the per-site `Substrate` route (owner, after the measurement in section 4). |
| 2026-12-21 | Context from both OmniPath (via ptmweave) and STRING v12, as separate features (owner). |
| 2026-12-21 | Fitted calibration published as a separate CC BY-NC-SA 3.0 asset (GitHub release + Zenodo), never inside the BSD code or packages (owner). |
| open | Which curated-pair resources go into the published calibration, after checking each one's terms (owner, from the list the benchmark phase prepares). |
