# ptmlink implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: use `superpowers:subagent-driven-development` (or
> `superpowers:executing-plans` when working inline) to work this plan task by task. Every task is test-first
> (`superpowers:test-driven-development`), and nothing is called done before `superpowers:verification-before-completion`.

**Goal:** ship ptmlink v0.1.0 (Kinase Library motif engine with exact parity, CLI, Python bindings, docs) and then
v0.2.0 (network context, expression gate, calibration, benchmark), at the quality of ptmcurve and ptmweave.

**Spec:** [`docs/superpowers/specs/2026-12-21-ptmlink-design.md`](../specs/2026-12-21-ptmlink-design.md). Read it
first; it is the authority. Where this plan and the spec differ, the spec wins and the difference is reported.

**Reference repositories** (read-only; clone next to this one): `bibymaths/ptmcurve` (Rust conventions, CI, publish,
progress, docs), `bibymaths/ptmweave` (identifiers, format v1, licence handling, Zensical docs, brand, community
files, `tools/check_public_safe.py`, `tools/check_release.py`).

**Branches:** `feat/v0.1` from `main` for phases 0–7, one commit per task, one PR to `main` at the end of phase 7.
`feat/v0.2` from `feat/v0.1` for phases 8–11, one PR at the end (based on `feat/v0.1` until that is merged, then
rebased onto `main`). The owner reviews, merges and tags; the agent never pushes to `main`, tags or publishes.

**Every task ends with** `cargo fmt --all --check`, `cargo clippy --all-targets --all-features -- -D warnings`,
`cargo test --all-features` (and the Python tests once phase 6 exists) green, then a Conventional Commit.

---

## Phase 0: scaffold

- [x] **0.1 Workspace.** `Cargo.toml` workspace with members `.` (crate `ptmlink`, lib + bin `ptmlink` behind feature
  `cli`) and `ptmlink-py` (cdylib, PyO3, `abi3-py311`). Edition 2024; set `rust-version` to the lowest version the
  chosen dependencies allow and state why in CONTRIBUTING (as ptmcurve does). Features: `default = ["parquet"]`,
  `cli`, `parquet`. `[profile.release] codegen-units = 1, lto = "thin"`. Empty `src/lib.rs` with crate docs; a
  smoke test.
- [x] **0.2 CI** `.github/workflows/ci.yml`, adapted from ptmcurve: fmt, clippy matrix, test on Linux/macOS/Windows,
  docs (`RUSTDOCFLAGS=-D warnings`), MSRV, cargo-deny (`deny.toml` is already in the repo), `cargo publish
  --dry-run`, plus `python` job (maturin develop + pytest on 3.11 and 3.14) and `public-safe` job
  (`python3 tools/check_public_safe.py`). Path filters as in ptmcurve.
- [x] **0.3 `tools/check_public_safe.py`**, adapted from ptmweave: fails if any file outside `tests/fixtures/` looks
  like data (tsv/csv/parquet/xlsx above a few KB), if any file contains a Kinase Library matrix header line
  (`\tP\tG\tA\tC\tS\tT\tV\tI\tL\tM\tF\tY\tW\tH\tK\tR\tQ\tN\tD\tE\ts\tt\ty`), or if a fixture lacks a README row saying it is
  invented. Test it on a temporary tree.
- [x] **0.4 `tools/check_release.py`**: versions agree across `Cargo.toml`, `ptmlink-py/pyproject.toml`,
  `CITATION.cff`, `.zenodo.json`, CHANGELOG heading; schema copies identical.
- [x] **0.5 Docs skeleton**: `zensical.toml` and `docs/` pages (index, quickstart, method, data-and-licences,
  formats, python, benchmarks, limitations, changelog) with headings and TODO-free placeholder text that says what
  is not written yet; `docs-deploy.yml` from ptmweave. `uv run --only-group docs zensical build --strict` passes.
- [x] **0.6 Brand**: `tools/build_brand.py` adapted from ptmweave/ptmcurve (wordmark light/dark, favicon) in
  `docs/assets/brand/`; README header uses them.

## Phase 1: Kinase Library data

- [x] **1.1 Fake library fixture.** `tests/fixtures/fake_kl/` in the sdist's layout with 3 invented Ser/Thr and 2
  invented Tyr matrices (random values, seeded generator script `tests/fixtures/make_fake_kl.py` committed), an
  invented `st_favorability.tsv`, `kinome_information.tsv` with invented names and real-looking but fake accessions
  (`Q0FAK1` …), and small scored-reference parquet files. README row: invented. All later unit tests use it.
- [x] **1.2 Reader** `src/data/`: parse matrices (positions and residue columns read from headers, any order),
  favorability, kinome table, scored reference; errors name the file, line and column. Tests on the fake library
  and on malformed copies.
- [x] **1.3 Compact cache**: convert to `f64` position-major (ruling in spec 5.1: `f32` breaks 4-decimal parity), kinase-contiguous arrays and sorted reference scores;
  store under the cache dir keyed by the source sha256 with a small header (format version, shapes, sha256); load
  with a check. Test round trip and invalidation.
- [x] **1.4 `fetch`**: PyPI JSON API → sdist URL and sha256 for the requested version (default 1.8.0), stream
  download with progress, verify sha256, extract `databases/` only, write `provenance.json`. `--from-installed`.
  Network code only in `src/fetch.rs`; unit tests use a local HTTP stub or a file URL; a `#[ignore]` live test.

## Phase 2: sites and sequences

- [x] **2.1 Identifiers**: parse and print ptmweave ids (`P04637-S-15-phospho`), accessions, isoform handling exactly
  as ptmweave `docs/identifiers.md` (canonical only; `-1` accepted). Property tests.
- [x] **2.2 Sequences**: FASTA reader (UniProt headers) and ptmweave mapping-table reader.
- [x] **2.3 Sites table**: CSV/TSV/parquet with the three accepted shapes (spec 6); every unusable row gets a reason
  (ptmweave's wording where the same case exists).
- [x] **2.4 Windows**: 15-mer extraction with `_` padding, validation of the acceptor, residue-index encoding (`u8`,
  23 symbols + pad + invalid). Tests against hand-worked examples.

## Phase 3: scoring

- [x] **3.1 Gather-sum scorer** with a naive one-hot reference implementation in tests (proptest: equal to 1e-6 on
  random windows and matrices); S/T favorability term; batch over sites with rayon; deterministic output order.
- [x] **3.2 Percentile and ranks**: `partition_point` on sorted reference; parity rounding mode reproducing the
  **batch route** (spec 4): `round(round(dot, 3) + log2(st_fav), 3)` with numpy's ties-to-even rule, percentile
  rounded to 2; ranks `min` method by percentile and by score. Unit tests for half-way values.
- [x] **3.3 Selection**: `min_percentile`, `top_k`, streaming writer for large inputs; memory test on 10^5 invented
  sites.
- [x] **3.4 Parity gate.** `tools/parity/make_reference.py` (run in Python 3.12 with `kinase-library==1.8.0`, batch
  route as in spec 9): scores, percentiles, ranks and dropped windows for (a) 2 000 invented windows (seeded) and
  (b) 2 000 windows sampled from the package's own reference phosphoproteome, written to `$PTMLINK_PARITY_DIR`
  (outside the repo), plus the informational agreement with the stored reference file. `tests/parity.rs`
  is `#[ignore]` unless `PTMLINK_PARITY_DIR` is set. CI job `parity`: setup-python 3.12, pip install, fetch, make
  reference, `cargo test --release --test parity -- --include-ignored`. Pass criteria: spec 9 (half-way cells
  classified, everything else exact). Settle every open point of spec 4 here and record the answer in
  `docs/method.md`.
- [x] **3.5 Speed**: criterion bench `benches/score.rs` (invented library of realistic size: 311 × 9 × 23 and
  93 × 10 × 23, 10^4–10^6 sites); record sites/s in `benchmarks/reports/SPEED.md` with machine details. Compare with
  `kinase-library` on the same windows in the parity job (time only, reported, not gated).

## Phase 4: outputs, manifest, progress

- [x] **4.1 Bundle writer**: `links.parquet`/`.csv`, `edges.parquet` (ptmweave format v1 edge columns), `sites.csv`,
  `manifest.json` (spec 6). JSON schemas in `schema/` (and a packaged copy, checked identical by
  `check_release.py`). Schema tests.
- [x] **4.2 `check`**: validate a bundle (schema, sha256s, counts consistent).
- [x] **4.3 Progress**: `Progress` trait, terminal bars/spinners, `--progress json`, `--quiet`; timings per stage in
  the manifest. Port the design of ptmcurve `src/progress.rs`.

## Phase 5: CLI

- [x] **5.1** `ptmlink fetch | inspect | score | check` with clap, `--help` text with examples, exit codes, errors
  that say what to do. `inspect` prints what the input contains and what would be dropped and why.
- [x] **5.2** CLI integration tests (assert_cmd) on the fake library; snapshot of `--help`.

## Phase 6: Python bindings

- [x] **6.1** `ptmlink-py` with maturin: `score`, `fetch`, `read`, `check`; inputs as pandas/pyarrow or paths;
  output a pyarrow Table (pandas via `.to_pandas()`); GIL released during scoring; progress callback.
- [x] **6.2** pytest suite on the fake library (Python 3.11 and 3.14); type stubs (`.pyi`) and docstrings.
- [x] **6.3** Wheels workflow (maturin-action; Linux x86_64/aarch64 manylinux, macOS x86_64/arm64, Windows x86_64),
  built in CI on every PR touching `ptmlink-py/` or `src/`, published only by the release workflow.

## Phase 7: docs, release preparation v0.1.0

- [x] **7.1** Docs pages written: quick start (CLI and Python), method (the score, percentile, parity results),
  data and licences (what is fetched, CC BY-NC-SA consequences), formats (links, edges, manifest, sites), limitations
  (sequence only, no cell context in v0.1), changelog. README: what, status, install, 10-line example, ecosystem
  table, licence, citation. Every number in docs comes from a report in `benchmarks/reports/`.
- [x] **7.2** `docs/INTEGRATION.md`: proposal for ptmweave's `kinase_library` connector to call `ptmlink.score`
  instead of the `kinase-library` package (removing its Python ≤ 3.13 limit), with the column mapping. Proposal only.
- [x] **7.3** Release files: `CHANGELOG.md` 0.1.0 section, `release-notes/v0.1.0.md` (what was run, what was not),
  `CITATION.cff`/`.zenodo.json` version, `RELEASING.md` (adapted from ptmcurve: checks, parity gate mandatory),
  `publish.yml` (crates.io on published release, tag = version check) and `release.yml` for PyPI wheels via trusted
  publishing. `python3 tools/check_release.py` passes.
- [ ] **7.4** Push `feat/v0.1`, open the PR with a summary, the verification evidence (command output), what was
  not run, and the exact commands for the owner to tag and release. **Stop here for v0.1 review**, then continue with
  phase 8 on `feat/v0.2` while the PR is open.

## Phase 8: network context

- [x] **8.1** Network readers: ptmweave format v1 directory (`protein-protein` edges, OmniPath) and STRING v12
  native files (links + aliases; names and columns checked against the STRING download page and real headers, mapping
  to UniProt with unmapped/ambiguous ids counted); generic edge list. CSR sparse matrix, column normalisation,
  isolated nodes counted. Invented fixtures in both layouts.
- [x] **8.2** RWR by power iteration, parallel over kinases; tests against a dense linear solve on small random graphs
  (equal to 1e-9) and invariants (probabilities sum to 1, restart = 1 gives the indicator).
- [x] **8.3** Degree-corrected context; null for missing nodes, counted per network; both networks in one run
  (`--omnipath <dir> --string-links <f> --string-aliases <f>`), columns per spec 5.2; `ptmlink context` CLI and Python
  function.
- [x] **8.4** Speed on an invented graph of 2·10^4 nodes and 5·10^5 edges; report.

## Phase 9: gate and calibration

- [x] **9.1** Expression table reader; gate flag on links.
- [x] **9.2** Logistic regression (IRLS with L2), tests against a closed form / reference values computed in the test
  from first principles; grouped k-fold by kinase and by substrate protein; optional isotonic step chosen on folds.
- [x] **9.3** `calibration.json` (coefficients, features, folds, metrics, matrix and network versions, input
  sha256s, licence block); `ptmlink calibrate` and `score --calibration`, which refuses mismatched versions or
  features; probability column; `edges.parquet` score becomes the probability.
- [x] **9.4** `ptmlink fetch calibration` (pinned sha256, in `src/fetch.rs`), and a release workflow step that
  attaches `calibration.json` + its `LICENSE` (CC BY-NC-SA 3.0) and attribution file as release assets. It is never
  packaged in the crate or wheels; `check_public_safe.py` and a packaging test prove it.

## Phase 10: benchmark

- [x] **10.1** `benchmarks/harness/` binary: inputs = ptmlink links, curated pairs (ptmweave edges with
  `evidence_class = curated`), both networks, expression; optional pynetworkin TSV mapped to site ids. Arms: motif;
  motif + OmniPath; motif + STRING; motif + both; + gate; pynetworkin. Metrics as spec 5.5. Also write
  `benchmarks/reports/CURATED_SOURCES.md`: each curated-pair resource used, its licence and whether its terms allow a
  derived model to be redistributed (with the source of that statement), for the owner's open decision. Outputs JSON + log per run in
  `benchmarks/results/` (aggregates only) and Markdown in `benchmarks/reports/`.
- [x] **10.2** Run it on at least one real public dataset the owner names (ask if none is named; otherwise use the
  curated pairs alone). Report honestly, including arms that do not help.

## Phase 11: docs, release preparation v0.2.0

- [x] **11.1** Docs for context, gate, calibration, benchmark results and their limits (closed-world negatives, study
  bias of curated pairs, hubs).
- [x] **11.2** Update `docs/INTEGRATION.md` (ptmweave can pass its `protein-protein` edges for context).
- [ ] **11.3** CHANGELOG 0.2.0, release notes, versions; push `feat/v0.2`, open the PR with evidence and the release
  commands. Stop.
  *Status 2026-12-22 (left unticked on purpose): done are the version bump to 0.2.0, the dated CHANGELOG section, the
  descriptions and `--help`, `release-notes/v0.2.0.md`, `RELEASING.md`, the local gates and the push of `feat/v0.2`. Not done:
  the pull request (and so CI on GitHub), the merge, the tag, the release and every publication: they are the owner's.*

---

## Definition of done (both milestones)

- All tasks ticked, CI green on all jobs including parity, `check_public_safe.py` and `check_release.py` pass.
- `cargo doc` and the docs site build with no warnings; every public item documented.
- No Kinase Library data or derived per-link values anywhere in git history (`git log -p | grep` for the matrix
  header returns nothing).
- Release notes list what was run and what was not.
