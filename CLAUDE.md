# CLAUDE.md: ptmlink

ptmlink links each PTM site to the enzymes likely to modify it: Kinase Library motif scores (v0.1), then network
context, an expression gate and a calibrated probability (v0.2). Rust core, CLI, Python bindings. It depends on no
other ecosystem repository and none imports it: **chronosptm** (time series), **ptmcurve** (smoothing),
**ptmweave** (networks; the intended caller), **KinOpt / TFOpt** (weights), **phoskintime** (models),
**phoskintime-vis**, **phoskintime-models** share only identifiers and file formats.

Start with `docs/superpowers/specs/2026-12-21-ptmlink-design.md` (the authority) and
`docs/superpowers/plans/2026-12-21-ptmlink-implementation.md` (the task list).

## Hard rules
1. **No Kinase Library data in git, packages or binaries.** It is CC BY-NC-SA 3.0. No matrix, favorability,
   reference score, per-link score or percentile from it is committed, embedded, packaged or uploaded. Fixtures are
   **invented** and say so in `tests/fixtures/README.md`; the one exception is `tests/fixtures/ptmweave/`, verbatim
   copies of ecosystem rule files (no data) whose README row gives the sha256 that `tools/check_public_safe.py`
   verifies. `tools/check_public_safe.py` must pass.
2. **Write from the published method, verify by parity.** Read the `kinase-library` source to learn its conventions,
   never translate it line by line. Parity with `kinase-library==1.8.0` is a gate: a mismatch is a finding to report,
   never a tolerance to widen.
3. **Never invent** a format, column, version, licence, URL, number or citation. Check it against the source itself
   and say in the code or docs what was checked and when.
4. **Never drop silently.** Every unusable site, matrix, node or row is counted with its reason in the manifest.
   Missing context is null, never zero.
5. **No tuning on test data.** Defaults of context and calibration come from training folds, recorded with the fold.
6. **Network calls only in `src/fetch.rs`.** Tests run offline; live tests are `#[ignore]` (Rust) or `-m live`
   (Python).
7. **Say what was not run** in every PR description and release note.
8. **Git:** work on `feat/*` branches, Conventional Commits, push the branch and open PRs. Never push to `main`,
   never tag, publish or deploy, never rewrite published history. The owner merges and releases; give exact commands.
9. Never change other ecosystem repositories. Proposals for them go in `docs/INTEGRATION.md`.
10. Decisions marked **open** in the spec are the owner's: ask, or stop and report, rather than choose.

## Commands
`cargo fmt --all`; `cargo clippy --all-targets --all-features -- -D warnings`; `cargo test --all-features`;
`cargo test --release --test parity -- --include-ignored` (needs `PTMLINK_PARITY_DIR`, see `tools/parity/`);
`RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features`; `cargo deny check`;
`cd ptmlink-py && maturin develop && pytest -q`; `python3 tools/check_public_safe.py`;
`python3 tools/check_release.py`; `uv run --only-group docs zensical build --strict`.

## Where things are
`src/`: `data/` (Kinase Library reader, compact cache), `fetch.rs`, `ids.rs`, `sites.rs`, `seq.rs`, `window.rs`,
`score.rs`, `context.rs` (v0.2), `calibrate.rs` (v0.2), `io/` (bundle, manifest, schema), `progress.rs`,
`bin/ptmlink/`. `ptmlink-py/`: PyO3 bindings. `schema/`: JSON schemas. `tests/fixtures/`: invented data only.
`tools/`: checks, parity reference generator, brand. `benchmarks/`: harness, aggregate results, reports.
`docs/`: Zensical site; `docs/superpowers/`: spec, plan, kickstart.
