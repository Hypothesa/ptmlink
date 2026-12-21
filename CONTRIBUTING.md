# Contributing

Thank you for helping. Bug reports, examples and code are all welcome. Please follow the
[Code of Conduct](CODE_OF_CONDUCT.md).

## Ground rules

* **No third-party data in the repository.** Kinase Library files are CC BY-NC-SA 3.0 and are fetched by each user.
  Fixtures are invented and listed in `tests/fixtures/README.md`. `python3 tools/check_public_safe.py` must pass.
* **Parity is a gate.** Scores, percentiles and ranks must equal `kinase-library` 1.8.0's (see `RELEASING.md`). Do not
  widen a tolerance to make it pass: a mismatch is a finding to report.
* **Never guess about data.** If a value, column or identifier cannot be read without assumptions, fail with an error
  that says what is missing. Nothing is dropped without being counted and reported.
* **No unverified claims.** Every column name, version boundary, licence and citation needs a source: a real file,
  the source's documentation, or the paper. Say in the code which one it was.
* **Small commits** with [Conventional Commit](https://www.conventionalcommits.org) messages (`feat:`, `fix:`,
  `docs:`, …). `git cliff` drafts the changelog from them.

## Development

The commands are listed in [CLAUDE.md](CLAUDE.md) (they are the same for people). In short:

```sh
cargo fmt --all
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo deny check
python3 tools/check_public_safe.py
```

The minimum supported Rust version (MSRV) is 1.85, set as `rust-version` in `Cargo.toml`. It is the lowest version
that edition 2024 allows. The dependencies so far (`pyo3` 0.30.1, `thiserror` 2.0.21, and with feature `parquet` the `parquet` and
`arrow-*` crates 59.3.3 with only the `arrow` and `snap` features; `ptmcurve` uses the same versions) declare 1.85
in their own manifests (`cargo info pyo3` and `cargo info parquet@59.3.3`, 2026-12-21), so none raises it. Verified with
`cargo +1.85 check --locked --all-targets --all-features -p ptmlink` (passed after adding the reader, 2026-12-21) and `cargo +1.85 check --locked -p ptmlink-py`.
The reason is extended here whenever a dependency raises the minimum; CI will check the MSRV build once it exists.

## Pull requests

* Keep each PR to one change. Include tests.
* Say how you verified any new column name, version boundary or citation, and what you did not run.
* CI must be green.
