# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Design, implementation plan, contribution and community files.
- Cargo workspace: library crate `ptmlink` (features `cli`, `parquet`) and PyO3 bindings `ptmlink-py` (abi3-py311); MSRV 1.85.
- CI workflow: fmt, clippy matrix, tests on Linux/macOS/Windows, docs with `-D warnings`, MSRV read from `Cargo.toml`, cargo-deny, package and `cargo publish --dry-run`, Python 3.11 and 3.14 bindings, public-safe check. Parity job deliberately commented out until task 3.4.
- `tools/check_public_safe.py`: fails on data files over 8 KB outside `tests/fixtures/`, on the Kinase Library matrix header line in any text file, and on fixtures without a README row that says "invented"; tested on temporary trees.
