# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `ptmlink::fetch` (task 1.4, feature `fetch`, enabled by `cli`): `fetch_kinase_library` reads the sdist URL and sha256 from PyPI's JSON API, streams the download with progress, checks the sha256 before extracting, extracts only `src/kinase_library/databases/` (no `..`, absolute paths or links; 1 GiB bound) into `<cache>/kinase-library/<version>/databases/` and writes `provenance.json` last; a complete extraction is reused without network unless `force`. `use_installed` takes an installed package with no network and writes nothing. It is the only module that uses the network. New optional dependencies `ureq` (rustls), `flate2`, `tar`, `serde_json`; `deny.toml` also allows ISC, MIT-0 and CDLA-Permissive-2.0 (rustls and its CA list); MSRV still 1.85.
- `ptmlink::data::cache` (task 1.3): `Cache::compile` converts the Kinase Library into `f64` position-major, residue, kinase-contiguous arrays (fixed 23-residue internal order), kinase metadata, favorability and per-kinase sorted `f64` reference scores; versioned little-endian file with trailing SHA-256, keyed by a digest of the source files; `load_or_build` rebuilds (and reports why) on a changed source, other format version, truncated or corrupt file. Cache folder: `PTMLINK_CACHE` or the platform cache folder. New dependency: `sha2`.
- `ptmlink::data` (task 1.2): `KinaseLibrary::open` (databases folder, installed package or sdist root) reads per-kinase log2 matrices (positions and residue columns from the headers, any order), `st_favorability`, `kinome_information` and, with feature `parquet`, the scored reference by column. `DataError` names file, line and column. New dependencies: `thiserror`, optional `parquet` (snap only) and `arrow-*`; MSRV still 1.85.

### Fixed

- `ptmlink::data::cache` (phase 1 review I3): nothing is left out silently. `Cache::warnings()` lists, with reasons and stored in the cache file, kinome rows without a matrix and reference columns with no matrix or of a type other than float64 (`ReferenceScores::skipped_columns`); a `MATRIX_NAME` that appears twice in a family's kinome table is an error. Cache format version 4.
- `ptmlink::data::cache` (phase 1 review I4): `KinaseMeta` keeps `subtype`, `uniprot_entry_name`, `pdb_id`, `kl_library`, `dual_specificity` and `display_name` from the kinome table, so later phases need no second read of the TSV. Cache format version 3.
- `ptmlink::data::cache` (phase 1 review I1): matrix cells are stored as `f64`, not `f32`; `f32` changed the 4-decimal rounded score in about 1 of 7 000 real (site, kinase) pairs and so could not pass the parity gate. Cache format version 2. Spec 5.1 records the ruling (measured 2026-12-21).
- `tools/check_public_safe.py` (phase 0 review): scans archive members (gzip, bz2, xz, zip, tar, nested) and the raw bytes of binary files for the matrix header; flags archives and data containers outside `tests/fixtures/` by extension whatever their size; also flags the 23 column names in any order outside fixtures (the real-order header is forbidden everywhere); `--history` scans `git log -p --all` and every committed file name; the README "invented" test is a whole-word match in the last cell.
- `tools/check_release.py`: a malformed `.zenodo.json` or TOML file is a `release check: FAIL` line naming the file, not a traceback.
- Workspace `default-members` now include `ptmlink-py`, so root-level clippy, test and doc cover the bindings; `ptmlink-py` sets `doc = false` (it shares the lib name `ptmlink`).
- CI: new `tools` job (`check_release.py`, `pytest tools/tests` on 3.11 and 3.14 via uvx with pyarrow, numpy, pandas); the public-safe job fetches full history and runs `--history`; `actions/checkout` and `astral-sh/setup-uv` pinned to the commit SHAs ptmweave uses; package and publish dry run use `-p ptmlink`.

### Added

- Design, implementation plan, contribution and community files.
- Cargo workspace: library crate `ptmlink` (features `cli`, `parquet`) and PyO3 bindings `ptmlink-py` (abi3-py311); MSRV 1.85.
- CI workflow: fmt, clippy matrix, tests on Linux/macOS/Windows, docs with `-D warnings`, MSRV read from `Cargo.toml`, cargo-deny, package and `cargo publish --dry-run`, Python 3.11 and 3.14 bindings, public-safe check. Parity job deliberately commented out until task 3.4.
- `tools/check_release.py`: checks that the versions agree across `Cargo.toml`, `ptmlink-py/Cargo.toml`, `ptmlink-py/pyproject.toml` (dynamic or literal), `CITATION.cff` and `.zenodo.json`, that the first released CHANGELOG heading matches the crate, and that the packaged schema copies are identical; `--strict-release` makes missing release metadata a failure. Tested on temporary trees.
- `tools/check_public_safe.py`: fails on data files over 8 KB outside `tests/fixtures/`, on the Kinase Library matrix header line in any text file, and on fixtures without a README row that says "invented"; tested on temporary trees.
- Brand: `tools/build_brand.py` (standard library, `--out`, `--no-rasters`) writes `docs/assets/brand/` (logo, favicon, wordmark light and dark, and with Inkscape the PNG, social-card and ICO rasters); navy and copper frame shared with the PhosKinTime projects, violet accent for ptmlink. Used by the README header and the docs site logo and favicon; `tools/tests/test_build_brand.py` checks the SVGs parse.
- Zensical documentation skeleton: `zensical.toml`, pages for the site with placeholder text naming the task that writes each, `docs/stylesheets/brand.css`, a root `pyproject.toml` holding only the `docs` dependency group (not a package) and `uv.lock`, and the GitHub Pages deploy workflow; `docs/superpowers/` is excluded from the site.
- Invented fake Kinase Library fixture `tests/fixtures/fake_kl/` (3 Ser/Thr and 2 Tyr matrices, favorability, kinome table, densitometry, 400 + 120 reference sites with scored parquet computed from the invented matrices) from the seeded generator `tests/fixtures/make_fake_kl.py`; residue column order is shuffled per file; `tools/tests/test_make_fake_kl.py` checks determinism, that the committed files are current, and score consistency.
