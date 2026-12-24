#!/usr/bin/env python3
"""Check the file list of the crate that `cargo package` would publish. Standard library only (Python 3.11+).

Usage: cargo package --locked --list -p ptmlink | python3 tools/check_package.py -
       python3 tools/check_package.py LIST_FILE
Exit 0 if the list has no problem, 1 otherwise (each problem is printed with the path it concerns).

The crate ships to crates.io, so it must hold code, the JSON Schemas, the documentation that the code reads and the
invented test fixtures, and nothing else. Checked:
1. the required files are present (Cargo.toml, README, licences, CITATION.cff, CHANGELOG, the schemas, src/lib.rs);
2. no development directory is packaged (docs/, tools/, benchmarks/, site/, .github/, .superpowers/, .cache/, .venv/,
   target/, ptmlink-py/): these are excluded by Cargo.toml `exclude`;
3. no path has a component named like the Kinase Library's data folder (kinase_library, kinase-library, databases);
4. data containers (parquet, archives, spreadsheets, databases, pickles) appear only as invented .parquet fixtures
   under tests/fixtures/fake_kl/;
5. tests/fixtures/ holds only the folders its README describes (fake_kl/, seq/, sites/, networks/, calibration/), its
   README and its generators;
6. no calibration file: nothing named calibration*.json except `schema/calibration.schema.json` (the schema that
   describes the file). A fitted calibration is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from its curated
   pairs' licences, so it is released separately and is never inside the BSD crate (spec section 5.4).

Rules 4 and 5 are about names only; the content of the fixtures is checked by tools/check_public_safe.py (in git).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path, PurePosixPath

REQUIRED = (
    "Cargo.toml",
    "README.md",
    "LICENSE",
    "DATA_LICENSE.md",
    "CITATION.cff",
    "CHANGELOG.md",
    "schema/manifest.schema.json",
    "schema/links.schema.json",
    "schema/edges.schema.json",
    "schema/calibration.schema.json",
    "src/lib.rs",
)
EXCLUDED_DIRS = (
    "docs/",
    "tools/",
    "benchmarks/",
    "site/",
    ".github/",
    ".superpowers/",
    ".cache/",
    ".venv/",
    "target/",
    "ptmlink-py/",
)
KINASE_LIBRARY_NAMES = {"kinase_library", "kinase-library", "databases"}
DATA_CONTAINERS = (
    ".parquet", ".gz", ".tgz", ".bz2", ".xz", ".zip", ".tar", ".7z", ".xlsx", ".feather", ".arrow", ".h5", ".hdf5",
    ".sqlite", ".db", ".pkl", ".pickle",
)
FIXTURE_ROOT = "tests/fixtures/"
FIXTURE_ALLOWED = (
    "tests/fixtures/README.md",
    "tests/fixtures/make_fake_kl.py",
    "tests/fixtures/make_fake_networks.py",
    "tests/fixtures/make_calibration_fixtures.py",
    "tests/fixtures/fake_kl/",
    "tests/fixtures/seq/",
    "tests/fixtures/sites/",
    "tests/fixtures/networks/",
    "tests/fixtures/calibration/",
)
# Verbatim copies of ecosystem rule files (no data), by exact path; tools/check_public_safe.py (rule 5b) checks their
# sha256 against tests/fixtures/README.md. Any other file under tests/fixtures/ptmweave/ is refused.
FIXTURE_COPIES = (
    "tests/fixtures/ptmweave/id-rules-v1.json",
    "tests/fixtures/ptmweave/LICENSE",
)
# Invented parquet files: the fake library's scored tables and the invented ptmweave network folders.
INVENTED_PARQUET = ("tests/fixtures/fake_kl/", "tests/fixtures/networks/")
CALIBRATION_SCHEMA = "schema/calibration.schema.json"


CALIBRATION_FORMAT = "ptmlink-calibration/1"


def is_fitted_calibration(root: Path | None, path: str) -> bool:
    """True when the packaged .json file `path` (read from `root`, when it exists there) is a fitted calibration."""
    if root is None:
        return False
    try:
        doc = json.loads((root / path).read_bytes())
    except (OSError, ValueError):
        return False
    return isinstance(doc, dict) and doc.get("format") == CALIBRATION_FORMAT


def check_package(paths: list[str], root: Path | None = None) -> list[str]:
    """Return the problems found in the list of packaged paths (empty when it is clean)."""
    problems: list[str] = []
    listed = {p.strip() for p in paths if p.strip()}
    for name in REQUIRED:
        if name not in listed:
            problems.append(f"required file is not packaged: {name}")
    for path in sorted(listed):
        if path.startswith(EXCLUDED_DIRS):
            problems.append(f"development file is packaged (add it to Cargo.toml exclude): {path}")
        parts = PurePosixPath(path).parts
        if any(part in KINASE_LIBRARY_NAMES for part in parts):
            problems.append(f"Kinase Library data folder name in the package: {path}")
        suffix = PurePosixPath(path).suffix.lower()
        if suffix in DATA_CONTAINERS:
            invented_parquet = path.startswith(INVENTED_PARQUET) and suffix == ".parquet"
            if not invented_parquet:
                problems.append(f"data container in the package: {path}")
        name = PurePosixPath(path).name.lower()
        if name.startswith("calibration") and name.endswith(".json") and path != CALIBRATION_SCHEMA:
            problems.append(f"calibration file in the package (a fitted calibration is never inside the crate): {path}")
        if name.endswith(".json") and not path.startswith(FIXTURE_ROOT) and is_fitted_calibration(root, path):
            problems.append(f"fitted calibration ({CALIBRATION_FORMAT}) under another name in the package: {path}")
        if path.startswith(FIXTURE_ROOT) and not path.startswith(FIXTURE_ALLOWED) and path not in FIXTURE_COPIES:
            problems.append(f"fixture outside the folders its README describes: {path}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check the file list of the crate that cargo would package.")
    parser.add_argument("source", help="a file of paths, one per line, or - for standard input")
    parser.add_argument("--root", type=Path, default=Path("."), help="where the listed files are (default: the current folder); .json files are read from it")
    args = parser.parse_args(argv)
    text = sys.stdin.read() if args.source == "-" else open(args.source, encoding="utf-8").read()
    problems = check_package(text.splitlines(), args.root)
    for problem in problems:
        print(f"package check: FAIL: {problem}")
    if problems:
        print(f"package check: {len(problems)} problem(s)")
        return 1
    print(f"package check: ok ({len(text.split())} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
