#!/usr/bin/env python3
"""Check that ptmlink's versions agree and that its schema copies are identical. Standard library only (Python 3.11+).

Usage: python3 tools/check_release.py [--strict-release] [--root DIR]. Exit 0 if no problem is found, 1 otherwise.
Warnings do not change the exit code; failures do. Adapted from ptmweave/tools/check_release.py (read-only reference).

Checks:
1. Versions agree. The reference is the `version` of the root Cargo.toml. Also compared: ptmlink-py/Cargo.toml, the
   effective version of ptmlink-py/pyproject.toml (a literal `version`, or, when `version` is listed in `dynamic`, the
   version of ptmlink-py/Cargo.toml that maturin reads), the `version:` key of CITATION.cff and the "version" key of
   .zenodo.json. A missing Cargo.toml or pyproject.toml is always a failure.
2. CHANGELOG.md. The first released heading "## [X.Y.Z] - YYYY-MM-DD" is read; "[Unreleased]" is allowed and ignored.
   A released heading newer than the crate version is a failure. When a heading for the crate version exists, it must
   be the first released heading. Without any heading for the crate version, the check warns: development is allowed.
3. Schema copies. When schema/ exists, every schema/*.json must have a byte-identical copy in
   ptmlink-py/python/ptmlink/schema/, and that directory must hold no other *.json. When schema/ is absent the check
   is skipped with a note, because the schemas arrive in task 4.1.

Missing release metadata is a warning by default: CITATION.cff `version:`, .zenodo.json itself or its "version" key,
and a CHANGELOG heading for the crate version. Task 7.3 creates them. With --strict-release (use it before tagging) each
of them is a failure, and CITATION.cff `date-released`, when present, must equal the CHANGELOG date of that version.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCHEMA_DIR = "schema"
PACKAGED_SCHEMA_DIR = "ptmlink-py/python/ptmlink/schema"
HEADING = re.compile(r"(?m)^## \[(\d+\.\d+\.\d+|Unreleased)\](?:\s+-\s+(\S+))?\s*$")


class ParseError(Exception):
    """A metadata file could not be parsed; the message names the file."""


def _toml(path: Path) -> dict:
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (tomllib.TOMLDecodeError, UnicodeDecodeError) as e:
        raise ParseError(f"{path} is not valid TOML: {e}") from e


def _semver(text: str) -> tuple[int, ...]:
    return tuple(int(x) for x in text.split("."))


def _cargo_version(path: Path, root: Path) -> str | None:
    """The [package].version of a Cargo.toml, following `version.workspace = true` to the root workspace."""
    package = _toml(path).get("package", {})
    version = package.get("version")
    if isinstance(version, dict) and version.get("workspace") is True:
        ws = _toml(root / "Cargo.toml")
        return ws.get("workspace", {}).get("package", {}).get("version")
    return version if isinstance(version, str) else None


def _cff_value(text: str, key: str) -> str | None:
    m = re.search(rf"(?m)^{key}:\s*['\"]?([^'\"\n]+?)['\"]?\s*$", text)
    return m.group(1).strip() if m else None


def check(root: Path, strict: bool) -> tuple[list[str], list[str], list[str]]:
    """Return (failures, warnings, notes) for the tree at `root`."""
    failures: list[str] = []
    warnings: list[str] = []
    notes: list[str] = []

    def missing_metadata(message: str) -> None:
        (failures if strict else warnings).append(message)

    # 1. Versions.
    root_cargo = root / "Cargo.toml"
    py_cargo = root / "ptmlink-py" / "Cargo.toml"
    pyproject = root / "ptmlink-py" / "pyproject.toml"
    for path in (root_cargo, py_cargo, pyproject):
        if not path.is_file():
            failures.append(f"{path.relative_to(root)} is missing")
    if failures:
        return failures, warnings, notes
    crate = _cargo_version(root_cargo, root)
    if crate is None:
        failures.append("Cargo.toml has no [package].version")
        return failures, warnings, notes
    versions: dict[str, str | None] = {
        "ptmlink-py/Cargo.toml": _cargo_version(py_cargo, root),
    }
    project = _toml(pyproject).get("project", {})
    if "version" in project:
        versions["ptmlink-py/pyproject.toml"] = project["version"]
    elif "version" in project.get("dynamic", []):
        versions["ptmlink-py/pyproject.toml"] = versions["ptmlink-py/Cargo.toml"]
        notes.append("ptmlink-py/pyproject.toml takes its version from ptmlink-py/Cargo.toml (dynamic)")
    else:
        failures.append("ptmlink-py/pyproject.toml declares neither version nor a dynamic version")
    for rel, value in versions.items():
        if value != crate:
            failures.append(f"{rel} has version {value!r}, Cargo.toml has {crate!r}")

    citation = root / "CITATION.cff"
    cff_version = _cff_value(citation.read_text(encoding="utf-8"), "version") if citation.is_file() else None
    if cff_version is None:
        missing_metadata("CITATION.cff has no version: key (task 7.3 adds it)")
    elif cff_version != crate:
        failures.append(f"CITATION.cff has version {cff_version!r}, Cargo.toml has {crate!r}")

    zenodo_path = root / ".zenodo.json"
    zenodo_version = None
    if not zenodo_path.is_file():
        missing_metadata(".zenodo.json is missing (task 7.3 creates it)")
    else:
        try:
            zenodo_doc = json.loads(zenodo_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, UnicodeDecodeError) as e:
            raise ParseError(f".zenodo.json is not valid JSON: {e}") from e
        zenodo_version = zenodo_doc.get("version") if isinstance(zenodo_doc, dict) else None
        if zenodo_version is None:
            missing_metadata(".zenodo.json has no version key (task 7.3 adds it)")
        elif zenodo_version != crate:
            failures.append(f".zenodo.json has version {zenodo_version!r}, Cargo.toml has {crate!r}")

    # 2. CHANGELOG.md: the first released heading.
    changelog = root / "CHANGELOG.md"
    heads = [(m.group(1), m.group(2)) for m in HEADING.finditer(changelog.read_text(encoding="utf-8"))]
    heads = [(v, d) for v, d in heads if v != "Unreleased"]
    crate_heads = [(v, d) for v, d in heads if v == crate]
    if heads and _semver(heads[0][0]) > _semver(crate):
        failures.append(f"CHANGELOG.md has released section [{heads[0][0]}], newer than the crate {crate!r}")
    elif heads and crate_heads and heads[0][0] != crate:
        failures.append(
            f"CHANGELOG.md: [{crate}] exists but the first released section is [{heads[0][0]}]; it must be the first"
        )
    elif not crate_heads:
        missing_metadata(f"CHANGELOG.md has no section '## [{crate}] - YYYY-MM-DD' yet (development is allowed)")
    else:
        date = crate_heads[0][1]
        try:
            dt.date.fromisoformat(date or "")
        except ValueError:
            failures.append(f"CHANGELOG.md: the date of [{crate}] is {date!r}, not YYYY-MM-DD")
        released = _cff_value(citation.read_text(encoding="utf-8"), "date-released") if citation.is_file() else None
        if released is not None and released != date:
            failures.append(f"CITATION.cff has date-released {released!r}, CHANGELOG.md {date!r}")

    # 2b. The wheel's licence file: ptmlink-py/LICENSE (maturin puts it in the wheel and sdist) is a copy of the root one.
    root_licence = root / "LICENSE"
    if root_licence.is_file():
        py_licence = root / "ptmlink-py" / "LICENSE"
        if not py_licence.is_file():
            failures.append("ptmlink-py/LICENSE is missing: it must be a copy of LICENSE")
        elif py_licence.read_bytes() != root_licence.read_bytes():
            failures.append("ptmlink-py/LICENSE differs from LICENSE")

    # 3. Schema copies.
    schema = root / SCHEMA_DIR
    if not schema.is_dir():
        notes.append(f"{SCHEMA_DIR}/ is absent: schema copy check skipped (schemas arrive in task 4.1)")
    else:
        packaged = root / PACKAGED_SCHEMA_DIR
        names = sorted(p.name for p in schema.glob("*.json"))
        if not packaged.is_dir():
            failures.append(f"{PACKAGED_SCHEMA_DIR}/ is missing: the packaged copy of {SCHEMA_DIR}/ is required")
        else:
            for name in names:
                copy = packaged / name
                if not copy.is_file():
                    failures.append(f"{PACKAGED_SCHEMA_DIR}/{name} is missing")
                elif copy.read_bytes() != (schema / name).read_bytes():
                    failures.append(f"{PACKAGED_SCHEMA_DIR}/{name} differs from {SCHEMA_DIR}/{name}")
            for copy in sorted(packaged.glob("*.json")):
                if copy.name not in names:
                    failures.append(f"{PACKAGED_SCHEMA_DIR}/{copy.name} has no counterpart in {SCHEMA_DIR}/")
    return failures, warnings, notes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check that ptmlink's versions agree and its schema copies match.")
    parser.add_argument("--strict-release", action="store_true", help="also require the release metadata (see docstring)")
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root (default: this repo)")
    args = parser.parse_args(argv)
    try:
        failures, warnings, notes = check(args.root.resolve(), args.strict_release)
    except ParseError as e:
        print(f"release check: FAIL: {e}")
        print("release check: 1 problem(s); nothing may be released")
        return 1
    for note in notes:
        print(f"release check: note: {note}")
    for warning in warnings:
        print(f"release check: warning: {warning}")
    for failure in failures:
        print(f"release check: FAIL: {failure}")
    if failures:
        print(f"release check: {len(failures)} problem(s); nothing may be released")
        return 1
    print(f"release check: ok ({len(warnings)} warning(s))")
    return 0


if __name__ == "__main__":
    sys.exit(main())
