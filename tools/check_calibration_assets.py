#!/usr/bin/env python3
"""Check the three assets of a published calibration against the pin table in src/fetch.rs. Standard library only.

Usage: python3 tools/check_calibration_assets.py DIR VERSION [--source src/fetch.rs]
  DIR      a folder holding calibration-<VERSION>.json, LICENSE-calibration.txt and ATTRIBUTION-calibration.md
  VERSION  the release version without the leading v (0.2.0)

This is the read-only post-publication check of `.github/workflows/calibration-assets.yml`. It reads files only. It
fails (exit 1, every problem printed) when an asset is missing or empty, when the sha256 of `calibration-<VERSION>.json` is
not the one pinned for VERSION in `CALIBRATION_PINS` (an unpinned VERSION is a failure), when the licence block does not
name CC BY-NC-SA 3.0, or when the licence and attribution files lack the licence URL and the Kinase Library DOIs the
calibration lists. The binary check (`ptmlink fetch calibration --from-file`) is a separate step of the workflow.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

LICENCE = "CC BY-NC-SA 3.0"
LEGALCODE_URL = "https://creativecommons.org/licenses/by-nc-sa/3.0/legalcode"
TABLE = re.compile(r"pub const CALIBRATION_PINS:\s*&\[\(&str,\s*&str\)\]\s*=\s*&\[(.*?)\];", re.S)
ENTRY = re.compile(r'\(\s*"([^"]*)"\s*,\s*"([^"]*)"\s*\)')


def parse_pin_table(source: str) -> dict[str, str]:
    """The `(version, sha256)` entries of `CALIBRATION_PINS` in the text of src/fetch.rs. Raises ValueError if the
    constant is not found, so a rename of the table cannot make the check pass by finding nothing."""
    m = TABLE.search(source)
    if m is None:
        raise ValueError("CALIBRATION_PINS is not in the source (renamed or reformatted?)")
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return {v: h for v, h in ENTRY.findall(body)}


def asset_names(version: str) -> tuple[str, str, str]:
    return f"calibration-{version}.json", "LICENSE-calibration.txt", "ATTRIBUTION-calibration.md"


def check_assets(directory: Path, version: str, pins: dict[str, str]) -> list[str]:
    problems: list[str] = []
    cal_name, lic_name, att_name = asset_names(version)
    for name in (cal_name, lic_name, att_name):
        p = directory / name
        if not p.is_file():
            problems.append(f"asset is missing: {name}")
        elif p.stat().st_size == 0:
            problems.append(f"asset is empty: {name}")
    if problems:
        return problems
    data = (directory / cal_name).read_bytes()
    actual = hashlib.sha256(data).hexdigest()
    pinned = pins.get(version)
    if pinned is None:
        problems.append(f"{version} is not pinned in CALIBRATION_PINS (sha256 of the asset is {actual})")
    elif pinned != actual:
        problems.append(f"sha256 of {cal_name} is {actual}, the pinned one is {pinned}")
    try:
        doc = json.loads(data)
    except ValueError as e:
        return problems + [f"{cal_name} is not JSON: {e}"]
    lic = doc.get("licence") if isinstance(doc, dict) else None
    if not isinstance(lic, dict) or lic.get("licence") != LICENCE:
        problems.append(f"the licence block of {cal_name} does not name {LICENCE}")
        return problems
    if doc.get("generator", {}).get("version") != version:
        problems.append(f"generator.version is {doc.get('generator', {}).get('version')!r}, the release is {version!r}")
    licence_text = (directory / lic_name).read_text(encoding="utf-8")
    if LICENCE not in licence_text or LEGALCODE_URL not in licence_text:
        problems.append(f"{lic_name} does not name {LICENCE} and {LEGALCODE_URL}")
    attribution = (directory / att_name).read_text(encoding="utf-8")
    dois = [c.get("doi") for c in lic.get("attribution", {}).get("citations", [])]
    if len(dois) < 2:
        problems.append(f"the licence block of {cal_name} lists fewer than two Kinase Library citations")
    problems += [f"{att_name} lacks the DOI {d}" for d in dois if not d or d not in attribution]
    unknown = [str(r.get("source_db")) for r in lic.get("curated_resources", []) if r.get("licence_unknown")]
    if unknown:
        problems.append(f"{cal_name} has curated resources with an unknown licence ({', '.join(unknown)}): resolve it before release")
    if lic.get("no_redistribution") is True:
        problems.append(f"the licence block of {cal_name} says no_redistribution: a release asset must not")
    for r in lic.get("curated_resources", []):
        if r.get("source_db") and str(r["source_db"]) not in attribution:
            problems.append(f"{att_name} does not mention the curated resource {r['source_db']}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check the assets of a published calibration against the pin table.")
    parser.add_argument("directory", type=Path)
    parser.add_argument("version")
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1] / "src" / "fetch.rs")
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+(?:[-+.][0-9A-Za-z.-]+)?", args.version):
        print(f"calibration assets: FAIL: {args.version!r} is not a version (give 0.2.0, not v0.2.0)")
        return 1
    try:
        pins = parse_pin_table(args.source.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        print(f"calibration assets: FAIL: {e}")
        return 1
    problems = check_assets(args.directory, args.version, pins)
    for p in problems:
        print(f"calibration assets: FAIL: {p}")
    if problems:
        return 1
    print(f"calibration assets: ok ({args.version}: sha256 matches the pin, licence and attribution present)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
