#!/usr/bin/env python3
"""Check the Python distributions (wheels and sdist) of ptmlink-py. Standard library only (Python 3.11+).

Usage: python3 tools/check_dist.py dist/*.whl dist/*.tar.gz
Exit 0 if nothing is wrong, 1 otherwise (each problem is printed with the distribution and the path).

A fitted `calibration.json` is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from its curated pairs' licences,
so it is released as a separate asset and is never inside a wheel or the sdist (spec section 5.4). A distribution that
holds a file named calibration*.json fails, except the schema that describes it (`.../schema/calibration.schema.json`).
This is a check of names, like the greps of `.github/workflows/wheels.yml`, which stay in place.
"""
from __future__ import annotations

import argparse
import json
import sys
import tarfile
import zipfile
from pathlib import Path, PurePosixPath

SCHEMA_NAME = "calibration.schema.json"


def members(path: Path) -> list[str]:
    """The file names inside a wheel (zip) or an sdist (tar.gz)."""
    if path.suffix == ".whl" or zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as zf:
            return zf.namelist()
    with tarfile.open(path) as tf:
        return [m.name for m in tf.getmembers() if m.isfile()]


def is_calibration_file(name: str) -> bool:
    p = PurePosixPath(name)
    low = p.name.lower()
    if not (low.startswith("calibration") and low.endswith(".json")):
        return False
    # the schema, in a `schema/` folder of the package (or of the repository copy inside the sdist)
    return not (p.name == SCHEMA_NAME and p.parent.name == "schema")


CALIBRATION_FORMAT = "ptmlink-calibration/1"


def calibration_by_content(path: Path, name: str) -> bool:
    """True when the .json member `name` of the distribution is a fitted calibration under another name."""
    try:
        if path.suffix == ".whl" or zipfile.is_zipfile(path):
            with zipfile.ZipFile(path) as zf:
                data = zf.read(name)
        else:
            with tarfile.open(path) as tf:
                f = tf.extractfile(name)
                data = f.read() if f else b""
        doc = json.loads(data)
    except (OSError, KeyError, ValueError, tarfile.TarError, zipfile.BadZipFile):
        return False
    return isinstance(doc, dict) and doc.get("format") == CALIBRATION_FORMAT


def check_dist(path: Path) -> list[str]:
    try:
        names = members(path)
    except (OSError, tarfile.TarError, zipfile.BadZipFile) as e:
        return [f"{path.name}: cannot be read ({type(e).__name__}: {e})"]
    problems = [
        f"{path.name}: calibration file inside the distribution (never ship a fitted calibration): {n}"
        for n in names
        if is_calibration_file(n)
    ]
    problems += [
        f"{path.name}: a fitted calibration ({CALIBRATION_FORMAT}) under another name inside the distribution: {n}"
        for n in names
        if n.lower().endswith(".json") and not is_calibration_file(n) and calibration_by_content(path, n)
    ]
    if not names:
        problems.append(f"{path.name}: the distribution is empty")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check wheels and sdists for files that must not ship.")
    parser.add_argument("dists", nargs="+", type=Path)
    args = parser.parse_args(argv)
    problems = [p for d in args.dists for p in check_dist(d)]
    for p in problems:
        print(f"dist check: FAIL: {p}")
    if problems:
        print(f"dist check: {len(problems)} problem(s)")
        return 1
    print(f"dist check: ok ({len(args.dists)} distribution(s))")
    return 0


if __name__ == "__main__":
    sys.exit(main())
