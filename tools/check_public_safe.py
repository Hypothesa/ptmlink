#!/usr/bin/env python3
"""Fail if a file in this repository must not be public. Standard library only (Python 3.11+).

Looks at the files git would commit: tracked files plus untracked files that git does not ignore. It checks:

1. data-looking files (.tsv, .csv, .parquet, .xlsx) larger than 8 KB outside tests/fixtures/;
2. any text file containing a Kinase Library matrix header line (tab, the 20 amino-acid letters, then s, t, y);
3. any file in tests/fixtures/ (other than its README) that has no README row which names it, or a glob covering
   it, and says it is invented.

Run by CI and as a pre-commit hook: `python3 tools/check_public_safe.py [--root DIR]`. Exit 0 if clean, 1 otherwise.
"""
import argparse
import fnmatch
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = "tests/fixtures/"
README = FIXTURES + "README.md"
DATA_SUFFIXES = (".tsv", ".csv", ".parquet", ".xlsx")
MAX_DATA_BYTES = 8 * 1024
# Built from parts so that this file never contains the literal header line.
MATRIX_HEADER = "\t" + "\t".join([*"PGACSTVILMFYWHKRQNDE", "s", "t", "y"])


def git_files(root: Path) -> list[str]:
    def listed(*flags: str) -> list[str]:
        out = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z", *flags], check=True, capture_output=True
        ).stdout
        return [p for p in out.decode("utf-8").split("\0") if p]

    return sorted(set(listed()) | set(listed("--others", "--exclude-standard")))


def covered_by_readme(rel: str, readme_text: str) -> bool:
    """True if a README table row whose path cell matches `rel` also says 'invented'.

    The path cell may be repo-relative (`tests/fixtures/x.json`), relative to tests/fixtures/ (`x.json`), or a glob
    (`tests/fixtures/**`). Backticks around the cell are ignored."""
    for line in readme_text.splitlines():
        if not line.lstrip().startswith("|") or "invented" not in line.lower():
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        pattern = cells[0].strip("`")
        if pattern and (fnmatch.fnmatchcase(rel, pattern) or fnmatch.fnmatchcase(rel, FIXTURES + pattern)):
            return True
    return False


def problems(root: Path, paths: list[str]) -> list[str]:
    readme = root / README
    readme_text = readme.read_text(encoding="utf-8") if readme.is_file() else ""
    found = []
    for rel in paths:
        path = root / rel
        if not path.is_file():  # listed by git but deleted from the working tree
            continue
        if rel.startswith(FIXTURES):
            if rel != README and not covered_by_readme(rel, readme_text):
                found.append(f"{rel}: fixture has no row in {README} that names it and says it is invented")
        elif rel.lower().endswith(DATA_SUFFIXES) and path.stat().st_size > MAX_DATA_BYTES:
            found.append(
                f"{rel}: data file of {path.stat().st_size} bytes outside {FIXTURES} "
                f"(limit {MAX_DATA_BYTES} bytes; fixtures must be small and invented)"
            )
        data = path.read_bytes()
        if b"\0" in data:  # binary: not a matrix in text form
            continue
        if MATRIX_HEADER in data.decode("utf-8", errors="replace"):
            found.append(f"{rel}: contains a Kinase Library matrix header line")
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Fail if a file must not be in this public repository.")
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root (default: this repo)")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    paths = git_files(root)
    bad = problems(root, paths)
    if bad:
        print(f"public-safety: {len(bad)} problem(s)")
        print("\n".join(f"- {b}" for b in bad))
        return 1
    print(f"public-safety: {len(paths)} files checked, none flagged")
    return 0


if __name__ == "__main__":
    sys.exit(main())
