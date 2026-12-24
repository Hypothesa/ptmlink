#!/usr/bin/env python3
"""Fail if a file in this repository must not be public. Standard library only (Python 3.11+).

Looks at the files git would commit: tracked files plus untracked files that git does not ignore. With `--history`
it also looks at everything ever committed on any ref. It checks:

1. archives and data containers outside tests/fixtures/ (.gz, .tgz, .tar, .zip, .bz2, .xz, .7z, .parquet, .xlsx,
   .feather, .arrow, .h5, .hdf5, .sqlite, .db), flagged by extension whatever their size, and .tsv/.csv files larger
   than 8 KB;
2. the Kinase Library matrix header line in its real column order (the 20 amino-acid letters, then s, t, y; tab or
   comma separated). This is forbidden EVERYWHERE, tests/fixtures/ included. It is searched in the raw bytes of every
   file, binary or not, and inside archives (gzip, bz2, xz, zip, tar, nested up to 3 levels, found by magic bytes,
   members read in memory, each stream bounded to 64 MiB; a stream that exceeds the bound is itself a problem);
3. the same 23 column tokens in ANY order, tab or comma separated, optionally after one leading index column. This
   heuristic applies OUTSIDE tests/fixtures/ only, because the invented fake matrices in tests/fixtures/ shuffle
   their column order on purpose (plan 1.1); they may not carry the real order;
4. a file named calibration*.json outside tests/fixtures/ (any folder), except the two copies of the schema
   `schema/calibration.schema.json` and `ptmlink-py/python/ptmlink/schema/calibration.schema.json`. A fitted calibration
   is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from its curated pairs' licences, so it is released
   separately and never lives in this repository, the crate or the wheels. The check is on the name; the matrix-header
   rules above still scan every file's content;
4b. by content: any .json file (outside tests/fixtures/) whose top level is a calibration (`"format":
   "ptmlink-calibration/1"`), whatever its name: renaming a fitted file to `model.json` does not get it past rule 4;
5. any file in tests/fixtures/ (other than its README) that has no README row which names it, or a glob covering it,
   and whose "how it was made" cell (the last cell) says, as a whole word and not negated, that it is invented;
5b. the one exception to rule 5: a file under tests/fixtures/ptmweave/ (verbatim copies of ecosystem rule files, no
   data; CLAUDE.md rule 1) passes if a README row names it exactly (no glob) and its last cell says "verbatim copy"
   and gives the file's sha256, which is recomputed here and must match. Rules 2 and 3 still scan these files.

With `--history`, every file name that ever existed is checked against rule 4 as well, and `git log -p --all` is scanned line by line with rules 2 and 3 (rule 3 skipped for diffs of
tests/fixtures/), and every file name that ever existed is checked against rule 1's extension list (outside
tests/fixtures/; .tsv/.csv sizes are not known there, so they are not checked). Archive contents of past commits are
not opened: `git log -p` does not print binary content, and rule 1 already forbids those names outside fixtures.

Run by CI and as a pre-commit hook: `python3 tools/check_public_safe.py [--root DIR] [--history]`.
Exit 0 if clean, 1 otherwise. This file never contains the literal header line: the patterns are built from parts.
"""
import argparse
import bz2
import fnmatch
import hashlib
import io
import json
import lzma
import re
import subprocess
import sys
import tarfile
import zipfile
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = "tests/fixtures/"
README = FIXTURES + "README.md"
# Rule 5b: the only folder of verbatim copies (ecosystem rule files, no data).
COPIES = FIXTURES + "ptmweave/"
SHA256 = re.compile(r"\b[0-9a-f]{64}\b")
ALWAYS_FLAGGED_SUFFIXES = (
    ".gz", ".tgz", ".tar", ".zip", ".bz2", ".xz", ".7z",
    ".parquet", ".xlsx", ".feather", ".arrow", ".h5", ".hdf5", ".sqlite", ".db",
)  # fmt: skip
SIZE_LIMITED_SUFFIXES = (".tsv", ".csv")
# Rule 4: a fitted calibration is never in the repository; the schema that describes it is.
CALIBRATION_SCHEMAS = ("schema/calibration.schema.json", "ptmlink-py/python/ptmlink/schema/calibration.schema.json")
MAX_DATA_BYTES = 8 * 1024
MAX_STREAM_BYTES = 64 * 1024 * 1024
MAX_DEPTH = 3
# Built from parts so that this file never contains the literal header line.
AMINO_ACIDS = "PGACSTVILMFYWHKRQNDE"
COLUMNS = [*AMINO_ACIDS, "s", "t", "y"]
MATRIX_HEADER = "\t".join(COLUMNS)  # real order, no leading tab: a substring test covers either start
EXACT_FORMS = [MATRIX_HEADER.encode(), ",".join(COLUMNS).encode()]
COLUMN_SET = frozenset(COLUMNS)
SEPARATOR = re.compile(r"[\t,]")
FILE_IN_DIFF = re.compile(r"^diff --git a/(.*) b/(.*)$")


def git_files(root: Path) -> list[str]:
    def listed(*flags: str) -> list[str]:
        out = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z", *flags], check=True, capture_output=True
        ).stdout
        return [p for p in out.decode("utf-8").split("\0") if p]

    return sorted(set(listed()) | set(listed("--others", "--exclude-standard")))


def is_calibration_file(rel: str) -> bool:
    """True for a file named calibration*.json that is not one of the two schema copies (outside tests/fixtures/)."""
    name = rel.rsplit("/", 1)[-1].lower()
    return (
        name.startswith("calibration")
        and name.endswith(".json")
        and not rel.startswith(FIXTURES)
        and rel not in CALIBRATION_SCHEMAS
    )


CALIBRATION_FORMAT = "ptmlink-calibration/1"


def is_calibration_content(data: bytes) -> bool:
    """True when `data` is a JSON document whose top-level `format` is the calibration format (a fitted file, whatever
    it is called). The schema that describes the format is not one: its own top level has no `format` string."""
    try:
        doc = json.loads(data)
    except ValueError:
        return False
    return isinstance(doc, dict) and doc.get("format") == CALIBRATION_FORMAT


def covered_by_readme(rel: str, readme_text: str) -> bool:
    """True if a README table row whose path cell matches `rel` says, in its last cell, that the file is invented.

    The path cell may be repo-relative (`tests/fixtures/x.json`), relative to tests/fixtures/ (`x.json`), or a glob
    (`tests/fixtures/**`). Backticks around the cell are ignored. The last cell is the "how it was made" cell; the
    word must stand alone ("reinvented" and "not invented" do not count)."""
    for line in readme_text.splitlines():
        if not line.lstrip().startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 2 or not re.search(r"(?<!not )(?<!non-)\binvented\b", cells[-1].lower()):
            continue
        pattern = cells[0].strip("`")
        if pattern and (fnmatch.fnmatchcase(rel, pattern) or fnmatch.fnmatchcase(rel, FIXTURES + pattern)):
            return True
    return False


def covered_by_copy_row(rel: str, readme_text: str, data: bytes) -> bool:
    """Rule 5b: True if `rel` is under COPIES and a README row that names it exactly (repo-relative or relative to
    tests/fixtures/, no glob) says in its last cell "verbatim copy" and gives the sha256 of `data`."""
    if not rel.startswith(COPIES):
        return False
    digest = hashlib.sha256(data).hexdigest()
    for line in readme_text.splitlines():
        if not line.lstrip().startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 2 or cells[0].strip("`") not in (rel, rel[len(FIXTURES):]):
            continue
        last = cells[-1].lower()
        if "verbatim copy" in last and digest in SHA256.findall(last):
            return True
    return False


def is_header_tokens(line: str) -> bool:
    """True if the line's tab/comma separated tokens are the 23 column names in any order, with at most one
    leading index column."""
    if len(line) > 400:
        return False
    tokens = [t.strip().strip("\"'") for t in SEPARATOR.split(line.rstrip("\r\n"))]
    if len(tokens) == len(COLUMNS) + 1 and tokens[0] not in COLUMN_SET:
        tokens = tokens[1:]
    return len(tokens) == len(COLUMNS) and set(tokens) == COLUMN_SET


def text_hit(text: str, allow_reordered: bool) -> str | None:
    """Reason a decoded text is a matrix header, or None. `allow_reordered` exempts the any-order heuristic."""
    for form in EXACT_FORMS:
        if form.decode() in text:
            return "contains a Kinase Library matrix header line"
    if not allow_reordered:
        for line in text.splitlines():
            if is_header_tokens(line):
                return "contains a line with the Kinase Library matrix column names (any order)"
    return None


def _inflate(data: bytes, decompressor) -> bytes | None:
    """Decompress with a bound; None when the bound is exceeded."""
    out = decompressor.decompress(data, MAX_STREAM_BYTES + 1)
    return out if len(out) <= MAX_STREAM_BYTES else None


def _members(data: bytes) -> list[tuple[str, bytes | None]] | None:
    """Contents of an archive found by magic bytes as (name, bytes or None if over the bound); None if not one."""
    if data[:2] == b"\x1f\x8b":
        return [("gzip", _inflate(data, zlib.decompressobj(31)))]
    if data[:3] == b"BZh":
        return [("bz2", _inflate(data, bz2.BZ2Decompressor()))]
    if data[:6] == b"\xfd7zXZ\x00":
        return [("xz", _inflate(data, lzma.LZMADecompressor()))]
    if data[:4] == b"PK\x03\x04":
        out: list[tuple[str, bytes | None]] = []
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                if info.file_size > MAX_STREAM_BYTES:
                    out.append((info.filename, None))
                else:
                    out.append((info.filename, zf.read(info)))
        return out
    if data[257:262] == b"ustar":
        out = []
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as tf:
            for info in tf:
                if not info.isfile():
                    continue
                if info.size > MAX_STREAM_BYTES:
                    out.append((info.name, None))
                else:
                    fh = tf.extractfile(info)
                    out.append((info.name, fh.read() if fh else b""))
        return out
    return None


def blob_problems(data: bytes, allow_reordered: bool, depth: int = 0) -> list[str]:
    """Reasons `data` (a file or an archive member) must not be public. Archives are opened in memory."""
    if any(form in data for form in EXACT_FORMS):  # raw bytes, binary or text
        return ["contains a Kinase Library matrix header line"]
    try:
        members = _members(data)
    except (OSError, EOFError, ValueError, zlib.error, lzma.LZMAError, zipfile.BadZipFile, tarfile.TarError) as e:
        return [f"looks like an archive but cannot be read ({type(e).__name__}); it was not inspected"]
    if members is None:
        if b"\0" in data:  # binary, and no exact header in the raw bytes
            return []
        hit = text_hit(data.decode("utf-8", errors="replace"), allow_reordered)
        return [hit] if hit else []
    found: list[str] = []
    for name, content in members:
        if content is None:
            found.append(f"archive member {name} exceeds {MAX_STREAM_BYTES} bytes; it was not inspected")
        elif depth >= MAX_DEPTH:
            found.append(f"archive member {name} is nested deeper than {MAX_DEPTH} levels; it was not inspected")
        else:
            found += [f"{r} (inside archive member {name})" for r in blob_problems(content, allow_reordered, depth + 1)]
    return found


def problems(root: Path, paths: list[str]) -> list[str]:
    readme = root / README
    readme_text = readme.read_text(encoding="utf-8") if readme.is_file() else ""
    found = []
    for rel in paths:
        path = root / rel
        if not path.is_file():  # listed by git but deleted from the working tree
            continue
        in_fixtures = rel.startswith(FIXTURES)
        lower = rel.lower()
        if in_fixtures:
            if rel == README or covered_by_readme(rel, readme_text):
                pass
            elif rel.startswith(COPIES):
                if not covered_by_copy_row(rel, readme_text, path.read_bytes()):
                    digest = hashlib.sha256(path.read_bytes()).hexdigest()
                    found.append(
                        f"{rel}: fixture has no row in {README} that names it and says it is invented, or that it is "
                        f"a verbatim copy with this file's sha256 ({digest})"
                    )
            else:
                found.append(f"{rel}: fixture has no row in {README} that names it and says it is invented")
        elif lower.endswith(ALWAYS_FLAGGED_SUFFIXES):
            found.append(f"{rel}: archive or data file outside {FIXTURES} (flagged by extension, whatever its size)")
        elif lower.endswith(SIZE_LIMITED_SUFFIXES) and path.stat().st_size > MAX_DATA_BYTES:
            found.append(
                f"{rel}: data file of {path.stat().st_size} bytes outside {FIXTURES} "
                f"(limit {MAX_DATA_BYTES} bytes; fixtures must be small and invented)"
            )
        if is_calibration_file(rel):
            found.append(
                f"{rel}: a calibration file (calibration*.json) is derived from Kinase Library scores (CC BY-NC-SA 3.0) "
                f"and must not be in this repository; release it separately (only invented ones under {FIXTURES})"
            )
        if lower.endswith(".json") and not in_fixtures and not is_calibration_file(rel):
            if is_calibration_content(path.read_bytes()):
                found.append(
                    f"{rel}: a fitted calibration ({CALIBRATION_FORMAT}) under another name; it is derived from Kinase Library "
                    "scores (CC BY-NC-SA 3.0) and must not be in this repository"
                )
        found += [f"{rel}: {r}" for r in blob_problems(path.read_bytes(), allow_reordered=in_fixtures)]
    return found


def history_problems(root: Path) -> list[str]:
    """Scan `git log -p --all` and every name that ever existed. See the module docstring."""
    found: list[str] = []
    seen_names: set[str] = set()
    names = subprocess.run(
        ["git", "-C", str(root), "log", "--all", "--name-only", "--pretty=format:", "-z"],
        capture_output=True,
    )
    if names.returncode == 0:
        for name in names.stdout.decode("utf-8", errors="replace").replace("\n", "\0").split("\0"):
            if name and name not in seen_names:
                seen_names.add(name)
                if not name.startswith(FIXTURES) and name.lower().endswith(ALWAYS_FLAGGED_SUFFIXES):
                    found.append(f"history: {name} was committed (archive or data file outside {FIXTURES})")
                if is_calibration_file(name):
                    found.append(f"history: {name} was committed (a calibration file; see rule 4)")
    proc = subprocess.Popen(
        ["git", "-C", str(root), "log", "--all", "-p", "--no-color", "--no-ext-diff", "--pretty=format:"],
        stdout=subprocess.PIPE,
    )
    current, reported = "?", set()
    assert proc.stdout is not None
    for raw in proc.stdout:
        line = raw.decode("utf-8", errors="replace")
        m = FILE_IN_DIFF.match(line.rstrip("\n"))
        if m:
            current = m.group(2)
            continue
        if line[:1] not in "+-":
            continue
        body = line[1:]
        hit = text_hit(body, allow_reordered=current.startswith(FIXTURES))
        if hit and (current, hit) not in reported:
            reported.add((current, hit))
            found.append(f"history: {current} {hit}")
    if proc.wait() != 0:
        found.append("history: git log failed; history was not scanned")
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Fail if a file must not be in this public repository.")
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root (default: this repo)")
    parser.add_argument("--history", action="store_true", help="also scan every commit on every ref")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    paths = git_files(root)
    bad = problems(root, paths)
    if args.history:
        bad += history_problems(root)
    if bad:
        print(f"public-safety: {len(bad)} problem(s)")
        print("\n".join(f"- {b}" for b in bad))
        return 1
    scope = " and history" if args.history else ""
    print(f"public-safety: {len(paths)} files{scope} checked, none flagged")
    return 0


if __name__ == "__main__":
    sys.exit(main())
