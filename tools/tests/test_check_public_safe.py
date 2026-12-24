"""Tests for tools/check_public_safe.py. Each test builds a temporary git tree and runs the script on it via --root."""
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "check_public_safe.py"
# Built from parts so that this file never contains the literal Kinase Library header line.
HEADER = "\t" + "\t".join([*"PGACSTVILMFYWHKRQNDE", "s", "t", "y"])
LIMIT = 8 * 1024
BIG = "x" * (LIMIT + 1024)
README_HEADER = "# Test fixtures\n\n| path | what | how it was made |\n|---|---|---|\n"
README_OK = README_HEADER + "| `tests/fixtures/sample.json` | a tiny sample | invented, copies the layout only |\n"


def write(root: Path, rel: str, content: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def make_repo(root: Path, tracked: dict[str, str], untracked: dict[str, str] | None = None) -> Path:
    """Tracked files are staged; untracked files are written after `git add` so they stay untracked."""
    root.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    for rel, content in tracked.items():
        write(root, rel, content)
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)
    for rel, content in (untracked or {}).items():
        write(root, rel, content)
    return root


def run_check(root: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--root", str(root)], capture_output=True, text=True
    )


def clean_files(**extra: str) -> dict[str, str]:
    files = {
        "README.md": "# project\n",
        "src/lib.rs": "fn main() {}\n",
        "tests/fixtures/README.md": README_OK,
        "tests/fixtures/sample.json": "{}\n",
    }
    files.update(extra)
    return files


def test_clean_tree_passes(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files()))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "none flagged" in proc.stdout


def test_data_file_over_limit_fails(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"data/big.csv": BIG})))
    assert proc.returncode == 1
    assert "data/big.csv" in proc.stdout
    assert "data file" in proc.stdout


def test_data_file_at_limit_passes(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"data/edge.csv": "x" * LIMIT})))
    assert proc.returncode == 0, proc.stdout


@pytest.mark.parametrize("name", ["table.tsv", "table.csv", "table.parquet", "table.xlsx", "TABLE.XLSX"])
def test_each_data_suffix_over_limit_fails(tmp_path, name):
    proc = run_check(make_repo(tmp_path, clean_files(**{f"out/{name}": BIG})))
    assert proc.returncode == 1
    assert f"out/{name}" in proc.stdout


def test_small_data_file_passes(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"docs/example.csv": "a,b\n1,2\n"})))
    assert proc.returncode == 0, proc.stdout


def test_large_fixture_passes_when_readme_row_says_invented(tmp_path):
    files = clean_files(**{"tests/fixtures/big.csv": BIG})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/big.csv` | padding | invented filler |\n"
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_untracked_data_file_over_limit_fails(tmp_path):
    root = make_repo(tmp_path, clean_files(), untracked={"notes/dump.tsv": BIG})
    proc = run_check(root)
    assert proc.returncode == 1
    assert "notes/dump.tsv" in proc.stdout


def test_gitignored_data_file_is_not_scanned(tmp_path):
    root = make_repo(
        tmp_path, clean_files(**{".gitignore": "*.tsv\n"}), untracked={"notes/dump.tsv": BIG}
    )
    proc = run_check(root)
    assert proc.returncode == 0, proc.stdout


@pytest.mark.parametrize("rel", ["docs/notes.txt", "src/matrix.rs", "tests/fixtures/sample.json"])
def test_matrix_header_in_tracked_file_fails(tmp_path, rel):
    proc = run_check(make_repo(tmp_path, clean_files(**{rel: f"# leaked\n{HEADER}\nP 0.5\n"})))
    assert proc.returncode == 1
    assert rel in proc.stdout
    assert "matrix header" in proc.stdout


def test_matrix_header_in_untracked_file_fails(tmp_path):
    root = make_repo(tmp_path, clean_files(), untracked={"scratch/table.txt": f"{HEADER}\n"})
    proc = run_check(root)
    assert proc.returncode == 1
    assert "scratch/table.txt" in proc.stdout


def test_fixture_without_readme_row_fails(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert "tests/fixtures/other.json" in proc.stdout
    assert "invented" in proc.stdout


def test_fixture_row_without_invented_word_fails(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/other.json` | a sample | copied from a source |\n"
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert "tests/fixtures/other.json" in proc.stdout


def test_fixture_covered_by_glob_row_passes(tmp_path):
    files = clean_files(**{"tests/fixtures/nested/other.json": "{}\n", "tests/fixtures/x.tsv": "a\tb\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/**` | all fixtures | invented, see above |\n"
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_fixture_row_relative_to_fixtures_dir_passes(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `other.json` | a sample | invented |\n"
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_fixture_dir_without_readme_fails(tmp_path):
    files = {"src/lib.rs": "fn main() {}\n", "tests/fixtures/sample.json": "{}\n"}
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert "tests/fixtures/sample.json" in proc.stdout


# ---- archives, binaries, header variants, history, README cell (phase 0 fix wave) ----
import gzip
import io
import tarfile
import zipfile


def write_bytes(root: Path, rel: str, data: bytes) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def make_repo_bytes(root: Path, blobs: dict[str, bytes]) -> Path:
    root = make_repo(root, clean_files())
    for rel, data in blobs.items():
        write_bytes(root, rel, data)
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)
    return root


def tar_gz(members: dict[str, bytes]) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    return buf.getvalue()


def zipped(members: dict[str, bytes]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for name, data in members.items():
            zf.writestr(name, data)
    return buf.getvalue()


PAYLOAD = (f"# leaked\n{HEADER}\n").encode()


def test_header_inside_gz_fails(tmp_path):
    proc = run_check(make_repo_bytes(tmp_path, {"out/matrix.txt.gz": gzip.compress(PAYLOAD)}))
    assert proc.returncode == 1
    assert "out/matrix.txt.gz" in proc.stdout


def test_header_inside_zip_fails(tmp_path):
    proc = run_check(make_repo_bytes(tmp_path, {"out/bundle.zip": zipped({"m/raw.tsv": PAYLOAD})}))
    assert proc.returncode == 1
    assert "matrix header" in proc.stdout


def test_header_inside_tar_gz_fails(tmp_path):
    proc = run_check(make_repo_bytes(tmp_path, {"out/sdist.tar.gz": tar_gz({"pkg/raw.tsv": PAYLOAD})}))
    assert proc.returncode == 1
    assert "matrix header" in proc.stdout


def test_header_inside_nested_archive_fails_even_when_renamed(tmp_path):
    inner = tar_gz({"pkg/raw.tsv": PAYLOAD})
    proc = run_check(make_repo_bytes(tmp_path, {"out/blob.dat": zipped({"inner.bin": inner})}))
    assert proc.returncode == 1
    assert "matrix header" in proc.stdout


@pytest.mark.parametrize("name", ["a.gz", "a.zip", "a.tar", "a.tgz", "a.tar.gz", "a.bz2", "a.xz", "a.7z",
                                  "a.parquet", "a.xlsx", "a.feather", "a.h5", "a.sqlite"])
def test_archive_or_data_binary_outside_fixtures_fails_even_when_tiny(tmp_path, name):
    proc = run_check(make_repo_bytes(tmp_path, {f"misc/{name}": b"\x00\x01tiny"}))
    assert proc.returncode == 1
    assert f"misc/{name}" in proc.stdout


def test_header_in_plain_binary_file_fails(tmp_path):
    proc = run_check(make_repo_bytes(tmp_path, {"misc/thing.bin": b"\x00\x01\x02" + PAYLOAD + b"\x00"}))
    assert proc.returncode == 1
    assert "matrix header" in proc.stdout


def test_clean_archive_in_fixtures_passes_when_readme_says_invented(tmp_path):
    root = make_repo(tmp_path, clean_files())
    write_bytes(root, "tests/fixtures/ok.zip", zipped({"a.txt": b"hello"}))
    write(root, "tests/fixtures/README.md", README_OK + "| `ok.zip` | tiny | invented |\n")
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)
    proc = run_check(root)
    assert proc.returncode == 0, proc.stdout


def test_exact_header_inside_archive_in_fixtures_fails(tmp_path):
    root = make_repo(tmp_path, clean_files())
    write_bytes(root, "tests/fixtures/bad.zip", zipped({"a.txt": PAYLOAD}))
    write(root, "tests/fixtures/README.md", README_OK + "| `bad.zip` | tiny | invented |\n")
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)
    proc = run_check(root)
    assert proc.returncode == 1
    assert "matrix header" in proc.stdout


AA = "PGACSTVILMFYWHKRQNDE"


def shuffled_header(sep: str, lead: str = "") -> str:
    order = [*reversed(AA), "y", "t", "s"]
    return lead + sep.join(order)


@pytest.mark.parametrize("sep", ["\t", ","])
@pytest.mark.parametrize("lead", ["", "idx" + "\t", "idx" + ","])
def test_reordered_header_outside_fixtures_fails(tmp_path, sep, lead):
    if lead and lead[-1] != sep:
        pytest.skip("leading column uses the same separator as the row")
    proc = run_check(make_repo(tmp_path, clean_files(**{"docs/t.txt": shuffled_header(sep, lead) + "\n"})))
    assert proc.returncode == 1
    assert "docs/t.txt" in proc.stdout


def test_reordered_header_in_fixture_is_exempt(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"tests/fixtures/sample.json": shuffled_header("\t") + "\n"})))
    assert proc.returncode == 0, proc.stdout


def test_exact_real_order_header_in_fixture_still_fails(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"tests/fixtures/sample.json": HEADER[1:] + "\n"})))
    assert proc.returncode == 1


def test_header_at_column_zero_fails(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"docs/t.txt": HEADER[1:] + "\n"})))
    assert proc.returncode == 1


def test_amino_acid_prose_does_not_trigger(tmp_path):
    line = "The residues P, G, A, C, S, T are common; so are s, t, y phospho forms.\n"
    proc = run_check(make_repo(tmp_path, clean_files(**{"docs/t.txt": line})))
    assert proc.returncode == 0, proc.stdout


def git(root: Path, *args: str) -> None:
    subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args], cwd=root, check=True,
        capture_output=True,
    )


def run_history(root: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--root", str(root), "--history"], capture_output=True, text=True
    )


def test_history_finds_header_committed_then_deleted(tmp_path):
    root = make_repo(tmp_path, clean_files())
    git(root, "commit", "-qm", "base")
    write(root, "docs/leak.txt", f"{HEADER}\n")
    git(root, "add", "-A")
    git(root, "commit", "-qm", "oops")
    git(root, "rm", "-q", "docs/leak.txt")
    git(root, "commit", "-qm", "remove")
    assert run_check(root).returncode == 0  # the working tree is clean
    proc = run_history(root)
    assert proc.returncode == 1
    assert "history" in proc.stdout and "docs/leak.txt" in proc.stdout


def test_history_finds_archive_filename_committed_then_deleted(tmp_path):
    root = make_repo(tmp_path, clean_files())
    git(root, "commit", "-qm", "base")
    write_bytes(root, "dl/data.tar.gz", b"\x00junk")
    git(root, "add", "-A")
    git(root, "commit", "-qm", "add")
    git(root, "rm", "-q", "dl/data.tar.gz")
    git(root, "commit", "-qm", "remove")
    proc = run_history(root)
    assert proc.returncode == 1
    assert "dl/data.tar.gz" in proc.stdout


def test_history_clean_repo_passes(tmp_path):
    root = make_repo(tmp_path, clean_files())
    git(root, "commit", "-qm", "base")
    proc = run_history(root)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_history_header_in_fixture_with_reordered_columns_is_exempt(tmp_path):
    root = make_repo(tmp_path, clean_files(**{"tests/fixtures/sample.json": shuffled_header("\t") + "\n"}))
    git(root, "commit", "-qm", "base")
    assert run_history(root).returncode == 0


# invented-word match is whole-word and read from the "how it was made" cell
def test_invented_substring_in_other_word_does_not_count(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/other.json` | a sample | reinvented from a source |\n"
    assert run_check(make_repo(tmp_path, files)).returncode == 1


def test_invented_word_in_description_cell_does_not_count(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/other.json` | invented-looking sample | copied from a source |\n"
    assert run_check(make_repo(tmp_path, files)).returncode == 1


def test_not_invented_does_not_count(tmp_path):
    files = clean_files(**{"tests/fixtures/other.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/other.json` | a sample | not invented: real values |\n"
    assert run_check(make_repo(tmp_path, files)).returncode == 1


# ---- rule 4: a fitted calibration is never in the repository (task 9.3) -----------------------------------------------


@pytest.mark.parametrize("rel", ["calibration.json", "release/calibration-v1.json", "data/Calibration.JSON", "ptmlink-py/python/ptmlink/calibration.json"])
def test_a_calibration_file_outside_the_fixtures_fails(tmp_path, rel):
    proc = run_check(make_repo(tmp_path, clean_files(**{rel: "{}\n"})))
    assert proc.returncode == 1
    assert rel in proc.stdout and "calibration" in proc.stdout


def test_an_untracked_calibration_file_fails_too(tmp_path):
    root = make_repo(tmp_path, clean_files(), untracked={"out/calibration.json": "{}\n"})
    proc = run_check(root)
    assert proc.returncode == 1 and "out/calibration.json" in proc.stdout


def test_the_two_schema_copies_are_not_calibration_files(tmp_path):
    files = clean_files(
        **{
            "schema/calibration.schema.json": "{}\n",
            "ptmlink-py/python/ptmlink/schema/calibration.schema.json": "{}\n",
        }
    )
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_the_schema_name_elsewhere_is_still_a_calibration_file(tmp_path):
    proc = run_check(make_repo(tmp_path, clean_files(**{"docs/calibration.schema.json": "{}\n"})))
    assert proc.returncode == 1 and "docs/calibration.schema.json" in proc.stdout


def test_an_invented_calibration_in_the_fixtures_is_allowed_when_the_readme_says_so(tmp_path):
    files = clean_files(**{"tests/fixtures/calibration.json": "{}\n"})
    files["tests/fixtures/README.md"] = README_OK + "| `tests/fixtures/calibration.json` | a model | invented numbers |\n"
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_history_finds_a_calibration_file_committed_then_deleted(tmp_path):
    root = make_repo(tmp_path, clean_files(**{"calibration.json": "{}\n"}))
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.invalid", "commit", "-q", "-m", "x"], cwd=root, check=True)
    subprocess.run(["git", "rm", "-q", "calibration.json"], cwd=root, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.invalid", "commit", "-q", "-m", "y"], cwd=root, check=True)
    proc = subprocess.run([sys.executable, str(SCRIPT), "--root", str(root), "--history"], capture_output=True, text=True)
    assert proc.returncode == 1 and "history: calibration.json" in proc.stdout


def test_a_fitted_calibration_under_another_name_fails(tmp_path):
    # content rule: the name `model.json` does not get a calibration past the check
    fitted = '{"format": "ptmlink-calibration/1", "model": {}}\n'
    proc = run_check(make_repo(tmp_path / "bad", clean_files(**{"data/model.json": fitted})))
    assert proc.returncode == 1
    assert "fitted calibration" in proc.stdout and "model.json" in proc.stdout
    # invented fixtures are exempt, and other json (a schema, a list, another format) is not a calibration
    ok = clean_files(
        **{
            "tests/fixtures/calibration/fitted.json": fitted,
            "data/other.json": '{"format": "something-else/1"}\n',
            "data/list.json": "[1, 2]\n",
            "schema/s.json": '{"$schema": "x", "properties": {"format": {"const": "ptmlink-calibration/1"}}}\n',
        }
    )
    ok["tests/fixtures/README.md"] = README_OK
    proc = run_check(make_repo(tmp_path / "ok", ok))
    assert "fitted calibration" not in proc.stdout, proc.stdout


# Rule 5b: verbatim copies of ecosystem rule files under tests/fixtures/ptmweave/, pinned by sha256.
COPY = "tests/fixtures/ptmweave/id-rules-v1.json"
COPY_TEXT = '{"format": "ptmweave-id-rules/1"}\n'


def copy_row(path: str, text: str, how: str = "not invented: a verbatim copy of ptmweave's file, sha256 `{}`") -> str:
    import hashlib

    return f"| `{path}` | the rules | {how.format(hashlib.sha256(text.encode()).hexdigest())} |\n"


def test_a_verbatim_copy_with_its_sha256_passes(tmp_path):
    files = clean_files(**{COPY: COPY_TEXT})
    files["tests/fixtures/README.md"] = README_OK + copy_row(COPY, COPY_TEXT)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_a_copy_row_relative_to_the_fixtures_dir_passes(tmp_path):
    files = clean_files(**{COPY: COPY_TEXT})
    files["tests/fixtures/README.md"] = README_OK + copy_row("ptmweave/id-rules-v1.json", COPY_TEXT)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 0, proc.stdout


def test_a_copy_whose_content_changed_fails_and_names_its_sha256(tmp_path):
    import hashlib

    files = clean_files(**{COPY: COPY_TEXT + " "})
    files["tests/fixtures/README.md"] = README_OK + copy_row(COPY, COPY_TEXT)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert COPY in proc.stdout
    assert hashlib.sha256((COPY_TEXT + " ").encode()).hexdigest() in proc.stdout


def test_a_copy_row_must_say_verbatim_copy(tmp_path):
    files = clean_files(**{COPY: COPY_TEXT})
    files["tests/fixtures/README.md"] = README_OK + copy_row(COPY, COPY_TEXT, how="copied, sha256 `{}`")
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert COPY in proc.stdout


def test_a_glob_row_does_not_cover_a_copy(tmp_path):
    files = clean_files(**{COPY: COPY_TEXT})
    files["tests/fixtures/README.md"] = README_OK + copy_row("tests/fixtures/ptmweave/*", COPY_TEXT)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert COPY in proc.stdout


def test_a_verbatim_copy_outside_the_ptmweave_folder_fails(tmp_path):
    other = "tests/fixtures/other/rules.json"
    files = clean_files(**{other: COPY_TEXT})
    files["tests/fixtures/README.md"] = README_OK + copy_row(other, COPY_TEXT)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert other in proc.stdout


def test_the_kinase_library_header_inside_a_pinned_copy_still_fails(tmp_path):
    text = f"# leaked\n{HEADER}\n"
    files = clean_files(**{COPY: text})
    files["tests/fixtures/README.md"] = README_OK + copy_row(COPY, text)
    proc = run_check(make_repo(tmp_path, files))
    assert proc.returncode == 1
    assert COPY in proc.stdout
