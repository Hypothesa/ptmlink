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
