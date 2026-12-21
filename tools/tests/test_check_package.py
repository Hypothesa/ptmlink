"""Tests for tools/check_package.py. The rules are checked on lists of paths, as `cargo package --list` prints them."""
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "check_package.py"
sys.path.insert(0, str(SCRIPT.parent))

import check_package  # noqa: E402

REQUIRED = [
    "Cargo.toml",
    "README.md",
    "LICENSE",
    "DATA_LICENSE.md",
    "CITATION.cff",
    "CHANGELOG.md",
    "schema/manifest.schema.json",
    "schema/links.schema.json",
    "schema/edges.schema.json",
    "src/lib.rs",
]
CLEAN = REQUIRED + [
    "build.rs",
    "src/bin/ptmlink/main.rs",
    "src/score.rs",
    "tests/bundle.rs",
    "tests/parity.rs",
    "tests/fixtures/README.md",
    "tests/fixtures/make_fake_kl.py",
    "tests/fixtures/fake_kl/matrices/ser_thr/log2/FAKA.tsv",
    "tests/fixtures/fake_kl/substrates/ochoa/scored_phosprots/ser_thr_phosphoproteome_scored.parquet",
    "tests/fixtures/seq/invented.fasta",
    "tests/fixtures/sites/shape1.csv",
]


def test_a_clean_list_has_no_problem():
    assert check_package.check_package(CLEAN) == []


def test_development_directories_are_not_packaged():
    for path in ["docs/superpowers/specs/x.md", "tools/check_release.py", "benchmarks/reports/SPEED.md",
                 ".github/workflows/ci.yml", ".superpowers/sdd/progress.md", "ptmlink-py/src/lib.rs"]:
        problems = check_package.check_package(CLEAN + [path])
        assert any(path in p for p in problems), path


def test_a_kinase_library_path_is_refused_anywhere():
    for path in ["src/kinase_library/x.txt", "tests/fixtures/fake_kl/kinase-library/x.txt",
                 "tests/fixtures/fake_kl/databases/x.tsv"]:
        assert any(path in p for p in check_package.check_package(CLEAN + [path])), path


def test_data_containers_are_refused_outside_the_invented_parquet_fixtures():
    for path in ["src/data/cache.parquet", "tests/fixtures/seq/x.gz", "tests/fixtures/sites/x.zip",
                 "tests/fixtures/fake_kl/x.xlsx", "tests/fixtures/fake_kl/x.tar"]:
        assert any(path in p for p in check_package.check_package(CLEAN + [path])), path


def test_only_the_listed_fixture_folders_are_packaged():
    problems = check_package.check_package(CLEAN + ["tests/fixtures/real/extra.tsv"])
    assert any("tests/fixtures/real/extra.tsv" in p for p in problems)


def test_a_missing_required_file_is_a_problem():
    for name in REQUIRED:
        listed = [p for p in CLEAN if p != name]
        assert any(name in p for p in check_package.check_package(listed)), name


def test_the_script_reads_a_list_on_stdin_and_exits_1_on_a_problem(tmp_path):
    good = "\n".join(CLEAN) + "\n"
    ok = subprocess.run([sys.executable, str(SCRIPT), "-"], input=good, text=True, capture_output=True)
    assert ok.returncode == 0, ok.stdout + ok.stderr
    bad = good + "docs/superpowers/specs/x.md\n"
    res = subprocess.run([sys.executable, str(SCRIPT), "-"], input=bad, text=True, capture_output=True)
    assert res.returncode == 1
    assert "docs/superpowers/specs/x.md" in res.stdout
