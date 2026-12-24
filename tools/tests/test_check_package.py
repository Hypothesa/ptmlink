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
    "schema/calibration.schema.json",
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
    "tests/fixtures/networks/context/omnipath/edges.parquet",
    "tests/fixtures/networks/context/string/9606.protein.links.v12.0.txt",
    "tests/fixtures/calibration/curated.csv",
    "tests/fixtures/make_calibration_fixtures.py",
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


def test_a_calibration_file_is_never_packaged():
    for path in ["calibration.json", "release/calibration-v1.json", "tests/fixtures/calibration/calibration.json",
                 "src/Calibration.JSON", "schema/other/calibration.schema.json"]:
        problems = check_package.check_package(CLEAN + [path])
        assert any(path in p and "calibration file" in p for p in problems), path
    # the schema that describes the file is packaged, and is required
    assert check_package.check_package(CLEAN) == []
    assert any("schema/calibration.schema.json" in p
               for p in check_package.check_package([p for p in CLEAN if p != "schema/calibration.schema.json"]))


def test_the_real_package_list_has_no_calibration_file():
    """`cargo package --list` of this repository: the crate holds no calibration*.json except the schema."""
    import shutil

    if shutil.which("cargo") is None:
        import pytest

        pytest.skip("cargo is not installed")
    root = Path(__file__).resolve().parents[2]
    out = subprocess.run(["cargo", "package", "--locked", "--list", "--allow-dirty", "-p", "ptmlink"], cwd=root,
                         capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    listed = out.stdout.split()
    assert listed, "an empty package list"
    named = [p for p in listed if Path(p).name.lower().startswith("calibration") and p.endswith(".json")]
    assert named == ["schema/calibration.schema.json"], named
    assert check_package.check_package(listed) == []


def test_the_pin_table_and_the_fetch_code_are_packaged_but_no_calibration_asset_is():
    """Task 9.4: `src/fetch.rs` (the pinned sha256 table and `fetch calibration`) is in the crate; the release assets
    `calibration-<version>.json`, `LICENSE-calibration.txt` and `ATTRIBUTION-calibration.md` are not, and nothing under
    the cache layout `calibration/<version>/` is."""
    import shutil

    if shutil.which("cargo") is None:
        import pytest

        pytest.skip("cargo is not installed")
    root = Path(__file__).resolve().parents[2]
    out = subprocess.run(["cargo", "package", "--locked", "--list", "--allow-dirty", "-p", "ptmlink"], cwd=root,
                         capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    listed = out.stdout.split()
    assert "src/fetch.rs" in listed
    assets = [p for p in listed
              if Path(p).name.lower().startswith(("calibration-", "license-calibration", "attribution-calibration"))]
    assert assets == [], assets
    assert [p for p in listed if p.startswith("calibration/")] == []
    # and the source holds the table as a constant array, not a file the crate reads at run time
    src = (root / "src" / "fetch.rs").read_text(encoding="utf-8")
    assert "pub const CALIBRATION_PINS: &[(&str, &str)]" in src
    assert "include_str!" not in src and "include_bytes!" not in src


def test_a_fitted_calibration_under_another_name_fails(tmp_path):
    (tmp_path / "src").mkdir()
    (tmp_path / "src/model.json").write_text('{"format": "ptmlink-calibration/1", "model": {}}')
    (tmp_path / "src/other.json").write_text('{"format": "other/1"}')
    problems = check_package.check_package(["src/model.json", "src/other.json"], tmp_path)
    assert any("src/model.json" in p and "another name" in p for p in problems), problems
    assert not any("other.json" in p for p in problems)
    # without a root the content is not read (the file list alone cannot show it)
    assert not any("another name" in p for p in check_package.check_package(["src/model.json"]))


def test_the_verbatim_copies_are_packaged_by_exact_path_only():
    copies = ["tests/fixtures/ptmweave/id-rules-v1.json", "tests/fixtures/ptmweave/LICENSE"]
    assert not check_package.check_package(CLEAN + copies)
    problems = check_package.check_package(CLEAN + ["tests/fixtures/ptmweave/other.json"])
    assert any("tests/fixtures/ptmweave/other.json" in p for p in problems)
