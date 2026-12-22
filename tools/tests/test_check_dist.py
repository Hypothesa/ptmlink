"""Tests for tools/check_dist.py: no fitted calibration in a wheel or an sdist."""
import io
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "check_dist.py"
sys.path.insert(0, str(SCRIPT.parent))

import check_dist  # noqa: E402


def wheel(path: Path, names: list[str]) -> Path:
    with zipfile.ZipFile(path, "w") as zf:
        for n in names:
            zf.writestr(n, "{}")
    return path


def sdist(path: Path, names: list[str]) -> Path:
    with tarfile.open(path, "w:gz") as tf:
        for n in names:
            data = b"{}"
            info = tarfile.TarInfo(n)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    return path


CLEAN = ["ptmlink/__init__.py", "ptmlink/schema/links.schema.json", "ptmlink/schema/calibration.schema.json"]


def test_clean_distributions_pass(tmp_path):
    assert check_dist.check_dist(wheel(tmp_path / "a.whl", CLEAN)) == []
    assert check_dist.check_dist(sdist(tmp_path / "a.tar.gz", ["ptmlink-0.1.0/" + n for n in CLEAN])) == []


@pytest.mark.parametrize(
    "bad",
    ["ptmlink/calibration.json", "ptmlink/data/calibration-v1.json", "ptmlink/schema/Calibration.JSON",
     "ptmlink/other/calibration.schema.json", "calibration.json"],
)
def test_a_calibration_file_fails_in_a_wheel_and_an_sdist(tmp_path, bad):
    w = check_dist.check_dist(wheel(tmp_path / "a.whl", CLEAN + [bad]))
    assert len(w) == 1 and bad in w[0]
    s = check_dist.check_dist(sdist(tmp_path / "a.tar.gz", ["ptmlink-0.1.0/" + n for n in CLEAN + [bad]]))
    assert len(s) == 1 and bad in s[0]


def test_an_unreadable_or_empty_distribution_fails(tmp_path):
    p = tmp_path / "x.whl"
    p.write_bytes(b"not a zip")
    assert check_dist.check_dist(p)
    assert check_dist.check_dist(wheel(tmp_path / "e.whl", []))


def test_the_script_exit_codes(tmp_path):
    good = wheel(tmp_path / "g.whl", CLEAN)
    bad = wheel(tmp_path / "b.whl", CLEAN + ["ptmlink/calibration.json"])
    assert subprocess.run([sys.executable, str(SCRIPT), str(good)], capture_output=True).returncode == 0
    res = subprocess.run([sys.executable, str(SCRIPT), str(good), str(bad)], capture_output=True, text=True)
    assert res.returncode == 1 and "calibration.json" in res.stdout


def test_the_sdist_that_maturin_builds_has_no_calibration_file(tmp_path):
    """The real sdist of ptmlink-py (skipped when maturin is not installed): only the schema may be named so."""
    maturin = [shutil.which("maturin")] if shutil.which("maturin") else (["uvx", "maturin"] if shutil.which("uvx") else None)
    if maturin is None:
        pytest.skip("neither maturin nor uvx is installed")
    root = Path(__file__).resolve().parents[2]
    out = subprocess.run(
        [*maturin, "sdist", "--manifest-path", str(root / "ptmlink-py" / "Cargo.toml"), "--out", str(tmp_path)],
        capture_output=True, text=True, timeout=600,
    )
    assert out.returncode == 0, out.stderr
    built = sorted(tmp_path.glob("*.tar.gz"))
    assert built
    assert check_dist.check_dist(built[0]) == []
    assert any(n.endswith("schema/calibration.schema.json") for n in check_dist.members(built[0]))


def test_a_fitted_calibration_under_another_name_fails(tmp_path):
    fitted = b'{"format": "ptmlink-calibration/1", "model": {}}'
    w = tmp_path / "x-0.1-py3-none-any.whl"
    with zipfile.ZipFile(w, "w") as zf:
        zf.writestr("ptmlink/model.json", fitted)
        zf.writestr("ptmlink/schema/calibration.schema.json", "{}")
        zf.writestr("ptmlink/other.json", b'{"format": "other/1"}')
    problems = check_dist.check_dist(w)
    assert len(problems) == 1 and "model.json" in problems[0] and "another name" in problems[0], problems
    t = tmp_path / "x-0.1.tar.gz"
    with tarfile.open(t, "w:gz") as tf:
        info = tarfile.TarInfo("x-0.1/data/m.json")
        info.size = len(fitted)
        tf.addfile(info, io.BytesIO(fitted))
    assert any("m.json" in p for p in check_dist.check_dist(t))
