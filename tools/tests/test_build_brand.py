"""Tests for tools/build_brand.py. The script writes into a temporary directory via --out; rasters are skipped."""
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "build_brand.py"
SVG_NS = "{http://www.w3.org/2000/svg}"
SVG_FILES = ("logo.svg", "favicon.svg", "wordmark-light.svg", "wordmark-dark.svg")


def run_script(out: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--out", str(out), "--no-rasters", *extra],
        capture_output=True,
        text=True,
        check=True,
    )


def test_writes_svgs_that_parse_as_xml(tmp_path):
    run_script(tmp_path)
    for name in SVG_FILES:
        root = ET.parse(tmp_path / name).getroot()
        assert root.tag == f"{SVG_NS}svg", name
        assert root.get("viewBox"), name


def test_wordmarks_carry_the_name_and_subtitle(tmp_path):
    run_script(tmp_path)
    for name in ("wordmark-light.svg", "wordmark-dark.svg"):
        root = ET.parse(tmp_path / name).getroot()
        assert root.get("aria-label", "").startswith("ptmlink:"), name
        texts = [t.text or "" for t in root.iter(f"{SVG_NS}text")]
        assert texts == ["Enzyme-to-site links for PTM sites, from public data"], name


def test_no_rasters_when_skipped(tmp_path):
    run_script(tmp_path)
    assert not any(tmp_path.glob("*.png")) and not (tmp_path / "favicon.ico").exists()


def test_default_output_is_the_brand_directory_argument_is_honoured(tmp_path):
    out = tmp_path / "nested" / "brand"
    result = run_script(out)
    assert out.is_dir()
    assert "wrote" in result.stdout and "favicon.svg" in result.stdout
