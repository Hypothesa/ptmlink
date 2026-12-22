"""Tests for tests/fixtures/make_calibration_fixtures.py: deterministic, the committed output is current, and the
invented data are what the calibration tests rely on. Standard library only."""
import importlib.util
from pathlib import Path

FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures"
COMMITTED = FIXTURES / "calibration"


def load():
    spec = importlib.util.spec_from_file_location("make_calibration_fixtures", FIXTURES / "make_calibration_fixtures.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def files(root: Path) -> list[Path]:
    return sorted(p.relative_to(root) for p in root.rglob("*") if p.is_file())


def test_deterministic_and_the_committed_output_is_current(tmp_path):
    gen = load()
    one, two = tmp_path / "one", tmp_path / "two"
    gen.main(one)
    gen.main(two)
    assert files(one) == files(two) == files(COMMITTED)
    for rel in files(one):
        assert (one / rel).read_bytes() == (two / rel).read_bytes() == (COMMITTED / rel).read_bytes(), rel


def test_the_invented_data_have_the_shape_the_tests_rely_on():
    sites = (COMMITTED / "sites.csv").read_text().splitlines()
    assert sites[0] == "site_id" and len(sites) == 63  # 50 Ser/Thr and 12 Tyr sites
    curated = (COMMITTED / "curated.csv").read_text().splitlines()
    assert curated[0] == "source_id,target_id,evidence_class,source_db,licence,reference"
    assert len(curated) == 68  # 62 pairs and 5 rows that are counted and skipped or merged
    assert {line.split(",")[3] for line in curated[1:]} == {"invdb", "invdb2", ""}
    fasta = (COMMITTED / "sequences.fasta").read_text()
    assert fasta.count(">sp|Q0P") == 31
    # nothing real: every accession is an invented Q0xxxx one
    for line in sites[1:]:
        assert line.startswith("Q0P")
