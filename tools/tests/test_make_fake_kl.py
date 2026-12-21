"""Tests for tests/fixtures/make_fake_kl.py: deterministic, committed output is current, scores consistent."""
import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")
pa = pytest.importorskip("pyarrow")
if not pa.Codec.is_available("snappy"):  # the fixture parquet files use snappy, like the real package
    pytest.skip("pyarrow without snappy support", allow_module_level=True)

FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures"
COMMITTED = FIXTURES / "fake_kl"
# Built from parts so that this file never contains the literal Kinase Library header line.
REAL_ORDER = "\t" + "\t".join([*"PGACSTVILMFYWHKRQNDE", "s", "t", "y"])


@pytest.fixture(scope="module")
def gen():
    spec = importlib.util.spec_from_file_location("make_fake_kl", FIXTURES / "make_fake_kl.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def files(root: Path) -> list[Path]:
    return sorted(p.relative_to(root) for p in root.rglob("*") if p.is_file())


def same_content(a: Path, b: Path) -> bool:
    if a.suffix == ".parquet":
        return pd.read_parquet(a).equals(pd.read_parquet(b))
    return a.read_bytes() == b.read_bytes()


def test_deterministic_and_committed_output_is_current(gen, tmp_path):
    one, two = tmp_path / "one", tmp_path / "two"
    assert gen.main(["--out", str(one)]) == 0
    assert gen.main(["--out", str(two)]) == 0
    assert files(one) == files(two) == files(COMMITTED)
    for rel in files(one):
        assert same_content(one / rel, two / rel), rel
        assert same_content(one / rel, COMMITTED / rel), f"{rel}: committed fixture is stale, rerun the generator"


def test_layout_and_shuffled_headers():
    st = COMMITTED / "matrices" / "ser_thr"
    assert sorted(p.stem for p in (st / "log2").glob("*.tsv")) == ["FAKA", "FAKB", "FAKC"]
    ty = COMMITTED / "matrices" / "tyrosine"
    assert sorted(p.stem for p in (ty / "norm").glob("*.tsv")) == ["FAKY1", "FAKY2"]
    for tsv in COMMITTED.rglob("*.tsv"):
        first = tsv.read_text(encoding="utf-8").splitlines()[0]
        assert not first.startswith(REAL_ORDER), tsv
    m = pd.read_csv(st / "log2" / "FAKA.tsv", sep="\t", index_col=0)
    assert m.index.tolist() == [-5, -4, -3, -2, -1, 1, 2, 3, 4]
    assert sorted(m.columns) == sorted([*"PGACSTVILMFYWHKRQNDE", "s", "t", "y"])
    assert pd.read_csv(ty / "log2" / "FAKY1.tsv", sep="\t", index_col=0).shape == (10, 23)


def test_reference_scores_match_matrices(gen):
    """Percentile tests rely on the scored parquet being a true scoring of the invented windows."""
    import numpy as np

    ref = COMMITTED / "substrates" / "ochoa"
    m = pd.read_csv(COMMITTED / "matrices" / "ser_thr" / "log2" / "FAKB.tsv", sep="\t", index_col=0)
    fav = pd.read_csv(COMMITTED / "matrices" / "ser_thr" / "st_favorability.tsv", sep="\t", index_col=0)
    scored = pd.read_parquet(ref / "scored_phosprots" / "ser_thr_phosphoproteome_scored.parquet")
    sites = pd.read_csv(ref / "phosphoproteome_ser_thr.txt", sep="\t")
    assert scored.index.name == "Sequence" and len(scored) == len(sites) == 400
    assert scored.index.tolist() == sites["Sequence"].tolist()
    for seq, got in list(zip(scored.index, scored["FAKB"]))[:80]:
        s = sum(m.loc[p, seq[gen.WINDOW.index(p)]] for p in m.index if seq[gen.WINDOW.index(p)] != "_")
        s += np.log2(fav.loc["FAKB", seq[7]])
        assert round(s, 4) == got
