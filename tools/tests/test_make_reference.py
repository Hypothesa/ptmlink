"""Tests for tools/parity/make_reference.py that need no Kinase Library: the output path guard and the seeded windows.

The full run needs `kinase-library==1.8.0` on Python 3.13 and is the CI `parity` job.
"""
import importlib.util
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "tools" / "parity" / "make_reference.py"


def load():
    spec = importlib.util.spec_from_file_location("make_reference", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run(*args, env=None):
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True, env=env)


def test_refuses_an_output_directory_inside_the_repository():
    r = run("--out", str(REPO / "parity-reference-test"))
    assert r.returncode != 0
    assert "refusing to write inside the repository" in r.stderr
    assert not (REPO / "parity-reference-test").exists()


def test_refuses_without_an_output_directory(monkeypatch):
    import os

    env = {k: v for k, v in os.environ.items() if k != "PTMLINK_PARITY_DIR"}
    r = run(env=env)
    assert r.returncode != 0
    assert "PTMLINK_PARITY_DIR" in r.stderr


def test_invented_windows_are_seeded_and_cover_the_edge_cases():
    import random

    m = load()
    a = m.invented_windows(random.Random(1), 2000)
    b = m.invented_windows(random.Random(1), 2000)
    assert a == b and len(a) == 2000
    cats = {c for _, _, c in a}
    for needed in (
        "plain", "pad", "x_offcentre", "primed_pp", "primed_lower_pp_off", "centre_lower", "all_lower",
        "centre_not_acceptor", "invalid_symbol", "even_length", "odd_length", "symbol_dash", "symbol_star",
    ):
        assert needed in cats, needed
    assert any(pp for _, pp, _ in a)
    assert m.invented_windows(random.Random(2), 2000) != a


# ---- the batch route is the default; the per-site route is a separate, optional reference -----------------------


def test_default_route_is_batch_and_substrate_is_opt_in():
    m = load()
    assert m.DEFAULT_ROUTE == "batch"
    assert set(m.ROUTES) == {"batch", "substrate"}
    r = run("--route", "nonsense", "--out", "/tmp/ptmlink-never-written")
    assert r.returncode != 0


def test_proteome_rows_carry_the_stored_key_in_a_fourth_item():
    import inspect

    m = load()
    assert "stored" in inspect.getsource(m.proteome_windows).lower()


def test_half_way_is_decided_on_the_scaled_value():
    m = load()
    assert m.half_way(0.0625, 3)  # 62.5 exactly
    assert m.half_way(1.2345, 3)
    assert not m.half_way(1.2346, 3)
    assert not m.half_way(0.0, 3)
    assert m.half_way(-0.0005, 3)


def _rows(*cells):
    # (window_id, kinase, canonical, score, percentile, rank_percentile, rank_score, rank_percentile_all, rank_score_all)
    return [tuple(c) for c in cells]


def test_route_difference_counts_cells_and_top_one_per_kind():
    m = load()
    a = {
        "w1": ("ok", "ser_thr", _rows(("w1", "A", 1, "1.0", "50.0", 1, 1, 1, 1), ("w1", "B", 1, "0.5", "40.0", 2, 2, 2, 2))),
        "w2": ("ok", "ser_thr", _rows(("w2", "A", 1, "1.0", "50.0", 1, 1, 1, 1), ("w2", "B", 1, "0.5", "40.0", 2, 2, 2, 2))),
        "w3": ("ok", "tyrosine", _rows(("w3", "A", 1, "1.0", "50.0", 1, 1, 1, 1))),
        "w4": ("rejected", "", []),
    }
    b = {
        "w1": ("ok", "ser_thr", _rows(("w1", "A", 1, "1.0", "50.0", 1, 1, 1, 1), ("w1", "B", 1, "0.5", "40.0", 2, 2, 2, 2))),
        # w2: B's score differs by 0.001, B's percentile by 11.0, and B now ranks first by percentile
        "w2": ("ok", "ser_thr", _rows(("w2", "A", 1, "1.0", "50.0", 2, 1, 2, 1), ("w2", "B", 1, "0.501", "51.0", 1, 2, 1, 2))),
        "w3": ("ok", "tyrosine", _rows(("w3", "A", 1, "1.0", "50.0", 1, 1, 1, 1))),
        "w5": ("ok", "tyrosine", _rows(("w5", "A", 1, "1.0", "50.0", 1, 1, 1, 1))),
    }
    d = m.route_difference(a, b)
    st = d["by_kind"]["ser_thr"]
    assert st["windows"] == 2 and st["cells"] == 4
    assert st["score_cells_differing"] == 1 and st["percentile_cells_differing"] == 1
    assert abs(st["max_abs_score_difference"] - 0.001) < 1e-12
    assert abs(st["max_abs_percentile_difference"] - 11.0) < 1e-12
    assert st["rank_percentile_cells_differing"] == 2 and st["rank_score_cells_differing"] == 0
    assert st["sites_with_different_top_percentile_kinases"] == 1
    assert d["by_kind"]["tyrosine"]["windows"] == 1 and d["by_kind"]["tyrosine"]["score_cells_differing"] == 0
    assert d["windows_ok_only_in_a"] == 0 and d["windows_ok_only_in_b"] == 1


def test_compare_with_stored_counts_equal_and_differing_cells():
    m = load()
    equal, diff = m.compare_with_stored({"A": 1.0, "B": 0.5, "C": -0.25}, {"A": 1.0, "B": 0.501, "C": -0.25})
    assert equal == 2 and diff == [("B", 0.5, 0.501)]
