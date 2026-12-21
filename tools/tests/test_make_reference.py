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
