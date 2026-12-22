"""``ptmlink.fetch_calibration``: offline paths only. Nothing is published, so there is nothing to download.

The calibration files here are INVENTED and minimal: they pass the loader and are not a fit of anything. No Kinase
Library value is involved.
"""

from __future__ import annotations

import hashlib
import inspect
import json

import pytest

import ptmlink


def invented(licence: str = "CC BY-NC-SA 3.0") -> dict:
    return {
        "format": "ptmlink-calibration/1",
        "generator": {"name": "ptmlink", "version": "9.9.9", "git_commit": None},
        "created": "2026-12-22T00:00:00Z",
        "requires": {
            "links_format": "ptmlink-links/1",
            "matrix": {"package": "kinase-library", "version": "9.9.9", "sdist_sha256": None},
            "scoring": {
                "parity": False,
                "score_decimals": 6,
                "percentile_decimals": 6,
                "include_noncanonical": False,
            },
            "networks": {},
            "rwr": None,
            "gate": False,
        },
        "settings": {},
        "parameters": {},
        "context_selection": {},
        "folds": {},
        "metrics": {},
        "data": {},
        "inputs": {},
        "model": {
            "kind": "logistic",
            "intercept": -1.0,
            "percentile_clip": 0.001,
            "context": [],
            "gate": False,
            "features": [
                {"name": "logit_percentile", "mean": 0.0, "sd": 1.0, "coefficient": 0.5, "constant_in_training": False},
                {"name": "log2_score", "mean": 0.0, "sd": 1.0, "coefficient": 0.25, "constant_in_training": False},
            ],
            "isotonic": {"used": False},
        },
        "licence": {"licence": licence},
    }


def write(path, doc) -> bytes:
    data = json.dumps(doc).encode()
    path.write_bytes(data)
    return data


def test_without_a_pin_it_says_how_to_go_on_and_caches_nothing(tmp_path):
    with pytest.raises(ptmlink.FetchError, match="no calibration is published for this ptmlink version") as info:
        ptmlink.fetch_calibration(version="9.9.9", cache=tmp_path)
    assert "--sha256 <hex>" in str(info.value)
    assert isinstance(info.value.hint, str) and info.value.hint
    assert not (tmp_path / "calibration").exists()


def test_from_file_installs_warns_about_the_licence_and_returns_the_path(tmp_path):
    src = tmp_path / "mine.json"
    data = write(src, invented())
    with pytest.warns(ptmlink.PtmlinkWarning, match="CC BY-NC-SA 3.0"):
        info = ptmlink.fetch_calibration(from_file=src, cache=tmp_path / "cache")
    assert str(info["path"]).replace("\\", "/").endswith("calibration/9.9.9/calibration.json")
    assert info["sha256"] == hashlib.sha256(data).hexdigest()
    assert info["sha256_from"] == "computed"
    assert info["source"] == "file" and info["reused"] is False
    assert info["licence"] == "CC BY-NC-SA 3.0" and info["generator_version"] == "9.9.9"
    assert "non-commercial" in info["notice"]
    with open(info["path"], "rb") as f:
        assert f.read() == data
    with pytest.warns(ptmlink.PtmlinkWarning):
        again = ptmlink.fetch_calibration(from_file=src, cache=tmp_path / "cache")
    assert again["reused"] is True


def test_sha256_is_checked_and_a_wrong_one_caches_nothing(tmp_path):
    src = tmp_path / "mine.json"
    data = write(src, invented())
    with pytest.raises(ptmlink.FetchError, match="sha256 mismatch"):
        ptmlink.fetch_calibration(from_file=src, cache=tmp_path / "c", sha256="0" * 64)
    assert not (tmp_path / "c" / "calibration" / "9.9.9").exists()
    with pytest.warns(ptmlink.PtmlinkWarning):
        ok = ptmlink.fetch_calibration(
            from_file=src, cache=tmp_path / "c", sha256=hashlib.sha256(data).hexdigest().upper(), version="0.2.0"
        )
    assert ok["sha256_from"] == "given" and str(ok["path"]).replace("\\", "/").endswith("calibration/0.2.0/calibration.json")


def test_a_wrong_licence_is_refused(tmp_path):
    src = tmp_path / "mit.json"
    write(src, invented("MIT"))
    with pytest.raises(ptmlink.FetchError, match="does not name CC BY-NC-SA 3.0"):
        ptmlink.fetch_calibration(from_file=src, cache=tmp_path / "c")
    assert not (tmp_path / "c" / "calibration" / "9.9.9").exists()


def test_an_invalid_file_is_refused(tmp_path):
    src = tmp_path / "bad.json"
    src.write_text("{}")
    with pytest.raises(ptmlink.FetchError, match="not a usable calibration"):
        ptmlink.fetch_calibration(from_file=src, cache=tmp_path / "c")


def test_the_signature_and_the_installed_path_goes_to_score(tmp_path):
    names = list(inspect.signature(ptmlink.fetch_calibration).parameters)
    assert names == ["version", "cache", "sha256", "from_file", "force", "progress"]
    assert "fetch_calibration" in ptmlink.__all__
    doc = ptmlink.fetch_calibration.__doc__
    assert "CC BY-NC-SA 3.0" in doc and "score(calibration=" in doc
