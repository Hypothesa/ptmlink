"""Tests for tools/make_calibration_attribution.py on an INVENTED calibration (built here, in a temporary folder, and not
committed: a calibration*.json is never in git). It holds a licence block only: no model, no Kinase Library value."""
import copy
import importlib.util
import json
from pathlib import Path

import pytest

TOOL = Path(__file__).resolve().parents[1] / "make_calibration_attribution.py"


def load_tool():
    spec = importlib.util.spec_from_file_location("make_calibration_attribution", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


tool = load_tool()

CITES = [
    {"authors": "Invented, A. et al.", "title": "An invented paper one.", "journal": "Invented Journal", "year": 2023,
     "volume": "1", "pages": "1-2", "doi": "10.0000/invented.one"},
    {"authors": "Invented, B. et al.", "title": "An invented paper two.", "journal": "Invented Journal", "year": 2024,
     "volume": "2", "pages": "3-4", "doi": "10.0000/invented.two"},
]


def invented(**over) -> dict:
    doc = {
        "format": "ptmlink-calibration/1",
        "generator": {"name": "ptmlink", "version": "9.9.9", "git_commit": None},
        "created": "2026-12-22T00:00:00Z",
        "licence": {
            "licence": "CC BY-NC-SA 3.0",
            "attribution": {"text": "Derived from invented scores.", "citations": copy.deepcopy(CITES)},
            "string": {"licence": "CC BY 4.0", "licence_url": "https://example.invalid/by4", "credit": "Invented STRING credit.",
                       "changes": "Invented changes: thresholded.", "source_version": "v99"},
            "omnipath": {"licences_block": {"invres": "invented-licence"}, "source_version": "op1"},
            "curated_resources": [
                {"source_db": "invdb", "rows": 10, "licences": ["CC BY 4.0"], "rows_without_licence": 0, "licence_unknown": False},
                {"source_db": "invdb2", "rows": 5, "licences": [], "rows_without_licence": 5, "licence_unknown": True},
            ],
            "not_for_redistribution_inside_crate": "Not for the BSD crate (invented wording).",
            "warnings": ["an invented warning"],
        },
    }
    doc["licence"].update(over)
    return doc


def write(tmp_path, doc, name="calibration.json") -> Path:
    p = tmp_path / name
    p.write_text(json.dumps(doc), encoding="utf-8")
    return p


def test_an_unknown_curated_licence_is_a_refusal_unless_allowed(tmp_path, capsys):
    cal = write(tmp_path, invented())
    assert tool.main([str(cal)]) == 1
    err = capsys.readouterr().err
    assert "REFUSED" in err and "invdb2" in err and "--allow-unknown-licence" in err
    assert not (tmp_path / "LICENSE-calibration.txt").exists()
    assert not (tmp_path / "ATTRIBUTION-calibration.md").exists()


def test_it_writes_both_files_next_to_the_calibration(tmp_path, capsys):
    cal = write(tmp_path, invented())
    assert tool.main([str(cal), "--allow-unknown-licence"]) == 0
    lic = (tmp_path / "LICENSE-calibration.txt").read_text()
    att = (tmp_path / "ATTRIBUTION-calibration.md").read_text()
    assert "CC BY-NC-SA 3.0" in lic and tool.LEGALCODE_URL in lic and tool.DEED_URL in lic
    assert "NON-COMMERCIAL" in lic and "BSD-3-Clause" in lic and "9.9.9" in lic
    for needle in ["10.0000/invented.one", "10.0000/invented.two", "An invented paper one.", "Invented STRING credit.",
                   "Invented changes: thresholded.", "CC BY 4.0", "invented-licence", "invdb", "invdb2", "Not for the BSD crate"]:
        assert needle in att, needle
    assert "https://doi.org/10.0000/invented.two" in att
    # the unknown licence is loud in the file and on stderr
    assert "LICENCE UNKNOWN" in att
    err = capsys.readouterr().err
    assert "invdb2" in err and "WARNING" in err and "invdb," not in err


def test_it_is_deterministic_and_does_not_overwrite_without_force(tmp_path, capsys):
    cal = write(tmp_path, invented())
    assert tool.main([str(cal), "--out-dir", str(tmp_path / "a"), "--allow-unknown-licence"]) == 0
    assert tool.main([str(cal), "--out-dir", str(tmp_path / "b"), "--allow-unknown-licence"]) == 0
    for name in (tool.LICENSE_NAME, tool.ATTRIBUTION_NAME):
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "b" / name).read_bytes()
    capsys.readouterr()
    assert tool.main([str(cal), "--out-dir", str(tmp_path / "a"), "--allow-unknown-licence"]) == 1
    assert "already exists" in capsys.readouterr().err
    assert tool.main([str(cal), "--out-dir", str(tmp_path / "a"), "--force", "--allow-unknown-licence"]) == 0


def test_without_string_or_omnipath_it_says_not_used(tmp_path):
    cal = write(tmp_path, invented(string=None, omnipath=None, warnings=[]))
    assert tool.main([str(cal), "--allow-unknown-licence"]) == 0
    att = (tmp_path / "ATTRIBUTION-calibration.md").read_text()
    assert "no STRING feature" in att and "no OmniPath feature" in att
    assert "Warnings recorded" not in att


@pytest.mark.parametrize("mutate, message", [
    (lambda d: d["licence"].update(licence="MIT"), "not 'CC BY-NC-SA 3.0'"),
    (lambda d: d["licence"]["attribution"].update(citations=CITES[:1]), "citations"),
    (lambda d: d["licence"]["attribution"]["citations"][0].pop("doi"), "lacks doi"),
    (lambda d: d["licence"].pop("curated_resources"), "curated_resources"),
    (lambda d: d.pop("licence"), "no licence block"),
    (lambda d: d.update(format="other/1"), "not a ptmlink calibration"),
])
def test_a_calibration_without_a_proper_licence_block_is_refused(tmp_path, capsys, mutate, message):
    doc = invented()
    mutate(doc)
    cal = write(tmp_path, doc)
    assert tool.main([str(cal)]) == 1
    assert message in capsys.readouterr().err
    assert not (tmp_path / "LICENSE-calibration.txt").exists()


def test_a_missing_or_broken_file_is_refused(tmp_path, capsys):
    assert tool.main([str(tmp_path / "none.json")]) == 1
    bad = tmp_path / "bad.json"
    bad.write_text("not json")
    assert tool.main([str(bad)]) == 1
    assert "REFUSED" in capsys.readouterr().err


def test_the_tool_never_reads_the_model_or_the_network():
    src = TOOL.read_text()
    assert '"model"' not in src and "urllib" not in src and "socket" not in src
