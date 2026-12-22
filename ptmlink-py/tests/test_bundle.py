"""read() and check(): the round trip of a written bundle, and what check reports for a damaged one."""

from __future__ import annotations

import json
import shutil

import pytest

import ptmlink


@pytest.fixture
def bundle(run, tmp_path):
    """A bundle written by score(out=...), copied per test so that tests can damage it."""
    src = tmp_path / "source"
    run(out=src)
    dst = tmp_path / "bundle"
    shutil.copytree(src, dst)
    return dst


def test_read_round_trip_equals_the_written_bundle(run, tmp_path):
    out = tmp_path / "bundle"
    table = run(out=out)
    bundle = ptmlink.read(out)
    assert bundle.links.equals(table)
    assert bundle.links.schema.names == table.schema.names
    assert bundle.sites.num_rows == 14
    assert bundle.edges.num_rows > 0
    assert bundle.path == out
    assert bundle.manifest["format"] == "ptmlink-links/1"
    assert bundle.manifest == json.loads((out / "manifest.json").read_text(encoding="utf-8"))


def test_read_sites_keeps_every_input_row_with_its_reason(run, tmp_path):
    out = tmp_path / "bundle"
    run(out=out)
    sites = ptmlink.read(out).sites
    statuses = sites.column("status").to_pylist()
    assert len(statuses) == 14
    assert sum(1 for s in statuses if s != "used") == 9
    reasons = [r for r in sites.column("reason").to_pylist() if r]
    assert len(reasons) == 9


def test_isoform_one_sites_are_unused_with_reason_isoform_not_canonical(run, tmp_path):
    """Owner decision 2026-12-22 (v0.2.0): ``ACC-1`` is not assumed canonical, a site on it is refused."""
    sites = tmp_path / "sites.csv"
    sites.write_text(
        "uniprot,residue,position,ptm\nQ0SEQ1,T,3,phospho\nQ0SEQ1-1,T,3,phospho\nQ0SEQ1-2,S,13,phospho\n",
        encoding="utf-8",
    )
    out = tmp_path / "bundle"
    run(sites, out=out)
    table = ptmlink.read(out).sites
    reasons = table.column("reason").to_pylist()
    assert reasons[0] in (None, "")
    assert reasons[1:] == ["isoform_not_canonical", "isoform_not_canonical"]
    assert "-1 is not assumed canonical" in table.column("detail").to_pylist()[1]
    assert ptmlink.read(out).manifest["counts"]["sites"]["unused_by_reason"]["isoform_not_canonical"] == 2


def test_check_accepts_an_untouched_bundle(bundle):
    report = ptmlink.check(bundle)
    assert report.ok is True
    assert bool(report) is True
    assert report.findings == ()


def test_check_reports_a_tampered_sites_file(bundle):
    sites = bundle / "sites.csv"
    sites.write_text(sites.read_text(encoding="utf-8").replace("Q0SEQ1", "Q0SEQX", 1), encoding="utf-8")
    report = ptmlink.check(bundle)
    assert report.ok is False
    assert bool(report) is False
    codes = {f.code for f in report.findings}
    assert "file.sha256" in codes
    assert all(f.severity in {"error", "warning"} for f in report.findings)
    assert any(f.severity == "error" for f in report.findings)


def test_check_reports_an_unreadable_parquet_file(bundle):
    (bundle / "links.parquet").write_bytes(b"not parquet")
    report = ptmlink.check(bundle)
    assert report.ok is False
    codes = {f.code for f in report.findings}
    assert "parquet.unreadable" in codes


def test_check_of_a_missing_folder_is_a_finding_not_an_exception(tmp_path):
    report = ptmlink.check(tmp_path / "nothing_here")
    assert report.ok is False
    assert report.findings


def test_read_refuses_a_folder_without_manifest(tmp_path):
    with pytest.raises(ptmlink.BundleError, match="no manifest.json"):
        ptmlink.read(tmp_path)


def test_read_refuses_a_manifest_of_another_format(bundle):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    manifest["format"] = "ptmlink-links/99"
    (bundle / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(ptmlink.BundleError, match="ptmlink-links/99"):
        ptmlink.read(bundle)
