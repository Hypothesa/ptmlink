"""The API that ptmweave 0.2.0 uses, pinned (INVENTED fixtures only; no Kinase Library data).

ptmweave 0.2.0 (``src/ptmweave/connectors/kinase_library.py``, read 2026-12-22) was built against ptmlink commit
604dc15, the v0.1.0 code. For 0.1.x these calls, arguments, return types, columns and manifest keys are FROZEN: later
versions may only ADD keyword arguments, columns and manifest keys, never remove, rename or retype one. This file is
the guard. A failure here is a breaking change: fix the code (additively), never this test.

Each test names the line of the connector it stands for. The calls are written as the connector writes them (no
``parity`` or ``overwrite`` argument, ``out`` a ``Path`` that does not exist yet, ``cache`` a folder).
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pyarrow as pa
import pytest

import ptmlink

from conftest import FIXTURES

pd = pytest.importorskip("pandas")

pytestmark = pytest.mark.filterwarnings("ignore::ptmlink.PtmlinkWarning")  # the invented library has no version

# The connector's own constants.
LIBRARY_VERSION = "1.8.0"
# ptmweave.network.EDGE_COLUMNS (ten columns, this order) and ptmlink's one extra column.
EDGE_COLUMNS = [
    "source_id",
    "target_id",
    "edge_type",
    "sign",
    "score",
    "evidence_class",
    "source_db",
    "db_version",
    "reference",
    "licence",
]
FETCH_KEYS = ["databases", "package", "version", "url", "sha256", "retrieved", "licence", "ptmlink_version"]

# Invented sequences (what ``resolver.sequence_of`` gives the connector: accession -> canonical sequence). Q0SEQ1 has
# T at 3 and S at 13; Q0SEQ2 is short; Q0NSQ1 has no sequence; K at 8 is not S, T or Y.
SEQUENCES = {
    "Q0SEQ1": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT",
    "Q0SEQ2": "ACDEFGHIKLMNPQRSTVWY",
}
SITE_IDS = [
    "Q0SEQ1-T-3-phospho",  # used
    "Q0SEQ1-S-13-phospho",  # used
    "Q0SEQ1-K-8-acetyl",  # unused: not a phosphosite
    "Q0SEQ1-A-4-phospho",  # unused: residue is not S, T or Y
    "Q0SEQ2-S-99-phospho",  # unused: position beyond the sequence
    "Q0NSQ1-S-3-phospho",  # unused: no sequence
]


@pytest.fixture(scope="module")
def fake_kl() -> Path:
    return FIXTURES / "fake_kl"


@pytest.fixture(scope="module")
def library(tmp_path_factory, fake_kl) -> str:
    """``ptmlink.fetch(version=, cache=, from_installed=)`` as ``_library`` calls it; the ``databases`` it returns."""
    cache = tmp_path_factory.mktemp("kl_cache")
    got = ptmlink.fetch(version=LIBRARY_VERSION, cache=cache, from_installed=str(fake_kl))
    return str(got["databases"])


@pytest.fixture(scope="module")
def bundle(tmp_path_factory, library):
    """The connector's call, as written there, and the folder it writes."""
    folder = tmp_path_factory.mktemp("bundle")
    out = folder / "links"
    cache = tmp_path_factory.mktemp("score_cache")
    table = ptmlink.score(
        pd.DataFrame({"site_id": SITE_IDS}),
        sequences=dict(SEQUENCES),
        library=library,
        min_percentile=float(90.0),
        out=out,
        cache=cache,
    )
    return table, out


def test_fetch_returns_a_dict_with_the_keys_the_connector_copies(tmp_path, fake_kl):
    got = ptmlink.fetch(version=LIBRARY_VERSION, cache=tmp_path / "c", from_installed=str(fake_kl))
    assert isinstance(got, dict)
    for key in FETCH_KEYS:
        assert key in got, f"fetch() no longer returns {key!r}: ptmweave 0.2.0 copies it with got.get"
    assert Path(got["databases"]).is_dir()
    assert got["ptmlink_version"] == ptmlink.__version__
    json.dumps(got, default=str)  # the connector writes the dict as JSON (default=str)


def test_fetch_accepts_the_three_keywords_and_a_path_or_string(tmp_path, fake_kl):
    sig = inspect.signature(ptmlink.fetch)
    for name in ("version", "cache", "from_installed"):
        assert name in sig.parameters
    got = ptmlink.fetch(version=LIBRARY_VERSION, cache=tmp_path / "c", from_installed=fake_kl)  # a Path too
    assert Path(got["databases"]).is_dir()


def test_score_signature_keeps_what_the_connector_passes():
    sig = inspect.signature(ptmlink.score)
    names = list(sig.parameters)
    # positional: sites; then sequences= and library= by keyword in the connector, but their order was frozen too
    assert names[:3] == ["sites", "sequences", "library"]
    for name in ("min_percentile", "out", "cache"):
        assert sig.parameters[name].kind is inspect.Parameter.KEYWORD_ONLY
    for name in ("sequences", "library"):
        assert sig.parameters[name].kind is inspect.Parameter.POSITIONAL_OR_KEYWORD


def test_score_returns_a_pyarrow_table(bundle):
    table, _out = bundle
    assert isinstance(table, pa.Table)
    assert table.num_rows > 0
    assert {"enzyme_id", "enzyme_gene", "site_id", "percentile", "log2_score", "matrix"} <= set(table.column_names)


def test_check_returns_ok_and_findings_with_messages(bundle):
    _table, out = bundle
    report = ptmlink.check(out)
    assert report.ok is True
    assert report.findings[:5] == report.findings[:5]  # a sequence: the connector slices it
    for finding in report.findings:
        assert isinstance(finding.message, str)


def test_check_reports_a_damaged_bundle_through_ok_and_messages(bundle, tmp_path):
    import shutil

    _table, out = bundle
    broken = tmp_path / "broken"
    shutil.copytree(out, broken)
    (broken / "edges.parquet").unlink()
    report = ptmlink.check(broken)
    assert not report.ok
    assert report.findings and all(isinstance(f.message, str) and f.message for f in report.findings)
    assert "; ".join(f.message for f in report.findings[:5])  # the connector's error text


def test_read_returns_the_four_parts_the_connector_uses(bundle):
    _table, out = bundle
    got = ptmlink.read(out)
    for part in (got.links, got.edges, got.sites):
        assert isinstance(part, pa.Table)
        assert isinstance(part.to_pandas(), pd.DataFrame)
    assert isinstance(got.manifest, dict)


def test_links_have_the_enzyme_columns(bundle):
    links = ptmlink.read(bundle[1]).links.to_pandas()
    for column in ("enzyme_id", "enzyme_gene", "site_id", "percentile", "log2_score", "matrix"):
        assert column in links.columns
    labels = dict(zip(links["enzyme_id"], links["enzyme_gene"]))  # the connector's label map
    assert labels


def test_edges_are_format_v1_plus_score_kind_exactly(bundle):
    """What ``_checked`` requires: no other column, none missing, score_kind only 'percentile', source_db
    'kinase_library', one edge per (source_id, target_id)."""
    edges = ptmlink.read(bundle[1]).edges.to_pandas()
    assert not edges.empty
    assert set(edges.columns) == set(EDGE_COLUMNS) | {"score_kind"}
    assert list(edges.columns)[:10] == EDGE_COLUMNS  # the order of EDGE_COLUMNS, score_kind after it
    assert set(edges["score_kind"].dropna()) == {"percentile"}
    assert set(edges["source_db"]) == {"kinase_library"}
    assert not edges.duplicated(["source_id", "target_id"]).any()
    assert set(edges["edge_type"]) == {"enzyme->site"}
    assert set(edges["sign"]) == {1}
    assert set(edges["evidence_class"]) == {"predicted"}
    assert edges["score"].between(0, 100).all()
    assert (edges["licence"] == "CC BY-NC-SA 3.0").all()


def test_edges_do_not_carry_context_or_gate_columns(bundle):
    """The connector reads ``edges`` straight; the extra v0.2 columns belong to links only."""
    got = ptmlink.read(bundle[1])
    assert not {c for c in got.edges.column_names if c.startswith("context_") or c == "gate"}


def test_sites_have_status_and_reason_with_unused(bundle):
    sites = ptmlink.read(bundle[1]).sites.to_pandas()
    assert {"status", "reason"} <= set(sites.columns)
    unused = sites.loc[sites["status"] == "unused", "reason"]
    assert len(unused) == len(SITE_IDS) - 2, "four invented sites are unusable, each with a reason"
    assert unused.notna().all() and (unused != "").all()
    # the codes ptmweave's REASONS table maps (a code it does not know is counted under its own name)
    assert set(unused) == {"not_phospho", "residue_not_STY", "position_beyond_sequence", "unknown_protein"}
    assert set(sites["status"]) == {"used", "unused"}


def test_manifest_keys_the_connector_reads(bundle):
    manifest = ptmlink.read(bundle[1]).manifest
    assert isinstance(manifest["generator"]["version"], str)
    assert "git_commit" in manifest["generator"]  # may be None
    library = manifest["inputs"]["library"]
    assert "sdist_sha256" in library and "version" in library  # may be None for an installed copy
    assert "parity_library_verified" in manifest["options"]
    citations = manifest["citations"]
    assert citations and all(isinstance(c["doi"], str) and c["doi"] for c in citations)
    # ``;``.join(f"doi:{c['doi']}") is what the connector writes in ``reference``
    edges = ptmlink.read(bundle[1]).edges.to_pandas()
    assert set(edges["reference"]) == {";".join(f"doi:{c['doi']}" for c in citations)}
