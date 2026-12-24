"""The result tables of ``LinksBundle``: each method against the data it wraps (INVENTED fixtures only)."""

from __future__ import annotations

import json
import sys

import pytest

import ptmlink

from conftest import FIXTURES
from test_calibration import env, score_with  # noqa: F401 - env is a fixture

pd = pytest.importorskip("pandas")

NETS = FIXTURES / "networks" / "context"
NETWORK = {
    "omnipath": NETS / "omnipath",
    "string_links": NETS / "string" / "9606.protein.links.v12.0.txt",
    "string_aliases": NETS / "string" / "9606.protein.aliases.v12.0.txt",
    "string_threshold": 500,
    "rwr": (0.3, 1e-12, 100_000),
}
SCORE_COLUMNS = [
    "site_id",
    "enzyme_id",
    "enzyme_gene",
    "matrix",
    "kin_type",
    "log2_score",
    "percentile",
    "rank_percentile",
    "rank_score",
    "input_row",
]
CONTEXT_COLUMNS = ["context_omnipath", "context_omnipath_dc", "context_string", "context_string_dc"]


@pytest.fixture
def plain(run, tmp_path):
    out = tmp_path / "plain"
    run(out=out)
    return ptmlink.read(out)


@pytest.fixture
def networked(run, tmp_path):
    out = tmp_path / "networked"
    run(out=out, expressed=["Q0FAK1"], **NETWORK)
    return ptmlink.read(out)


@pytest.fixture(scope="module")
def calibrated(env, tmp_path_factory):  # noqa: F811
    out = tmp_path_factory.mktemp("facade") / "calibrated"
    score_with(env, env["cal"] / "calibration.json", out=out)
    return ptmlink.read(out)


def test_scores_are_the_score_columns_of_the_links_table(plain, networked):
    for bundle in (plain, networked):
        frame = bundle.scores()
        assert list(frame.columns) == SCORE_COLUMNS
        pd.testing.assert_frame_equal(frame, bundle.links.to_pandas()[SCORE_COLUMNS])
        assert len(frame) == bundle.links.num_rows > 0


def test_scores_keep_probability_when_the_run_was_calibrated(calibrated):
    frame = calibrated.scores()
    assert "calibration" in calibrated.manifest
    assert list(frame.columns) == SCORE_COLUMNS + ["probability"]
    pd.testing.assert_frame_equal(frame, calibrated.links.to_pandas()[SCORE_COLUMNS + ["probability"]])
    assert frame["probability"].notna().any()


def test_unmapped_is_the_unused_rows_of_sites(plain):
    frame = plain.unmapped()
    sites = plain.sites.to_pandas()
    expected = sites[sites["status"] == "unused"].reset_index(drop=True)
    pd.testing.assert_frame_equal(frame, expected)
    assert len(frame) == plain.manifest["counts"]["sites"]["unused"] == 9
    assert frame["reason"].notna().all() and frame["detail"].notna().all()


def test_unmapped_is_empty_with_the_same_columns_when_every_row_was_used(run, tmp_path):
    sites = tmp_path / "sites.csv"
    sites.write_text("uniprot,residue,position,ptm\nQ0SEQ1,T,3,phospho\n", encoding="utf-8")
    out = tmp_path / "bundle"
    run(sites, out=out)
    bundle = ptmlink.read(out)
    frame = bundle.unmapped()
    assert len(frame) == 0
    assert list(frame.columns) == bundle.sites.column_names


def of_kind(frame, kind):
    return frame[frame["kind"] == kind]


def assert_manifest_terms(frame, manifest):
    """Every licence string, flag, note, input and citation of the manifest is in the frame."""
    block = manifest["licences"]
    assert of_kind(frame, "licence")["licence"].tolist() == block["licences"]
    flags = of_kind(frame, "flag")
    assert dict(zip(flags["name"], flags["flag"])) == {
        "non_commercial": block["non_commercial"],
        "no_redistribution": block["no_redistribution"],
    }
    assert of_kind(frame, "note")["note"].tolist() == block["notes"]
    inputs = of_kind(frame, "input")
    assert [
        (r.name, r.licence, None if pd.isna(r.note) else r.note) for r in inputs.itertuples(index=False)
    ] == [(i["name"], i["licence"], i["note"]) for i in block["inputs"]]
    library = of_kind(frame, "library")
    assert library["licence"].tolist() == [manifest["inputs"]["library"]["licence"]]
    assert library["name"].tolist() == [manifest["inputs"]["library"]["package"]]
    citations = of_kind(frame, "citation")
    for field in ("authors", "title", "journal", "year", "volume", "pages", "doi"):
        assert citations[field].tolist() == [c[field] for c in manifest["citations"]], field


def test_licences_reproduce_the_manifest_of_a_plain_run(plain):
    frame = plain.licences()
    assert list(frame.columns) == [
        "kind", "name", "licence", "note", "flag", "url",
        "authors", "title", "journal", "year", "volume", "pages", "doi",
    ]  # fmt: skip
    assert_manifest_terms(frame, plain.manifest)
    assert set(frame["kind"]) == {"licence", "flag", "note", "input", "library", "citation"} - (
        set() if plain.manifest["licences"]["inputs"] else {"input"}
    )


def test_licences_include_the_terms_of_the_networks(networked):
    frame = networked.licences()
    assert_manifest_terms(frame, networked.manifest)
    assert len(of_kind(frame, "input")) > 0
    networks = networked.manifest["context"]["networks"]
    rows = of_kind(frame, "network").set_index("name")
    assert sorted(rows.index) == ["omnipath", "string"]
    for name, net in networks.items():
        for column, key in (("licence", "licence"), ("url", "licence_url"), ("note", "credit")):
            value = rows.loc[name, column]
            assert (None if pd.isna(value) else value) == net[key], (name, key)
        changes = of_kind(frame, "network_change")
        assert changes[changes["name"] == name]["note"].tolist() == net["changes"]
        blocks = of_kind(frame, "network_licences_block")
        found = [json.loads(t) for t in blocks[blocks["name"] == name]["note"]]
        assert found == ([] if net["licences_block"] is None else [net["licences_block"]])
    assert networks["string"]["licence_url"] and networks["string"]["changes"]
    assert networks["omnipath"]["licences_block"]


def test_licences_include_the_terms_of_the_calibration(calibrated):
    frame = calibrated.licences()
    assert_manifest_terms(frame, calibrated.manifest)
    terms = calibrated.manifest["calibration"]["licence"]
    head = of_kind(frame, "calibration")
    assert head["licence"].tolist() == [terms["licence"]]
    assert head["note"].tolist() == [terms["attribution"]["text"]]
    assert of_kind(frame, "calibration_citation")["doi"].tolist() == [c["doi"] for c in terms["attribution"]["citations"]]
    string = of_kind(frame, "calibration_network")
    string = string[string["name"] == "string"]
    assert string["licence"].tolist() == [terms["string"]["licence"]]
    assert string["url"].tolist() == [terms["string"]["licence_url"]]
    assert string["note"].tolist() == [terms["string"]["credit"]]
    changes = of_kind(frame, "calibration_network_change")
    assert changes[changes["name"] == "string"]["note"].tolist() == terms["string"]["changes"]
    blocks = of_kind(frame, "calibration_network_licences_block")
    assert [json.loads(t) for t in blocks["note"]] == [terms["omnipath"]["licences_block"]]
    resources = of_kind(frame, "calibration_resource")
    expected = [(r, x) for r in terms["curated_resources"] for x in (r["licences"] or [None])]
    assert expected
    assert resources["name"].tolist() == [r["source_db"] for r, _ in expected]
    assert [None if pd.isna(x) else x for x in resources["licence"]] == [x for _, x in expected]
    assert [json.loads(t) for t in resources["note"]] == [r for r, _ in expected]
    assert resources["flag"].tolist() == [r["licence_unknown"] for r, _ in expected]
    assert of_kind(frame, "calibration_flag")["flag"].tolist() == [terms["no_redistribution"]]
    assert of_kind(frame, "calibration_note")["note"].tolist() == [terms["not_for_redistribution_inside_crate"]]
    assert of_kind(frame, "calibration_warning")["note"].tolist() == terms["warnings"]


def test_context_is_the_context_columns_of_the_links_table(networked):
    frame = networked.context()
    expected = ["site_id", "enzyme_id", "enzyme_gene", "matrix", "kin_type", "input_row", *CONTEXT_COLUMNS]
    assert list(frame.columns) == expected
    pd.testing.assert_frame_equal(frame, networked.links.to_pandas()[expected])
    assert frame[CONTEXT_COLUMNS].notna().any().all()


def test_context_reads_a_bundle_made_by_the_function_of_the_same_name(plain, tmp_path):
    out = tmp_path / "ctx"
    table = ptmlink.context(plain.path, out=out, **NETWORK)
    frame = ptmlink.read(out).context()
    pd.testing.assert_frame_equal(frame[CONTEXT_COLUMNS], table.select(CONTEXT_COLUMNS).to_pandas())


def test_context_raises_without_network_context(plain):
    with pytest.raises(ptmlink.BundleError, match="no network context") as info:
        plain.context()
    assert "ptmlink context" in str(info.value) and "score(omnipath=" in str(info.value)


@pytest.mark.parametrize("method", ["scores", "unmapped", "licences", "context"])
def test_without_pandas_the_error_names_the_extra(networked, monkeypatch, method):
    monkeypatch.setitem(sys.modules, "pandas", None)  # makes `import pandas` raise ImportError
    with pytest.raises(ptmlink.PtmlinkError, match=r"pandas is required.*pip install 'ptmlink\[pandas\]'"):
        getattr(networked, method)()
