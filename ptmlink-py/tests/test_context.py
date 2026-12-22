"""Network context columns (v0.2, task 8.3) on the INVENTED networks of ``tests/fixtures/networks/context``.

The expected values are computed here by a dense linear solve on the invented graph, not by ptmlink.
"""

from __future__ import annotations

import json

import numpy as np
import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
import pytest

import ptmlink

from conftest import FIXTURES
from test_schema import assert_matches_schema

NETS = FIXTURES / "networks" / "context"
OMNIPATH = NETS / "omnipath"
STRING_LINKS = NETS / "string" / "9606.protein.links.v12.0.txt"
STRING_ALIASES = NETS / "string" / "9606.protein.aliases.v12.0.txt"
R, TOL, MAX_ITER = 0.3, 1e-13, 100_000
THRESHOLD = 500
COLUMNS = ["context_omnipath", "context_omnipath_dc", "context_string", "context_string_dc"]

# The invented networks, written out by hand (the same edges as tests/fixtures/make_fake_networks.py).
OMNI_EDGES = [
    ("Q0FAK1", "Q0FAK2", 0.9),
    ("Q0FAK2", "Q0SEQ1", 0.8),
    ("Q0FAK1", "Q0SEQ1", 0.5),
    ("Q0SEQ1", "Q0SEQ2", 0.4),
    ("Q0FAK2", "Q0SEQ2", 0.6),
    ("Q0FAK3", "Q0NETA", 1.0),
]
OMNI_NODES = ["Q0FAK1", "Q0FAK2", "Q0FAK3", "Q0ISO1", "Q0NETA", "Q0SEQ1", "Q0SEQ2"]
STRING_EDGES = [("Q0FAK1", "Q0FAK2", 0.9), ("Q0FAK1", "Q0SEQ1", 0.7), ("Q0SEQ1", "Q0FAK3", 0.999), ("Q0FAK4", "Q0SEQ1", 0.8)]
STRING_NODES = ["Q0FAK1", "Q0FAK2", "Q0FAK3", "Q0FAK4", "Q0SEQ1"]


def dense(nodes, edges, kinase, substrate):
    """(raw, dc) of the walk from ``kinase`` to ``substrate``; None where either is not a node."""
    if kinase not in nodes or substrate not in nodes:
        return None, None
    n = len(nodes)
    idx = {a: i for i, a in enumerate(nodes)}
    w = np.zeros((n, n))
    for a, b, x in edges:
        w[idx[a], idx[b]] = w[idx[b], idx[a]] = x
    d = w.sum(axis=0)
    m = np.divide(w, d, out=np.zeros_like(w), where=d > 0)
    e = np.zeros(n)
    e[idx[kinase]] = R
    p = np.linalg.solve(np.eye(n) - (1 - R) * m, e)
    # pi: degree / volume of the connected component
    comp = list(range(n))
    for _ in range(n):
        for i in range(n):
            for j in range(n):
                if w[i, j] > 0:
                    comp[i] = min(comp[i], comp[j])
    s = idx[substrate]
    vol = sum(d[j] for j in range(n) if comp[j] == comp[s])
    pi = d[s] / vol if d[s] > 0 else 0.0
    return float(p[s]), (float(p[s] / pi) if pi > 0 else None)


@pytest.fixture
def network_kwargs():
    return dict(
        omnipath=OMNIPATH,
        string_links=STRING_LINKS,
        string_aliases=STRING_ALIASES,
        string_threshold=THRESHOLD,
        rwr=(R, TOL, MAX_ITER),
    )


def sites_by_row(bundle_dir):
    sites = pacsv.read_csv(
        bundle_dir / "sites.csv",
        convert_options=pacsv.ConvertOptions(column_types={"uniprot": pa.string()}, null_values=[""]),
    ).to_pydict()
    return {r: u for r, u in zip(sites["input_row"], sites["uniprot"]) if u}


def test_context_columns_equal_a_dense_computation(run, network_kwargs, tmp_path):
    out = tmp_path / "bundle"
    table = run(out=out, **network_kwargs)
    assert table.schema.names[-4:] == COLUMNS
    sites = sites_by_row(out)
    rows = table.to_pydict()
    seen_value = seen_null = 0
    for i, (enzyme, row) in enumerate(zip(rows["enzyme_id"], rows["input_row"])):
        sub = sites.get(row)
        for first, (nodes, edges) in ((0, (OMNI_NODES, OMNI_EDGES)), (2, (STRING_NODES, STRING_EDGES))):
            raw, dc = dense(nodes, edges, enzyme, sub)
            for col, want in ((COLUMNS[first], raw), (COLUMNS[first + 1], dc)):
                got = rows[col][i]
                if want is None:
                    assert got is None, (col, enzyme, sub)
                else:
                    assert got == pytest.approx(want, rel=1e-9, abs=1e-12), (col, enzyme, sub)
            seen_value += raw is not None
            seen_null += raw is None
    assert seen_value and seen_null


def test_the_returned_table_matches_the_schema_with_context(run, links_schema, network_kwargs):
    assert_matches_schema(run(**network_kwargs), links_schema, context=True)
    assert_matches_schema(run(), links_schema, context=False)


def test_null_is_not_zero(run, network_kwargs):
    rows = run(**network_kwargs).to_pydict()
    for i, enzyme in enumerate(rows["enzyme_id"]):
        if enzyme == "Q0FAK3":  # in OmniPath, cannot reach the substrates: a real zero
            assert rows["context_omnipath"][i] == 0.0
        if enzyme in ("Q0FAK4", "Q0FAK5"):  # not nodes of OmniPath
            assert rows["context_omnipath"][i] is None
            assert rows["context_omnipath_dc"][i] is None


def test_one_network_leaves_the_other_columns_null(run, tmp_path):
    out = tmp_path / "bundle"
    table = run(out=out, omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER))
    assert table.schema.names[-4:] == COLUMNS
    assert table.column("context_string").null_count == table.num_rows
    assert table.column("context_string_dc").null_count == table.num_rows
    assert table.column("context_omnipath").null_count < table.num_rows
    manifest = json.loads(table.schema.metadata[ptmlink.MANIFEST_METADATA_KEY])
    assert manifest["context"]["networks"]["string"] is None
    assert ptmlink.check(out).ok


def test_manifest_counts_and_string_statement(run, network_kwargs, tmp_path):
    out = tmp_path / "bundle"
    table = run(out=out, **network_kwargs)
    ctx = ptmlink.read(out).manifest["context"]
    for name, col in (("omnipath", "context_omnipath"), ("string", "context_string")):
        counts = ctx["networks"][name]["counts"]
        assert counts["links"] == table.num_rows
        assert counts["links_null_context"] == table.column(col).null_count
        assert sum(counts["null_by_reason"].values()) == counts["links_null_context"]
    st = ctx["networks"]["string"]
    assert st["threshold"] == THRESHOLD and st["licence"] == "CC BY 4.0"
    assert "CC BY 4.0" in st["credit"] and "Changes made by ptmlink" in st["credit"]
    assert ctx["rwr"] == {"restart": R, "tol": TOL, "max_iter": MAX_ITER}
    assert ptmlink.check(out).ok


def test_a_network_needs_its_parameters(run):
    with pytest.raises(ptmlink.InputError, match="no default") as e:
        run(omnipath=OMNIPATH)
    assert e.value.hint and "rwr" in e.value.hint
    with pytest.raises(ptmlink.InputError, match="threshold"):
        run(string_links=STRING_LINKS, string_aliases=STRING_ALIASES, rwr=(R, TOL, MAX_ITER))
    with pytest.raises(ptmlink.InputError):
        run(rwr=(R, TOL, MAX_ITER))  # parameters without a network
    with pytest.raises(ptmlink.InputError, match="restart"):
        run(omnipath=OMNIPATH, rwr=(0.0, TOL, MAX_ITER))
    with pytest.raises(ptmlink.InputError, match="keys"):
        run(omnipath=OMNIPATH, rwr={"restart": R})
    with pytest.raises(ptmlink.InputError):
        run(omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER), string_threshold=2000)


def test_rwr_as_a_dict(run):
    a = run(omnipath=OMNIPATH, rwr={"restart": R, "tol": TOL, "max_iter": MAX_ITER})
    b = run(omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER))
    assert a.equals(b)


def test_context_function_equals_score_with_context(run, network_kwargs, tmp_path):
    plain = tmp_path / "plain"
    run(out=plain)
    direct = run(**network_kwargs)
    derived_dir = tmp_path / "derived"
    derived = ptmlink.context(plain, out=derived_dir, **network_kwargs)
    assert derived.schema.names == direct.schema.names
    for name in direct.schema.names:
        assert derived.column(name).equals(direct.column(name)), name
    assert ptmlink.check(derived_dir).ok
    assert ptmlink.check(plain).ok  # the parent is untouched
    manifest = ptmlink.read(derived_dir).manifest
    parent = manifest["context"]["parent"]
    assert len(parent["manifest_sha256"]) == 64
    assert {o["file"] for o in parent["outputs"]} >= {"links.parquet", "edges.parquet", "sites.csv"}
    # without out: a temporary bundle, the table and its manifest come back
    again = ptmlink.context(plain, omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER))
    assert ptmlink.MANIFEST_METADATA_KEY in again.schema.metadata
    assert pq.read_table(derived_dir / "links.parquet").num_rows == derived.num_rows


def test_context_refuses_a_bundle_with_context_and_a_missing_network(run, network_kwargs, tmp_path):
    with_ctx = tmp_path / "with"
    run(out=with_ctx, **network_kwargs)
    with pytest.raises(ptmlink.InputError, match="already has context"):
        ptmlink.context(with_ctx, out=tmp_path / "again", **network_kwargs)
    with pytest.raises(ptmlink.InputError, match="no network"):
        ptmlink.context(with_ctx, out=tmp_path / "none", rwr=None)
    with pytest.raises(ptmlink.InputError):
        ptmlink.context(tmp_path / "missing", out=tmp_path / "x", omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER))


def test_context_is_deterministic_across_thread_counts(run, network_kwargs):
    one = run(threads=1, **network_kwargs)
    four = run(threads=4, **network_kwargs)
    assert one.equals(four)
