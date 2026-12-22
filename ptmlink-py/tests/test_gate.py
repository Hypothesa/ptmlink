"""The expression gate (v0.2, task 9.1) on the INVENTED fake library, sites and sequences. No Kinase Library data."""

from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import ptmlink

from conftest import FIXTURES
from test_schema import assert_matches_schema

# Q0FAK1..Q0FAK3 are the Ser/Thr kinases of the fake library, Q0FAK4 and Q0FAK5 the tyrosine ones.
DETECTED = ["Q0FAK1", "Q0FAK3", "Q0FAK5", "Q0OTH1"]


def gate_of(table: pa.Table) -> dict[str, set[bool | None]]:
    """The set of gate values of each enzyme."""
    out: dict[str, set[bool | None]] = {}
    for enzyme, gate in zip(table.column("enzyme_id").to_pylist(), table.column("gate").to_pylist(), strict=True):
        out.setdefault(enzyme, set()).add(gate)
    return out


def manifest_of(table: pa.Table) -> dict:
    return json.loads(table.schema.metadata[ptmlink.MANIFEST_METADATA_KEY])


def test_a_list_in_memory_gives_the_gate_column(run, links_schema):
    t = run(expressed=DETECTED)
    assert_matches_schema(t, links_schema, gate=True)
    assert t.schema.field("gate").type == pa.bool_() and t.schema.field("gate").nullable
    assert gate_of(t) == {
        "Q0FAK1": {True},
        "Q0FAK2": {False},
        "Q0FAK3": {True},
        "Q0FAK4": {False},
        "Q0FAK5": {True},
    }


def test_nothing_is_dropped(run):
    with_gate, without = run(expressed=DETECTED), run()
    assert without.schema.names == with_gate.schema.names[:-1]
    assert with_gate.drop_columns(["gate"]).equals(without)


def test_a_series_a_set_a_generator_and_a_pyarrow_array_are_accepted(run):
    pd = pytest.importorskip("pandas")
    want = run(expressed=DETECTED).column("gate").to_pylist()
    for given in (pd.Series(DETECTED), set(DETECTED), (a for a in DETECTED), pa.array(DETECTED), tuple(DETECTED)):
        assert run(expressed=given).column("gate").to_pylist() == want
    label = manifest_of(run(expressed=pd.Series(DETECTED)))["gate"]["expressed"]["file"]
    assert label == "in-memory accessions (Series)"


def test_a_file_is_read_as_the_cli_reads_it(run, tmp_path):
    want = run(expressed=DETECTED).column("gate").to_pylist()
    for name, text in [("e.csv", "uniprot\nQ0FAK1\nQ0FAK3\nQ0FAK5\n"), ("e.tsv", "uniprot\nQ0FAK1\nQ0FAK3\nQ0FAK5\n")]:
        p = tmp_path / name
        p.write_text(text)
        assert run(expressed=p).column("gate").to_pylist() == want
        assert run(expressed=str(p)).column("gate").to_pylist() == want
    p = tmp_path / "e.parquet"
    pq.write_table(pa.table({"uniprot": ["Q0FAK1", "Q0FAK3", "Q0FAK5"]}), p)
    assert run(expressed=p).column("gate").to_pylist() == want


def test_the_manifest_has_the_block(run, tmp_path):
    m = manifest_of(run(expressed=DETECTED + ["Q0FAK1"]))
    g = m["gate"]
    assert g["expressed"]["rows_read"] == 5 and g["expressed"]["accessions"] == 4
    assert g["expressed"]["duplicates"] == 1 and g["expressed"]["invalid"] == 0
    assert g["kinases"] == {
        "in_kinome": 5,
        "detected": 3,
        "not_detected": 2,
        "without_accession": 0,
        "invalid_accession": 0,
    }
    assert g["links"]["null"] == 0 and g["links"]["true"] > 0 and g["links"]["false"] > 0
    assert "not evidence" in g["note"]


def test_the_written_bundle_checks_and_is_read_back(run, tmp_path):
    out = tmp_path / "bundle"
    run(expressed=DETECTED, out=out, csv=True)
    assert ptmlink.check(out).ok
    b = ptmlink.read(out)
    assert b.links.schema.names[-1] == "gate"
    assert b.manifest["gate"]["links"]["true"] == sum(v is True for v in b.links.column("gate").to_pylist())


def test_context_on_a_gated_bundle_keeps_the_gate_last(run, tmp_path):
    from test_context import OMNIPATH, R, TOL, MAX_ITER

    parent = tmp_path / "parent"
    run(expressed=DETECTED, out=parent)
    t = ptmlink.context(parent, omnipath=OMNIPATH, rwr=(R, TOL, MAX_ITER), out=tmp_path / "ctx")
    assert t.schema.names[-1] == "gate" and t.schema.names[10] == "context_omnipath"
    assert t.column("gate").to_pylist() == pq.read_table(parent / "links.parquet").column("gate").to_pylist()
    assert ptmlink.check(tmp_path / "ctx").ok


def test_the_errors_are_input_errors_with_the_reason(run, tmp_path):
    def refused(expressed, what):
        with pytest.raises(ptmlink.InputError) as e:
            run(expressed=expressed)
        assert what in str(e.value), str(e.value)
        return e.value

    bad = tmp_path / "bad.csv"
    bad.write_text("uniprot,gene\nQ0FAK1,FAKA\n")
    refused(bad, "more than one column")
    bad.write_text("accession\nQ0FAK1\n")
    refused(bad, "must be exactly `uniprot`")
    bad.write_text("uniprot\n")
    refused(bad, "no accession")
    refused(["Q0FAK1", "not an accession"], "line 3")
    e = refused(["Q0FAK1", "P12345-2"], "isoform_not_canonical")
    assert "not evidence" in (e.hint or "")
    refused([], "no accession")
    refused(["Q0FAK1", 5], "not a UniProt accession string")
    pd = pytest.importorskip("pandas")
    refused(pd.DataFrame({"uniprot": ["Q0FAK1"], "gene": ["FAKA"]}), "several columns")
    refused({"Q0FAK1": 1}, "got a mapping")
    refused(tmp_path / "missing.csv", "missing.csv")


def test_the_same_inputs_give_the_same_table(run):
    a, b = run(expressed=DETECTED), run(expressed=list(reversed(DETECTED)))
    assert a.equals(b)


def test_the_package_schema_has_the_gate_column(links_schema):
    assert links_schema["x-gate-columns"] == ["gate"]
    prop = links_schema["properties"]["gate"]
    assert prop["x-arrow-type"] == "Boolean" and "null" in prop["type"]
    assert "not evidence" in prop["description"]
