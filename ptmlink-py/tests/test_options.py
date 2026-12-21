"""Options of score(): what each one keeps, writes and records in the manifest, and how bad values are refused."""

from __future__ import annotations

import json

import pyarrow.compute as pc
import pytest

import ptmlink


def manifest_of(table) -> dict:
    return json.loads(table.schema.metadata[ptmlink.MANIFEST_METADATA_KEY])


def test_top_k_keeps_at_most_one_link_per_site(run):
    full = run()
    top = run(top_k=1)
    counts = pc.value_counts(top.column("site_id")).to_pylist()
    assert all(c["counts"] == 1 for c in counts)
    assert top.num_rows < full.num_rows
    assert manifest_of(top)["options"]["top_k"] == 1


def test_top_k_keeps_the_best_link_of_each_site(run):
    full = run().to_pylist()
    top = run(top_k=1).to_pylist()
    best = {}
    for row in full:
        cur = best.get(row["site_id"])
        if cur is None or row["percentile"] > cur["percentile"]:
            best[row["site_id"]] = row
    assert {r["enzyme_id"] for r in top} == {r["enzyme_id"] for r in best.values()}


def test_min_percentile_keeps_exactly_the_links_at_or_above(run):
    full = run()
    kept = run(min_percentile=50)
    expected = full.filter(pc.greater_equal(full.column("percentile"), 50.0))
    assert kept.num_rows == expected.num_rows
    assert kept.equals(expected)
    assert all(p >= 50 for p in kept.column("percentile").to_pylist())
    assert manifest_of(kept)["counts"]["links"]["dropped"]["min_percentile"] > 0


def test_include_noncanonical_is_recorded(run):
    assert manifest_of(run())["options"]["include_noncanonical"] is False
    assert manifest_of(run(include_noncanonical=True))["options"]["include_noncanonical"] is True


def test_parity_false_is_recorded_and_the_schema_is_unchanged(run, links_schema):
    table = run(parity=False)
    assert manifest_of(table)["options"]["parity"] is False
    assert manifest_of(run())["options"]["parity"] is True
    assert table.schema.names == links_schema["required"]


def test_csv_writes_links_csv_only_with_out(run, tmp_path):
    run(out=tmp_path / "with_csv", csv=True)
    run(out=tmp_path / "no_csv", csv=False)
    assert (tmp_path / "with_csv" / "links.csv").is_file()
    assert not (tmp_path / "no_csv" / "links.csv").exists()


def test_out_refuses_a_non_empty_folder_until_overwrite(run, tmp_path):
    out = tmp_path / "bundle"
    run(out=out)
    with pytest.raises(ptmlink.BundleError, match="is not empty") as info:
        run(out=out)
    assert info.value.hint and "overwrite" in info.value.hint
    run(out=out, overwrite=True)
    assert ptmlink.check(out).ok


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"top_k": 0}, "top_k must be at least 1"),
        ({"min_percentile": 150}, "min_percentile must be a number from 0 to 100"),
    ],
)
def test_bad_option_is_an_input_error_with_a_hint_slot(run, kwargs, message):
    with pytest.raises(ptmlink.InputError, match=message) as info:
        run(**kwargs)
    assert isinstance(info.value, ptmlink.PtmlinkError)
    assert info.value.hint is None or isinstance(info.value.hint, str)
