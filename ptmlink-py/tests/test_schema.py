"""The table score() returns is the links table of schema/links.schema.json, and carries the manifest in its metadata."""

from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import ptmlink

# The Arrow type each schema property names in its x-arrow-type.
ARROW_TYPES = {"Utf8": pa.string(), "Float64": pa.float64(), "UInt32": pa.uint32(), "Boolean": pa.bool_()}


def expected_nullable(prop: dict) -> bool:
    """A property is nullable when its JSON type lists null; an enum without a type is not."""
    t = prop.get("type")
    return isinstance(t, list) and "null" in t


def assert_matches_schema(
    table: pa.Table, schema: dict, context: bool = False, gate: bool = False, calibration: bool = False
) -> None:
    """The required columns, plus the optional context columns (``x-context-columns``) when ``context`` and the optional
    ``gate`` column (``x-gate-columns``, last) when ``gate``."""
    expected = (
        schema["required"]
        + (schema["x-context-columns"] if context else [])
        + (schema["x-gate-columns"] if gate else [])
        + (schema["x-calibration-columns"] if calibration else [])
    )
    assert table.schema.names == expected
    assert set(schema["properties"]) == (
        set(schema["required"])
        | set(schema["x-context-columns"])
        | set(schema["x-gate-columns"])
        | set(schema["x-calibration-columns"])
    )
    for name in expected:
        prop = schema["properties"][name]
        field = table.schema.field(name)
        assert field.type == ARROW_TYPES[prop["x-arrow-type"]], name
        assert field.nullable == expected_nullable(prop), name


def test_returned_table_matches_links_schema(run, links_schema):
    assert_matches_schema(run(), links_schema)


def test_written_links_parquet_matches_links_schema(run, links_schema, tmp_path):
    run(out=tmp_path / "bundle")
    on_disk = pq.read_table(tmp_path / "bundle" / "links.parquet")
    assert_matches_schema(on_disk, links_schema)


def test_manifest_is_in_schema_metadata(run, tmp_path):
    table = run(out=tmp_path / "bundle")
    text = table.schema.metadata[ptmlink.MANIFEST_METADATA_KEY].decode("utf-8")
    manifest = json.loads(text)
    assert manifest["format"] == "ptmlink-links/1"
    assert text == (tmp_path / "bundle" / "manifest.json").read_text(encoding="utf-8")


def test_manifest_metadata_without_out_is_the_same_format(run):
    manifest = json.loads(run().schema.metadata[ptmlink.MANIFEST_METADATA_KEY])
    assert manifest["format"] == "ptmlink-links/1"
    assert manifest["licences"]


@pytest.mark.parametrize("name", ["matrix", "kin_type", "input_row"])
def test_required_columns_are_not_null(run, name):
    assert run().column(name).null_count == 0
