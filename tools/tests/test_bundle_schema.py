"""The manifest, links and edges schemas against a bundle written by the Rust writer from the INVENTED fixtures.

Needs `jsonschema` (run with `uvx --with pytest --with jsonschema pytest tools/tests/test_bundle_schema.py`) and a Rust
toolchain: the bundle comes from `cargo run --example write_fixture_bundle`. The tests skip when either is missing.
The parquet tables are also checked when `pyarrow` is importable. No Kinase Library value is involved.
"""
import csv
import json
import shutil
import subprocess
from pathlib import Path

import pytest

jsonschema = pytest.importorskip("jsonschema")

ROOT = Path(__file__).resolve().parents[2]
SCHEMA = ROOT / "schema"


def load(name: str) -> dict:
    return json.loads((SCHEMA / name).read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def bundle(tmp_path_factory) -> Path:
    if shutil.which("cargo") is None:
        pytest.skip("cargo not found")
    out = tmp_path_factory.mktemp("bundle") / "out"
    run = subprocess.run(
        ["cargo", "run", "--quiet", "--example", "write_fixture_bundle", "--", str(out)],
        cwd=ROOT, capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stderr
    return out


def test_schemas_are_valid_json_schemas():
    for name in ("manifest.schema.json", "links.schema.json", "edges.schema.json"):
        jsonschema.Draft202012Validator.check_schema(load(name))


def test_manifest_validates(bundle):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator(load("manifest.schema.json")).validate(manifest)
    assert manifest["format"] == "ptmlink-links/1"
    assert manifest["licences"]["licences"][0] == "CC BY-NC-SA 3.0"


def test_manifest_counts_are_consistent(bundle):
    c = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))["counts"]
    assert c["sites"]["read"] == c["sites"]["used"] + c["sites"]["unused"] == sum(c["sites"]["unused_by_reason"].values()) + c["sites"]["used"]
    assert c["links"]["evaluated"] == c["links"]["kept"] + c["links"]["dropped"]["total"]
    assert c["links"]["kept"] == c["links"]["written"]
    assert c["edges"]["written"] + sum(c["edges"]["not_written"].values()) == c["links"]["written"]


def test_manifest_schema_refuses_a_broken_manifest(bundle):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    validator = jsonschema.Draft202012Validator(load("manifest.schema.json"))
    for mutate in (
        lambda m: m.update(format="ptmlink-links/2"),
        lambda m: m["inputs"]["library"].update(licence="MIT"),
        lambda m: m["inputs"]["sites"].update(sha256="short"),
        lambda m: m.pop("counts"),
    ):
        bad = json.loads(json.dumps(manifest))
        mutate(bad)
        assert not validator.is_valid(bad)


def test_csv_files_have_the_documented_columns(bundle):
    links = load("links.schema.json")["required"]
    with (bundle / "links.csv").open(newline="", encoding="utf-8") as f:
        assert next(csv.reader(f)) == links
    with (bundle / "sites.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    assert len(rows) == manifest["counts"]["sites"]["read"]


def test_parquet_tables_validate(bundle):
    pq = pytest.importorskip("pyarrow.parquet")
    for file, schema_name in (("links.parquet", "links.schema.json"), ("edges.parquet", "edges.schema.json")):
        schema = load(schema_name)
        table = pq.read_table(bundle / file)
        assert table.column_names == schema["required"]
        validator = jsonschema.Draft202012Validator(schema)
        rows = table.to_pylist()
        assert rows
        for row in rows:
            validator.validate(row)
