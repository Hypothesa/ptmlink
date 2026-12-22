"""Tests for tools/check_calibration_assets.py on INVENTED assets built in a temporary folder (nothing is committed:
a calibration*.json is never in git)."""
import hashlib
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT / "tools" / "check_calibration_assets.py"


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


tool = load(TOOL, "check_calibration_assets")
attr = load(ROOT / "tools" / "make_calibration_attribution.py", "make_calibration_attribution")

V = "9.9.9"


def calibration(licence="CC BY-NC-SA 3.0", version=V) -> dict:
    return {
        "format": "ptmlink-calibration/1",
        "generator": {"name": "ptmlink", "version": version, "git_commit": None},
        "created": "2026-12-22T00:00:00Z",
        "licence": {
            "licence": licence,
            "attribution": {"text": "Invented.", "citations": [
                {"authors": "A.", "title": "T1", "journal": "J", "year": 2023, "volume": "1", "pages": "1", "doi": "10.0000/one"},
                {"authors": "B.", "title": "T2", "journal": "J", "year": 2024, "volume": "2", "pages": "2", "doi": "10.0000/two"}]},
            "string": None, "omnipath": None,
            "curated_resources": [{"source_db": "invdb", "rows": 1, "licences": ["CC BY 4.0"], "rows_without_licence": 0,
                                   "licence_unknown": False}],
            "not_for_redistribution_inside_crate": "x", "warnings": [],
        },
    }


def assets(tmp_path, doc=None) -> tuple[Path, dict[str, str]]:
    doc = doc or calibration()
    cal = tmp_path / f"calibration-{V}.json"
    cal.write_text(json.dumps(doc))
    assert attr.main([str(cal)]) == 0  # writes LICENSE-calibration.txt and ATTRIBUTION-calibration.md next to it
    return tmp_path, {V: hashlib.sha256(cal.read_bytes()).hexdigest()}


def test_a_complete_pinned_set_passes(tmp_path):
    d, pins = assets(tmp_path)
    assert tool.check_assets(d, V, pins) == []


def test_a_missing_asset_is_a_loud_failure(tmp_path):
    d, pins = assets(tmp_path)
    for name in tool.asset_names(V):
        (d / name).rename(d / (name + ".moved"))
        problems = tool.check_assets(d, V, pins)
        assert problems == [f"asset is missing: {name}"], problems
        (d / (name + ".moved")).rename(d / name)


def test_an_empty_asset_fails(tmp_path):
    d, pins = assets(tmp_path)
    (d / "ATTRIBUTION-calibration.md").write_text("")
    assert tool.check_assets(d, V, pins) == ["asset is empty: ATTRIBUTION-calibration.md"]


def test_an_unpinned_version_and_a_wrong_pin_fail(tmp_path):
    d, pins = assets(tmp_path)
    assert any("not pinned" in p for p in tool.check_assets(d, V, {}))
    assert any("the pinned one is" in p for p in tool.check_assets(d, V, {V: "0" * 64}))


def test_a_wrong_licence_or_generator_version_fails(tmp_path):
    d, _ = assets(tmp_path)  # the attribution tool itself refuses a non-CC licence, so change the asset afterwards
    cal = d / f"calibration-{V}.json"
    cal.write_text(json.dumps(calibration("MIT")))
    pins = {V: hashlib.sha256(cal.read_bytes()).hexdigest()}
    assert any("does not name CC BY-NC-SA 3.0" in p for p in tool.check_assets(d, V, pins))
    cal.write_text(json.dumps(calibration(version="1.0.0")))
    pins = {V: hashlib.sha256(cal.read_bytes()).hexdigest()}
    assert any("generator.version" in p for p in tool.check_assets(d, V, pins))


def test_an_unknown_curated_licence_in_a_release_asset_fails(tmp_path):
    doc = calibration()
    doc["licence"]["curated_resources"][0].update({"licences": [], "rows_without_licence": 1, "licence_unknown": True})
    cal = tmp_path / f"calibration-{V}.json"
    cal.write_text(json.dumps(doc))
    assert attr.main([str(cal), "--allow-unknown-licence"]) == 0
    pins = {V: hashlib.sha256(cal.read_bytes()).hexdigest()}
    problems = tool.check_assets(tmp_path, V, pins)
    assert any("unknown licence" in x and "invdb" in x for x in problems), problems
    doc2 = calibration()
    doc2["licence"]["no_redistribution"] = True
    cal.write_text(json.dumps(doc2))
    pins = {V: hashlib.sha256(cal.read_bytes()).hexdigest()}
    assert any("no_redistribution" in x for x in tool.check_assets(tmp_path, V, pins))


def test_an_attribution_without_a_doi_fails(tmp_path):
    d, pins = assets(tmp_path)
    p = d / "ATTRIBUTION-calibration.md"
    p.write_text(p.read_text().replace("10.0000/two", "removed"))
    assert any("lacks the DOI 10.0000/two" in x for x in tool.check_assets(d, V, pins))


def test_the_pin_table_parser_reads_a_table_and_the_real_source():
    src = 'pub const CALIBRATION_PINS: &[(&str, &str)] = &[\n    // a comment ("1.0.0", "x")\n    ("0.2.0", "%s"),\n    ("0.3.0", "%s"),\n];' % ("a" * 64, "b" * 64)
    assert tool.parse_pin_table(src) == {"0.2.0": "a" * 64, "0.3.0": "b" * 64}
    assert tool.parse_pin_table("pub const CALIBRATION_PINS: &[(&str, &str)] = &[];") == {}
    real = (ROOT / "src" / "fetch.rs").read_text(encoding="utf-8")
    pins = tool.parse_pin_table(real)  # raises if the constant is renamed or reshaped
    for v, h in pins.items():
        assert len(h) == 64 and h == h.lower()


def test_the_script_exits_1_on_a_problem_and_0_when_clean(tmp_path, capsys):
    d, pins = assets(tmp_path)
    src = tmp_path / "fetch.rs"
    src.write_text('pub const CALIBRATION_PINS: &[(&str, &str)] = &[("%s", "%s")];' % (V, pins[V]))
    assert tool.main([str(d), V, "--source", str(src)]) == 0
    src.write_text("pub const CALIBRATION_PINS: &[(&str, &str)] = &[];")
    assert tool.main([str(d), V, "--source", str(src)]) == 1
    assert tool.main([str(d), "v" + V, "--source", str(src)]) == 1
    assert "FAIL" in capsys.readouterr().out


def test_the_verification_workflow_is_read_only_and_manual():
    """`.github/workflows/calibration-assets.yml`: workflow_dispatch only, contents: read, no command that uploads or edits."""
    text = (ROOT / ".github" / "workflows" / "calibration-assets.yml").read_text(encoding="utf-8")
    code = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
    on_block = code.split("jobs:")[0]
    assert "workflow_dispatch:" in on_block and "tag:" in on_block
    for trigger in ("push:", "pull_request", "release:", "schedule:", "workflow_call", "workflow_run"):
        assert trigger not in on_block, trigger
    assert code.count("permissions:") == 1 and "contents: read" in code
    assert "write" not in code.replace("read-only", "")  # no write permission of any kind
    for forbidden in ("gh release upload", "gh release edit", "gh release create", "gh release delete", "gh api",
                      "git push", "git tag", "gh workflow run", "cargo publish", "twine", "upload-artifact"):
        assert forbidden not in code, forbidden
    assert "gh release download" in code and "tools/check_calibration_assets.py" in code
    assert "fetch calibration" in code and "--from-file" in code
