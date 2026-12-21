"""Tests for tools/check_release.py. Each test builds a temporary tree and runs the script on it via --root."""
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "check_release.py"
PACKAGED = "ptmlink-py/python/ptmlink/schema"
SCHEMA_BYTES = '{"title": "invented"}\n'

CARGO = '[package]\nname = "ptmlink"\nversion = "{v}"\n'
PY_CARGO = '[package]\nname = "ptmlink-py"\nversion = "{v}"\n'
PYPROJECT_DYNAMIC = '[project]\nname = "ptmlink"\ndynamic = ["version"]\n'
PYPROJECT_LITERAL = '[project]\nname = "ptmlink"\nversion = "{v}"\n'
CITATION = 'cff-version: 1.2.0\ntitle: "ptmlink"\nversion: "{v}"\ndate-released: {d}\n'
CHANGELOG = "# Changelog\n\n## [Unreleased]\n\n### Added\n\n- Things.\n\n{rest}"


def write(root: Path, rel: str, content: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def tree(root: Path, **overrides) -> Path:
    """A consistent release-ready tree at version 0.1.0. Overrides replace files by relative path."""
    files = {
        "Cargo.toml": CARGO.format(v="0.1.0"),
        "ptmlink-py/Cargo.toml": PY_CARGO.format(v="0.1.0"),
        "ptmlink-py/pyproject.toml": PYPROJECT_DYNAMIC,
        "CITATION.cff": CITATION.format(v="0.1.0", d="2026-12-21"),
        ".zenodo.json": json.dumps({"title": "ptmlink", "version": "0.1.0"}) + "\n",
        "CHANGELOG.md": CHANGELOG.format(rest="## [0.1.0] - 2026-12-21\n\n- First release.\n"),
        "schema/network.schema.json": SCHEMA_BYTES,
        f"{PACKAGED}/network.schema.json": SCHEMA_BYTES,
    }
    files.update(overrides)
    for rel, content in files.items():
        if content is None:
            continue
        write(root, rel, content)
    for rel, content in overrides.items():
        if content is None and (root / rel).exists():
            (root / rel).unlink()
    return root


def run_check(root: Path, *flags: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--root", str(root), *flags], check=False, capture_output=True, text=True
    )


def test_consistent_tree_passes_strict(tmp_path):
    proc = run_check(tree(tmp_path), "--strict-release")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "release check: ok (0 warning(s))" in proc.stdout


def test_development_tree_passes_with_warnings(tmp_path):
    # No CITATION version, no .zenodo.json, and only [Unreleased] in the CHANGELOG: typical during development.
    root = tree(
        tmp_path,
        **{
            "CITATION.cff": 'cff-version: 1.2.0\ntitle: "ptmlink"\n',
            ".zenodo.json": None,
            "CHANGELOG.md": CHANGELOG.format(rest=""),
        },
    )
    proc = run_check(root)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "warning: CITATION.cff has no version" in proc.stdout
    assert "warning: .zenodo.json is missing" in proc.stdout
    assert "no section '## [0.1.0]" in proc.stdout


def test_strict_release_fails_on_missing_metadata(tmp_path):
    root = tree(
        tmp_path,
        **{
            "CITATION.cff": 'cff-version: 1.2.0\ntitle: "ptmlink"\n',
            ".zenodo.json": None,
            "CHANGELOG.md": CHANGELOG.format(rest=""),
        },
    )
    proc = run_check(root, "--strict-release")
    assert proc.returncode == 1
    assert "FAIL: CITATION.cff has no version" in proc.stdout
    assert "FAIL: .zenodo.json is missing" in proc.stdout
    assert "FAIL: CHANGELOG.md has no section" in proc.stdout


def test_zenodo_without_version_key_is_warning_then_failure(tmp_path):
    root = tree(tmp_path, **{".zenodo.json": json.dumps({"title": "ptmlink"}) + "\n"})
    default = run_check(root)
    assert default.returncode == 0
    assert "warning: .zenodo.json has no version key" in default.stdout
    strict = run_check(root, "--strict-release")
    assert strict.returncode == 1
    assert "FAIL: .zenodo.json has no version key" in strict.stdout


def test_cargo_root_mismatch_with_pyproject_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{"ptmlink-py/Cargo.toml": PY_CARGO.format(v="0.2.0")}))
    assert proc.returncode == 1
    assert "ptmlink-py/Cargo.toml has version '0.2.0', Cargo.toml has '0.1.0'" in proc.stdout


def test_literal_pyproject_version_mismatch_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{"ptmlink-py/pyproject.toml": PYPROJECT_LITERAL.format(v="0.1.1")}))
    assert proc.returncode == 1
    assert "ptmlink-py/pyproject.toml has version '0.1.1'" in proc.stdout


def test_literal_pyproject_version_agreeing_passes(tmp_path):
    proc = run_check(tree(tmp_path, **{"ptmlink-py/pyproject.toml": PYPROJECT_LITERAL.format(v="0.1.0")}))
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_pyproject_without_version_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{"ptmlink-py/pyproject.toml": '[project]\nname = "ptmlink"\n'}))
    assert proc.returncode == 1
    assert "declares neither version nor a dynamic version" in proc.stdout


def test_citation_version_mismatch_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{"CITATION.cff": CITATION.format(v="0.2.0", d="2026-12-21")}))
    assert proc.returncode == 1
    assert "CITATION.cff has version '0.2.0'" in proc.stdout


def test_zenodo_version_mismatch_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{".zenodo.json": json.dumps({"version": "0.1.1"}) + "\n"}))
    assert proc.returncode == 1
    assert ".zenodo.json has version '0.1.1'" in proc.stdout


def test_changelog_top_release_older_than_crate_is_development(tmp_path):
    rest = "## [0.0.9] - 2026-01-01\n\n- Earlier.\n"
    proc = run_check(tree(tmp_path, **{"CHANGELOG.md": CHANGELOG.format(rest=rest)}))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "no section '## [0.1.0]" in proc.stdout


def test_changelog_released_section_newer_than_crate_fails(tmp_path):
    rest = "## [0.2.0] - 2026-12-21\n\n- Newer.\n"
    proc = run_check(tree(tmp_path, **{"CHANGELOG.md": CHANGELOG.format(rest=rest)}))
    assert proc.returncode == 1
    assert "newer than the crate '0.1.0'" in proc.stdout


def test_changelog_crate_heading_not_first_fails(tmp_path):
    rest = "## [0.0.9] - 2026-01-01\n\n- Earlier.\n\n## [0.1.0] - 2026-12-21\n\n- First release.\n"
    proc = run_check(tree(tmp_path, **{"CHANGELOG.md": CHANGELOG.format(rest=rest)}))
    assert proc.returncode == 1
    assert "it must be the first" in proc.stdout


def test_changelog_bad_date_fails(tmp_path):
    rest = "## [0.1.0] - RELEASE-DATE\n\n- First release.\n"
    proc = run_check(tree(tmp_path, **{"CHANGELOG.md": CHANGELOG.format(rest=rest)}))
    assert proc.returncode == 1
    assert "not YYYY-MM-DD" in proc.stdout


def test_strict_citation_date_released_mismatch_fails(tmp_path):
    rest = "## [0.1.0] - 2026-12-21\n\n- First release.\n"
    root = tree(
        tmp_path,
        **{
            "CHANGELOG.md": CHANGELOG.format(rest=rest),
            "CITATION.cff": CITATION.format(v="0.1.0", d="2026-12-01"),
        },
    )
    proc = run_check(root, "--strict-release")
    assert proc.returncode == 1
    assert "CITATION.cff has date-released '2026-12-01', CHANGELOG.md '2026-12-21'" in proc.stdout


def test_schema_absent_is_skipped_with_note(tmp_path):
    proc = run_check(tree(tmp_path, **{"schema/network.schema.json": None, f"{PACKAGED}/network.schema.json": None}))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "schema/ is absent: schema copy check skipped" in proc.stdout


def test_schema_copy_differs_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{f"{PACKAGED}/network.schema.json": '{"title": "edited"}\n'}))
    assert proc.returncode == 1
    assert f"{PACKAGED}/network.schema.json differs" in proc.stdout


def test_schema_copy_missing_fails(tmp_path):
    # A placeholder keeps the packaged directory present, so only the copy itself is missing.
    proc = run_check(tree(tmp_path, **{f"{PACKAGED}/network.schema.json": None, f"{PACKAGED}/.keep": ""}))
    assert proc.returncode == 1
    assert f"{PACKAGED}/network.schema.json is missing" in proc.stdout


def test_packaged_directory_missing_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{f"{PACKAGED}/network.schema.json": None}))
    assert proc.returncode == 1
    assert f"{PACKAGED}/ is missing" in proc.stdout


def test_extra_packaged_schema_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{f"{PACKAGED}/extra.schema.json": SCHEMA_BYTES}))
    assert proc.returncode == 1
    assert f"{PACKAGED}/extra.schema.json has no counterpart" in proc.stdout


def test_missing_root_cargo_fails(tmp_path):
    proc = run_check(tree(tmp_path, **{"Cargo.toml": None}))
    assert proc.returncode == 1
    assert "Cargo.toml is missing" in proc.stdout


def test_workspace_inherited_version_is_followed(tmp_path):
    root = tree(
        tmp_path,
        **{
            "Cargo.toml": '[workspace]\nmembers = ["ptmlink-py"]\n\n[workspace.package]\nversion = "0.1.0"\n\n'
            '[package]\nname = "ptmlink"\nversion.workspace = true\n',
            "ptmlink-py/Cargo.toml": '[package]\nname = "ptmlink-py"\nversion.workspace = true\n',
        },
    )
    proc = run_check(root)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_malformed_zenodo_json_is_a_clean_failure(tmp_path):
    root = tree(tmp_path, **{".zenodo.json": "{not json"})
    proc = subprocess.run([sys.executable, str(SCRIPT), "--root", str(root)], capture_output=True, text=True)
    assert proc.returncode == 1
    assert "release check: FAIL" in proc.stdout and ".zenodo.json" in proc.stdout
    assert "Traceback" not in proc.stderr


def test_malformed_toml_is_a_clean_failure(tmp_path):
    for rel in ("Cargo.toml", "ptmlink-py/pyproject.toml"):
        root = tree(tmp_path / rel.replace("/", "_"), **{rel: "[package\nversion = "})
        proc = subprocess.run([sys.executable, str(SCRIPT), "--root", str(root)], capture_output=True, text=True)
        assert proc.returncode == 1, rel
        assert "release check: FAIL" in proc.stdout and rel in proc.stdout
        assert "Traceback" not in proc.stderr


def test_py_licence_copy_must_match_root(tmp_path):
    ok = tree(tmp_path / "ok", **{"LICENSE": "BSD invented\n", "ptmlink-py/LICENSE": "BSD invented\n"})
    assert run_check(ok, "--strict-release").returncode == 0
    differs = tree(tmp_path / "d", **{"LICENSE": "BSD invented\n", "ptmlink-py/LICENSE": "other\n"})
    proc = run_check(differs)
    assert proc.returncode == 1 and "ptmlink-py/LICENSE differs from LICENSE" in proc.stdout + proc.stderr
    missing = tree(tmp_path / "m", **{"LICENSE": "BSD invented\n"})
    proc = run_check(missing)
    assert proc.returncode == 1 and "ptmlink-py/LICENSE is missing" in proc.stdout + proc.stderr
