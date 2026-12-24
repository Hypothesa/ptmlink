"""``ptmlink.calibrate`` and ``score(calibration=...)`` (task 9.3) on INVENTED data only.

The library is a copy of the fake Kinase Library (``tests/fixtures/fake_kl``) with an invented ``provenance.json``; the
sites, sequences, networks, expressed list and curated pairs are those of ``tests/fixtures/calibration/`` (made by
``tests/fixtures/make_calibration_fixtures.py``). The expected probabilities are recomputed here from the numbers of
``calibration.json``. No Kinase Library, STRING, OmniPath or curated-pair value is involved.
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
from pathlib import Path

import pyarrow as pa
import pytest

import ptmlink

from conftest import FIXTURES, REPO
from test_schema import assert_matches_schema

CAL = FIXTURES / "calibration"
SHA = "ab" * 32
NETWORK = {
    "string_links": CAL / "string" / "9606.protein.links.v12.0.txt",
    "string_aliases": CAL / "string" / "9606.protein.aliases.v12.0.txt",
    "string_threshold": 400,
    "omnipath": CAL / "omnipath",
    "rwr": (0.3, 1e-12, 100_000),
}
GRID = (0.01, 100.0, 5)


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("calibration")
    lib = root / "lib" / "databases"
    shutil.copytree(FIXTURES / "fake_kl", lib)
    (root / "lib" / "provenance.json").write_text(
        json.dumps(
            {
                "source": "pypi-sdist",
                "package": "kinase-library",
                "version": "9.9.9",
                "url": "https://example.invalid/invented.tar.gz",
                "sha256": SHA,
                "path": None,
                "retrieved": "2026-12-22",
            }
        )
    )
    cache = root / "cache"
    links = root / "links"
    ptmlink.score(
        CAL / "sites.csv",
        CAL / "sequences.fasta",
        lib,
        out=links,
        cache=cache,
        expressed=CAL / "expressed.csv",
        **NETWORK,
    )
    out = root / "cal"
    summary = ptmlink.calibrate(
        links, CAL / "curated.csv", out, lambdas=GRID, percentile_clip=0.001, folds=3
    )
    return {"root": root, "lib": lib, "cache": cache, "links": links, "cal": out, "summary": summary}


def score_with(env, calibration, **overrides):
    kwargs = {
        "cache": env["cache"],
        "expressed": CAL / "expressed.csv",
        "calibration": calibration,
        **NETWORK,
        **overrides,
    }
    return ptmlink.score(CAL / "sites.csv", CAL / "sequences.fasta", env["lib"], **kwargs)


def test_calibrate_returns_a_summary_and_writes_the_two_files(env):
    s = env["summary"]
    assert (env["cal"] / "calibration.json").is_file() and (env["cal"] / "report.md").is_file()
    assert (s["rows"], s["positives"], s["negatives"]) == (174, 62, 112)
    assert (s["sites_used"], s["sites_without_positive"], s["kinases"], s["proteins"]) == (62, 0, 5, 31)
    assert set(s["context_variants"]) == {"omnipath", "string"}
    assert set(s["context_variants"].values()) <= {"raw", "dc"}
    for split in ("kinase", "protein"):
        assert s[split]["folds"] == 3 and 0.0 <= s[split]["auroc"] <= 1.0 and s[split]["n"] == 174
    assert s["calibration"].endswith("calibration.json") and isinstance(s["warnings"], list)
    doc = json.loads((env["cal"] / "calibration.json").read_text())
    assert doc["format"] == "ptmlink-calibration/1"
    assert doc["licence"]["licence"] == "CC BY-NC-SA 3.0"
    assert "not part of the BSD-3-Clause" in doc["licence"]["not_for_redistribution_inside_crate"]


def recompute(doc: dict, row: dict) -> float:
    m = doc["model"]
    c = m["percentile_clip"]
    q = min(max(row["percentile"] / 100.0, c), 1.0 - c)
    cols = {e["network"]: e["column"] for e in m["context"]}
    eta = m["intercept"]
    for f in m["features"]:
        name = f["name"]
        if name == "logit_percentile":
            x = math.log(q / (1.0 - q))
        elif name == "log2_score":
            x = row["log2_score"]
        elif name == "gate":
            x = 0.0 if row["gate"] is None else float(row["gate"])
        elif name == "gate_missing":
            x = float(row["gate"] is None)
        elif name.startswith("context_"):
            v = row[cols[name.removeprefix("context_")]]
            x = 0.0 if v is None else v
        else:
            v = row[cols[name.removeprefix("missing_")]]
            x = float(v is None)
        eta += f["coefficient"] * (x - f["mean"]) / f["sd"]
    p = 1.0 / (1.0 + math.exp(-eta))
    if m["isotonic"]["used"]:
        raise AssertionError("not exercised here")
    return p


def test_score_with_a_calibration_adds_probabilities_equal_to_the_formula(env, links_schema):
    cal = env["cal"] / "calibration.json"
    t = score_with(env, cal)
    assert_matches_schema(t, links_schema, context=True, gate=True, calibration=True)
    assert t.schema.field("probability").type == pa.float64() and t.schema.field("probability").nullable
    doc = json.loads(cal.read_text())
    if doc["model"]["isotonic"]["used"]:
        pytest.skip("the invented data chose the isotonic step; the Rust tests recompute it")
    rows = t.to_pylist()
    assert len(rows) == 174
    for r in rows:
        assert 0.0 <= r["probability"] <= 1.0
        assert r["probability"] == pytest.approx(recompute(doc, r), abs=1e-12)
    manifest = json.loads(t.schema.metadata[ptmlink.MANIFEST_METADATA_KEY])
    block = manifest["calibration"]
    assert block["counts"]["with_probability"] == 174 and block["counts"]["imputed"] == {"context_string": 4}
    assert manifest["edges"]["score_kind"] == "probability"
    assert block["sha256"] and block["licence"]["licence"] == "CC BY-NC-SA 3.0"


def test_the_bundle_written_with_a_calibration_passes_check_and_its_edges_are_probabilities(env, tmp_path):
    out = tmp_path / "b"
    score_with(env, env["cal"] / "calibration.json", out=out)
    report = ptmlink.check(out)
    assert report.ok, report.findings
    bundle = ptmlink.read(out)
    probs = {}
    for r in bundle.links.to_pylist():
        probs[(r["enzyme_id"], r["site_id"], r["matrix"])] = r["probability"]
    for e in bundle.edges.to_pylist():
        assert e["score_kind"] == "probability"
        assert e["score"] in {v for (k0, k1, _), v in probs.items() if (k0, k1) == (e["source_id"], e["target_id"])}


def test_a_calibration_that_does_not_match_is_refused_with_every_difference(env):
    cal = env["cal"] / "calibration.json"
    with pytest.raises(ptmlink.InputError) as e:
        score_with(env, cal, expressed=None, rwr=(0.5, 1e-12, 100_000))
    msg = str(e.value)
    assert "does not match this run" in msg
    assert "feature set (networks and gate)" in msg and "random walk parameters" in msg
    assert e.value.hint and "ptmlink calibrate" in e.value.hint


def test_another_format_is_refused(env, tmp_path):
    doc = json.loads((env["cal"] / "calibration.json").read_text())
    doc["format"] = "ptmlink-calibration/2"
    p = tmp_path / "c.json"
    p.write_text(json.dumps(doc))
    with pytest.raises(ptmlink.InputError, match="ptmlink-calibration/2"):
        score_with(env, p)


def test_there_are_no_defaults_for_the_grid_or_the_clip(env, tmp_path):
    with pytest.raises(TypeError):
        ptmlink.calibrate(env["links"], CAL / "curated.csv", tmp_path / "x", percentile_clip=0.001)  # type: ignore[call-arg]
    with pytest.raises(TypeError):
        ptmlink.calibrate(env["links"], CAL / "curated.csv", tmp_path / "x", lambdas=GRID)  # type: ignore[call-arg]
    with pytest.raises(ptmlink.InputError, match="lambdas"):
        ptmlink.calibrate(env["links"], CAL / "curated.csv", tmp_path / "x", lambdas=(1.0, 2.0), percentile_clip=0.001)  # type: ignore[arg-type]
    with pytest.raises(ptmlink.InputError, match="clip"):
        ptmlink.calibrate(env["links"], CAL / "curated.csv", tmp_path / "x", lambdas=GRID, percentile_clip=0.7)
    with pytest.raises(ptmlink.InputError, match="class_weighting"):
        ptmlink.calibrate(
            env["links"], CAL / "curated.csv", tmp_path / "x", lambdas=GRID, percentile_clip=0.001, class_weighting="x"
        )


def test_the_curated_file_is_strict(env, tmp_path):
    bad = tmp_path / "curated.csv"
    bad.write_text("source_id,target_id,evidence_class,source_db,reference,score\nQ0FAK1,Q0P001-S-10-phospho,curated,x,r,1\n")
    with pytest.raises(ptmlink.InputError, match=r"unknown column\(s\)"):
        ptmlink.calibrate(env["links"], bad, tmp_path / "x", lambdas=GRID, percentile_clip=0.001, folds=3)
    # a non-empty output folder is refused unless overwrite
    with pytest.raises(ptmlink.BundleError, match="not empty"):
        ptmlink.calibrate(env["links"], CAL / "curated.csv", env["cal"], lambdas=GRID, percentile_clip=0.001, folds=3)
    ptmlink.calibrate(
        env["links"], CAL / "curated.csv", env["cal"], lambdas=GRID, percentile_clip=0.001, folds=3, overwrite=True
    )


def test_a_progress_callback_sees_the_stages_and_can_stop_the_run(env, tmp_path):
    seen = []
    ptmlink.calibrate(
        [env["links"]], CAL / "curated.csv", tmp_path / "p", lambdas=GRID, percentile_clip=0.001, folds=3,
        progress=seen.append,
    )
    stages = {u["stage"] for u in seen}
    assert {"read", "calibrate"} <= stages
    assert seen[-1]["stage"] == "calibrate" and seen[-1]["done"] == seen[-1]["total"] == 7

    class Stop(Exception):
        pass

    def boom(_u):
        raise Stop

    with pytest.raises(Stop):
        ptmlink.calibrate(
            env["links"], CAL / "curated.csv", tmp_path / "q", lambdas=GRID, percentile_clip=0.001, folds=3, progress=boom
        )
    assert not (tmp_path / "q" / "calibration.json").exists()


def test_the_calibration_is_never_inside_the_package():
    pkg = Path(ptmlink.__file__).parent
    # the schema of the file is a schema, not data: it ships; no other calibration*.json may
    found = [p for p in pkg.rglob("calibration*.json") if p != pkg / "schema" / "calibration.schema.json"]
    assert not found, found
    assert (pkg / "schema" / "calibration.schema.json").is_file()


def test_check_with_the_calibration_file_compares_the_block_with_it(env, tmp_path):
    out = tmp_path / "scored"
    score_with(env, env["cal"] / "calibration.json", out=out, cache=env["cache"])
    cal = env["cal"] / "calibration.json"
    assert ptmlink.check(out).ok
    assert ptmlink.check(out, calibration=cal).ok
    manifest = json.loads((out / "manifest.json").read_text())
    manifest["calibration"]["sha256"] = "0" * 64
    (out / "manifest.json").write_text(json.dumps(manifest))
    assert ptmlink.check(out).ok  # without the file the hash cannot be compared
    report = ptmlink.check(out, calibration=cal)
    assert not report.ok and any(f.code == "calibration.file" for f in report.findings)


def test_calibrate_refuses_a_truncated_bundle_unless_allowed(env, tmp_path):
    links = tmp_path / "trunc"
    ptmlink.score(
        CAL / "sites.csv", CAL / "sequences.fasta", env["lib"], out=links, cache=env["cache"],
        expressed=CAL / "expressed.csv", top_k=2, **NETWORK,
    )
    with pytest.raises(ptmlink.InputError, match="truncated"):
        ptmlink.calibrate(links, CAL / "curated.csv", tmp_path / "c1", lambdas=GRID, percentile_clip=0.001, folds=3)
    ptmlink.calibrate(
        links, CAL / "curated.csv", tmp_path / "c2", lambdas=GRID, percentile_clip=0.001, folds=3, allow_truncated=True
    )
    doc = json.loads((tmp_path / "c2" / "calibration.json").read_text())
    assert doc["settings"]["allow_truncated"] is True and len(doc["data"]["truncated_bundles"]) == 1


def test_string_known_is_strict_and_needs_string(env, tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("accession\nQ0FAK1\n")
    with pytest.raises(ptmlink.InputError, match="string-known"):
        ptmlink.score(
            CAL / "sites.csv", CAL / "sequences.fasta", env["lib"], out=tmp_path / "o", cache=env["cache"],
            string_known=bad, **NETWORK,
        )
    good = tmp_path / "good.csv"
    good.write_text("uniprot\nQ0FAK1\n")
    with pytest.raises(ptmlink.InputError, match="STRING known-accession list"):
        ptmlink.score(
            CAL / "sites.csv", CAL / "sequences.fasta", env["lib"], out=tmp_path / "o2", cache=env["cache"],
            omnipath=CAL / "omnipath", rwr=(0.3, 1e-12, 100_000), string_known=good,
        )
    out = tmp_path / "o3"
    ptmlink.score(
        CAL / "sites.csv", CAL / "sequences.fasta", env["lib"], out=out, cache=env["cache"],
        string_known=good, **NETWORK,
    )
    mapping = json.loads((out / "manifest.json").read_text())["context"]["networks"]["string"]["mapping"]
    assert mapping["known_set"]["file"] == str(good) and len(mapping["known_set"]["sha256"]) == 64


# ---- mask_curated (the Python form of --mask-curated) ------------------------------------------------------------


def cli_calibrate(env, out: Path, mode: str) -> dict:
    """``ptmlink calibrate --mask-curated <mode>`` (built from this tree by cargo) on the same inputs as ``env``."""
    if shutil.which("cargo") is None or not (REPO / "Cargo.toml").is_file():
        pytest.skip("comparing with the command line needs cargo and the repository")
    restart, tol, max_iter = NETWORK["rwr"]
    flags = {
        "links": env["links"],
        "curated": CAL / "curated.csv",
        "out": out,
        "folds": 3,
        "lambda-min": GRID[0],
        "lambda-max": GRID[1],
        "lambda-n": GRID[2],
        "percentile-clip": 0.001,
        "mask-curated": mode,
        "omnipath": NETWORK["omnipath"],
        "string-links": NETWORK["string_links"],
        "string-aliases": NETWORK["string_aliases"],
        "string-threshold": NETWORK["string_threshold"],
        "rwr-restart": restart,
        "rwr-tol": tol,
        "rwr-max-iter": max_iter,
    }
    command = ["cargo", "run", "--locked", "--quiet", "-p", "ptmlink", "--features", "cli", "--bin", "ptmlink", "--"]
    command.append("calibrate")
    for name, value in flags.items():
        command += [f"--{name}", str(value)]
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
    return json.loads((out / "calibration.json").read_text())


@pytest.mark.parametrize("mode", ["held-out", "all"])
def test_mask_curated_gives_the_calibration_of_the_command_line(env, tmp_path, mode):
    summary = ptmlink.calibrate(
        env["links"],
        CAL / "curated.csv",
        tmp_path / "py",
        lambdas=GRID,
        percentile_clip=0.001,
        folds=3,
        mask_curated=mode,
        **NETWORK,
    )
    doc = json.loads(Path(summary["calibration"]).read_text())
    cli = cli_calibrate(env, tmp_path / "cli", mode)
    assert doc["mask"]["mode"] == mode
    assert doc["mask"] == cli["mask"]
    assert doc["model"] == cli["model"]  # the intercept, the coefficients, the imputation and the standardisation


def test_without_mask_curated_the_mask_is_off(env):
    doc = json.loads((env["cal"] / "calibration.json").read_text())
    assert doc["mask"]["mode"] == "off"


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"mask_curated": "held_out", **NETWORK}, "mask_curated"),
        ({"mask_curated": "off", **NETWORK}, "mask_curated"),
        ({"mask_curated": True, **NETWORK}, "mask_curated"),
        ({"omnipath": NETWORK["omnipath"]}, "without mask_curated"),
    ],
)
def test_mask_curated_bad_options_are_refused(env, tmp_path, kwargs, match):
    with pytest.raises(ptmlink.InputError, match=match):
        ptmlink.calibrate(
            env["links"], CAL / "curated.csv", tmp_path / "x", lambdas=GRID, percentile_clip=0.001, folds=3, **kwargs
        )
    assert not (tmp_path / "x").exists()
