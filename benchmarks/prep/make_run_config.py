#!/usr/bin/env python3
"""Write config.toml of a result folder from its results.json (the settings of the run, as the harness recorded them).

Same layout as the config.toml of the 2026-12-22 runs, plus the follow-up settings when the run has them
(`context_transform`, `bootstrap`). Usage: make_run_config.py RESULT_DIR [SCRATCH_RUN_DIR_WITH_results.json [BINARY_COMMIT]]

The harness records `git rev-parse HEAD` of its working directory; if it was started from another checkout, that value
is not the commit of the binary. BINARY_COMMIT (the commit the binary was built from) is then written as well.
"""
import json
import sys
from pathlib import Path


def toml_val(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(v)
    if isinstance(v, str):
        return json.dumps(v)
    if isinstance(v, list):
        return "[" + ", ".join(toml_val(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{k} = {toml_val(x)}" for k, x in v.items()) + " }"
    return json.dumps(v)


def main():
    d = Path(sys.argv[1])
    d.mkdir(parents=True, exist_ok=True)
    src = Path(sys.argv[2]) if len(sys.argv) > 2 else d
    doc = json.loads((src / "results.json").read_text())
    s = doc["settings"]
    lines = [f"# Settings of run {doc['run_id']} (copied from its results.json; the grids were fixed in ../GRIDS.toml, the follow-up settings in ../GRIDS_FOLLOWUPS.toml, before any run)"]
    for k in ("mask_curated", "r_grid", "tol", "max_iter", "string_threshold_grid", "lambda", "percentile_clip",
              "coverage_threshold", "folds", "inner_folds", "seed", "class_weighting", "isotonic"):
        if k in s and s[k] is not None:
            lines.append(f"{k} = {toml_val(s[k])}")
    if "context_transform" in s:
        ct = s["context_transform"]
        lines.append(f"context_transform = {toml_val(ct)}")
    if s.get("bootstrap"):
        lines.append(f"bootstrap = {toml_val(s['bootstrap'])}")
    lines.append(f"git_commit = {json.dumps(doc['inputs']['software']['git_commit'])}")
    dirty = doc["inputs"]["software"]["git_dirty"]
    if dirty is None:
        lines.append("# git_dirty: not known (the working directory was not the build commit, or no build commit)")
    else:
        lines.append(f"git_dirty = {toml_val(dirty)}")
    if len(sys.argv) > 3 and sys.argv[3] != doc["inputs"]["software"]["git_commit"]:
        lines.append(f"# git_commit above is that of the harness' working directory when it ran, not of the binary; the binary was built from:")
        lines.append(f"binary_git_commit = {json.dumps(sys.argv[3])}")
    (d / "config.toml").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
