#!/usr/bin/env python3
"""Print the tables of the follow-ups of issue #17 (benchmarks/results/GRIDS_FOLLOWUPS.toml) as Markdown.

Every number is copied from a results.json (aggregates only); the only arithmetic here is mean, sample sd, min and max
over seeds (as the pre-registration says) and the majority of the per-fold choices (ties reported as ties).
Usage: make_followup_report.py --results benchmarks/results > tables.md
"""
import argparse
import json
import statistics as st
from collections import Counter
from pathlib import Path

ARMS = ["A1", "A2", "A3", "A4"]
SEEDS = [1, 2, 3, 4, 5]


def load(results, rid):
    p = results / rid / "results.json"
    return json.loads(p.read_text()) if p.is_file() else None


def arm(doc, a):
    return next(x for x in doc["arms"] if x["id"] == a)


def pooled(doc, a, split, key):
    return arm(doc, a)["splits"][split]["pooled"][key]


def f4(x):
    return "n/a" if x is None else f"{x:.4f}"


def spread(vals):
    if len(vals) < 2:
        return "n/a"
    return f"{st.mean(vals):.4f} +/- {st.stdev(vals):.4f} ({min(vals):.4f} to {max(vals):.4f})"


def majority(doc, a, key):
    c = Counter()
    for f in arm(doc, a)["splits"]["kinase"]["fold_choices"]:
        v = f["chosen"].get(key)
        if v is not None:
            c[v] += 1
    if not c:
        return "-"
    top = c.most_common()
    best = top[0][1]
    tied = [str(k) for k, n in top if n == best]
    return ("/".join(tied) + f" ({best} of 5" + (", TIE)" if len(tied) > 1 else ")"))


def maskall(results):
    out = []
    for label, title in (("dbptm", "dbPTM"), ("sensitivity", "text-mined and KEA (sensitivity)")):
        h, al = load(results, f"v02-{label}-masked"), load(results, f"v02-{label}-maskall")
        if not (h and al):
            continue
        out += [f"{title}, held-out kinases (pooled), `--mask-curated held-out` (2026-12-22 run) against `all` (2026-12-24 run):", "",
                "| arm | AUPRC held-out | AUPRC all | AUROC held-out | AUROC all | Brier held-out | Brier all | r (all, majority) | STRING threshold (all) |",
                "|---|---:|---:|---:|---:|---:|---:|---|---|"]
        for a in ARMS:
            out.append(f"| {a} | {f4(pooled(h, a, 'kinase', 'auprc'))} | {f4(pooled(al, a, 'kinase', 'auprc'))} | "
                       f"{f4(pooled(h, a, 'kinase', 'auroc'))} | {f4(pooled(al, a, 'kinase', 'auroc'))} | "
                       f"{f4(pooled(h, a, 'kinase', 'brier'))} | {f4(pooled(al, a, 'kinase', 'brier'))} | "
                       f"{majority(al, a, 'r') if a != 'A1' else '-'} | {majority(al, a, 'string_threshold') if a in ('A3', 'A4') else '-'} |")
        out += ["", "Change against A1 in the `all` run (kinase split): " + "; ".join(
            f"{a} AUPRC {pooled(al, a, 'kinase', 'auprc') - pooled(al, 'A1', 'kinase', 'auprc'):+.4f}, "
            f"folds improved {al['paired_vs_a1']['kinase'][a]['folds_where_auprc_improved']} of {al['paired_vs_a1']['kinase'][a]['folds_compared']}"
            for a in ARMS[1:]), ""]
    return "\n".join(out)


def seeds(results):
    docs = {s: load(results, f"v02-signor-masked-seed{s}") for s in SEEDS}
    docs = {s: d for s, d in docs.items() if d}
    if not docs:
        return "_not run_"
    out = [f"Seeds run: {sorted(docs)}. Spread over seeds: mean +/- sample sd (min to max) of the pooled held-out value.", ""]
    for split in ("kinase", "protein"):
        out += [f"Held-out {split}s, pooled:", "", "| arm | AUPRC | AUROC | Brier | change in AUPRC against A1 | change in AUROC against A1 |", "|---|---|---|---|---|---|"]
        for a in ARMS:
            au = [pooled(d, a, split, "auprc") for d in docs.values()]
            ro = [pooled(d, a, split, "auroc") for d in docs.values()]
            br = [pooled(d, a, split, "brier") for d in docs.values()]
            if a == "A1":
                dp = dr = "-"
            else:
                dp = spread([d["paired_vs_a1"][split][a]["delta_auprc_pooled"] for d in docs.values()])
                dr = spread([d["paired_vs_a1"][split][a]["delta_auroc_pooled"] for d in docs.values()])
            out.append(f"| {a} | {spread(au)} | {spread(ro)} | {spread(br)} | {dp} | {dr} |")
        out.append("")
    out += ["Per seed, held-out kinases (AUPRC pooled; folds of 5 where the arm beat A1 by fold AUPRC):", "",
            "| seed | A1 | A2 | A3 | A4 | A2 folds | A3 folds | A4 folds |", "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for s, d in sorted(docs.items()):
        fo = [f"{d['paired_vs_a1']['kinase'][a]['folds_where_auprc_improved']} of {d['paired_vs_a1']['kinase'][a]['folds_compared']}" for a in ARMS[1:]]
        out.append(f"| {s} | " + " | ".join(f4(pooled(d, a, "kinase", "auprc")) for a in ARMS) + " | " + " | ".join(fo) + " |")
    out.append("")
    return "\n".join(out)


def iv(i):
    return "n/a" if not i or i.get("lo") is None else f"{i['point']:.4f} ({i['lo']:.4f} to {i['hi']:.4f})"


def div(i):
    return "-" if not i or i.get("lo") is None else f"{i['point']:+.4f} ({i['lo']:+.4f} to {i['hi']:+.4f})"


def bootstrap(results, rid, title):
    d = load(results, rid)
    if not d or not d.get("bootstrap"):
        return f"_no bootstrap in `{rid}`_"
    b = d["bootstrap"]
    out = [f"{title} (`{rid}`; {b['replicates']} replicates, seed {b['seed']}, interval {b['lower']} to {b['upper']}):", ""]
    for split in ("kinase", "protein"):
        s = b["splits"][split]
        out += [f"Unit: {s['unit']}; {s['groups']} groups.", "", "| arm | AUPRC | AUROC | Brier | change in AUPRC against A1 | change in AUROC against A1 |", "|---|---|---|---|---|---|"]
        for a in ARMS:
            x = s["arms"].get(a)
            if x:
                out.append(f"| {a} | {iv(x['auprc'])} | {iv(x['auroc'])} | {iv(x['brier'])} | {div(x['delta_auprc_vs_base'])} | {div(x['delta_auroc_vs_base'])} |")
        out.append("")
    return "\n".join(out)


def logctx(results):
    runs = [("v02-signor-masked", "context as it is (2026-12-22 run)"), ("v02-signor-masked-seed1", "context as it is (2026-12-24 rerun)"),
            ("v02-signor-masked-log1e-9", "ln(c + 1e-9)"), ("v02-signor-masked-log1e-6", "ln(c + 1e-6)")]
    docs = [(r, t, load(results, r)) for r, t in runs]
    docs = [x for x in docs if x[2]]
    out = ["Held-out kinases, pooled, SIGNOR, `held-out` masking, seed 1:", "", "| context | arm | AUPRC | AUROC | Brier | log-loss | change in AUPRC against A1 | r / STRING threshold / variants chosen (majority of 5 folds) |", "|---|---|---:|---:|---:|---:|---:|---|"]
    for r, t, d in docs:
        for a in ARMS:
            ch = "-"
            if a != "A1":
                parts = [f"r {majority(d, a, 'r')}"]
                if a in ("A3", "A4"):
                    parts += [f"thr {majority(d, a, 'string_threshold')}", f"string {majority(d, a, 'string_variant')}"]
                if a in ("A2", "A4"):
                    parts += [f"omnipath {majority(d, a, 'omnipath_variant')}"]
                ch = "; ".join(parts)
            dl = "-" if a == "A1" else f"{d['paired_vs_a1']['kinase'][a]['delta_auprc_pooled']:+.4f}"
            out.append(f"| {t} | {a} | {f4(pooled(d, a, 'kinase', 'auprc'))} | {f4(pooled(d, a, 'kinase', 'auroc'))} | {f4(pooled(d, a, 'kinase', 'brier'))} | {f4(pooled(d, a, 'kinase', 'log_loss'))} | {dl} | {ch} |")
    out.append("")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True, type=Path)
    a = ap.parse_args()
    r = a.results
    print("### Maskall\n\n" + maskall(r))
    print("### Seeds\n\n" + seeds(r))
    print("### Bootstrap\n\n" + bootstrap(r, "v02-signor-masked-seed1", "SIGNOR masked, seed 1"))
    for rid, t in (("v02-signor-masked-log1e-9", "log context eps 1e-9"), ("v02-signor-masked-log1e-6", "log context eps 1e-6")):
        if load(r, rid):
            print(bootstrap(r, rid, t))
    print("### Log context\n\n" + logctx(r))


if __name__ == "__main__":
    main()
