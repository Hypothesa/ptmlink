#!/usr/bin/env python3
"""Fill the generated blocks of benchmarks/reports/BENCHMARK_v0.2.md from the results.json files of the runs.

Every number is copied from a results.json (aggregates only); nothing is computed here except the difference between a
masked and an unmasked run of the same label set (printed as such) and the majority rule of the candidate defaults
(the value chosen in the most outer folds, ties reported as ties). Text outside the markers
`<!-- BEGIN GENERATED name -->` / `<!-- END GENERATED name -->` is hand-written and is never touched.

Usage: make_report.py --results benchmarks/results --report benchmarks/reports/BENCHMARK_v0.2.md
"""
import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

SETS = [("signor", "SIGNOR (headline)"), ("dbptm", "dbPTM (additional, licence unresolved)"),
        ("sensitivity", "ProtMapper family and KEA (sensitivity)")]
ARMS = ["A1", "A2", "A3", "A4", "A5", "A6"]


def load(results: Path, rid: str):
    p = results / rid / "results.json"
    return json.loads(p.read_text()) if p.is_file() else None


def f4(x):
    return "n/a" if x is None else f"{x:.4f}"


def fold_cell(s):
    return f"{s['mean']:.4f} +/- {s['sd']:.4f} ({s['min']:.4f} to {s['max']:.4f})" if s and s.get("n") else "n/a"


def arm_of(doc, arm):
    return next((a for a in doc["arms"] if a["id"] == arm), None)


def runs_table(results, ids):
    out = ["| run | label set | mask | rows | positives | sites | kinases | fit seconds | wall seconds |", "|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for rid in ids:
        d = load(results, rid)
        if not d:
            continue
        t = d["timings"]
        out.append(f"| `{rid}` | {rid.split('-')[1]} | {d['settings']['mask_curated'] or 'none'} | {d['data']['rows']} | "
                   f"{d['data']['positives']} | {d['data']['sites']} | {d['data']['kinases']} | {t['fit_seconds']:.0f} | {t['total_seconds']:.0f} |")
    return "\n".join(out)


def headline(results, label, split):
    m, u = load(results, f"v02-{label}-masked"), load(results, f"v02-{label}-unmasked")
    if not m:
        return "_not run_"
    out = [f"| arm | AUPRC pooled, masked | AUPRC over folds, masked | AUROC pooled, masked | AUROC over folds, masked | AUPRC pooled, unmasked | AUROC pooled, unmasked | change in AUPRC pooled (unmasked - masked) |",
           "|---|---:|---|---:|---|---:|---:|---:|"]
    for arm in ARMS:
        a = arm_of(m, arm)
        if not a:
            continue
        s = a["splits"][split]
        ua = arm_of(u, arm) if u else None
        us = ua["splits"][split] if ua else None
        d = (us["pooled"]["auprc"] - s["pooled"]["auprc"]) if us else None
        out.append(f"| {arm} | {f4(s['pooled']['auprc'])} | {fold_cell(s['fold_summary']['auprc'])} | {f4(s['pooled']['auroc'])} | "
                   f"{fold_cell(s['fold_summary']['auroc'])} | {f4(us['pooled']['auprc']) if us else 'not run'} | "
                   f"{f4(us['pooled']['auroc']) if us else 'not run'} | {('%+.4f' % d) if d is not None else 'n/a'} |")
    return "\n".join(out)


def metrics_table(results, label, mask, split):
    d = load(results, f"v02-{label}-{mask}")
    if not d:
        return "_not run_"
    out = ["| arm | Brier | log-loss | P@1 | P@3 | P@10 | coverage at 0.5 | prevalence |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for arm in ARMS:
        a = arm_of(d, arm)
        if not a:
            continue
        s = a["splits"][split]
        p = {x["k"]: x["mean"] for x in s["precision_at"]}
        prev = s["pooled"]["positives"] / s["pooled"]["n"]
        out.append(f"| {arm} | {f4(s['pooled']['brier'])} | {f4(s['pooled']['log_loss'])} | {f4(p.get(1))} | {f4(p.get(3))} | {f4(p.get(10))} | "
                   f"{f4(s['coverage']['fraction'])} | {prev:.4f} |")
    return "\n".join(out)


def paired(results, label, mask):
    d = load(results, f"v02-{label}-{mask}")
    if not d:
        return "_not run_"
    out = ["| split | arm | change in AUPRC pooled | change in AUROC pooled | change in AUPRC over folds | folds improved |", "|---|---|---:|---:|---|---:|"]
    for split in ("kinase", "protein"):
        for arm, v in sorted(d["paired_vs_a1"].get(split, {}).items()):
            out.append(f"| {split} | {arm} | {v['delta_auprc_pooled']:+.4f} | {v['delta_auroc_pooled']:+.4f} | "
                       f"{fold_cell(v['delta_auprc_fold_summary'])} | {v['folds_where_auprc_improved']} of {v['folds_compared']} |")
    return "\n".join(out)


def choices(results, label, mask):
    d = load(results, f"v02-{label}-{mask}")
    if not d:
        return "_not run_"
    out = ["| arm | fold | restart r | STRING threshold | OmniPath variant | STRING variant | lambda | isotonic |", "|---|---:|---:|---:|---|---|---:|---|"]
    rules = []
    for a in d["arms"]:
        sp = a["splits"]["kinase"]
        cnt = {k: Counter() for k in ("r", "string_threshold", "omnipath_variant", "string_variant")}
        for fc in sp["fold_choices"]:
            c = fc["chosen"]
            out.append(f"| {a['id']} | {fc['fold']} | {c.get('r', '-') if c.get('r') is not None else '-'} | {c.get('string_threshold') if c.get('string_threshold') is not None else '-'} | "
                       f"{c.get('omnipath_variant') or '-'} | {c.get('string_variant') or '-'} | {fc['lambda']:.4g} | {str(fc['isotonic']).lower()} |")
            for k in cnt:
                if c.get(k) is not None:
                    cnt[k][c[k]] += 1
        parts = []
        for k, c in cnt.items():
            if not c:
                continue
            top = c.most_common()
            best = top[0][1]
            winners = [str(v) for v, n in top if n == best]
            parts.append(f"{k} = {' / '.join(winners)} ({best} of {len(sp['fold_choices'])} folds{', TIE' if len(winners) > 1 else ''})")
        lam = Counter(round(fc["lambda"], 6) for fc in sp["fold_choices"])
        top = lam.most_common()
        w = [str(v) for v, n in top if n == top[0][1]]
        parts.append(f"lambda = {' / '.join(w)} ({top[0][1]} of {len(sp['fold_choices'])} folds{', TIE' if len(w) > 1 else ''})")
        rules.append(f"- {a['id']}: " + "; ".join(parts))
    return "\n".join(out) + "\n\nMajority rule (kinase split, outer folds):\n\n" + "\n".join(rules)


def family(results, label, mask):
    d = load(results, f"v02-{label}-{mask}")
    if not d:
        return "_not run_"
    arms = [a for a in d["arms"]]
    out = ["| family | positives | " + " | ".join(f"{a['id']} AUROC | {a['id']} AUPRC" for a in arms) + " |", "|---|---:|" + "---:|---:|" * len(arms)]
    fam0 = {f["family"]: f for f in arms[0]["splits"]["kinase"]["per_family"]}
    for name in sorted(fam0):
        cells = []
        for a in arms:
            f = next(x for x in a["splits"]["kinase"]["per_family"] if x["family"] == name)
            cells += [f4(f.get("auroc")), f4(f.get("auprc"))]
        out.append(f"| {name} | {fam0[name]['positives']} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def a6_block(results):
    d = load(results, "v02-signor-masked-a6")
    if not d or not d.get("a6"):
        return "_not run_"
    a = d["a6"]
    py = d["pynetworkin"]
    out = [f"pynetworkin rows read: {py['rows_read']}; mapped to benchmark rows: {py['pairs_mapped']}; rows of the benchmark it did not report: {a['rows_without_a_score']} (ranked below every reported row, not scored 0); "
           f"not mapped, by reason: {json.dumps(py['unmapped_by_reason'], sort_keys=True)}.", "",
           "| ranking | AUPRC pooled | AUROC pooled | AUPRC over folds | AUROC over folds |", "|---|---:|---:|---|---|"]
    for split in ("kinase",):
        s = a["splits"][split]
        out.append(f"| A6 on all {s['pooled']['n']} rows (held-out kinases) | {f4(s['pooled']['auprc'])} | {f4(s['pooled']['auroc'])} | {fold_cell(s['fold_summary']['auprc'])} | {fold_cell(s['fold_summary']['auroc'])} |")
        for arm in ("A1", "A2", "A3", "A4"):
            x = arm_of(d, arm)["splits"][split]
            out.append(f"| {arm} on all rows | {f4(x['pooled']['auprc'])} | {f4(x['pooled']['auroc'])} | {fold_cell(x['fold_summary']['auprc'])} | {fold_cell(x['fold_summary']['auroc'])} |")
    out += ["", "On the rows pynetworkin reported (held-out kinases):", "", "| ranking | rows | positives | AUPRC pooled | AUROC pooled |", "|---|---:|---:|---:|---:|"]
    for k, v in a["on_rows_pynetworkin_reported"]["kinase"].items():
        out.append(f"| {k} | {v['pooled']['n']} | {v['pooled']['positives']} | {f4(v['pooled']['auprc'])} | {f4(v['pooled']['auroc'])} |")
    pc = py["pair_comparison"]
    out += ["", f"Pairs found ({pc['ptmlink_arm']} out-of-fold probability >= 0.5 against {pc['pynetworkin_finds']}), (pairs, of which curated): " +
            "; ".join(f"{k} {v['pairs']} ({v['curated']})" for k, v in sorted(pc["pairs"].items()))]
    return "\n".join(out)


def extras(results):
    out = ["| run | A1 AUPRC | A2 AUPRC | A3 AUPRC | A4 AUPRC | A1 AUROC | A2 AUROC | A3 AUROC | A4 AUROC | chosen r (A2/A3/A4, majority) |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for rid, name in [("v02-signor-masked", "headline: held-out masked"), ("v02-signor-unmasked", "unmasked"), ("v02-signor-maskall", "`all` masked (training too)"), ("v02-signor-masked-rext", "held-out masked, r grid extended")]:
        d = load(results, rid)
        if not d:
            out.append(f"| {name} | not run |||||||||")
            continue
        au = [arm_of(d, x)["splits"]["kinase"]["pooled"] for x in ("A1", "A2", "A3", "A4")]
        rs = []
        for x in ("A2", "A3", "A4"):
            c = Counter(fc["chosen"]["r"] for fc in arm_of(d, x)["splits"]["kinase"]["fold_choices"])
            rs.append(" / ".join(f"{k}" for k, n in c.most_common(1)))
        out.append(f"| {name} (`{rid}`) | " + " | ".join(f4(p["auprc"]) for p in au) + " | " + " | ".join(f4(p["auroc"]) for p in au) + " | " + ", ".join(rs) + " |")
    return "\n".join(out)


def blocks(results: Path):
    ids = sorted(p.name for p in results.iterdir() if (p / "results.json").is_file())
    b = {"runs": runs_table(results, ids), "a6": a6_block(results), "extras": extras(results)}
    for label, _ in SETS:
        for split in ("kinase", "protein"):
            b[f"headline_{label}_{split}"] = headline(results, label, split)
            b[f"metrics_{label}_{split}_masked"] = metrics_table(results, label, "masked", split)
        b[f"paired_{label}_masked"] = paired(results, label, "masked")
        b[f"paired_{label}_unmasked"] = paired(results, label, "unmasked")
        b[f"choices_{label}_masked"] = choices(results, label, "masked")
        b[f"family_{label}_masked"] = family(results, label, "masked")
    return b


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()
    text = a.report.read_text()
    b = blocks(a.results)
    names = re.findall(r"<!-- BEGIN GENERATED (\S+) -->", text)
    missing = [n for n in names if n not in b]
    if missing:
        print(f"unknown block(s): {missing}", file=sys.stderr)
        return 2
    for n in names:
        text = re.sub(rf"(<!-- BEGIN GENERATED {re.escape(n)} -->\n).*?(<!-- END GENERATED {re.escape(n)} -->)",
                      lambda m: m.group(1) + b[n] + "\n" + m.group(2), text, flags=re.S)
    a.report.write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
