#!/usr/bin/env python3
"""Build the curated-pair label sets of the v0.2 benchmark (task 10.2) from OmniPath's enzyme-substrate table.

Python tooling, not product code. Reads the files `fetch_inputs.py` downloaded (OmniPath `enzsub` as served, read
2026-12-22, server omnipath-server 0.1.5; the UniProt reviewed human FASTA) and writes the strict pairs files that
`ptmlink calibrate` and `ptmlink-bench` read (columns exactly: source_id, target_id, evidence_class, source_db,
reference, licence), plus a site list for `ptmlink score` and a JSON of counts (aggregates only).

The OmniPath columns used (checked against the live header 2026-12-22): enzyme, substrate, residue_type,
residue_offset, modification, sources (`;`-separated resource names), references (`;`-separated `Resource:PMID`).

Owner decisions of 2026-12-22 (CURATED_SOURCES.md), applied here:

* headline set `signor`: rows supported by the resource SIGNOR (CC BY 4.0, verified at signor.uniroma2.it/about);
* additional set `dbptm`: rows supported by dbPTM (licence unresolved: the licence column is left empty, never merged
  into the headline);
* sensitivity set `sensitivity`: rows supported by a text-mined / INDRA-derived resource (ProtMapper and every
  `*_ProtMapper`) or KEA; the licence column says "per OmniPath: <name>" (not verified at the source);
* never used, counted: phosphoELM, HPRD, EPSD (not in OmniPath), every dephosphorylation (sign -1), the predictions
  (MIMP and `*_MIMP`), PhosphoNetworks (high-throughput), and every other resource (PhosphoSite family, DEPOD, Li2012).

A pair row is kept when: modification is `phosphorylation`; the residue is S, T or Y; the substrate is a reviewed human
protein of the FASTA and the residue at the stated 1-based position is the stated one (positions are never moved); the
enzyme is a UniProt accession (not a complex). Everything else is counted by reason. One output row per
(pair, resource of the set that supports it).

Usage: make_pairs.py --enzsub FILE --fasta FILE --resources FILE --out DIR
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

ACCESSION = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
PAIR_COLUMNS = ["source_id", "target_id", "evidence_class", "source_db", "reference", "licence"]

EXCLUDED = {"phosphoELM": "academic-only, no redistribution (verified)", "HPRD": "academic-only, no commercial licence"}


def classify_resource(name: str) -> str:
    """The label set of one OmniPath resource name, or the reason it is not used."""
    if name == "SIGNOR":
        return "signor"
    if name == "dbPTM":
        return "dbptm"
    if name == "ProtMapper" or name.endswith("_ProtMapper") or name == "KEA":
        return "sensitivity"
    if name in EXCLUDED:
        return "excluded:" + name
    if name == "MIMP" or name.endswith("_MIMP"):
        return "unused:prediction"
    if name == "PhosphoNetworks":
        return "unused:high_throughput"
    return "unused:other_resource"


def read_fasta(path: Path) -> dict:
    """accession -> sequence of the canonical entries (`>sp|ACC|...`)."""
    seqs, acc, parts = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(parts)
                fields = line[1:].split("|")
                acc = fields[1] if len(fields) > 2 else None
                parts = []
            elif acc:
                parts.append(line.strip())
    if acc:
        seqs[acc] = "".join(parts)
    return seqs


def references_of(refs: str, resource: str) -> str:
    out = []
    for r in refs.split(";"):
        res, _, pmid = r.partition(":")
        if res == resource and pmid.strip():
            out.append("PMID:" + pmid.strip())
    return ";".join(sorted(set(out), key=lambda p: (len(p), p)))


def build(rows, seqs, licences):
    """rows: dicts of the enzsub table. Returns (pair rows per set, counts)."""
    sets = {"signor": [], "dbptm": [], "sensitivity": []}
    c = Counter()
    sites_by_set = {k: set() for k in sets}
    for r in rows:
        c["rows_read"] += 1
        mod = r["modification"].strip().lower()
        if mod == "dephosphorylation":
            c["dropped:dephosphorylation_sign_-1"] += 1
            continue
        if mod != "phosphorylation":
            c["dropped:not_phosphorylation"] += 1
            continue
        if r["residue_type"] not in ("S", "T", "Y"):
            c["dropped:residue_not_STY"] += 1
            continue
        enzyme, sub = r["enzyme"], r["substrate"]
        if not ACCESSION.match(enzyme):
            c["dropped:enzyme_not_accession"] += 1
            continue
        if sub not in seqs:
            c["dropped:substrate_not_in_reviewed_fasta"] += 1
            continue
        try:
            pos = int(r["residue_offset"])
        except ValueError:
            c["dropped:position_not_integer"] += 1
            continue
        seq = seqs[sub]
        if pos < 1 or pos > len(seq):
            c["dropped:position_beyond_sequence"] += 1
            continue
        if seq[pos - 1] != r["residue_type"]:
            c["dropped:residue_mismatch"] += 1
            continue
        c["usable_phospho_rows"] += 1
        site = f"{sub}-{r['residue_type']}-{pos}-phospho"
        kept_any = False
        for res in sorted(set(x for x in r["sources"].split(";") if x)):
            cls = classify_resource(res)
            if cls in sets:
                lic = licences.get(res, {}).get("name", "")
                if cls == "signor":
                    lic = "CC BY 4.0"
                elif cls == "dbptm":
                    lic = ""
                else:
                    lic = "per OmniPath: " + lic if lic else ""
                sets[cls].append(
                    {"source_id": enzyme, "target_id": site, "evidence_class": "curated", "source_db": res,
                     "reference": references_of(r["references"], res), "licence": lic})
                sites_by_set[cls].add(site)
                c[f"resource_rows:{res}"] += 1
                kept_any = True
            else:
                c[f"resource_rows_not_used:{cls}:{res}"] += 1
        if not kept_any:
            c["usable_rows_without_a_used_resource"] += 1
    counts = dict(sorted(c.items()))
    for k, v in sets.items():
        counts[f"set:{k}:rows"] = len(v)
        counts[f"set:{k}:pairs"] = len({(x["source_id"], x["target_id"]) for x in v})
        counts[f"set:{k}:sites"] = len(sites_by_set[k])
    union = set().union(*sites_by_set.values())
    counts["union:sites"] = len(union)
    counts["union:pairs"] = len({(x["source_id"], x["target_id"]) for v in sets.values() for x in v})
    return sets, sorted(union), counts


def write_csv(path: Path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--enzsub", type=Path, required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--resources", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with open(a.enzsub, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    seqs = read_fasta(a.fasta)
    licences = json.loads(a.resources.read_text())
    sets, union_sites, counts = build(rows, seqs, licences)
    for k, v in sets.items():
        write_csv(a.out / f"pairs_{k}.csv", PAIR_COLUMNS, v)
    sites = []
    for s in union_sites:
        u, res, pos, ptm = s.split("-")
        sites.append({"uniprot": u, "residue": res, "position": pos, "ptm": ptm})
    write_csv(a.out / "sites_union.csv", ["uniprot", "residue", "position", "ptm"], sites)
    meta = {"inputs": {p.name: {"sha256": sha256_of(p), "bytes": p.stat().st_size} for p in (a.enzsub, a.fasta, a.resources)},
            "counts": counts}
    (a.out / "pairs_counts.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    print(json.dumps(meta, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
