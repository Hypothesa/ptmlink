#!/usr/bin/env python3
"""Seeded generator of the INVENTED fixtures for the calibration tests (task 9.3): `tests/fixtures/calibration/`.

Everything here is made up: the proteins `Q0P001..Q0P025`, the windows (random letters), the networks (random edges and
scores in the layouts of ptmweave's network directory and of the STRING v12 files, as `make_fake_networks.py` does) and
the curated pairs (a made-up resource called `invdb`). No Kinase Library, STRING, OmniPath or curated-pair value was
read or copied. The kinases are the five of the invented fake library (`tests/fixtures/fake_kl`): Ser/Thr `Q0FAK1`..`Q0FAK3`
and tyrosine `Q0FAK4`, `Q0FAK5`.

Standard library only. Run

    python3 tests/fixtures/make_calibration_fixtures.py [--out DIR]

The output (default: tests/fixtures/calibration/) is committed; `tools/tests/test_make_calibration_fixtures.py` checks that
this script reproduces it.

Files:
  sequences.fasta     one invented 45-residue sequence per substrate protein (Q0P001..Q0P031), `>sp|ACC|NAME` headers
  sites.csv           `site_id`: 50 Ser/Thr sites (S10 and T20 on each of Q0P001..Q0P025) and 12 Tyr sites (Y15 and Y30 on
                      Q0P026..Q0P031), all matching the sequences
  omnipath/           a ptmweave network directory (manifest.json, nodes.csv, edges.csv): kinases and substrates
  string/             STRING-layout links and aliases for the same proteins (a different random graph)
  curated.csv         curated pairs (source_id,target_id,evidence_class,source_db,licence,reference) with a few rows that are
                      skipped on purpose (predicted, duplicate, bad id, no resource) and a second resource without a licence
  expressed.csv       the proteins "detected in the study": FAK1, FAK2 and FAK4 are in, FAK3 and FAK5 are not
"""
from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
ST_SITES = [f"Q0P{n:03d}" for n in range(1, 26)]
TYR_SITES = [f"Q0P{n:03d}" for n in range(26, 32)]
KINASES_ST = ["Q0FAK1", "Q0FAK2", "Q0FAK3"]
KINASES_Y = ["Q0FAK4", "Q0FAK5"]


def pick(rng: random.Random, items):
    return items[int(rng.random() * len(items)) % len(items)]


def sequence(rng: random.Random, marks: dict[int, str]) -> str:
    """45 random residues with the given 1-based positions set to S, T or Y."""
    seq = [pick(rng, AA) for _ in range(45)]
    for pos, res in marks.items():
        seq[pos - 1] = res
    return "".join(seq)


def main(out: Path) -> None:
    rng = random.Random(20261222)
    out.mkdir(parents=True, exist_ok=True)

    # Sequences and sites: S10 and T20 on each Ser/Thr protein, Y15 and Y30 on each Tyr protein.
    sites, fasta = [], ""
    for p in ST_SITES + TYR_SITES:
        marks = {10: "S", 20: "T"} if p in ST_SITES else {15: "Y", 30: "Y"}
        fasta += f">sp|{p}|P{p[3:]}_INV Invented protein {p}\n{sequence(rng, marks)}\n"
        sites += [f"{p}-{res}-{pos}-phospho" for pos, res in marks.items()]
    (out / "sequences.fasta").write_text(fasta)
    (out / "sites.csv").write_text("site_id\n" + "".join(f"{a}\n" for a in sites))

    # Which kinase is curated for a site: it follows the network (proteins 1-8 and 9-16 and 17-25 belong to FAK1, FAK2,
    # FAK3), with one site in five given to a random kinase of its type, so the context carries signal but not all of it.
    def owner(protein: str) -> str:
        n = int(protein[3:])
        if n <= 25:
            return KINASES_ST[0 if n <= 8 else 1 if n <= 16 else 2]
        return KINASES_Y[0 if n <= 28 else 1]

    curated = []
    for sid in sites:
        protein = sid.split("-")[0]
        kinase = owner(protein)
        if rng.random() < 0.2:
            kinase = pick(rng, KINASES_ST if protein in ST_SITES else KINASES_Y)
        curated.append((kinase, sid))
    rows = ["source_id,target_id,evidence_class,source_db,licence,reference"]
    for i, (k, s) in enumerate(curated):
        # every fourth pair comes from the second resource, which gives no licence
        if i % 4 == 3:
            rows.append(f"{k},{s},curated,invdb2,,invref:{i}")
        else:
            rows.append(f"{k},{s},curated,invdb,CC0-invented,invref:{i}")
    # rows that must be counted and skipped, and a duplicate that is merged
    rows.append("Q0FAK1,Q0P001-S-10-phospho,predicted,invdb,CC0-invented,invref:x1")
    rows.append("not-an-accession,Q0P001-S-10-phospho,curated,invdb,CC0-invented,invref:x2")
    rows.append("Q0FAK1,not-a-site,curated,invdb,CC0-invented,invref:x3")
    rows.append("Q0FAK2,Q0P002-S-10-phospho,curated,,CC0-invented,invref:x4")
    rows.append(rows[1].replace("invref:0", "invref:dup"))
    (out / "curated.csv").write_text("\n".join(rows) + "\n")

    # OmniPath-like network: each kinase connected to the proteins it owns (weight 0.5-1) and a few random ones; the
    # substrates connected to each other along a ring (so a walk reaches them with different probabilities).
    proteins = ST_SITES + TYR_SITES
    nodes = KINASES_ST + KINASES_Y + proteins
    edges = []
    for p in proteins:
        k = owner(p)
        edges.append((k, p, round(0.5 + 0.5 * rng.random(), 3)))
        if rng.random() < 0.3:
            edges.append((pick(rng, KINASES_ST + KINASES_Y), p, round(0.2 + 0.3 * rng.random(), 3)))
    for i, p in enumerate(proteins):
        edges.append((p, proteins[(i + 1) % len(proteins)], round(0.3 + 0.4 * rng.random(), 3)))
    d = out / "omnipath"
    d.mkdir(exist_ok=True)
    (d / "nodes.csv").write_text(
        "id,kind,uniprot,gene,residue,position,ptm,in_input\n"
        + "".join(f"{n},protein,{n},G{n[2:]},,,,True\n" for n in nodes))
    (d / "edges.csv").write_text(
        "source_id,target_id,edge_type,sign,score,evidence_class,source_db,db_version,reference,licence\n"
        + "".join(f"{a},{b},protein-protein,0,{w},curated,invented,invented-1,,invented\n" for a, b, w in edges))
    manifest = {
        "format": "ptmweave-network/1", "ptmweave_version": "invented", "created": "2026-12-22T00:00:00+00:00",
        "sources": {"invented": {"title": "Invented network", "status": "on", "version": "invented-1",
                                 "licence": "invented", "licence_url": "https://example.invalid/invented",
                                 "non_commercial": False, "no_redistribution": False}},
        "unmapped": [],
        "licences": {"licences": ["invented"], "non_commercial": False, "no_redistribution": False,
                     "notes": ["invented fixture"]},
        "counts": {"nodes": len(nodes), "edges": len(edges)},
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    # STRING-layout files over the same proteins, with another random graph.
    d = out / "string"
    d.mkdir(exist_ok=True)
    ids = {n: f"9606.ENSP9990002{i:04d}" for i, n in enumerate(nodes)}
    (d / "9606.protein.aliases.v12.0.txt").write_text(
        "#string_protein_id\talias\tsource\n" + "".join(f"{ids[n]}\t{n}\tUniProt_AC\n" for n in nodes))
    links = []
    for p in proteins:
        k = owner(p)
        if rng.random() < 0.8:
            links.append((k, p, int(500 + 450 * rng.random())))
        if rng.random() < 0.3:
            links.append((pick(rng, KINASES_ST + KINASES_Y), p, int(300 + 400 * rng.random())))
    for _ in range(40):
        a, b = pick(rng, proteins), pick(rng, proteins)
        if a != b:
            links.append((a, b, int(200 + 700 * rng.random())))
    text = "protein1 protein2 combined_score\n"
    for a, b, w in links:
        text += f"{ids[a]} {ids[b]} {w}\n{ids[b]} {ids[a]} {w}\n"
    (d / "9606.protein.links.v12.0.txt").write_text(text)

    # Expression list: the study "detected" FAK1, FAK2, FAK4 and the substrates.
    (out / "expressed.csv").write_text("uniprot\n" + "".join(f"{n}\n" for n in ["Q0FAK1", "Q0FAK2", "Q0FAK4"] + proteins))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "calibration")
    main(ap.parse_args().out)
