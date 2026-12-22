#!/usr/bin/env python3
"""Generate tests/fixtures/networks/, INVENTED stand-ins for the network inputs of ptmlink v0.2 (task 8.1).

Only file layouts follow the real sources: ptmweave network format v1 (docs/format.md of ptmweave: `manifest.json`,
`nodes.parquet`, `edges.parquet`, column names and edge types) and the STRING v12 per-species downloads
(`9606.protein.links.v12.0.txt`: space separated, header `protein1 protein2 combined_score`; and
`9606.protein.aliases.v12.0.txt`: tab separated, header `#string_protein_id<TAB>alias<TAB>source`, UniProt accessions in
source `UniProt_AC`; layouts read from the real files on 2026-12-21, see the module docs of `src/context/string.rs`).
Every protein id, accession, score and edge here is invented: accessions `Q0NET1..`, `Q0STR1..`, `Q0LST1..`, STRING-like
ids `9606.ENSP999...`. No STRING, OmniPath or Kinase Library value was copied.

Requirements: Python >= 3.11, pandas, pyarrow. Run

    uvx --with pandas --with pyarrow python tests/fixtures/make_fake_networks.py [--out DIR]

Deterministic (no randomness). The output (default: tests/fixtures/networks/) is committed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

NODE_COLUMNS = ["id", "kind", "uniprot", "gene", "residue", "position", "ptm", "in_input"]
EDGE_COLUMNS = ["source_id", "target_id", "edge_type", "sign", "score", "evidence_class", "source_db", "db_version",
                "reference", "licence"]
SITE = "Q0NET1-S-15-phospho"


def ptmweave_dir(out: Path) -> None:
    d = out / "ptmweave_v1"
    d.mkdir(parents=True, exist_ok=True)
    proteins = ["Q0NET1", "Q0NET2", "Q0NET3", "Q0NET4", "Q0NET5", "Q0NET6", "Q0NET9"]
    nodes = [dict(id=p, kind="protein", uniprot=p, gene=f"NETG{p[-1]}", residue=None, position=None, ptm=None,
                  in_input=True) for p in proteins]
    nodes.append(dict(id=SITE, kind="site", uniprot="Q0NET1", gene="NETG1", residue="S", position=15, ptm="phospho",
                      in_input=True))
    pp = "protein-protein"

    def e(s, t, typ, score):
        return dict(source_id=s, target_id=t, edge_type=typ, sign=0, score=score, evidence_class="curated",
                    source_db="invented", db_version="invented-1", reference=None, licence="invented")

    edges = [
        e("Q0NET1", "Q0NET2", pp, 0.9),
        e("Q0NET2", "Q0NET1", pp, 0.5),         # the same pair in the other direction: merged, max weight
        e("Q0NET2", "Q0NET3", pp, None),        # no score: weight 1
        e("Q0NET3", "Q0NET4", pp, 1.0),
        e("Q0NET4", "Q0NET4", pp, 0.8),         # self loop
        e("Q0NET1", "Q0NET5", pp, 2.5),         # above 1: weight 1
        e("Q0NET5", "Q0NET6", pp, -1.0),        # bad weight
        e("Q0NET1", "Q0NET7", pp, 0.7),         # Q0NET7 is not a node
        e("Q0NET1", SITE, pp, 0.6),             # a site id is not a protein accession
        e("Q0NET2", SITE, "enzyme->site", 0.3),
        e("Q0NET3", "Q0NET6", "tf->gene", 0.2),
        e("Q0NET2", "Q0NET6", pp, 0.4),
    ]
    pd.DataFrame(nodes, columns=NODE_COLUMNS).astype({"position": "Int64"}).to_parquet(d / "nodes.parquet", index=False)
    pd.DataFrame(edges, columns=EDGE_COLUMNS).astype({"score": "float64", "sign": "int8"}).to_parquet(
        d / "edges.parquet", index=False)
    manifest = {
        "format": "ptmweave-network/1",
        "ptmweave_version": "invented",
        "created": "2026-12-21T00:00:00+00:00",
        "sources": {"invented": {"title": "Invented network", "status": "on", "version": "invented-1",
                                 "licence": "invented", "licence_url": "https://example.invalid/invented",
                                 "non_commercial": False, "no_redistribution": False}},
        "unmapped": [],
        "licences": {"licences": ["invented"], "non_commercial": False, "no_redistribution": False,
                     "notes": ["invented fixture"]},
        "counts": {"nodes": len(nodes), "edges": len(edges)},
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def string_like(out: Path) -> None:
    d = out / "string_like"
    d.mkdir(parents=True, exist_ok=True)
    p = lambda n: f"9606.ENSP9990000{n:04d}"  # noqa: E731
    alias = [
        (p(1), "Q0STR1", "UniProt_AC"), (p(1), "FAKE1", "Ensembl_gene"), (p(1), "Q0STR1", "UniProt_AC"),
        (p(2), "Q0STR2", "UniProt_AC"),
        (p(3), "Q0STR3", "UniProt_AC"), (p(3), "Q0STR8", "UniProt_AC"),       # two accessions: ambiguous
        (p(4), "Q0STR4", "UniProt_AC"),
        (p(5), "FAKE5", "Ensembl_gene"), (p(5), "Q0STR5", "Ensembl_UniProt"),  # no UniProt_AC row
        (p(6), "Q0STR4", "UniProt_AC"),                                        # the same accession as p4
        (p(7), "not an accession", "UniProt_AC"),
    ]
    (d / "9606.protein.aliases.v12.0.txt").write_text(
        "#string_protein_id\talias\tsource\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in alias))
    links = [
        (1, 2, 900), (2, 1, 900), (1, 3, 700), (3, 1, 700), (2, 4, 450), (4, 2, 450), (1, 4, 300), (4, 1, 300),
        (1, 5, 800), (5, 1, 800), (3, 4, 999), (4, 3, 999), (4, 6, 600), (1, 7, 500),
    ]
    text = "protein1 protein2 combined_score\n" + "".join(f"{p(a)} {p(b)} {s}\n" for a, b, s in links)
    text += f"{p(2)} 9606.ENSP9990009999 600\n"       # absent from the aliases file
    text += f"{p(1)} {p(2)}\n"                        # two cells: a bad row
    text += f"{p(1)} {p(2)} x\n"                      # score not an integer
    text += f"{p(1)} {p(2)} 1001\n"                   # beyond 1000
    text += f"{p(2)} {p(4)} 0\n"                      # score 0: weight 0
    text += f"{p(2)} {p(2)} 800\n"                    # a self loop as given
    (d / "9606.protein.links.v12.0.txt").write_text(text)


def edge_lists(out: Path) -> None:
    d = out / "edgelist"
    d.mkdir(parents=True, exist_ok=True)
    (d / "edges.csv").write_text(
        "a,b,weight\nQ0LST1,Q0LST2,0.5\nQ0LST2,Q0LST3,\nQ0LST3,Q0LST4,abc\nQ0LST1,Q0LST1,0.9\nQ0LST4,NOPE,0.5\n"
        "Q0LST2,Q0LST1,0.8\nQ0LST4,Q0LST5,0\nQ0LST5,Q0LST6,3\nQ0LST6\n")
    (d / "edges.tsv").write_text("a\tb\nQ0LST1\tQ0LST2\nQ0LST2\tQ0LST3\nQ0LST3\tQ0LST1\n")
    pd.DataFrame({"a": ["Q0LST1", "Q0LST2"], "b": ["Q0LST2", "Q0LST3"], "weight": [0.25, None]}).to_parquet(
        d / "edges.parquet", index=False)
    (d / "no_b.csv").write_text("a,weight\nQ0LST1,0.5\n")


def context_networks(out: Path) -> None:
    """Networks whose accessions meet the invented fake Kinase Library (`fake_kl`: kinases Q0FAK1..Q0FAK5) and the invented
    sites and sequences (`Q0SEQ1`, `Q0SEQ2`), for the tests of the context columns (task 8.3). Layouts as above; every
    protein, edge and score is invented.

    omnipath/: kinases Q0FAK1..3 and substrates Q0SEQ1, Q0SEQ2 in one component, Q0FAK3 with Q0NETA in another
    (so FAK3 cannot reach the substrates: a real zero), Q0ISO1 listed without an edge (isolated); Q0FAK4 and Q0FAK5
    are not nodes.
    string/: Q0FAK1..4 and Q0SEQ1 (whose STRING id also lists a second accession, Q0TREM, so it maps only with the
    known set); Q0SEQ2 and Q0FAK5 are not in it.
    """
    pp = "protein-protein"
    d = out / "context" / "omnipath"
    d.mkdir(parents=True, exist_ok=True)
    proteins = ["Q0FAK1", "Q0FAK2", "Q0FAK3", "Q0SEQ1", "Q0SEQ2", "Q0NETA", "Q0ISO1"]
    nodes = [dict(id=q, kind="protein", uniprot=q, gene=f"G{q[-4:]}", residue=None, position=None, ptm=None,
                  in_input=True) for q in proteins]

    def e(a, b, score):
        return dict(source_id=a, target_id=b, edge_type=pp, sign=0, score=score, evidence_class="curated",
                    source_db="invented", db_version="invented-1", reference=None, licence="invented")

    edges = [e("Q0FAK1", "Q0FAK2", 0.9), e("Q0FAK2", "Q0SEQ1", 0.8), e("Q0FAK1", "Q0SEQ1", 0.5),
             e("Q0SEQ1", "Q0SEQ2", 0.4), e("Q0FAK2", "Q0SEQ2", 0.6), e("Q0FAK3", "Q0NETA", 1.0)]
    pd.DataFrame(nodes, columns=NODE_COLUMNS).astype({"position": "Int64"}).to_parquet(d / "nodes.parquet", index=False)
    pd.DataFrame(edges, columns=EDGE_COLUMNS).astype({"score": "float64", "sign": "int8"}).to_parquet(
        d / "edges.parquet", index=False)
    manifest = {
        "format": "ptmweave-network/1", "ptmweave_version": "invented", "created": "2026-12-21T00:00:00+00:00",
        "sources": {"invented": {"title": "Invented network", "status": "on", "version": "invented-1",
                                 "licence": "invented", "licence_url": "https://example.invalid/invented",
                                 "non_commercial": False, "no_redistribution": False}},
        "unmapped": [],
        "licences": {"licences": ["invented"], "non_commercial": False, "no_redistribution": False,
                     "notes": ["invented fixture"]},
        "counts": {"nodes": len(nodes), "edges": len(edges)},
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    d = out / "context" / "string"
    d.mkdir(parents=True, exist_ok=True)
    p = lambda n: f"9606.ENSP9990001{n:04d}"  # noqa: E731
    alias = [(p(1), "Q0FAK1", "UniProt_AC"), (p(2), "Q0FAK2", "UniProt_AC"), (p(3), "Q0SEQ1", "UniProt_AC"),
             (p(3), "Q0TREM", "UniProt_AC"), (p(4), "Q0FAK3", "UniProt_AC"), (p(5), "Q0FAK4", "UniProt_AC")]
    (d / "9606.protein.aliases.v12.0.txt").write_text(
        "#string_protein_id\talias\tsource\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in alias))
    links = [(1, 2, 900), (1, 3, 700), (2, 4, 450), (3, 4, 999), (5, 3, 800)]
    text = "protein1 protein2 combined_score\n"
    for a, b, sc in links:
        text += f"{p(a)} {p(b)} {sc}\n{p(b)} {p(a)} {sc}\n"
    (d / "9606.protein.links.v12.0.txt").write_text(text)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "networks")
    args = ap.parse_args()
    ptmweave_dir(args.out)
    string_like(args.out)
    edge_lists(args.out)
    context_networks(args.out)
