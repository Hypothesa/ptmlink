#!/usr/bin/env python3
"""Generate tests/fixtures/fake_kl/, an INVENTED stand-in for `src/kinase_library/databases/` of the Kinase Library sdist.

Only the file layout, header and index conventions, number formatting and parquet schema follow the real package
(checked 2026-12-21 against kinase-library 1.8.0 in a scratch install; layout in spec section 4). Every name,
accession and number here is invented: kinases FAKA..FAKC (Ser/Thr) and FAKY1, FAKY2 (Tyr), accessions Q0FAK1.., all
values drawn from a seeded generator. No value of the real package was copied.

Requirements: Python >= 3.11, numpy, pandas, pyarrow. Run it in a scratch environment, for example

    uvx --with numpy --with pandas --with pyarrow python tests/fixtures/make_fake_kl.py [--out DIR]

The output (default: tests/fixtures/fake_kl/) is committed. The run is deterministic: same seed, same bytes (parquet
files carry only the writer version in their footer, so tests compare parquet by content).

Conventions reproduced (so that the reader of task 1.2 is exercised on them):
- per-kinase matrices: tab separated, header = empty first cell + 23 residue columns, index = integer positions
  (Ser/Thr -5..-1,1..4; Tyr -5..-1,1..5), LF line endings;
- the residue column order is read from each file's header, never assumed: the order is SHUFFLED per file (seeded),
  which also keeps these files clear of the Kinase Library header line that tools/check_public_safe.py rejects;
- concatenated `*_all_*_matrices.tsv`: index = kinase, columns `<position><residue>` in position-major order;
- `st_favorability.tsv`: index = kinase, columns `s`, `t`, the larger of the two is 1.0;
- `kinome_information.tsv`: CRLF line endings, 12 columns, empty PDB_ID allowed;
- densitometry: `<KINASE>_densitometry.txt`, CRLF, header ` ,1,..,N`, rows = letters A..X;
- reference phosphoproteome `.txt`: one row per site; scored parquet: one row per site (same order), one float64
  column per kinase plus the 15-mer `Sequence` (phospho-residue lower case) as pandas index; duplicates allowed;
  score = round(sum of log2 matrix entries over the matrix positions [+ log2 favorability of the centre residue
  for Ser/Thr], 4), `_` padding contributing 0, computed from the rounded matrices written here.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261221
AA = "PGACSTVILMFYWHKRQNDE"
RESIDUES = [*AA, "s", "t", "y"]
ST = {"FAKA": "Q0FAK1", "FAKB": "Q0FAK2", "FAKC": "Q0FAK3"}
TYR = {"FAKY1": "Q0FAK4", "FAKY2": "Q0FAK5"}
POS = {"ser_thr": [-5, -4, -3, -2, -1, 1, 2, 3, 4], "tyrosine": [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]}
WINDOW = list(range(-7, 0)) + [0] + list(range(1, 8))  # 15-mer positions
N_REF = {"ser_thr": 400, "tyrosine": 120}
KINDS = ("raw", "norm", "log2")


def fnum(x: float, nd: int) -> str:
    """Shortest repr of the rounded value, like the real files (0.237, -1.0, 7614134.38)."""
    return repr(round(float(x), nd))


def tsv(path: Path, rows: list[list[str]], eol: str = "\n") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("".join("\t".join(r) + eol for r in rows))


def make_matrices(rng: np.random.Generator, kinases: list[str], positions: list[int]) -> dict:
    """{kinase: {raw, norm, log2: array (positions x 23) in canonical RESIDUES order}}; log2 from rounded norm."""
    out = {}
    for k in kinases:
        raw = np.round(rng.lognormal(mean=15.5, sigma=0.5, size=(len(positions), 23)), 2)
        norm = np.round(raw / raw.sum(axis=1, keepdims=True), 4)
        norm = np.maximum(norm, 0.0001)
        log2 = np.round(np.log2(norm / norm[:, :20].mean(axis=1, keepdims=True)), 4)
        out[k] = {"raw": raw, "norm": norm, "log2": log2}
    return out


def shuffled_order(rng: np.random.Generator) -> list[int]:
    canon = list(range(23))
    while True:
        order = [int(i) for i in rng.permutation(23)]
        if order != canon:
            return order


def write_family(out: Path, typ: str, mats: dict, rng: np.random.Generator) -> None:
    positions = POS[typ]
    base = out / "matrices" / typ
    nd = {"raw": 2, "norm": 4, "log2": 4}
    for kind in KINDS:
        for k, m in mats.items():
            order = shuffled_order(rng)
            rows = [[""] + [RESIDUES[i] for i in order]]
            for r, p in enumerate(positions):
                rows.append([str(p)] + [fnum(m[kind][r, i], nd[kind]) for i in order])
            tsv(base / kind / f"{k}.tsv", rows)
        order = shuffled_order(rng)  # one order for the concatenated file
        rows = [[""] + [f"{p}{RESIDUES[i]}" for p in positions for i in order]]
        for k in sorted(mats):
            rows.append([k] + [fnum(mats[k][kind][r, i], nd[kind]) for r in range(len(positions)) for i in order])
        tsv(base / f"{typ}_all_{kind}_matrices.tsv", rows)
    ncol = 12 if typ == "ser_thr" else 14
    letters = [chr(c) for c in range(ord("A"), ord("X") + 1)]
    for k in mats:
        rows = [[" "] + [str(i) for i in range(1, ncol + 1)]]
        for ch in letters:
            rows.append([ch] + [fnum(rng.lognormal(15.5, 0.6), 2) for _ in range(ncol)])
        tsv(base / "densitometry" / f"{k}_densitometry.txt", rows, eol="\r\n")


def make_reference(rng, typ: str, centre_choices: list[str], mats: dict, fav: pd.DataFrame | None):
    """Invented reference sites and their scores. Returns (sites DataFrame, scored DataFrame indexed by Sequence)."""
    n = N_REF[typ]
    n_unique = n - n // 20
    wins = []
    for _ in range(n_unique):
        w = [AA[int(i)] for i in rng.integers(0, 20, size=15)]
        if rng.random() < 0.08:  # N-terminal padding
            cut = int(rng.integers(1, 7))
            w[:cut] = ["_"] * cut
        elif rng.random() < 0.08:  # C-terminal padding
            cut = int(rng.integers(1, 7))
            w[15 - cut :] = ["_"] * cut
        w[7] = centre_choices[int(rng.integers(0, len(centre_choices)))]
        wins.append("".join(w))
    wins += [wins[int(i)] for i in rng.integers(0, n_unique, size=n - n_unique)]  # repeated windows
    wins = [wins[int(i)] for i in rng.permutation(n)]
    prefix = "Q0FR" if typ == "ser_thr" else "Q0FT"
    sites = pd.DataFrame(
        {
            "uniprot": [f"{prefix}{i // 10:02d}"[:6] for i in range(n)],
            "protein": "",
            "gene": [f"FRG{i // 10}" if i % 7 else "" for i in range(n)],
            "description": [f"Invented reference protein {i // 10}" for i in range(n)],
            "position": rng.integers(1, 900, size=n),
            "residue": [w[7].upper() for w in wins],
            "best_localization_prob": np.round(rng.uniform(0.75, 1.0, size=n), 6),
            "ORIGINAL_Sequence": [w.upper() for w in wins],
            "phos_res": [w[7].lower() for w in wins],
            "Sequence": [w[:7] + w[7].lower() + w[8:] for w in wins],
        }
    )
    sites["protein"] = sites["uniprot"]
    cols = {}
    for k, m in mats.items():
        log2 = m["log2"]
        scores = []
        for seq in sites["Sequence"]:
            s = 0.0
            for r, p in enumerate(POS[typ]):
                ch = seq[WINDOW.index(p)]
                if ch != "_":
                    s += log2[r, RESIDUES.index(ch)]
            if fav is not None:
                s += float(np.log2(fav.loc[k, seq[7].lower()]))
            scores.append(round(s, 4))
        cols[k] = scores
    scored = pd.DataFrame(cols, index=pd.Index(sites["Sequence"], name="Sequence"))
    return sites, scored


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "fake_kl")
    out = ap.parse_args(argv).out
    rng = np.random.default_rng(SEED)

    st_mats = make_matrices(rng, sorted(ST), POS["ser_thr"])
    ty_mats = make_matrices(rng, sorted(TYR), POS["tyrosine"])
    write_family(out, "ser_thr", st_mats, rng)
    write_family(out, "tyrosine", ty_mats, rng)

    fav_rows = [["", "s", "t"]]
    fav = {}
    for k in sorted(ST):
        a, b = np.round(rng.uniform(0.05, 0.95), 4), 1.0
        s, t = (a, b) if rng.random() < 0.5 else (b, a)
        fav[k] = {"s": float(s), "t": float(t)}
        fav_rows.append([k, fnum(s, 4), fnum(t, 4)])
    tsv(out / "matrices" / "ser_thr" / "st_favorability.tsv", fav_rows)
    fav_df = pd.DataFrame(fav).T

    header = ["MATRIX_NAME", "KINASE", "GENE_NAME", "TYPE", "SUBTYPE", "FAMILY", "UNIPROT_ID", "UNIPROT_ENTRY_NAME",
              "PDB_ID", "KL_LIBRARY", "DUAL_SPECIFICITY", "DISPLAY_NAME"]
    info = [header]
    for i, (k, acc) in enumerate({**ST, **TYR}.items()):
        tyr = k in TYR
        info.append([k, k, k, "tyrosine" if tyr else "ser_thr", "nRTK" if tyr else "STK", "FAKFAM" + ("T" if tyr else "S"),
                     acc, f"{k}_HUMAN", "" if i % 2 else f"9FA{i}", "tyr" if tyr else "ser_thr", "FALSE", k])
    tsv(out / "kinase_data" / "kinome_information.tsv", info, eol="\r\n")

    ref = out / "substrates" / "ochoa"
    parts = []
    for typ, name, centres, mats, f in (
        ("ser_thr", "ser_thr", ["S", "T"], st_mats, fav_df),
        ("tyrosine", "tyrosine", ["Y"], ty_mats, None),
    ):
        sites, scored = make_reference(rng, typ, centres, mats, f)
        (ref / "scored_phosprots").mkdir(parents=True, exist_ok=True)
        scored.to_parquet(ref / "scored_phosprots" / f"{name}_phosphoproteome_scored.parquet", engine="pyarrow")
        sites.to_csv(ref / f"phosphoproteome_{name}.txt", sep="\t", index=False, lineterminator="\n")
        parts.append(sites)
    pd.concat(parts, ignore_index=True).to_csv(ref / "phosphoproteome.txt", sep="\t", index=False, lineterminator="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
