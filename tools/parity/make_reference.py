#!/usr/bin/env python3
"""Write the parity reference for ptmlink: what `kinase-library==1.8.0` answers for a fixed set of windows.

Run with Python 3.13 in an environment where `kinase-library==1.8.0` is installed (see tools/parity/README.md):

    PTMLINK_PARITY_DIR=/path/outside/the/repo python tools/parity/make_reference.py

Output (all in `$PTMLINK_PARITY_DIR`, which must lie OUTSIDE this repository: the files hold Kinase Library derived
values, CC BY-NC-SA 3.0, and must never be committed):

    windows.tsv   id, set, window, pp, kind, status (ok|rejected), category, message
    scores.tsv    window_id, kinase, canonical, score, percentile, rank_percentile, rank_score,
                  rank_percentile_all, rank_score_all
    meta.json     package and python versions, seed, sha256 of every input, counts, timings, and the comparison of
                  the package's two paths (Substrate vs PhosphoProteomics batch)

The reference is the user-facing single-site API, `kl.Substrate(window, pp=...)`:
`.score()`, `.percentile()`, `.rank(method='percentile')`, `.rank(method='score')`, each with the package defaults
(score rounded to 4 decimals, percentile to 2). `canonical` follows `get_kinase_list(non_canonical=False)`; the
`rank_*` columns rank the canonical kinases only (the package default), the `rank_*_all` columns rank every matrix
(`non_canonical=True`). The windows come in two sets: `invented` (seeded random, edge cases, invalid ones) and
`proteome` (sampled with the same seed from the package's own reference phosphoproteome; these windows are also
members of the reference, so their scores sit exactly on stored values, which exercises ties).

Nothing here is a translation of the package: the script only calls its public API.
"""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
import platform
import random
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
SEED = 20261221
N_PER_SET = 2000
AA = "ACDEFGHIKLMNPQRSTVWY"

_state = {}


def _inside_repo(path: Path) -> bool:
    try:
        path.resolve().relative_to(REPO)
        return True
    except ValueError:
        return False


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------------------------------- windows


def _rand_flank(rng, n):
    return "".join(rng.choice(AA) for _ in range(n))


def _acceptor(rng):
    return rng.choices("STY", weights=[45, 25, 30])[0]


def invented_windows(rng, n):
    """`n` rows (window, pp, category). Valid and invalid ones, every edge case the spec names."""
    rows = []

    def add(window, pp, cat):
        rows.append((window, pp, cat))

    # (a) plain random 15-mers (the bulk)
    n_plain = n - 450
    for _ in range(n_plain):
        add(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7), False, "plain")
    # (b) padding at the termini: 1..7 pad characters at the front or back (or both)
    for _ in range(100):
        left, right = rng.randint(0, 7), rng.randint(0, 7)
        core = _rand_flank(rng, 7 - left) + _acceptor(rng) + _rand_flank(rng, 7 - right)
        add("_" * left + core + "_" * right, False, "pad")
    # (c) X off-centre (any number of them)
    for _ in range(50):
        w = list(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7))
        for slot in rng.sample([i for i in range(15) if i != 7], rng.randint(1, 5)):
            w[slot] = "X"
        add("".join(w), False, "x_offcentre")
    # (d) other tolerated symbols: lower x, '-', '*'
    for sym in "x-*":
        for _ in range(10):
            w = list(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7))
            for slot in rng.sample([i for i in range(15) if i != 7], rng.randint(1, 3)):
                w[slot] = sym
            add("".join(w), False, "symbol_" + {"x": "lower_x", "-": "dash", "*": "star"}[sym])
    # (e) lower-case s/t/y off-centre, pp off (package upper-cases them) and pp on (phospho-priming columns)
    for pp in (False, True):
        for _ in range(100 if pp else 40):
            w = list(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7))
            for slot in rng.sample([i for i in range(15) if i != 7], rng.randint(1, 4)):
                w[slot] = rng.choice("sty")
            add("".join(w), pp, "primed_pp" if pp else "primed_lower_pp_off")
    # (f) lower-case centre and whole-window lower case
    for _ in range(20):
        w = _rand_flank(rng, 7) + _acceptor(rng).lower() + _rand_flank(rng, 7)
        add(w, False, "centre_lower")
    for _ in range(20):
        add((_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7)).lower(), False, "all_lower")
    # (g) all-X and all-pad around an acceptor (score is the favorability term alone)
    for a in "STY":
        add("X" * 7 + a + "X" * 7, False, "all_x")
        add("_" * 7 + a + "_" * 7, False, "all_pad")
    # (h) invalid: centre not an acceptor, invalid symbol, even length, odd length other than 15
    for _ in range(12):
        w = _rand_flank(rng, 7) + rng.choice("ACDEFGHIKLMNPQRVW") + _rand_flank(rng, 7)
        add(w, False, "centre_not_acceptor")
    for centre in "_X-":
        add(_rand_flank(rng, 7) + centre + _rand_flank(rng, 7), False, "centre_not_acceptor")
    for bad in "UBZJO1.? ":
        w = list(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7))
        w[rng.choice([i for i in range(15) if i != 7])] = bad
        add("".join(w), False, "invalid_symbol")
    for _ in range(5):
        add(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 8), False, "even_length")
    for flank in (3, 4, 5, 6, 8, 9):
        add(_rand_flank(rng, flank) + _acceptor(rng) + _rand_flank(rng, flank), False, "odd_length")
    # top up (or trim) to exactly n with plain windows
    while len(rows) < n:
        add(_rand_flank(rng, 7) + _acceptor(rng) + _rand_flank(rng, 7), False, "plain")
    rng.shuffle(rows)
    return rows[:n]


def proteome_windows(rng, base: Path, n):
    """`n` windows sampled from the reference phosphoproteome: 70% the plain 15-mer (pp off), 30% the package's
    own primed form (pp on). 94% Ser/Thr and 6% Tyr is whatever the proportion of the file gives."""
    import pandas as pd

    frames = []
    for kt in ("ser_thr", "tyrosine"):
        df = pd.read_csv(base / "substrates" / "ochoa" / f"phosphoproteome_{kt}.txt", sep="\t")
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    idx = rng.sample(range(len(df)), n)
    rows = []
    for k, i in enumerate(idx):
        if k % 10 < 7:
            rows.append((df["ORIGINAL_Sequence"].iat[i], False, "proteome_plain"))
        else:
            rows.append((df["Sequence"].iat[i], True, "proteome_primed"))
    return rows


# --------------------------------------------------------------------------------------------- package calls


def _init_worker():
    import kinase_library as kl  # noqa: F401  (loads the scored reference once per process; fork shares it)


def reference_for(args):
    """Score one window with the package. Returns (id, status, kind, message, rows)."""
    wid, window, pp = args
    import kinase_library as kl

    try:
        sub = kl.Substrate(window, pp=pp)
    except Exception as e:  # the package's own refusal
        return wid, "rejected", "", str(e).splitlines()[0][:200], []
    kt = sub.kin_type
    score = sub.score(non_canonical=True, output_type="dict")
    perc = sub.percentile(non_canonical=True, output_type="dict")
    rp = sub.rank(method="percentile", non_canonical=False, output_type="dict")
    rs = sub.rank(method="score", non_canonical=False, output_type="dict")
    if kt == "tyrosine":
        rp_all = sub.rank(method="percentile", non_canonical=True, output_type="dict")
        rs_all = sub.rank(method="score", non_canonical=True, output_type="dict")
    else:
        rp_all, rs_all = rp, rs
    rows = []
    for k in sorted(score):
        rows.append(
            (
                wid,
                k,
                1 if k in rp else 0,
                repr(float(score[k])),
                repr(float(perc[k])),
                rp.get(k, ""),
                rs.get(k, ""),
                rp_all[k],
                rs_all[k],
            )
        )
    return wid, "ok", kt, "", rows


def batch_path_comparison(ok_rows, workers_note):
    """Run the PhosphoProteomics batch path on the valid pp-off 15-mers and compare it with the Substrate values.
    Returns (summary dict, seconds). Not part of the gate: a finding recorded in meta.json."""
    import numpy as np
    import pandas as pd
    import kinase_library as kl
    from kinase_library.modules import data as kdata

    seqs = sorted({w for (w, pp, kt, sub_scores) in ok_rows if not pp and len(w) == 15 and w == w.upper() and set(w) <= set(AA + "XS_TY")})
    out = {"windows": len(seqs)}
    t0 = time.time()
    summary = {}
    for kt in ("ser_thr", "tyrosine"):
        letters = "ST" if kt == "ser_thr" else "Y"
        sel = [s for s in seqs if s[7] in letters]
        if not sel:
            continue
        pps = kl.PhosphoProteomics(pd.DataFrame({"Sequence": sel}), seq_col="Sequence", suppress_warnings=True)
        kins = kdata.get_kinase_list(kt, non_canonical=True)
        sc = pps.score(kin_type=kt, kinases=kins, values_only=True)
        pc = pps.percentile(kin_type=kt, kinases=kins, values_only=True)
        n_cells = int(sc.size)
        sel_set = set(sel)
        ref = {w: sub_scores for w, pp, kind, sub_scores in ok_rows if w in sel_set and not pp}
        diff_s = diff_p = 0
        max_ds = 0.0
        # the batch frame is indexed by the padded substrate (lower-case centre); align by position in `sel`
        sc_vals, pc_vals = sc.values, pc.values
        cols = list(sc.columns)
        for i, w in enumerate(sel):
            s_ref, p_ref = ref[w]
            for j, k in enumerate(cols):
                a, b = float(sc_vals[i, j]), s_ref[k]
                if a != b:
                    diff_s += 1
                    max_ds = max(max_ds, abs(a - b))
                if float(pc_vals[i, j]) != p_ref[k]:
                    diff_p += 1
        summary[kt] = {
            "windows": len(sel),
            "cells": n_cells,
            "score_cells_differing": diff_s,
            "max_abs_score_difference": max_ds,
            "percentile_cells_differing": diff_p,
        }
    out["by_kind"] = summary
    out["seconds"] = round(time.time() - t0, 2)
    out["note"] = (
        "PhosphoProteome.score rounds the matrix sum to 3 decimals before adding log2(favorability), then rounds "
        "again; Substrate.score rounds the full sum once to 4 decimals (package defaults). The two public paths of "
        "the same package therefore disagree on some cells; ptmlink targets the single-site Substrate path."
    )
    return out


# ------------------------------------------------------------------------------------------------------- main


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=os.environ.get("PTMLINK_PARITY_DIR"), help="default: $PTMLINK_PARITY_DIR")
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--n", type=int, default=N_PER_SET, help="windows per set")
    ap.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 1))
    ap.add_argument("--time-sample", type=int, default=100, help="windows timed one by one for the speed figure")
    args = ap.parse_args()
    if not args.out:
        sys.exit("set PTMLINK_PARITY_DIR (or --out) to a directory outside the repository")
    out = Path(args.out).expanduser()
    if _inside_repo(out):
        sys.exit(f"refusing to write inside the repository ({REPO}): the files hold Kinase Library derived values")
    try:
        import kinase_library as kl
        from importlib.metadata import version

        pkg_version = version("kinase-library")
    except ImportError:
        sys.exit("kinase-library is not installed: uv venv --python 3.13 && uv pip install kinase-library==1.8.0")
    if pkg_version != "1.8.0":
        sys.exit(f"kinase-library {pkg_version} is installed; the gate is defined for 1.8.0")
    if sys.version_info[:2] != (3, 13):
        print(f"warning: Python {sys.version_info[:2]}, the gate is run on 3.13", file=sys.stderr)
    out.mkdir(parents=True, exist_ok=True)
    base = Path(kl.__file__).parent / "databases"

    rng = random.Random(args.seed)
    rows = [("invented",) + r for r in invented_windows(rng, args.n)]
    rows += [("proteome",) + r for r in proteome_windows(rng, base, args.n)]
    jobs = []
    for i, (st, w, pp, cat) in enumerate(rows):
        jobs.append((f"{'inv' if st == 'invented' else 'prot'}{i:06d}", st, w, pp, cat))

    t0 = time.time()
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers, initializer=_init_worker) as pool:
        results = pool.map(reference_for, [(j[0], j[2], j[3]) for j in jobs], chunksize=16)
    wall_parallel = time.time() - t0
    by_id = {r[0]: r for r in results}

    # timing: the same calls, one window at a time, in this process, on the first N valid windows
    sample = [j for j in jobs if by_id[j[0]][1] == "ok"][: args.time_sample]
    t0 = time.time()
    for j in sample:
        reference_for((j[0], j[2], j[3]))
    wall_serial = time.time() - t0

    n_ok = n_rej = n_cmp = 0
    kinds = {"ser_thr": 0, "tyrosine": 0}
    with open(out / "windows.tsv", "w") as fw, open(out / "scores.tsv", "w") as fs:
        fw.write("id\tset\twindow\tpp\tkind\tstatus\tcategory\tmessage\n")
        fs.write("window_id\tkinase\tcanonical\tscore\tpercentile\trank_percentile\trank_score\trank_percentile_all\trank_score_all\n")
        ok_rows = []
        for wid, st, w, pp, cat in jobs:
            _, status, kt, msg, srows = by_id[wid]
            if "\t" in w or "\n" in w:
                w_out = w.replace("\t", "<TAB>").replace("\n", "<NL>")
            else:
                w_out = w
            fw.write(f"{wid}\t{st}\t{w_out}\t{int(pp)}\t{kt}\t{status}\t{cat}\t{msg}\n")
            if status == "ok":
                n_ok += 1
                kinds[kt] += 1
                sc = {r[1]: float(r[3]) for r in srows}
                pc = {r[1]: float(r[4]) for r in srows}
                ok_rows.append((w, pp, kt, (sc, pc)))
                for r in srows:
                    fs.write("\t".join(str(x) for x in r) + "\n")
                    n_cmp += 1
            else:
                n_rej += 1

    batch = batch_path_comparison(ok_rows, None)

    inputs = {}
    for rel in (
        "substrates/ochoa/scored_phosprots/ser_thr_phosphoproteome_scored.parquet",
        "substrates/ochoa/scored_phosprots/tyrosine_phosphoproteome_scored.parquet",
        "substrates/ochoa/phosphoproteome_ser_thr.txt",
        "substrates/ochoa/phosphoproteome_tyrosine.txt",
        "kinase_data/kinome_information.tsv",
    ):
        inputs[rel] = sha256_file(base / rel)
    import numpy, pandas

    meta = {
        "package": "kinase-library",
        "package_version": pkg_version,
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
        "platform": platform.platform(),
        "seed": args.seed,
        "windows_per_set": args.n,
        "windows_total": len(jobs),
        "windows_ok": n_ok,
        "windows_rejected": n_rej,
        "windows_ok_by_kind": kinds,
        "score_rows": n_cmp,
        "databases_dir": str(base),
        "sha256": {
            "windows.tsv": sha256_file(out / "windows.tsv"),
            "scores.tsv": sha256_file(out / "scores.tsv"),
            **{f"input:{k}": v for k, v in inputs.items()},
        },
        "timing_seconds": {
            "reference_wall_parallel": round(wall_parallel, 2),
            "workers": args.workers,
            "serial_sample_windows": len(sample),
            "serial_sample_wall": round(wall_serial, 2),
            "serial_seconds_per_window": round(wall_serial / max(1, len(sample)), 4),
            "calls_per_window": "Substrate(), score, percentile, rank x2 (+ rank x2 for tyrosine all-matrices)",
        },
        "batch_path_vs_substrate": batch,
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps({k: meta[k] for k in ("windows_total", "windows_ok", "windows_rejected", "score_rows", "timing_seconds")}, indent=2))
    print("batch path vs Substrate:", json.dumps(batch["by_kind"]))


if __name__ == "__main__":
    main()
