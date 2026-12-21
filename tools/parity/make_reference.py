#!/usr/bin/env python3
"""Write the parity reference for ptmlink: what `kinase-library==1.8.0` answers for a fixed set of windows.

Run with Python 3.12 in an environment where `kinase-library==1.8.0` is installed (see tools/parity/README.md):

    PTMLINK_PARITY_DIR=/path/outside/the/repo python tools/parity/make_reference.py

Output (all in `$PTMLINK_PARITY_DIR`, which must lie OUTSIDE this repository: the files hold Kinase Library derived
values, CC BY-NC-SA 3.0, and must never be committed):

    windows.tsv   id, set, window, pp, kind, status (ok|rejected), category, message
    scores.tsv    window_id, kinase, canonical, score, percentile, rank_percentile, rank_score,
                  rank_percentile_all, rank_score_all, score_canon, percentile_canon (the scores of the call over
                  the canonical kinases only, from which rank_percentile and rank_score were computed)
    stored.tsv    window_id, kinase, stored_score: the package's STORED reference score of each proteome window
                  (informational comparison only; the gate compares scores.tsv)
    meta.json     package and python versions, seed, sha256 of every input, counts, timings, and how often the
                  package's live batch scores equal its stored reference file
    known_difference.json   only with `--route substrate`: how the per-site route differs from the batch route

The reference is the **batch route**, as ptmweave calls it (spec section 4): `PhosphoProteomics(df, pad=False,
pp=pp, drop_invalid_subs=True)`, then `.score(values_only=True)` and `.percentile(values_only=True)` over every
matrix of the family, and the package's own rank columns (`method='min'`, descending). A window the package drops
(`drop_invalid_subs=True`) has status `rejected`; ptmlink must reject the same set. `canonical` follows
`get_kinase_list(non_canonical=False)`; the `rank_*` columns rank the canonical kinases only (the package default),
the `rank_*_all` columns rank every matrix (`non_canonical=True`). The windows come in two sets: `invented` (seeded
random, edge cases, invalid ones) and `proteome` (sampled with the same seed from the package's own reference
phosphoproteome; these windows are also members of the reference, so their scores sit exactly on stored values,
which exercises ties).

`--route substrate` additionally runs the per-site route (`kl.Substrate(window, pp=...)` with its defaults) over the
same windows and writes how many cells differ: the known difference between the package's two routes, for the docs.
It is not a parity target.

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
    own primed form (pp on). 94% Ser/Thr and 6% Tyr is whatever the proportion of the file gives. The fourth item
    of a row is the primed `Sequence`, the key of the window in the package's stored reference file."""
    import pandas as pd

    frames = []
    for kt in ("ser_thr", "tyrosine"):
        df = pd.read_csv(base / "substrates" / "ochoa" / f"phosphoproteome_{kt}.txt", sep="\t")
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    idx = rng.sample(range(len(df)), n)
    rows = []
    for k, i in enumerate(idx):
        key = df["Sequence"].iat[i]
        if k % 10 < 7:
            rows.append((df["ORIGINAL_Sequence"].iat[i], False, "proteome_plain", key))
        else:
            rows.append((key, True, "proteome_primed", key))
    return rows


# ------------------------------------------------------------------------------------------- pure helpers


def half_way(x: float, decimals: int, eps: float = 1e-6) -> bool:
    """True when `x * 10**decimals` lies within `eps` of a half-way value `k + 0.5` (a rounding tie)."""
    scaled = abs(x) * 10**decimals
    return abs(scaled - int(scaled) - 0.5) < eps


def compare_with_stored(live: dict, stored: dict):
    """Cells of one window where the package's live score equals / differs from its stored reference score.
    Returns (number equal, [(kinase, live, stored), ...] of the differing cells)."""
    equal = 0
    diff = []
    for k, v in live.items():
        if k not in stored:
            continue
        if v == stored[k]:
            equal += 1
        else:
            diff.append((k, v, stored[k]))
    return equal, diff


def route_difference(a: dict, b: dict) -> dict:
    """Cell counts by which two routes differ, over the windows both can score. `a` and `b` map a window id to
    `(status, kind, rows)`, rows as written to scores.tsv. Aggregate numbers only."""
    out = {}
    only_a = only_b = 0
    for wid in set(a) | set(b):
        ra, rb = a.get(wid), b.get(wid)
        ok_a = ra is not None and ra[0] == "ok"
        ok_b = rb is not None and rb[0] == "ok"
        if ok_a != ok_b:
            only_a += ok_a
            only_b += ok_b
            continue
        if not ok_a:
            continue
        kind = ra[1]
        agg = out.setdefault(
            kind,
            {
                "windows": 0,
                "cells": 0,
                "score_cells_differing": 0,
                "percentile_cells_differing": 0,
                "max_abs_score_difference": 0.0,
                "max_abs_percentile_difference": 0.0,
                "canonical_cells": 0,
                "rank_percentile_cells_differing": 0,
                "rank_score_cells_differing": 0,
                "sites_with_different_top_percentile_kinases": 0,
            },
        )
        agg["windows"] += 1
        by_b = {r[1]: r for r in rb[2]}
        top_a, top_b = set(), set()
        for r in ra[2]:
            q = by_b[r[1]]
            agg["cells"] += 1
            ds = abs(float(r[3]) - float(q[3]))
            dp = abs(float(r[4]) - float(q[4]))
            if ds != 0:
                agg["score_cells_differing"] += 1
                agg["max_abs_score_difference"] = max(agg["max_abs_score_difference"], ds)
            if dp != 0:
                agg["percentile_cells_differing"] += 1
                agg["max_abs_percentile_difference"] = max(agg["max_abs_percentile_difference"], dp)
            if r[5] != "":
                agg["canonical_cells"] += 1
                agg["rank_percentile_cells_differing"] += r[5] != q[5]
                agg["rank_score_cells_differing"] += r[6] != q[6]
                if r[5] == 1:
                    top_a.add(r[1])
                if q[5] == 1:
                    top_b.add(r[1])
        agg["sites_with_different_top_percentile_kinases"] += top_a != top_b
    return {"by_kind": out, "windows_ok_only_in_a": only_a, "windows_ok_only_in_b": only_b}


# --------------------------------------------------------------------------------------------- package calls


def _init_worker():
    import kinase_library as kl  # noqa: F401  (loads the scored reference once per process; fork shares it)


def _quiet():
    """Silence the package's progress prints (stdout) and bars (stderr) around a call."""
    import contextlib
    import io

    stack = contextlib.ExitStack()
    stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
    stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
    return stack


def substrate_reference_for(args):
    """The per-site route (`kl.Substrate`, defaults) for one window. Returns (id, status, kind, message, rows)."""
    wid, window, pp = args
    import kinase_library as kl

    try:
        with _quiet():
            sub = kl.Substrate(window, pp=pp)
    except Exception as e:  # the package's own refusal
        return wid, "rejected", "", str(e).splitlines()[0][:200], []
    kt = sub.kin_type
    with _quiet():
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
                repr(float(score[k])) if k in rp else "",
                repr(float(perc[k])) if k in rp else "",
            )
        )
    return wid, "ok", kt, "", rows


def substrate_reference(jobs, workers):
    ctx = mp.get_context("fork")
    with ctx.Pool(workers, initializer=_init_worker) as pool:
        results = pool.map(substrate_reference_for, [(j[0], j[2], j[3]) for j in jobs], chunksize=16)
    return {r[0]: (r[1], r[2], r[4]) for r in results}, {r[0]: r[3] for r in results}


BATCH_CALL = (
    "PhosphoProteomics(df, seq_col='Sequence', pad=False, pp=pp, drop_invalid_subs=True)"
    ".score(kin_type, kinases, values_only=True) and .percentile(kin_type, kinases, values_only=True); ranks are "
    "the package's own `{kin_type}_score_ranks` and `{kin_type}_percentile_ranks` (rank method=min, descending)"
)


def batch_reference(jobs):
    """The batch route, as ptmweave calls it. One `PhosphoProteomics` per `pp` value; a window the package drops
    (`drop_invalid_subs=True`) is `rejected`. Returns (results, messages, unrounded) where results maps a window
    id to `(status, kind, rows)` and `unrounded` maps (kind, id) to `{kinase: score without rounding}` for the
    window's own kinase family, used only to describe the stored-reference differences."""
    import pandas as pd
    import kinase_library as kl
    from kinase_library.modules import data as kdata

    results = {j[0]: ("rejected", "", []) for j in jobs}
    messages = {j[0]: "dropped by PhosphoProteomics(drop_invalid_subs=True)" for j in jobs}
    unrounded = {}
    for pp in (False, True):
        sel = [j for j in jobs if j[3] == pp]
        if not sel:
            continue
        df = pd.DataFrame({"Sequence": [j[2] for j in sel], "wid": [j[0] for j in sel]})
        with _quiet():
            pps = kl.PhosphoProteomics(df, seq_col="Sequence", pad=False, pp=pp, drop_invalid_subs=True, suppress_warnings=True)
        for kt in ("ser_thr", "tyrosine"):
            ids = getattr(pps, kt + "_data")["wid"].tolist()
            if not ids:
                continue
            all_k = kdata.get_kinase_list(kt, non_canonical=True)
            canon_k = kdata.get_kinase_list(kt, non_canonical=False)
            with _quiet():
                sc = pps.score(kin_type=kt, kinases=all_k, values_only=True).copy()
                rs_all = getattr(pps, kt + "_score_ranks").copy()
                pc = pps.percentile(kin_type=kt, kinases=all_k, values_only=True).copy()
                rp_all = getattr(pps, kt + "_percentile_ranks").copy()
                if kt == "tyrosine":
                    # A second call over the canonical kinases only (the package's default set), as the package
                    # ranks them. Its scores can differ from the first call's at half-way cells (BLAS noise, see
                    # tests/parity.rs), so they are kept too: ranks are checked against the scores of their call.
                    sc_c = pps.score(kin_type=kt, kinases=canon_k, values_only=True).copy()
                    rs = getattr(pps, kt + "_score_ranks").copy()
                    pc_c = pps.percentile(kin_type=kt, kinases=canon_k, values_only=True).copy()
                    rp = getattr(pps, kt + "_percentile_ranks").copy()
                else:
                    sc_c, pc_c, rs, rp = sc, pc, rs_all, rp_all
                raw = pps.score(kin_type=kt, kinases=all_k, values_only=True, round_digits=9).copy()
            canon = set(canon_k)
            cols = list(sc.columns)
            assert cols == list(pc.columns) == list(rs_all.columns) == list(rp_all.columns)
            sc_v, pc_v, rsa_v, rpa_v, raw_v = sc.values, pc.values, rs_all.values, rp_all.values, raw.values
            rs_pos = {k: i for i, k in enumerate(rs.columns)}
            rp_pos = {k: i for i, k in enumerate(rp.columns)}
            rs_v, rp_v = rs.values, rp.values
            sc_c_pos = {k: i for i, k in enumerate(sc_c.columns)}
            sc_c_v, pc_c_v = sc_c.values, pc_c.values
            for i, wid in enumerate(ids):
                rows = []
                for j, k in enumerate(cols):
                    is_c = k in canon
                    rows.append(
                        (
                            wid,
                            k,
                            1 if is_c else 0,
                            repr(float(sc_v[i, j])),
                            repr(float(pc_v[i, j])),
                            int(rp_v[i, rp_pos[k]]) if is_c else "",
                            int(rs_v[i, rs_pos[k]]) if is_c else "",
                            int(rpa_v[i, j]),
                            int(rsa_v[i, j]),
                            repr(float(sc_c_v[i, sc_c_pos[k]])) if is_c else "",
                            repr(float(pc_c_v[i, sc_c_pos[k]])) if is_c else "",
                        )
                    )
                rows.sort(key=lambda r: r[1])
                results[wid] = ("ok", kt, rows)
                messages[wid] = ""
                unrounded[wid] = {k: float(raw_v[i, j]) for j, k in enumerate(cols)}
    return results, messages, unrounded


def stored_scores(base: Path, jobs, results):
    """The package's stored reference scores of the proteome windows: {window id: {kinase: score}} for windows
    whose key occurs once in the stored file, and the number of windows left out because it occurs more than
    once. Only the proteome windows have a stored row; the key is their primed `Sequence`."""
    import pandas as pd

    frames = {}
    for kt in ("ser_thr", "tyrosine"):
        d = pd.read_parquet(base / "substrates" / "ochoa" / "scored_phosprots" / f"{kt}_phosphoproteome_scored.parquet")
        frames[kt] = d[~d.index.duplicated(keep=False)]
    out, ambiguous = {}, 0
    for j in jobs:
        key = j[5] if len(j) > 5 else None
        if key is None or results[j[0]][0] != "ok":
            continue
        d = frames[results[j[0]][1]]
        if key in d.index:
            out[j[0]] = {k: float(v) for k, v in d.loc[key].items()}
        else:
            ambiguous += 1
    return out, ambiguous


def stored_agreement(jobs, results, unrounded, stored):
    """How often the package's live batch scores equal its stored reference file, by family and by `pp`, and what
    the differing cells look like. Aggregate numbers only."""
    pp_of = {j[0]: j[3] for j in jobs}
    out = {}
    for wid, st in stored.items():
        status, kt, rows = results[wid]
        live = {r[1]: float(r[3]) for r in rows}
        key = f"{kt}_pp_{'on' if pp_of[wid] else 'off'}"
        agg = out.setdefault(
            key,
            {"windows": 0, "cells": 0, "equal": 0, "differing": 0, "differing_halfway_before_final_rounding": 0, "differing_by_exactly_0.001": 0, "differing_equal_to_one_rounding_of_the_sum": 0},
        )
        equal, diff = compare_with_stored(live, st)
        agg["windows"] += 1
        agg["cells"] += equal + len(diff)
        agg["equal"] += equal
        agg["differing"] += len(diff)
        for k, v, sv in diff:
            u = unrounded[wid][k]
            agg["differing_halfway_before_final_rounding"] += half_way(u, 3)
            agg["differing_by_exactly_0.001"] += abs(abs(v - sv) - 0.001) < 1e-9
            agg["differing_equal_to_one_rounding_of_the_sum"] += round(u, 3) == sv
    for agg in out.values():
        agg["fraction_equal"] = agg["equal"] / agg["cells"] if agg["cells"] else None
    tot = {"cells": sum(a["cells"] for a in out.values()), "equal": sum(a["equal"] for a in out.values())}
    tot["fraction_equal"] = tot["equal"] / tot["cells"] if tot["cells"] else None
    return {"by_kind_and_pp": out, "total": tot}


# ------------------------------------------------------------------------------------------------------- main

DEFAULT_ROUTE = "batch"
ROUTES = ("batch", "substrate")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=os.environ.get("PTMLINK_PARITY_DIR"), help="default: $PTMLINK_PARITY_DIR")
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--n", type=int, default=N_PER_SET, help="windows per set")
    ap.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 1), help="per-site route only")
    ap.add_argument(
        "--route",
        choices=ROUTES,
        default=DEFAULT_ROUTE,
        help="batch (default): the parity reference. substrate: ALSO run the per-site route over the same windows "
        "and write its known difference from the batch route to known_difference.json (slow, for the docs only)",
    )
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
        sys.exit("kinase-library is not installed: uv venv --python 3.12 && uv pip install kinase-library==1.8.0")
    if pkg_version != "1.8.0":
        sys.exit(f"kinase-library {pkg_version} is installed; the gate is defined for 1.8.0")
    if sys.version_info[:2] != (3, 12):
        print(f"warning: Python {sys.version_info[:2]}, the gate is run on 3.12", file=sys.stderr)
    out.mkdir(parents=True, exist_ok=True)
    base = Path(kl.__file__).parent / "databases"

    rng = random.Random(args.seed)
    rows = [("invented",) + r + (None,) for r in invented_windows(rng, args.n)]
    rows += [("proteome",) + r for r in proteome_windows(rng, base, args.n)]
    jobs = []
    for i, (st, w, pp, cat, key) in enumerate(rows):
        jobs.append((f"{'inv' if st == 'invented' else 'prot'}{i:06d}", st, w, pp, cat, key))

    t0 = time.time()
    results, messages, unrounded = batch_reference([j[:5] for j in jobs])
    wall_batch = time.time() - t0

    n_ok = n_rej = n_cmp = 0
    kinds = {"ser_thr": 0, "tyrosine": 0}
    with open(out / "windows.tsv", "w") as fw, open(out / "scores.tsv", "w") as fs:
        fw.write("id\tset\twindow\tpp\tkind\tstatus\tcategory\tmessage\n")
        fs.write("window_id\tkinase\tcanonical\tscore\tpercentile\trank_percentile\trank_score\trank_percentile_all\trank_score_all\tscore_canon\tpercentile_canon\n")
        for wid, st, w, pp, cat, _key in jobs:
            status, kt, srows = results[wid]
            w_out = w.replace("\t", "<TAB>").replace("\n", "<NL>")
            fw.write(f"{wid}\t{st}\t{w_out}\t{int(pp)}\t{kt}\t{status}\t{cat}\t{messages[wid]}\n")
            if status == "ok":
                n_ok += 1
                kinds[kt] += 1
                for r in srows:
                    fs.write("\t".join(str(x) for x in r) + "\n")
                    n_cmp += 1
            else:
                n_rej += 1

    stored, stored_ambiguous = stored_scores(base, jobs, results)
    with open(out / "stored.tsv", "w") as ft:
        ft.write("window_id\tkinase\tstored_score\n")
        for wid in sorted(stored):
            for k in sorted(stored[wid]):
                ft.write(f"{wid}\t{k}\t{stored[wid][k]!r}\n")
    agreement = stored_agreement(jobs, results, unrounded, stored)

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
        "route": "batch",
        "route_call": BATCH_CALL,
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
            "stored.tsv": sha256_file(out / "stored.tsv"),
            **{f"input:{k}": v for k, v in inputs.items()},
        },
        "timing_seconds": {"batch_route_wall": round(wall_batch, 2)},
        "stored_reference": {
            "windows_with_a_stored_row": len(stored),
            "windows_left_out_key_not_unique_or_missing": stored_ambiguous,
            "live_batch_scores_vs_stored_file": agreement,
        },
    }

    if args.route == "substrate":
        t0 = time.time()
        sub, sub_msgs = substrate_reference([j[:5] for j in jobs], args.workers)
        wall_sub = time.time() - t0
        diff = route_difference(results, sub)
        diff.update(
            {
                "a": "batch (PhosphoProteomics)",
                "b": "per site (Substrate)",
                "per_site_wall_seconds": round(wall_sub, 2),
                "per_site_workers": args.workers,
                "windows_rejected_by_batch_only": sum(1 for w in results if results[w][0] != "ok" and sub[w][0] == "ok"),
                "windows_rejected_by_per_site_only": sum(1 for w in results if results[w][0] == "ok" and sub[w][0] != "ok"),
            }
        )
        # the per-site route against the stored file, for the same cells
        sub_vs_stored = {}
        for wid, st in stored.items():
            if sub[wid][0] != "ok":
                continue
            live = {r[1]: float(r[3]) for r in sub[wid][2]}
            eq, df_ = compare_with_stored(live, st)
            a = sub_vs_stored.setdefault(results[wid][1], {"cells": 0, "equal": 0})
            a["cells"] += eq + len(df_)
            a["equal"] += eq
        for a in sub_vs_stored.values():
            a["fraction_equal"] = a["equal"] / a["cells"] if a["cells"] else None
        diff["per_site_scores_vs_stored_file"] = sub_vs_stored
        (out / "known_difference.json").write_text(json.dumps(diff, indent=2) + "\n")
        meta["known_difference"] = {"file": "known_difference.json", "sha256": sha256_file(out / "known_difference.json")}
        print("known difference (batch vs per-site):", json.dumps(diff["by_kind"]))
        print("per-site vs stored file:", json.dumps(sub_vs_stored))

    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps({k: meta[k] for k in ("windows_total", "windows_ok", "windows_rejected", "score_rows", "timing_seconds")}, indent=2))
    print("live batch scores vs stored reference file:", json.dumps(agreement["total"]))


if __name__ == "__main__":
    main()
