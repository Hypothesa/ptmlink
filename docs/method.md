# Method

What ptmlink v0.1 computes for a site, and **how it agrees with `kinase-library==1.8.0`**: the rules the parity gate
settled and its aggregate results. The page contains rules and counts only, no Kinase Library value. The method is the
Kinase Library's (Johnson et al. 2023, Yaron-Barir et al. 2024; see [Data and licences](data-and-licences.md)); ptmlink
was written from the published method and from the conventions of the package's source (file layout, rounding,
padding), and verified against the package's output, not translated from its code.

> **Known difference: the package's own routes, and its own half-way cells.**
> ptmlink reproduces the **batch route** of the package (`PhosphoProteomics.score` and `.percentile`, the route
> ptmweave calls; owner decision of 2026-12-21). The package's per-site route (`Substrate`) rounds differently and is
> not the target: its scores differ from the batch route's in 90 percent of cells, its percentiles in 39 percent
> (Ser/Thr) and 28 percent (Tyr), see "The two routes". Separately, in about one cell in ten (a matrix sum that is
> half-way at the third decimal) the package's *own* batch score depends on the floating-point noise of its BLAS
> call and is not a function of the window; ptmlink uses one fixed rule and equals the package in 98.8 percent of
> those cells and in all others. This is also why the package's live scores differ from its stored reference file in
> 2 percent of cells. See "Half-way cells".
>
> **The classification gate is a property of the package, not a tolerance of ptmlink.** At a half-way cell the
> package's batch score is not a function of the window (it depends on BLAS noise), so no implementation can equal it
> exactly. ptmlink is exact there up to the two rounded neighbours: its value is one of them, and so is the package's.
> Every other cell is compared exactly, with no tolerance, and the agreement rate at half-way cells is printed
> (98.80 percent). The owner accepted this design on 2026-12-21.

## From a site to links

1. **The window.** A site given by protein, residue and position is cut from the canonical sequence: 7 residues on
   each side of the acceptor, 15 in all, with `_` where the sequence ends. A site is refused, with a reason and a count
   in the manifest, when the residue is not at that position, the position is beyond the sequence, the protein is
   unknown, the site is on an isoform other than the canonical one (its position is not on the canonical sequence),
   the modification is not phosphorylation or the residue is not Ser, Thr or Tyr. A window given directly must be 15
   residues (see "Rules settled by the gate"). ptmlink never moves or guesses a site.
2. **The matrices.** A Ser/Thr acceptor (`S`, `T`) is scored against the Ser/Thr matrices, a Tyr acceptor (`Y`)
   against the tyrosine matrices. Each matrix holds one log2 value per position and residue (positions are read from
   the file, never assumed); Ser/Thr kinases also have a favorability for `S` and for `T` as the acceptor.
3. **The score**: the sum of the matrix values at the residues of the window, plus the log2 favorability for Ser/Thr
   kinases, rounded as in "The rule".
4. **The percentile**: where the score falls among the scores that the same kinase gives the reference
   phosphoproteome (the sites of the package's scored reference, of the kinase's type): 100 percent minus the share
   of reference sites that score higher. A high percentile means the site is a better substrate than most reference
   sites for that kinase; it is a rank against a reference, not a probability.
5. **The ranks**: for each site, the kinases ranked by percentile and by score, 1 is best; kinases that tie share the
   lowest rank. Ranks are taken over the canonical kinases of the family (311 Ser/Thr; 78 Tyr of the 93, or all 93 with
   `--include-noncanonical`), before any selection, so a rank does not change with `--top-k` or `--min-percentile`.
6. **The selection.** All (site, kinase) links are kept unless `--min-percentile P` (keep percentile at least P, the
   reported percentile) and/or `--top-k K` (keep the first K in rank order: percentile descending, then score
   descending, then the kinase's order in the kinome table) say otherwise. Links removed are counted by reason in
   the manifest. Within a site the links are written in rank order, sites in input order; the output is identical for
   any thread count and chunk size.

Everything ptmlink computes in v0.1 comes from the sequence around the site. There is no cell, tissue, expression or
network information in it (see [Limitations](limitations.md)).

## The rule

For a window of 15 residues centred on the acceptor and a kinase matrix:

```text
dot   = sum over positions (ascending) of M[position][residue]          # the one-hot product
score = round(round(dot, 3) + log2(favorability[acceptor]), 3)          # Ser/Thr; Tyr: round(dot, 3)
pct   = round(100 * count(reference <= score) / n_reference, 2)
rank  = 1 + number of kinases with a strictly greater rounded value     # by score and by percentile
```

`round` is numpy's: `rint(x * 10^d) / 10^d`, halves to even on the binary value (`f64::round_ties_even` after the
scaling in Rust). It was compared with `numpy.round` on 2 300 000 values at 3 and 2 decimals, among them 1 500 000
half-way ones: bit-identical. The reference is the package's stored scored phosphoproteome; its scores are at 3
decimals (every one of the 26 235 668 values equals `numpy.round(v, 3)`), which is why the 3-decimal score is the
right comparison. The compact cache stores them as integers of `score x 1e4`, which represents them exactly (a
3-decimal value is on the 4-decimal grid), so the cache format did not change. Matrix values are `f64`. With
`parity = false` nothing is rounded and the unrounded score is compared with the 3-decimal reference; the manifest says
which mode ran.

## The parity gate

`tests/parity.rs` compares ptmlink with the package (`kinase-library==1.8.0`, Python 3.12.10, numpy 1.26.4, pandas
2.2.3) on 4 000 windows and every matrix. The windows are written by `tools/parity/make_reference.py` (seeded,
outside the repository; see `tools/parity/README.md`): 2 000 invented windows, with padding, `X`, lower case,
phospho-priming and invalid inputs, and 2 000 sampled from the package's own reference phosphoproteome (these lie on
stored reference values, which exercises ties in the percentile). The reference is the batch route:
`PhosphoProteomics(df, seq_col="Sequence", pad=False, pp=pp, drop_invalid_subs=True)`, then `.score(values_only=True)`
and `.percentile(values_only=True)` over every matrix of the family, and the package's own rank columns.

What the gate asserts, with no tolerance (item 3 is the classification of the package's half-way cells, a property of
the package and not a tolerance of ptmlink: no value is "close enough" anywhere; at a half-way cell the only two values
the sum can round to are the two accepted ones; owner-accepted design, 2026-12-21):

1. **The dropped windows.** The windows the package drops (`drop_invalid_subs=True`) are the windows ptmlink's
   encoder refuses, in both directions.
2. **The score**, on every cell whose exact decimal dot is not half-way at the third decimal (the matrices have 4
   decimals, so the dot is an exact multiple of 0.0001, computed in the test with integers).
3. **At half-way cells** the package's score and ptmlink's score must each be one of the two rounded neighbours
   (the dot rounded down or up, then the favorability term and the second rounding). The rate of equality is printed.
4. **The percentile of the package's own score** (`percentile_of` on the package's score) equals the package's
   percentile, for every cell.
5. **The ranks of the package's own scores and percentiles**, canonical and over all matrices, equal the package's
   ranks, for every cell.
6. The percentile end to end (from the window) equals the package's on every non-half-way cell.

**Result, 2026-12-21** (release build): 4 000 windows, of which the package drops 49 (15 centre not an acceptor, 9
invalid symbol, 5 even length, 20 all in lower case) and ptmlink rejects the same 49; by design ptmlink also rejects 6
odd-length windows (other than 15) that the package pads or trims, which are counted and not compared; 3 945 windows
compared (the 3 951 the package scores, minus the 6 odd-length ones), 311 Ser/Thr and 93 Tyr matrices; **9 590 994 comparisons, 0 mismatches**.
`parity_through_links_score` runs the 3 245 unprimed windows through `links::score` and `links::score_stream`
(canonical and all matrices, `min_percentile`, `top_k`, both, and chunked streaming) and asserts that every kept link
equals ptmlink's direct computation for its (window, matrix) and that the selected set and order follow the documented
rule: 9 201 175 comparisons, 0 mismatches. (It checks the plumbing; the package's values enter through the first test.)

Informational, printed and not asserted:

| quantity, end to end from the window | cells | equal to the package |
|---|---:|---:|
| score | 1 069 281 | 99.88 % |
| percentile | 1 069 281 | 99.90 % |
| rank by percentile (canonical) | 1 058 436 | 99.99 % |
| rank by score (canonical) | 1 058 436 | 99.99 % |

The cells that differ are the half-way ones and their consequences (a score of 0.001 more or less moves the
percentile and the ranks of its window).

CI runs the same comparison in the `parity` job on every pull request that changes code, in Python 3.12 (the
package's pinned matplotlib 3.8.4 has no Python 3.13 wheel), and fails on any mismatch. The failure output lists the
count per quantity and the first offending cells. A mismatch is a finding to be fixed in the scorer; the test never
takes a tolerance.

**What the gate does not confirm: summation order.** The order in which the matrix terms of one site are added is
fixed (ascending position, the favorability term last) so that results are identical for any thread count; it is
pinned by the unit test `summation_order_is_pinned_to_ascending_positions` in `src/score.rs`. Away from half-way cells
the order cannot change a result, and at half-way cells the package's own order is not fixed (next section).

## Half-way cells

**Finding (measured 2026-12-21, reported as an upstream property; it is not absorbed into ptmlink).** The matrices of
the package are written with 4 decimals, so a sum of matrix terms is an exact multiple of 0.0001 and about one cell in
ten (106 834 of 1 069 281 here, 9.99 percent) ends in 5 at the fourth decimal: half-way at the third. Rounding such a
sum with `numpy.round` depends on the last bit of the floating-point sum. The package forms the sum with `np.dot` on
an `int64` window matrix, which numpy converts and gives to OpenBLAS (the build bundled with numpy 1.26.4, 0.3.23.dev,
`DYNAMIC_ARCH`); the order in which that library adds depends on the kernel it selects for the CPU and on the size of
the call. Measured on the 653 tyrosine windows of the
reference: scoring the first 7, 64, 200 or 333 of them in a smaller batch changes the rounded score of the same window
in 1, 25, 67 and 122 cells (0.15 to 0.4 percent of cells), by exactly 0.001 each; they can only be half-way cells, since
any other sum is at least 0.0001 from a rounding boundary and floating-point noise is about 1e-15. So the
package's batch score is not a function of the window at these cells, and the package's own canonical tyrosine ranks
come from a second call whose scores can differ from the first call's in a few cells (the reference file stores both).
On the 6 006 half-way cells of the 653 tyrosine windows no fixed rounding rule of the exact decimal reproduces the package:
round-half-to-even gives its value in 72 percent, always rounding up in 52, always down in 48, towards zero in 51. ptmlink's fixed summation order gives it in
**98.80 percent** (105 549 of 106 834), the best agreement a deterministic rule can be expected to reach, not an
equality.

The same effect explains the package's stored reference file (3 decimals): on the 1 889 proteome windows with a unique
row in it, ptmlink's scores equal the stored file in 97.99 percent of 563 717 cells, and **all 11 328 differing cells
are half-way cells** (by 0.001 each); the package's live batch scores equal it in 97.98 percent. The file was not
necessarily produced by a different code path: a different BLAS, CPU or batch size is enough. A user who compares
ptmlink with a stored value or with a fresh package run should expect about 2 percent of cells to differ by 0.001,
all of them half-way cells, and the percentile and ranks that follow.

The earlier per-site gate rounded to 4 decimals, the grid of the matrices, so no cell was half-way and the effect was
invisible there.

## The two routes

The package has a second route, `Substrate.score` and `.percentile`, meant for one window. It rounds the full sum once
to 4 decimals (`round(dot + log2(fav), 4)`), which is not the batch route's `round(round(dot, 3) + log2(fav), 3)`, and
it compares that 4-decimal score with the 3-decimal reference. Measured on the same 4 000 windows (3 951 scored by the
batch route; both routes score the same windows except 20 all-lower-case windows that only the per-site route accepts),
by `make_reference.py --route substrate`:

| Family | Windows | Cells | Scores differing | Percentiles differing | Largest percentile difference | Canonical ranks by percentile differing | Sites whose top-percentile kinases differ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ser/Thr | 3 228 | 1 003 908 | 905 305 (90.2 %) | 388 386 (38.7 %) | 0.13 | 34 384 of 1 003 908 (3.4 %) | 15 (0.5 %) |
| Tyr | 723 | 67 239 | 60 416 (89.9 %) | 18 898 (28.1 %) | 0.5 | 1 037 of 56 394 (1.8 %) | 3 (0.4 %) |

The largest score difference is 0.001 (Ser/Thr) and 0.0005 (Tyr). Against the stored reference file the per-site
route's scores are equal in 9.8 percent (Ser/Thr) and 9.4 percent (Tyr) of cells, because it keeps a fourth decimal
the file does not have. These are not errors of either route. ptmweave uses the batch route, which is why it is the
target. Measured once, on one seeded reference (2026-12-21), counting cells that differ.

## Rules settled by the gate

These are the open points of the design (spec section 4). Each was decided from the package's source and by probes on
invented windows, then confirmed by the gate. The source files were read on 2026-12-21; nothing was translated line by
line.

**Padding and invalid residues.** The batch route accepts `_` (padding, a truncated sequence end), `X` and `x` (any
residue), `-` and `*` at any off-centre position; each contributes exactly zero to the score. Its alphabet is
**case-sensitive**: the 20 upper-case residues and `s t y x`; any other lower-case letter makes the window invalid and
`drop_invalid_subs=True` drops it (the per-site route upper-cased such windows; the gate found 20 of them and
`window::encode` now refuses them as `window_invalid_char`). It refuses a window whose centre is not `S`, `T` or `Y`
(`_` and `X` included), a symbol outside the alphabet (`U`, `B`, `Z`, `J`, `O`, digits and punctuation), and an even
length. ptmlink takes the same decisions, with a stable reason code per refusal (`window_centre_pad`,
`window_not_acceptor`, `window_invalid_char`, `window_length`), and counts each refused site in the manifest. Windows
of odd length other than 15 are the deliberate difference: the package pads or trims them around the middle, ptmlink
refuses them as `window_length` (cut the window with the site-and-sequence input instead, which pads with `_` the same
way). The gate counts them as "rejected by design" and compares nothing for them. A window given in a table is **not** case-folded: it is passed to the same encoder as the package's batch route, so a
lower-case letter other than `s t y x` makes the row unused as `window_invalid_char` (counted in the manifest), a
lower-case centre is the acceptor, and lower-case `s t y` flanks keep their priming meaning when priming is on.

**Non-canonical tyrosine matrices.** The package ships 93 tyrosine matrices and scores 78 of them by default; the 15
others are marked by `_TYR` in the matrix name (`TYRO3` is canonical) and need `non_canonical=True`. ptmlink follows:
the default kinase set is the canonical one, and **ranks are taken over that set**, so adding the 15 changes the rank
of most tyrosine sites. Scores and percentiles of the non-canonical matrices are compared too. The Ser/Thr set has no
non-canonical matrix (311 of 311).

**Phospho-priming.** Lower-case `s`, `t` or `y` next to the site are read as phosphorylated residues only when priming
is on (`pp=True` in the package; `EncodeOptions::priming` in ptmlink; off by default in both). With priming off they
are upper-cased and score as unmodified `S`, `T`, `Y`. Both modes pass the gate: windows with priming on, windows with
lower-case residues and priming off, and windows of the reference phosphoproteome in their primed form (the form the
package scored them in). The package scores priming on and off in separate `PhosphoProteomics` objects, as the
reference script does.
Priming is a switch of the Rust library only: the command line and the Python bindings of v0.1 always run with it
off (a lower-case `s`, `t`, `y` flank scores as the unmodified residue).

**Rounding and ranks.** See "The rule". Ranks are `method="min"` on the rounded values: rank 1 is the highest, ties
share the lowest rank. Matrix values are `f64` (the gate cannot be passed with `f32` storage, spec 5.1).

## Speed

On the machine of this run (48 hardware threads), the package's batch route took 10.6 s for the 3 951 windows
(scores, percentiles and ranks over every matrix, in one process, including loading its reference), and its per-site
route 151 s on 24 worker processes. ptmlink scored, ranked and computed percentiles for the same windows and all
matrices in 0.08 s in one batch, after the 2.47 s it takes to build its cache from the package's data (a one-time cost;
later runs load the cache). The timing is reported by the CI job and is not gated.
