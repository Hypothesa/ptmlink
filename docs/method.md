# Method

> **Warning: the `kinase-library` package gives two different answers, and ptmlink reproduces one of them.**
> The package has two routes: the per-site route (`Substrate`, one window at a time) and the batch route
> (`PhosphoProteomics`, a whole table). With their default settings they disagree. On the 3 153 reference windows both
> can score (842 589 window-kinase cells), the batch route differs from the per-site route in **90 percent of the
> log2 scores** (759 848 cells; by at most 0.001) and in **38 percent of the percentiles** (319 211 cells). ptmlink
> targets the **per-site route** and matches it with 0 mismatches. A user who scored a whole phosphoproteome with the
> batch route and compares with ptmlink will see last-digit score differences in about nine cells in ten and
> different percentiles in about four in ten; the size of the percentile differences and their effect on ranks were
> not measured. These are not errors of either tool. Compare ptmlink with `Substrate`, not with `PhosphoProteomics`.
> How the numbers were obtained is under "Two public paths of the package disagree" below.

The full method page (the score, percentiles, selection, outputs) is written in task 7.1. This page already holds
the part that task 3.4 settled: **how ptmlink agrees with `kinase-library==1.8.0`**, the rules that the parity gate
established, and the aggregate result. It contains rules and counts only, no Kinase Library value.

## The parity gate

`tests/parity.rs` compares ptmlink with the package (`kinase-library==1.8.0`, Python 3.13.18, numpy 1.26.4,
pandas 2.2.3) on 4 000 windows and every matrix, with **exact equality** and no tolerance:

- the log2 score, after the package's rounding (4 decimals, half to even on the scaled `f64`);
- the percentile (2 decimals);
- the rank by percentile and the rank by score, over the canonical kinases (the package default) and over every
  matrix.

The reference is the single-site API, `kl.Substrate(window, pp=...)`: `.score()`, `.percentile()`,
`.rank(method="percentile")` and `.rank(method="score")`, each with the package defaults. The windows are written by
`tools/parity/make_reference.py` (seeded, outside the repository; see `tools/parity/README.md`): 2 000 invented
windows, with padding, `X`, lower case, phospho-priming and invalid inputs, and 2 000 sampled from the package's own
reference phosphoproteome (these lie on stored reference values, which exercises ties in the percentile).

**Result, 2026-12-21** (release build): 4 000 windows, of which the package rejects 29 (ptmlink rejects the same 29)
and, by design, ptmlink rejects 6 that the package pads or trims (odd length other than 15); 3 965 windows compared
(3 235 Ser/Thr and 730 Tyr); 311 Ser/Thr and 93 Tyr matrices; **7 495 925 comparisons, 0 mismatches**.

**What the gate does not confirm: summation order.** The order in which the matrix terms of one site are added is
fixed (favorability first, then ascending position) so that results are identical for any thread count. Measured on
2026-12-21, adding the positions in reverse order leaves the gate at 0 mismatches (7 495 925 comparisons of the scorer
and 9 250 225 through `links::score`), so the 4-decimal rounding hides the order on these 3 965 windows. The gate
therefore cannot show that ptmlink's order equals the package's to the last bit, and this page does not claim it; the
order is pinned by the unit test `summation_order_is_pinned_to_ascending_positions` in `src/score.rs`. Likewise the
rounding rule (half to even on the scaled value rather than half away from zero) is not seen by the gate on these
cells; it is held by the unit test `half_to_even_on_the_scaled_value` in `src/percentile.rs`.

**Through the pipeline.** A second test in `tests/parity.rs`, `parity_through_links_score`, runs the 3 265 unprimed
windows through `links::score` and `links::score_stream` (canonical and all matrices, `min_percentile`, `top_k`, both,
and chunked streaming) and asserts that every kept link carries the reference score, percentile and ranks of its own
(window, matrix) and that the selected set and order equal the selection made directly on the reference values:
9 250 225 comparisons, 0 mismatches.

CI runs the same comparison in the `parity` job on every pull request that changes code, and fails on any mismatch.
The failure output lists the count per quantity and the first 20 offending cells. A mismatch is a finding to be
fixed in the scorer; the test never takes a tolerance.

## Rules settled by the gate

These are the open points of the design (spec section 4). Each was decided from the package's source and by probes
on invented windows, then confirmed by the gate. The source files were read on 2026-12-21; nothing was translated
line by line.

**Padding and invalid residues.** The package accepts `_` (padding, a truncated sequence end), `X` and `x` (any
residue), `-` and `*` at any off-centre position; each contributes exactly zero to the score. It upper-cases letters,
so lower-case windows score like their upper-case form. It refuses a window whose centre is not `S`, `T` or `Y`
(`_` and `X` included), a symbol outside that alphabet (`U`, `B`, `Z`, `J`, `O`, digits and punctuation), and an even
length. ptmlink takes the same decisions, with a stable reason code per refusal (`window_centre_pad`,
`window_not_acceptor`, `window_invalid_char`, `window_length`), and counts each refused site in the manifest. Windows
of odd length other than 15 are the one deliberate difference: the package pads or trims them around the middle,
ptmlink refuses them as `window_length` (cut the window with the site-and-sequence input instead, which pads with `_`
the same way). The gate counts them as "rejected by design" and compares nothing for them.

**Non-canonical tyrosine matrices.** The package ships 93 tyrosine matrices and scores 78 of them by default; the
15 others are marked by `_TYR` in the matrix name (`TYRO3` is canonical) and need `non_canonical=True`. ptmlink
follows: the default kinase set is the canonical one, and **ranks are taken over that set**, so adding the 15 changes
the rank of most tyrosine sites (it did for all 730 compared tyrosine windows in the gate). Scores and percentiles
of the non-canonical matrices are compared too and equal. The Ser/Thr set has no non-canonical matrix (311 of 311).

**Phospho-priming.** Lower-case `s`, `t` or `y` next to the site are read as phosphorylated residues only when
priming is on (`pp=True` in the package; `EncodeOptions::priming` in ptmlink; off by default in both). With priming
off they are upper-cased and score as unmodified `S`, `T`, `Y`. Both modes pass the gate: 100 invented windows with
priming on, 40 with lower-case residues and priming off, and 600 windows of the reference phosphoproteome in its
primed form (the form the package scored them in).

**Rounding.** The log2 score is the full sum (matrix terms plus `log2` of the favorability, Ser/Thr only), rounded
once to 4 decimals, as numpy rounds (halves to even on the scaled `f64`). The percentile is `count(reference <=
score) / n * 100` rounded to 2 decimals, where `score` is the 4-decimal score and `reference` is the package's stored
column for the kinase. Ranks are `method="min"` on the rounded values: rank 1 is the highest, ties share the lowest
rank. Matrix values are `f64` (the gate cannot be passed with `f32` storage, spec 5.1).

## Two public paths of the package disagree

The package has a second route, `PhosphoProteomics.score` and `.percentile`, meant for a whole table. Its default
rounds the matrix sum to 3 decimals before adding the favorability term and again after, and so differs from
`Substrate.score` (4 decimals once). **How the percentages above were computed:** `make_reference.py` scores the same
windows with both routes and writes the cell counts to `meta.json` (`batch_path_vs_substrate`); the numbers are the
sums of its two families.

| Family | Windows | Cells | Scores differing | Percentiles differing | Largest score difference |
|---|---:|---:|---:|---:|---:|
| Ser/Thr | 2 520 | 783 720 | 706 976 (90.2 %) | 303 154 (38.7 %) | 0.001 |
| Tyr | 633 | 58 869 | 52 872 (89.8 %) | 16 057 (27.3 %) | 0.0005 |
| Both | 3 153 | 842 589 | 759 848 (90.2 %) | 319 211 (37.9 %) | 0.001 |

The comparison covers the windows that both routes can score; it was run on one reference of seeded windows
(2026-12-21, `kinase-library==1.8.0`), and it counts cells that differ, not by how much a percentile or a rank moves.
ptmlink targets the single-site route, whose rules are in the documentation of `Substrate`.

## Open question for the owner

Which of the two published behaviours of the package is "the" Kinase Library value is a choice, not a fact that the
code can settle (CLAUDE.md rule 10 in spirit). The spec (section 9) names `kinase-library==1.8.0` as the parity
target without saying which route; the implementation chose `Substrate` because it is documented per site and
rounds once. Decision needed: **keep `Substrate` as the only parity target** (the current behaviour), or also offer a
mode that reproduces the batch route (3-decimal pre-rounding) for users who scored with `PhosphoProteomics`. Until
decided, ptmlink offers only the per-site route and the manifest records `parity with kinase-library 1.8.0`
(`ScoringMode::description`) without naming the route.

## Speed

On the machine of this run (48 hardware threads), the package took 0.41 s per window for the five calls above in one
process (100 windows timed). ptmlink scored, ranked and computed percentiles for the 3 965 windows and all matrices
in 0.26 s in one batch, after the 2.5 s it takes to build its cache from the package's data (a one-time cost; later
runs load the cache). The timing is reported by the CI job and is not gated.
