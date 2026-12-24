# Method

What ptmlink computes for a site: the v0.1 motif score, and **how it agrees with `kinase-library==1.8.0`** (the rules the
parity gate settled and its aggregate results), then the v0.2 parts : network context, the expression gate
and the calibration. The page contains rules and counts only, no Kinase Library value. The method is the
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
   unknown, the site is on a numbered isoform, `ACC-1` included (`-1` is not assumed canonical, because UniProt's canonical isoform can carry another number; its position is not confirmed on the canonical sequence),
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

## Network context (v0.2)

Context asks how close the kinase is to the site's protein in a protein network. For each network (OmniPath, read from
a ptmweave network folder through its `protein-protein` edges, and STRING v12, read from its human links and aliases
files) ptmlink builds an undirected weighted graph whose nodes are UniProt accessions and runs a **random walk with
restart** from the kinase.

**The graph.** Edge weights are in (0, 1]: a score or weight in (0, 1] as given; no score gives 1; a score above 1
gives 1 (ptmweave scores are on the source's own scale); a non-positive or non-numeric one skips the edge. STRING's
`combined_score / 1000` is the weight, and links below the threshold you give are dropped. Pairs are undirected, and a
pair given several times keeps the largest weight. A STRING protein id is mapped to UniProt through the aliases file
(rows from source `UniProt_AC`). An id with **one** accession is always mapped to it. An id with **several** is mapped
only through the known set (see *Resolving STRING ids* below), otherwise it is counted (`ids_ambiguous`, or
`ids_not_in_known_set` when none of its accessions is known) and its links are left out. Every row and id not used is
counted with its reason in the manifest.

**Resolving STRING ids.** On STRING v12.0 most ids have several UniProt accessions (checked on 2026-12-22 against the real
aliases file: 19,399 ids with an accession, 17,224 of them with more than one). The default known set is the kinome plus
the accessions of the sequence file you gave to `score`: enough to resolve the ids of **your** proteins, but it leaves
most other ids unresolved, and the walks then run on a graph that is much smaller than STRING. Give `--string-known FILE`
(Python: `string_known=`) a list of UniProt accessions, for example those of the reviewed human proteome, and the known
set is that list plus the kinome. On the same files, the reviewed proteome (20,429 accessions) resolves 18,974 of the
19,399 ids (97.8%) with none left ambiguous (review measurement; your run records its own numbers). The file is strict:
one column named `uniprot` (`.csv`, `.tsv`, `.txt` or `.parquet`), canonical accessions, an error otherwise. UniProt
documents the download of a list of accessions in its API: for the reviewed human proteome

    https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=list

(the URL answered HTTP 200 with `content-type: text/plain;format=list` on 2026-12-22, one accession per line and **no
header**: add the line `uniprot` at the top, for example `(echo uniprot; curl -s URL) > reviewed.txt`; ptmlink never
downloads it for you). The manifest's `context.networks.string.mapping` records how many ids were mapped (and how: with
one accession, or resolved by the known set), ambiguous or not in the known set, and `known_set` (where the set comes
from, its size, and the file with its sha256). A run prints a **WARNING** when more than half of the STRING ids that have
a UniProt alias stay unresolved. `ptmlink calibrate --mask-curated` re-reads STRING and checks these counts against the
bundles', so give it the same `--string-known` file.

**The walk.** With `W` the symmetric weight matrix, `d_j` the weighted degree of node `j` and `M = W D^-1`, the
distribution `p_k` after infinitely many steps from kinase `k` with restart probability `r` solves
`p = r e_k + (1 - r) M' p`, where `M'` is `M` with the column of every isolated node replaced by `e_k` (a walker with no
edge to follow restarts at once, so `p` stays a probability distribution). ptmlink iterates
`p <- (1 - r) M p + (r + (1 - r) * mass on isolated nodes) e_k` from `e_k` until the L1 change is below `tol` or
`max_iter` steps were made; a walk that stopped at the limit is counted (`rwr.not_converged`,
`links_non_converged_source`), not hidden. The raw context of a link is `c(k, s) = p_k(s)` for the site's protein `s`.

**Degree correction.** Raw walks favour hubs. The baseline is the stationary distribution of the walk without restart,
`pi(s) = d_s / vol(C)` on the connected component `C` of `s` (normalised within each component, because a walk never
leaves its component), and `c_dc(k, s) = c(k, s) / pi(s)`. The two columns are `context_<network>` and
`context_<network>_dc`.

**Two conventions to know.** (1) *A kinase that is its own substrate* (autophosphorylation: the site's protein is the
kinase) gets `c(k, k) = p_k(k) >= r`, because the walk restarts at the kinase: that value is large by construction and
says nothing about the network. It is not special-cased in this version; read such links with that in mind. (2)
*`converged` is an L1 test*: the walk stops when the L1 change of the iterate is below `tol`, and the error of the iterate
itself can be up to `(1 - r) / r` times that change (about 19 times for `r = 0.05`), so a value reported as converged at
`tol = 1e-9` can be off by about `2e-8` there. Choose `tol` with that factor in mind.

**Null is not zero.** A value is null, and counted by reason per network, when the kinase has no accession, its id is not
a canonical accession, or it is not a node of the network; when the site has no UniProt accession; or when the site's
protein is not a node of the network. The degree-corrected value is also null where `pi(s) = 0` (a protein listed
without an edge). A raw value of exactly 0 is real: the protein is in another connected component than the kinase. A
network that is not given has null columns and is recorded as such in the manifest.

**No defaults.** The restart probability, the tolerance, the iteration limit and the STRING threshold are given by the
caller. `ptmlink calibrate` records the values of the bundles it reads and does not tune them, and the tool refuses a run
that gives a network and no parameters. Nothing here claims how good the context is: that is measured by the benchmark,
not by this page.

**Defaults.** *There is no default for the walk parameters or the STRING threshold in v0.2.0, and none is claimed.* The
v0.2 benchmark ran (2026-12-22, see [Benchmarks](benchmarks.md)) and chose a restart probability, a STRING threshold and
a raw or degree-corrected variant inside each outer fold, on its training groups only. Its values are **candidates, and
weakly determined**: the restart probability was the lower edge of the grid (0.1) in every fold of every context arm, an
extended grid and another masking mode chose other values (0.01 to 0.7), and the inner scores of the candidates differ by
about 5 percent. Defaults are the owner's to publish, with the fold records they came from, in the release notes; until then
nobody, ptmlink included, picks them in advance, and a value in an example or a test is an invented value for that test.

**Cost.** The walks of all kinases that are nodes of the network are computed once, in parallel and deterministically for
any number of threads, before the links are written; the table holds 8 bytes times kinases times nodes per network. A
link is then two table lookups.

## Expression gate (v0.2)

The gate says whether the **kinase** of a link was detected in your study. You give one list of UniProt accessions, the
proteins detected in the study (a total proteome, or the proteins of a ptmweave network or a phoskintime study), and
every link gets `gate`: `true` when its `enzyme_id` is in the list, `false` when it is not, and **null** when the link
has no kinase accession (`enzyme_id` null or not a canonical accession): the kinase is unknown, which is not the same as
not detected. The nulls are counted by reason in the manifest.

**Detected phosphosites are not evidence of expression of the kinase.** A phosphosite seen on a substrate says nothing
about the kinase that may modify it being expressed: a kinase can be absent from a phosphoproteome and present in the
cell, and the other way round. The list must therefore be proteins detected in the study (for example a total
proteome), not the proteins whose sites were detected: do not pass the proteins of your sites table.

**A flag, not a filter.** A link whose kinase is not in the list keeps its row with `gate = false`; nothing is dropped
(a test compares the links with and without a list), so a model that uses the links can see the flag as a feature and
the user can filter on it. The edges are not changed by the gate in this version.

**Strict input.** One column, `uniprot` (the header is exactly that), of accessions, read by the protein rule of ptmweave's id rules: `ACC-n`, whatever `n`, is the protein `ACC` (a
numbered isoform detected in the study means its protein is expressed; before this change `-1` was stripped and any
other isoform refused; unlike sites, where every isoform is refused); `.csv`, `.tsv`, `.txt` or `.parquet` (one string column `uniprot`). Any other
column, a header with another name, an accession that is not canonical (the error lists the lines), or a list with no
accession is an error, never ignored: a typo would otherwise turn a detected kinase into "not detected". Duplicates are
merged and counted. The manifest's `gate` block records the file and its sha256, the rows read, the distinct
accessions, the duplicates, the links with `gate` true, false and null, and how many kinases of the scored kinome
(distinct accessions) are in the list. A run warns when no kinase of the kinome is in the list, which usually means the
wrong list.

## Calibration (v0.2)

A calibration turns the features of a link into a **probability** that the kinase modifies the site. `ptmlink calibrate`
fits it from your links bundles and a table of curated kinase-site pairs; `ptmlink score --calibration FILE` applies
it. This page states no performance: the numbers of a fit are in its own `report.md` and `calibration.json`, and the
v0.2 benchmark ([Benchmarks](benchmarks.md)) measured the context arms with the leakage mask on and off.

**Labels.** A link is a **positive** when its (kinase accession, site id) is a curated pair of your table. The
**negatives** of a site are the *other* links of the same site and the same kinase type (Ser/Thr or Tyr): the scored
kinases that are not curated for it. A site with no positive link is not used, and is counted (with its links); a
curated pair that matches no usable link is counted by reason (`site_not_in_links`, `kinase_not_scored_for_site`, ...).
A site that occurs in two bundles is used once.

**Features.** `logit(clip(percentile / 100, c, 1 - c))` (the clip `c` is yours, recorded, no default), the motif log2
score, per network the context (the raw column or the degree-corrected one, see below) with a missing indicator, and the
gate with a missing indicator. A missing context is imputed 0 **and** the indicator is 1, so "no context" is a feature
and never a silent zero; the same for a null gate. Features are standardised with the mean and sd of the training rows
only, and both are stored (the imputed 0 enters before standardisation: it is `(0 - mean) / sd`, as the indicator is 1).

**Model.** L2-regularised logistic regression (Newton / IRLS, exact gradient and Hessian, no penalty on the intercept),
optionally followed by an isotonic step (pool-adjacent-violators), fitted with **whole groups held out**: the primary
split holds out whole kinases, a second split whole substrate proteins. A group goes to exactly one fold: the groups are
put in a seeded random order, stable-sorted by their number of rows, largest first, and each is given to the fold with the
fewest rows so far (the longest-processing-time rule; the assignment of every kinase and every protein is stored in
`calibration.json`, and a seed gives the same assignment again); both are reported, with AUROC, AUPRC, Brier
score, log-loss and a reliability curve per fold and pooled. Everything that is chosen is chosen on the **training**
groups of each outer fold by an inner grouped cross-validation, never on a held-out fold: lambda (from a log-spaced grid
you give, no default), whether the raw or the degree-corrected context of each network enters (every combination is a
candidate, scored by its best pooled inner out-of-fold log-loss; ties go to raw), and whether the isotonic step is used
(only when it lowers the pooled inner held-out Brier score). The stored model repeats the same choices on all rows, and
`calibration.json` records, for each outer fold, what was chosen.

**Truncated bundles are refused.** A bundle scored with `--min-percentile` or `--top-k` (or with any link dropped) lacks the
low-percentile negatives, and any curated positive below the cut, so the base rate, the intercept and the held-out
metrics would be biased. `ptmlink calibrate` refuses such a bundle unless `--allow-truncated` (Python
`allow_truncated=True`) is given; the calibration then records `settings.allow_truncated` and lists the bundles in
`data.truncated_bundles`.

**An unknown curated licence forbids redistribution.** When a curated resource has no licence in the curated file (or
some of its rows have none), `calibration.json` has `licence.no_redistribution = true`, a bundle scored with it gets
`licences.no_redistribution = true` (as for a ptmweave network that states no licence), `ptmlink check` expects that, and
`tools/make_calibration_attribution.py` and `tools/check_calibration_assets.py` fail for a release asset in that state.

**`ptmlink check` on a calibrated bundle** recomputes the imputed counts from the null context and gate columns of the
links that have a probability, requires the feature list to be the one the model's networks and gate imply, and requires
the `context` block (walk parameters, network file hashes, versions, STRING threshold) to equal what the applied
calibration records. With `ptmlink check --calibration FILE` it also compares the block's sha256 and the facts copied from
the file with the file itself; without the file the sha256 cannot be checked. The walk parameters of a bundle that has
**no** calibration cannot be verified without re-running the walk.

**What is not chosen here.** The walk parameters and the STRING threshold are those of the links bundles, which you gave
explicitly when you made them; the calibration records them with `source: "user"` and the manifests they were read from.
They are not tuned by `ptmlink calibrate`. All bundles of one calibration must have been made the same way (library
version and sdist sha256, scoring mode, networks and their file sha256s, walk parameters, gate present or not): the
differences are listed and the run stops.

**What lambda means.** The penalty `lambda` multiplies a **sum** over the training rows (the objective is the summed
log-loss plus `lambda / 2` times the squared coefficients), not a mean, so the same grid shrinks less at a million rows than at a
thousand: the grid is yours and the inner folds choose within it, so give a grid that spans the sizes you have. The Newton
gradient tolerance is absolute (`1e-10`, recorded in `settings.newton`); at a very large number of rows it may need to be
raised, and a fit that does not reach it is counted (`nonconverged_fits`), never hidden. The isotonic step's block values
are bounded by `1/(n+2)` and `1 - 1/(n+2)` (recorded in `model.isotonic.value_bounds`), so it never gives a probability
of exactly 0 or 1.

**Applying it.** The probability of a link is `sigmoid(intercept + sum_k coefficient_k (x_k - mean_k) / sd_k)`, then the
isotonic map when used (clamped outside its blocks); the formula is in `schema/calibration.schema.json` and the tests
recompute it from the numbers of the file. A link with no percentile or no log2 score has a **null** probability
(counted); a link with a missing context or gate uses the recorded imputation, counted per feature in the manifest. With
a calibration, `edges.parquet` carries the probability as `score` (`score_kind = probability`), and the edge of an
(enzyme, site) pair is the link with the highest probability (ties: the higher log2 score, then the smaller matrix name).

**It refuses a calibration that does not match the run**, and lists every difference: the links format, the Kinase
Library version (an unknown version never matches) and sdist sha256, the scoring mode (parity, decimals, non-canonical
matrices), each network's file sha256s, version and STRING threshold, the walk parameters, and the feature set (which of
OmniPath, STRING and the gate the run has, which must be **equal**, so a bundle never looks calibrated on features it
does not use). Nothing is written when it refuses.

**Label leakage: the context can encode the label.** The positives are curated kinase-substrate pairs, and the networks
that give the context contain the same literature: OmniPath is built from the curated resources (a ptmweave network's
`protein-protein` layer is the network the curated pairs are usually selected from), and STRING has database and
text-mining channels. A positive `(kinase, site)` therefore tends to have a direct edge between the kinase and the
site's protein, or a short path, in the very graph that computes `context_*(kinase, protein)`: the feature is partly the
label. Holding out whole kinases does not remove it, because the held-out kinase's own edges are in the graph and the
walk starts at that kinase. **Until a mask is used, AUROC and AUPRC of a model with context (in `calibration.json`, in
`ptmlink-bench` results and in any report) are not clean estimates** of how it ranks a novel kinase-site pair, which has
no such edge; the coefficient of the context feature is inflated, and a pair with no edge gets a probability that is
too low or mis-ranked relative to training. `calibration.json` says so in `mask.label_leakage` whatever the mode.

`--mask-curated MODE` (on `ptmlink calibrate` and on `ptmlink-bench`; off by default) takes the direct edge between the
kinase and the **protein** of a curated pair out of the network and walks again (the networks have proteins, not
sites; the weights of the remaining edges are re-normalised by the walk). It needs the same network files and walk
parameters as the bundles, which are checked (file sha256, parameters, and the unmasked context of a sample of rows must
be reproduced, otherwise the run stops):

- `held-out`: in each outer fold the context of the **held-out** rows is computed without the edges of the held-out
  curated pairs; training rows and everything chosen on them keep the unmasked context, and so does the stored model.
  The estimate answers: how well does a model trained on this data rank pairs whose edge is absent.
- `all`: the edges of every curated pair are removed from the network for all rows (training too), and the stored model
  is fitted on that context. The masked network does not depend on the fold, so it is built once.

Indirect paths that come from the same literature (kinase to another substrate of the same protein complex and so on)
remain: the mask removes the direct edge, not every trace of the curated record. The owner chose `held-out`
for the headline of the v0.2 benchmark (2026-12-22, recorded in `benchmarks/reports/BENCHMARK_v0.2.md`), which also
reports the unmasked run and a labelled `all` run. **Which mode, if any, the published calibration is fitted with is not
decided here**: the stored model of `held-out` is trained on unmasked context, and only `all` fits it on masked context
(see [Calibration release](calibration-release.md)).
**Measured effect** (SIGNOR, held-out kinases, [Benchmarks](benchmarks.md)): with the OmniPath arm, AUPRC pooled is 0.0504
without the mask and 0.0308 with it (motif only: 0.0305); with both networks, 0.0975 without and 0.0308 with it; OmniPath
held a direct edge for 3,779 of the 3,794 curated pairs masked. STRING moves little (0.0369 without, 0.0348 with).
**Cost:** a masked copy of the graph is one pass over the CSR arrays (`O(nodes + edges)`); the walks are those of the
distinct kinases of the rows concerned (about one unmasked set in total for the held-out kinase split, up to `k` times
that for the held-out protein split, one set for `all`). `calibration.json` records, per fold and network, the rows
recomputed, the curated pairs and the edges removed (`mask`).

**Limitations, in words.**

- *Label leakage* (above): the context can encode the label unless the mask is on.
- *Heavy-tailed context.* The raw context is a probability that spans many decades, and the degree-corrected one,
  `c / pi`, is unbounded (hubs have a tiny `pi`). A few extreme rows can set the standardiser's sd and leave the rest
  near one value, so a linear coefficient on the raw or dc column may carry little. A monotone transform of the
  context (for example `log10(x + eps)`, with `eps` fixed from training rows) is **not** a candidate in this version;
  it is not implemented. The benchmark harness (not ptmlink) evaluated `ln(c + eps)` on 2026-12-24: it improved the AUROC of the
  arms with context but not their AUPRC, and made the probabilities worse (see [Benchmarks](benchmarks.md) and
  [Limitations](limitations.md)).
- *Closed world.* Some of the negatives are true substrates that nobody has curated. The probabilities are therefore
  lower bounds on the truth for a link, and the metrics on held-out groups are pessimistic.
- *Study bias.* Curated pairs come from the literature, which over-represents well-studied kinases, sites and proteins.
  A model fitted on them rewards what has been studied. Holding out whole kinases tests generalisation to a kinase it
  has not seen; it does not remove the bias.
- *Hubs.* Network context favours hubs (see above); the degree-corrected column is a candidate in the selection, not a
  cure. A well-connected protein is also better studied, so context and curation are entangled.
- *One model for both kinase types.* Ser/Thr and Tyr links are pooled in one model (the percentile is within type).
- *A probability for your data only if your data look like the training data.* The file records the library, the
  networks and the scoring mode so that a mismatch is refused; it cannot know that your sites differ in other ways.

**Licence.** A calibration is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from the curated pairs' own
licences, so the file carries a licence block (the two Nature papers, the STRING credit and changes when STRING is used,
every curated resource with the licence its rows give, or unknown) and the statement that it is **not part of the
BSD-3-Clause crate, the wheels or the repository**. It is distributed separately; you can always fit your own.

## Speed

On the machine of this run (48 hardware threads), the package's batch route took 10.6 s for the 3 951 windows
(scores, percentiles and ranks over every matrix, in one process, including loading its reference), and its per-site
route 151 s on 24 worker processes. ptmlink scored, ranked and computed percentiles for the same windows and all
matrices in 0.08 s in one batch, after the 2.47 s it takes to build its cache from the package's data (a one-time cost;
later runs load the cache). The timing is reported by the CI job and is not gated.
