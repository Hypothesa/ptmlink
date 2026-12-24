<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bibymaths/ptmlink/main/docs/assets/brand/wordmark-dark.svg">
    <img alt="ptmlink" src="https://raw.githubusercontent.com/bibymaths/ptmlink/main/docs/assets/brand/wordmark-light.svg" width="560">
  </picture>
</p>

[![ci](https://github.com/bibymaths/ptmlink/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/bibymaths/ptmlink/actions/workflows/ci.yml)
[![licence: BSD-3-Clause](https://img.shields.io/badge/licence-BSD--3--Clause-1f2a44)](https://github.com/bibymaths/ptmlink/blob/main/LICENSE)

<!-- --8<-- [start:body] -->
Kinase Library motif scores, percentiles and ranks for PTM sites from sequence, with optional network context (OmniPath, STRING), an expression gate and a calibration you fit yourself (0.3.1; no calibration is published).

ptmlink links each post-translational modification site to the enzymes likely to modify it. **Version 0.1 scores
each phospho-Ser/Thr/Tyr site against the Kinase Library's measured specificity matrices** (311 Ser/Thr and 93
tyrosine matrices, 78 of them canonical): the log2 score, the percentile against a reference phosphoproteome, and the
ranks, numerically identical to `kinase-library` 1.8.0 (its batch route) except where that package is itself not
reproducible, see below. It is a Rust core with a command line and Python bindings (Python 3.11 to 3.14, abi3), and
writes a result bundle: links, edges in [ptmweave](https://github.com/bibymaths/ptmweave) network format v1, a table of
every input row with its reason if it was not scored, and a manifest with every input's sha256, the counts and the
licences. Version 0.2 adds network context, an expression gate and a calibrated probability.

**Status.** Version **0.3.1** (this README) reads a protein id on a numbered isoform (`P12345-2`) as its protein in
lists, as ptmweave's id rules say, and tests ptmlink's id rules against ptmweave's; 0.3.0 added `mask_curated` to the
Python `calibrate` and reports `isoform_not_canonical` for site ids on isoform `-2` and higher; 0.2.1 added four read-only table methods on the Python
result bundle, and 0.2.0 added network context, an expression gate and a calibration to the 0.1.0 motif scores. Version 0.1.0 was released earlier (GitHub release `v0.1.0`, crates.io and PyPI `ptmlink` 0.1.0, checked
2026-12-22). Without the optional inputs ptmlink is **sequence only**: no cell, expression or network information, and a
percentile is a rank against a reference, not a probability. The optional inputs add context and, if you fit one, a
probability; read what they do and do not show in the [limitations](https://bibymaths.github.io/ptmlink/limitations/).
**No fitted calibration is published**: a published one would be a separate asset, and it does not exist yet.

| version | what |
|---|---|
| 0.1.0 | Kinase Library scores, percentiles and ranks, identical to `kinase-library` 1.8.0 (batch route); CLI; Python bindings |
| 0.2.0 | network context from OmniPath and STRING v12 (random walk with restart), an expression gate, calibrated probabilities (`ptmlink calibrate`; **no calibration is published**, and when it is, it is a separate CC BY-NC-SA 3.0 asset), a benchmark, and a stricter rule for numbered-isoform sites (`ACC-1` is refused: breaking for callers who relied on `-1`) |
| 0.2.1 | Python: `LinksBundle.scores()`, `.unmapped()`, `.licences()` and `.context()` return a read bundle as `pandas.DataFrame` (read-only; needs `ptmlink[pandas]`) |
| 0.3.0 | Python: `ptmlink.calibrate(mask_curated=...)` with the network keywords it needs; site ids on isoform `-2` and higher report `isoform_not_canonical` instead of `site_format` (a changed reason code); the owner's settings for a published calibration and the benchmark follow-ups are documented (**still no calibration is published**) |
| 0.3.1 | a protein id `ACC-n` in an expression list, a network or edge list or a curated pair is the protein `ACC`, as in ptmweave's id rules (0.3.0 refused `-2` and higher there); `src/ids.rs` is tested against a copy of ptmweave 0.4.0's `schema/id-rules-v1.json`; sites and scores unchanged |

**What v0.2 adds, and what the first benchmark found.** `ptmlink score` takes a network you bring (a ptmweave network folder
of OmniPath, and/or the STRING v12 human files) and adds four context columns (a random walk with restart from the kinase to
the site's protein, raw and degree-corrected); a list of the proteins detected in your study adds a `gate` flag for each
kinase; and `ptmlink calibrate` fits, from curated kinase-site pairs, a probability per link that `score --calibration`
applies. Where a value is unknown it is null, never zero. The first benchmark (curated SIGNOR pairs, whole kinases held out,
2026-12-22; [Benchmarks](https://bibymaths.github.io/ptmlink/benchmarks/)) found that **only STRING context helped, and by
a little** (AUPRC 0.0305 motif only, 0.0348 with STRING, better in 5 of 5 folds); **OmniPath context added nothing once the
held-out pairs' own network edges were masked**, and without that mask it looked 1.6 to 3.2 times better: label leakage.
The expression gate was not benchmarked, the walk parameters were weakly determined and **have no default in 0.2.0**, and the
negatives are a closed world (some are true substrates nobody curated).

**Parity.** `kinase-library` 1.8.0 has two routes that disagree: the batch route (`PhosphoProteomics`, what ptmweave
calls) and the per-site route (`Substrate`). ptmlink reproduces the **batch route**. About one cell in ten is half-way
at the third decimal, where the package's own score depends on the floating-point noise of its linear-algebra call;
there ptmlink agrees with it in 98.8 percent of cells and everywhere else exactly. The gate (4 000 windows, every
matrix, no tolerance) finds 0 mismatches. Numbers and rules:
[method](https://bibymaths.github.io/ptmlink/method/).

## Install

From the registries: `cargo install ptmlink --features cli` and `pip install ptmlink` (Python 3.11
to 3.14). From a checkout (Rust 1.85 or newer):

```bash
cargo install --path . --features cli                              # the `ptmlink` command
python -m pip install maturin pyarrow && (cd ptmlink-py && maturin develop --release)   # `import ptmlink`
```

## Use

```bash
ptmlink fetch kinase-library                  # once: downloads kinase-library 1.8.0 (CC BY-NC-SA 3.0) into your cache
ptmlink inspect sites.csv --sequences human.fasta
ptmlink score --sites sites.csv --sequences human.fasta --out links/ --top-k 10
ptmlink check links/
```

```python
import ptmlink

links = ptmlink.score("sites.csv", "human.fasta", top_k=10)   # a pyarrow.Table, one row per site and kinase
print(links.to_pandas().head())
```

With v0.2 (the values after `=` are yours to choose, ptmlink has no defaults for them):

```bash
ptmlink score --sites sites.csv --sequences human.fasta --out links/ \
    --omnipath omnipath-net/ --rwr-restart R --rwr-tol T --rwr-max-iter M --expressed proteome.csv
ptmlink calibrate --links links/ --curated curated-pairs.csv --out cal/ \
    --lambda-min L1 --lambda-max L2 --lambda-n N --percentile-clip C
```

`sites.csv` has `uniprot, residue, position` (and optionally `ptm`), or `site_id`, or a `window`; see the
[quick start](https://bibymaths.github.io/ptmlink/quickstart/).

## Data and licences

ptmlink's code is BSD-3-Clause. **The Kinase Library data are CC BY-NC-SA 3.0 and are not part of ptmlink**: you
download them yourself (`ptmlink fetch kinase-library`), and every result that contains them is marked
non-commercial, share-alike. See [DATA_LICENSE.md](https://github.com/bibymaths/ptmlink/blob/main/DATA_LICENSE.md). This
is not legal advice.

## Ecosystem

| repository | role |
|---|---|
| [chronosptm](https://github.com/bibymaths/chronosptm) | stores curated PTM time series |
| [ptmcurve](https://github.com/bibymaths/ptmcurve) | smooths sparse PTM time series |
| **ptmlink** | predicts enzyme → site links |
| [ptmweave](https://github.com/bibymaths/ptmweave) | builds the prior network |
| [KinOpt](https://github.com/bibymaths/KinOpt) / [TFOpt](https://github.com/bibymaths/TFOpt) | weight it |
| [phoskintime](https://github.com/bibymaths/phoskintime) | models it |
| [phoskintime-vis](https://github.com/BioVisForge/phoskintime-vis) | shows it |
| [phoskintime-models](https://github.com/bibymaths/phoskintime-models) | keeps fitted results |

ptmlink depends on no other repository and none imports it; they share identifiers and file formats. It succeeds
[pynetphorest](https://github.com/bibymaths/pynetphorest) and [pynetworkin](https://github.com/bibymaths/pynetworkin),
both retired.

## Citing

Cite ptmlink, doi:[10.5281/zenodo.25507884](https://doi.org/10.5281/zenodo.25507884) (all versions; each release has
its own version DOI on Zenodo, see [CITATION.cff](https://github.com/bibymaths/ptmlink/blob/main/CITATION.cff)), **and** the
Kinase Library:

- Johnson JL et al. (2023) An atlas of substrate specificities for the human serine/threonine kinome. *Nature*
  613:759–766. doi:[10.1038/s41586-022-05575-3](https://doi.org/10.1038/s41586-022-05575-3)
- Yaron-Barir TM et al. (2024) The intrinsic substrate specificity of the human tyrosine kinome. *Nature*
  629:1174–1181. doi:[10.1038/s41586-024-07407-y](https://doi.org/10.1038/s41586-024-07407-y)
<!-- --8<-- [end:body] -->

## Licence

BSD-3-Clause, see [LICENSE](https://github.com/bibymaths/ptmlink/blob/main/LICENSE).
