<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bibymaths/ptmlink/main/docs/assets/brand/wordmark-dark.svg">
    <img alt="ptmlink" src="https://raw.githubusercontent.com/bibymaths/ptmlink/main/docs/assets/brand/wordmark-light.svg" width="560">
  </picture>
</p>

[![ci](https://github.com/bibymaths/ptmlink/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/bibymaths/ptmlink/actions/workflows/ci.yml)
[![licence: BSD-3-Clause](https://img.shields.io/badge/licence-BSD--3--Clause-1f2a44)](https://github.com/bibymaths/ptmlink/blob/main/LICENSE)

<!-- --8<-- [start:body] -->
Kinase Library motif scores, percentiles and ranks for PTM sites, from sequence only (0.1; the rest is the 0.2 roadmap below).

ptmlink links each post-translational modification site to the enzymes likely to modify it. **Version 0.1 scores
each phospho-Ser/Thr/Tyr site against the Kinase Library's measured specificity matrices** (311 Ser/Thr and 93
tyrosine matrices, 78 of them canonical): the log2 score, the percentile against a reference phosphoproteome, and the
ranks, numerically identical to `kinase-library` 1.8.0 (its batch route) except where that package is itself not
reproducible, see below. It is a Rust core with a command line and Python bindings (Python 3.11 to 3.14, abi3), and
writes a result bundle: links, edges in [ptmweave](https://github.com/bibymaths/ptmweave) network format v1, a table of
every input row with its reason if it was not scored, and a manifest with every input's sha256, the counts and the
licences. Version 0.2 will add network context, an expression gate and a calibrated probability.

**Status: version 0.1.0, not released yet.** The code and the documentation are on branch `feat/v0.1`; nothing is on
crates.io or PyPI until the owner publishes a GitHub release. v0.1 is **sequence only**: no cell, expression or
network information, and a percentile is a rank against a reference, not a probability
([limitations](https://bibymaths.github.io/ptmlink/limitations/)).

| version | what |
|---|---|
| 0.1.0 | Kinase Library scores, percentiles and ranks, identical to `kinase-library` 1.8.0 (batch route); CLI; Python bindings |
| 0.2.0 (planned) | network context from OmniPath and STRING v12 (random walk with restart), expression gate, calibrated probabilities (calibration published separately under CC BY-NC-SA 3.0), benchmark |

**Parity.** `kinase-library` 1.8.0 has two routes that disagree: the batch route (`PhosphoProteomics`, what ptmweave
calls) and the per-site route (`Substrate`). ptmlink reproduces the **batch route**. About one cell in ten is half-way
at the third decimal, where the package's own score depends on the floating-point noise of its linear-algebra call;
there ptmlink agrees with it in 98.8 percent of cells and everywhere else exactly. The gate (4 000 windows, every
matrix, no tolerance) finds 0 mismatches. Numbers and rules:
[method](https://bibymaths.github.io/ptmlink/method/).

## Install

Not published yet. Build from a checkout (Rust 1.85 or newer):

```bash
cargo install --path . --features cli                              # the `ptmlink` command
python -m pip install maturin pyarrow && (cd ptmlink-py && maturin develop --release)   # `import ptmlink`
```

After the release: `cargo install ptmlink --features cli` and `pip install ptmlink`.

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

Cite ptmlink (see [CITATION.cff](https://github.com/bibymaths/ptmlink/blob/main/CITATION.cff); a DOI will be added with
the first release) **and** the Kinase Library:

- Johnson JL et al. (2023) An atlas of substrate specificities for the human serine/threonine kinome. *Nature*
  613:759–766. doi:[10.1038/s41586-022-05575-3](https://doi.org/10.1038/s41586-022-05575-3)
- Yaron-Barir TM et al. (2024) The intrinsic substrate specificity of the human tyrosine kinome. *Nature*
  629:1174–1181. doi:[10.1038/s41586-024-07407-y](https://doi.org/10.1038/s41586-024-07407-y)
<!-- --8<-- [end:body] -->

## Licence

BSD-3-Clause, see [LICENSE](https://github.com/bibymaths/ptmlink/blob/main/LICENSE).
