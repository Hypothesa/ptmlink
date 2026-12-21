<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/brand/wordmark-dark.svg">
    <img alt="ptmlink" src="docs/assets/brand/wordmark-light.svg" width="560">
  </picture>
</p>

Fast, calibrated enzyme–site predictions for PTM networks.

ptmlink links each post-translational modification site to the enzymes likely to modify it. It scores every site
against the [Kinase Library](https://github.com/TheKinaseLibrary/kinase-library)'s measured specificity matrices (303
Ser/Thr and 78 Tyr kinases), adds network context from a current interaction network, and turns both into a calibrated
probability per link. Rust core, command line and Python bindings (any Python ≥ 3.11, including 3.14).

**Status: in development, nothing released yet.** The design is in
[`docs/superpowers/specs/2026-12-21-ptmlink-design.md`](docs/superpowers/specs/2026-12-21-ptmlink-design.md) and the
plan in [`docs/superpowers/plans/2026-12-21-ptmlink-implementation.md`](docs/superpowers/plans/2026-12-21-ptmlink-implementation.md).

| version | what |
|---|---|
| 0.1.0 (planned) | Kinase Library scores, percentiles and ranks, identical to `kinase-library` 1.8.0; CLI; Python bindings |
| 0.2.0 (planned) | network context from OmniPath and STRING v12 (random walk with restart), expression gate, calibrated probabilities (calibration published separately under CC BY-NC-SA 3.0), benchmark |

> **Parity note.** `kinase-library` 1.8.0 has two routes that disagree: the batch route (`PhosphoProteomics`, what
> ptmweave calls) and the per-site route (`Substrate`). ptmlink reproduces the **batch route**. At the third decimal
> the package's own score at half-way cells (about one cell in ten) depends on the floating-point noise of its BLAS
> call, so there ptmlink agrees with it in 98.8 percent of cells and everywhere else exactly; the same effect is why
> the package's live scores differ from its own stored reference file in 2 percent of cells. The numbers and the
> per-site route's differences are in [`docs/method.md`](docs/method.md).

## Data and licences

ptmlink's code is BSD-3-Clause. **The Kinase Library data are CC BY-NC-SA 3.0 and are not part of ptmlink**: you
download them yourself (`ptmlink fetch kinase-library`), and every result that contains them is marked
non-commercial, share-alike. See [DATA_LICENSE.md](DATA_LICENSE.md). This is not legal advice.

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

ptmlink succeeds [pynetphorest](https://github.com/bibymaths/pynetphorest) and
[pynetworkin](https://github.com/bibymaths/pynetworkin), both retired.

## Citing

Cite ptmlink (a DOI will be added with the first release) **and** the Kinase Library:

- Johnson JL et al. (2023) An atlas of substrate specificities for the human serine/threonine kinome. *Nature*
  613:759–766. doi:[10.1038/s41586-022-05575-3](https://doi.org/10.1038/s41586-022-05575-3)
- Yaron-Barir TM et al. (2024) The intrinsic substrate specificity of the human tyrosine kinome. *Nature*
  629:1174–1181. doi:[10.1038/s41586-024-07407-y](https://doi.org/10.1038/s41586-024-07407-y)

## Licence

BSD-3-Clause, see [LICENSE](LICENSE).
