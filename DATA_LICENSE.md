# Data licences

ptmlink's code is BSD-3-Clause ([LICENSE](LICENSE)). **ptmlink contains no third-party data.** Everything it scores
against is downloaded by you, into your own cache, under the source's own terms.

## Kinase Library

| | |
|---|---|
| What | position-specific specificity matrices of 311 Ser/Thr and 93 Tyr matrices, S/T favorability, a scored reference phosphoproteome, kinase annotations |
| From | the `kinase-library` package on PyPI (<https://pypi.org/project/kinase-library/>), version 1.8.0 by default |
| Licence | Creative Commons Attribution-NonCommercial-ShareAlike 3.0 Unported (package metadata and `LICENSE` of the 1.8.0 sdist, read 2026-12-21) |
| How ptmlink gets it | `ptmlink fetch kinase-library` downloads the sdist from PyPI, checks its sha256 and keeps only its `databases/` folder in your cache; or `--from-installed` reads an installed package |

Consequences:

- Scores, percentiles, ranks and probabilities computed from these data are derived from CC BY-NC-SA material. ptmlink
  marks every such link with `licence = "CC BY-NC-SA 3.0"` and says so in the manifest's licence summary.
- Non-commercial use only, unless you have other terms from the Kinase Library's authors; results you share must carry
  the same licence and the attribution below.
- Attribution: Johnson JL et al. (2023) *Nature* 613:759–766, doi:10.1038/s41586-022-05575-3; Yaron-Barir TM et al.
  (2024) *Nature* 629:1174–1181, doi:10.1038/s41586-024-07407-y.

## Networks, expression and curated pairs (v0.2)

You supply them (for example from ptmweave, which records each source's licence). ptmlink copies a ptmweave
manifest's licence block into its own manifest and adds nothing to it.

This is not legal advice.
