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

You supply them. ptmlink copies a ptmweave manifest's licence block into its own manifest and adds nothing to it.

- **OmniPath** interactions, through ptmweave: each resource keeps its own licence, as ptmweave records it.
- **STRING v12**: CC BY 4.0. STRING asks to be credited and for changes to be indicated (string-db.org/cgi/access,
  read 2026-12-21); ptmlink's manifest states the changes it makes (score threshold, mapping to UniProt, use as
  random-walk features).

## The published calibration (v0.2)

The fitted `calibration.json` is derived from Kinase Library scores and curated pairs, so it is **not** BSD: it is
released under CC BY-NC-SA 3.0 (or stricter if an input requires it), as a separate asset on each GitHub release and
its own Zenodo record, with its own licence and attribution files. It is never inside the code, the crate or the
wheels. `ptmlink fetch calibration` downloads it; you can also fit your own with `ptmlink calibrate`.

This is not legal advice.
