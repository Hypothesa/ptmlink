# Data and licences

ptmlink's code is **BSD-3-Clause**. ptmlink contains no third-party data: everything it scores against is downloaded
by you, into your own cache, under the source's own terms. The summary is in
[DATA_LICENSE.md](https://github.com/bibymaths/ptmlink/blob/main/DATA_LICENSE.md); this page explains it. It is not
legal advice, and where something is unclear the decision is yours (or your institution's).

## What is fetched

`ptmlink fetch kinase-library [--version 1.8.0]` (and `ptmlink.fetch()` in Python) does the following, and nothing
else touches the network:

1. It asks PyPI's JSON API for the source distribution of `kinase-library` at that version, and takes the URL and the
   sha256 from the answer (both are recorded).
2. It downloads the archive (about 70 MB for 1.8.0), checks the sha256, and extracts **only** its `databases/` folder:
   the 311 Ser/Thr and 93 tyrosine matrices, the Ser/Thr favorability, the kinome table and the scored reference
   phosphoproteome. The remaining files of the archive are not kept.
3. It writes `provenance.json` next to it: package, version, URL, sha256, licence, date, ptmlink version.

`--from-installed <path>` skips the download and uses a `kinase_library` package you already installed (or its
`databases/` folder); nothing is copied. `score --library <databases/>` points a run at any such folder.

## Where it goes

| what | where |
|---|---|
| the fetched copy | `<cache>/kinase-library/<version>/databases/` and `provenance.json` |
| ptmlink's compact cache | `<cache>/ptmlink-<sha256>.cache` and a `.digest` stamp, built on the first `score` |

`<cache>` is `--cache`, else the environment variable `PTMLINK_CACHE`, else the platform folder: `$XDG_CACHE_HOME/ptmlink`
or `~/.cache/ptmlink` on Linux, `~/Library/Caches/ptmlink` on macOS, `%LOCALAPPDATA%\ptmlink` on Windows. The compact
cache is derived data: it is keyed by the digest of the source files, rebuilt when they change, and never leaves your
machine (`score --verify` re-hashes the sources instead of trusting the stamp). Fetching 1.8.0 and building the
cache took 199 MB of cache folder on the development machine (`du`, 2026-12-21).

## What the Kinase Library licence means

The Kinase Library (the data and the `kinase-library` package) is **CC BY-NC-SA 3.0**: Creative Commons
Attribution-NonCommercial-ShareAlike 3.0 Unported (package metadata and `LICENSE` of the 1.8.0 source distribution,
read 2026-12-21). For you:

- **Non-commercial.** Scores, percentiles, ranks and anything built from them may not be used commercially without
  other terms from the Kinase Library's authors.
- **Share-alike.** Results you share (tables, figures, derived networks) carry the same licence.
- **Attribution.** Cite both papers:
  Johnson JL et al. (2023) An atlas of substrate specificities for the human serine/threonine kinome. *Nature*
  613:759–766, doi:[10.1038/s41586-022-05575-3](https://doi.org/10.1038/s41586-022-05575-3);
  Yaron-Barir TM et al. (2024) The intrinsic substrate specificity of the human tyrosine kinome. *Nature*
  629:1174–1181, doi:[10.1038/s41586-024-07407-y](https://doi.org/10.1038/s41586-024-07407-y).

## What ptmlink does about it

- **Never in git, packages or binaries.** No matrix, favorability, reference score, per-link score or percentile from
  the Kinase Library is committed, embedded in a binary, or placed in a crate, wheel or release asset. The test
  fixtures are invented (their README says how each was made), the parity reference is generated outside the
  repository for each run and never uploaded, and `tools/check_public_safe.py` fails the build when a file looks like
  Kinase Library data (it also scans the whole history). The documentation, the benchmark reports and this site hold
  aggregate counts and timings only.
- **Written from the published method.** ptmlink does not contain code translated from the package; it implements the
  published method and is verified against the package's output (see [Method](method.md)).
- **Outputs are marked.** Every result bundle says what it contains:

| where | what it carries |
|---|---|
| `edges.parquet`, column `licence` | `CC BY-NC-SA 3.0` on every edge; `source_db` `kinase_library`; `score_kind` `percentile`; `db_version` the Kinase Library version; `reference` the two DOIs |
| `manifest.json`, `licences` | the list of licences of the data in the outputs, `non_commercial: true`, notes saying the outputs are derived from CC BY-NC-SA material and are not covered by BSD |
| `manifest.json`, `inputs.library` | package, version, URL, sdist sha256, retrieval date, licence, cache key |
| `manifest.json`, `citations` | the two papers above, with DOIs |
| the command line | the `score` summary ends with the licence, and `ptmlink --help` states it |

`links.parquet` and `sites.csv` have no licence column; the manifest next to them covers them. If you pass the files
on, pass the manifest with them.

## Your own inputs

Sites and sequences are yours; ptmlink reads them and records their sha256 and row counts in the manifest. UniProt
sequences are CC BY 4.0 (as ptmweave records it). A licence block of another input, passed in by a caller, is copied
into `manifest.json` under `licences.inputs` and not altered; v0.1 has no option on the command line to give one.

## Network context (v0.2) and what is not in v0.1

Network context reads networks that **you** bring: a ptmweave network folder (OmniPath; each resource keeps its own
licence, which the ptmweave manifest states and ptmlink copies into `context.networks.omnipath.licences_block` and
`licences.inputs`) and the STRING v12 human files (CC BY 4.0). ptmlink never downloads or redistributes a network. STRING
asks to be credited and changes to be indicated: the manifest's `context.networks.string.credit` and `changes` say that
the links were thresholded, weighted, mapped to UniProt and used as random-walk features. The licence of an OmniPath
resource that forbids redistribution makes `licences.no_redistribution` true in the manifest; a ptmweave manifest that
states no licence is recorded as `unknown` and treated the same way. Not in this repository: a **published
calibration**. `ptmlink calibrate` (v0.2) writes a `calibration.json` whose licence block names the two Kinase Library
papers, the STRING credit and changes, and every curated-pair resource with the licence its rows give (or `unknown`);
`tools/check_public_safe.py`, `tools/check_package.py` and `tools/check_dist.py` fail if a `calibration*.json` is tracked, packaged
or shipped (only its schema ships). The fitted calibration is derived from Kinase Library
scores and from curated pairs, so it will be released **separately** from the code, under CC BY-NC-SA 3.0 (or stricter
if an input requires it), as a GitHub release asset with its own Zenodo record, never inside the crate, the wheels or
the repository. **No calibration is published**: none has been released, and the pin table is empty. For the curated pairs, the
owner's decisions of 2026-12-22 are: the published calibration uses only resources whose licence was verified at their
source and allows it, which is **SIGNOR** (CC BY 4.0) so far; dbPTM stays unresolved (OmniPath and ptmweave read its
licence differently); text-mined and INDRA-derived pairs (the ProtMapper family, KEA) are a sensitivity analysis only;
phosphoELM, HPRD, EPSD and every dephosphorylation (sign -1) pair are left out. `benchmarks/reports/CURATED_SOURCES.md`
lists what could and could not be read at each resource, and the benchmark report applies the same rule to its label
sets. The calibration is
not in 0.1.0.

`ptmlink fetch calibration` (`ptmlink.fetch_calibration`) is how a user gets the published file: it downloads
`calibration-<version>.json` from the GitHub release of that version, checks the bytes against a sha256 **pinned in
ptmlink** (`CALIBRATION_PINS` in `src/fetch.rs`, empty until the owner publishes a calibration) or given with
`--sha256`, validates the file, and refuses one whose licence block does not name CC BY-NC-SA 3.0. It prints the licence
terms (non-commercial, attribution, share-alike) every time. The file is stored in the user's cache, never in ptmlink.
The owner's procedure for publishing it is [Calibration release](calibration-release.md).
