# Publishing a calibration (owner procedure)

This page is for the owner of the repository. Nothing here is run by a script or a pull request, and no workflow builds
or attaches the calibration. A fitted `calibration.json` is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from
the curated pairs' own licences, so it is **never** inside the repository, the crate or the wheels
(`tools/check_public_safe.py`, `tools/check_package.py` and `tools/check_dist.py` fail if it is). It is published by hand
as three assets of the GitHub release of the same version, with its own Zenodo record. Users get it with
`ptmlink fetch calibration` ([Data and licences](data-and-licences.md)).

The release assets are named after the version `X.Y.Z` of the release they belong to:

| asset | what it is |
| --- | --- |
| `calibration-X.Y.Z.json` | the file `ptmlink calibrate` wrote (`generator.version` must be `X.Y.Z`) |
| `LICENSE-calibration.txt` | CC BY-NC-SA 3.0, with the legal-code URL |
| `ATTRIBUTION-calibration.md` | the papers and DOIs, the STRING credit and changes, the OmniPath licences, each curated resource and its licence |

The download URL has the GitHub form
`https://github.com/bibymaths/ptmlink/releases/download/vX.Y.Z/calibration-X.Y.Z.json`. Checked on 2026-12-22 with
`curl -I` against the v0.1.0 assets: `.../releases/download/v0.1.0/ptmlink-0.1.0.tar.gz` answers `302` with an absolute
`https://release-assets.githubusercontent.com/...` `Location`, and `gh release view v0.1.0` lists that asset. The
legal-code URL `https://creativecommons.org/licenses/by-nc-sa/3.0/legalcode` and the deed
`https://creativecommons.org/licenses/by-nc-sa/3.0/` answered `200` the same day.

## Before you start

- **Curated-pair resources (owner decision of 2026-12-22).** The calibration uses only resources whose terms were
  verified at their source and allow redistribution of a derived model: **SIGNOR** (CC BY 4.0) so far. dbPTM is left
  out (no licence could be read at its source; owner, 2026-12-24, issue #7), a licence known only from OmniPath's
  `license` field is not enough (issue #8), iPTMNet (CC BY-NC-SA 4.0, non-commercial) is left out, and the fitted
  coefficients are treated as an adaptation of the Kinase Library, hence CC BY-NC-SA 3.0 (issue #9), text-mined and INDRA-derived pairs (the
  ProtMapper family, KEA) are a sensitivity analysis only, and phosphoELM, HPRD, EPSD and every `sign = -1` pair are left
  out (`benchmarks/reports/CURATED_SOURCES.md`, `benchmarks/repo- **Fit settings (owner decision of 2026-12-24, issue #6).** Context: motif plus **STRING only** (the benchmark's arm
  A3, the one context arm that improved on motif only once the leakage mask was on; OmniPath is not used). Walk restart
  **r = 0.3**, STRING threshold **900**, **raw** (not degree-corrected) STRING context, `tol` 1e-9, `max_iter` 1000:
  the A3 choices of the benchmark run with `--mask-curated all` (`benchmarks/results/v02-signor-maskall/results.json`,
  r = 0.3 in 4 of 5 outer folds of the kinase split, 900 and raw in 5 of 5), chosen there on training folds. Leakage mask
  **`--mask-curated all`**, so the stored model is fitted on masked context (`held-out` would store a model fitted on
  unmasked context, whose context coefficients are inflated by the leak, see [Method](method.md)). Lambda grid
  `--lambda-min 0.001 --lambda-max 1000 --lambda-n 7`, chosen by the inner folds; `--percentile-clip 0.001` (both from
  `benchmarks/results/GRIDS.toml`). These are the settings of the published fit, not defaults of `ptmlink calibrate`,
  which still has none. `report.md` and `calibration.json` (`mask`) record the mode used.
on masked context; `held-out` masks the evaluation and
  stores a model fitted on unmasked context, whose context coefficients are then inflated by the leak (see
  [Method](method.md)). `report.md` and `calibration.json` (`mask`) record which mode was used.
- **Nothing has been published.** No calibration has been fitted for release, no asset exists, and `CALIBRATION_PINS`
  is empty; this page is the procedure, not a record of a release.
- Fit with a binary built from the commit you will release, whose `Cargo.toml` version is `X.Y.Z`, so that
  `generator.version` is `X.Y.Z`. The inputs (links bundles, curated pairs, networks, expression) stay outside the
  repository.

## Steps

1. **Fit locally.** Run `ptmlink calibrate --links ... --curated ... --out ~/calibration-X.Y.Z/ --lambda-min ...
   --lambda-max ... --lambda-n ... --percentile-clip ...` (see `ptmlink calibrate --help`; there are no defaults for the
   grid or the clip; lambda is chosen by the inner folds on training rows from your grid and recorded per outer fold, hard
   rule 5; use the fit settings above).
2. **Review `report.md`.** It holds aggregate metrics only (AUROC, AUPRC, Brier, log-loss, reliability, counts, the
   closed-world statement). Read the `licence.warnings` and `licence.curated_resources` of the JSON as well. No per-link
   score is in either file.
3. **Name the asset and write the licence files.**

   ```sh
   cd ~/calibration-X.Y.Z/
   cp calibration.json calibration-X.Y.Z.json
   python3 /path/to/ptmlink/tools/make_calibration_attribution.py calibration-X.Y.Z.json
   ```

   The script reads only the licence block and `generator.version`, and writes `LICENSE-calibration.txt` and
   `ATTRIBUTION-calibration.md` next to the file. It refuses a calibration whose licence is not CC BY-NC-SA 3.0 or that
   lacks the two Kinase Library citations, **and one with a curated resource of unknown licence** (such a calibration has `licence.no_redistribution = true`, and `tools/check_calibration_assets.py` fails it too; `--allow-unknown-licence` writes a draft only). Read
   both files. If a resource's own terms are stricter than CC BY-NC-SA 3.0, say so in the release notes.
4. **Hash it.** `sha256sum calibration-X.Y.Z.json` (keep the 64 hex digits).
5. **Check it once offline.** `ptmlink fetch calibration --from-file calibration-X.Y.Z.json --cache "$(mktemp -d)"`
   validates it exactly as a user's download is validated (loader, required keys, licence).
6. **Pin the hash in a pull request.** Add `("X.Y.Z", "<sha256>")` to `CALIBRATION_PINS` in `src/fetch.rs` on a
   `feat/*` branch. The test `the_published_pin_table_is_well_formed` fails on a malformed entry (not 64 lower-case hex
   digits, a bad or repeated version). Merge it as for any change.
7. **Upload the assets to the release.**

   ```sh
   gh release upload vX.Y.Z calibration-X.Y.Z.json LICENSE-calibration.txt ATTRIBUTION-calibration.md --repo bibymaths/ptmlink
   ```

   Order: the pin must be in the tagged code for users of `X.Y.Z` to find it. So fit with a release-candidate build,
   hash the file, merge the pin, then tag, create the release as a draft (RELEASING.md section 5), upload the three
   assets to the draft, and publish. The pin does not depend on the tag: the hash is that of the file, and the file does
   not contain the code. If the pin cannot land before the tag, users of `X.Y.Z` pass `--sha256 <hex>` (print the hash
   in the release notes), and the pin ships in the next version.
8. **Verify after publication.** `gh workflow run calibration-assets.yml -f tag=vX.Y.Z --ref main` (see below).
9. **Zenodo.** The GitHub integration archives the source of a release, not its assets, and the code record is
   BSD-3-Clause. Make a **separate** Zenodo record for the calibration: upload the three files, choose the licence
   Creative Commons Attribution-NonCommercial-ShareAlike 3.0 Unported, list the Kinase Library papers (Johnson et al.
   2023, doi:10.1038/s41586-022-05575-3; Yaron-Barir et al. 2024, doi:10.1038/s41586-024-07407-y) and the other
   resources as related works, and link the GitHub release. It gets its own DOI. Add that DOI to the release notes
   only after the record exists; never invent one. Do not add the calibration to `.zenodo.json` or `CITATION.cff` of the
   code.
10. **Release notes.** Add this sentence to `release-notes/vX.Y.Z.md` (with the real values):

    > The fitted calibration is a separate release asset, `calibration-X.Y.Z.json` (sha256 `<hex>`), under
    > CC BY-NC-SA 3.0 (non-commercial, attribution, share-alike), with `LICENSE-calibration.txt` and
    > `ATTRIBUTION-calibration.md`; it is derived from Kinase Library scores and from <list of the curated resources and
    > their licences>. It is not part of the crate, the wheels or the repository; get it with `ptmlink fetch calibration
    > --version X.Y.Z`. Not run: <what was not run>.

## The verification workflow

`.github/workflows/calibration-assets.yml` is a **post-publication check**, started by hand (`workflow_dispatch`, input
`tag`). It is read-only (`permissions: contents: read`; it only runs `gh release download`) and never uploads, edits or
deletes a release or an asset. It fails loudly when:

- any of the three assets is missing or empty (the release does not exist, or an upload was forgotten);
- the sha256 of `calibration-X.Y.Z.json` is not the `CALIBRATION_PINS` entry of the ref it runs on (an unpinned
  version fails too), so dispatch it on the branch that holds the pin, normally `main`;
- the licence block does not name CC BY-NC-SA 3.0, `generator.version` is not `X.Y.Z`, or the licence and attribution
  files lack the legal-code URL, the Kinase Library DOIs or a curated resource;
- a freshly built `ptmlink fetch calibration --from-file` refuses the asset.

It cannot publish or repair anything: the fix is always a new upload by the owner (`gh release upload --clobber` for a
corrected asset, followed by a new pin if the hash changed) or a new version. A tag is never moved.
