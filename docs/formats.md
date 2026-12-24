# Formats

ptmlink reads a sites table and sequences, and writes a **result bundle**: a folder of five files. The format name is
`ptmlink-links/1` (written in `manifest.json`); adding optional keys keeps it at 1. Identifiers follow ptmweave: a
protein is a UniProt accession, a site is `UNIPROT-RESIDUE-POSITION-PTM`, e.g. `P04637-S-15-phospho`.

## Bundle layout

```text
links/
  links.parquet     one row per site x kinase kept
  links.csv         the same, only with --csv
  edges.parquet     the same links as ptmweave network format v1 edges
  sites.csv         every input row, used or not, and why
  manifest.json     written last: inputs with sha256, options, counts, licences, citations
```

`manifest.json` is written last, so a folder without it is an unfinished run. The same inputs and options give the
same table files, byte for byte, for any thread count (checked by the CLI tests on one machine); the manifest differs
in `created` and `timings` only. Tables are parquet with Snappy
compression.

## Input: sites

A `.csv`, `.tsv` or `.parquet` table in one of three shapes (the columns are found by name):

| shape | columns | needs sequences |
|---|---|---|
| `columns` | `uniprot`, `residue`, `position`, optional `ptm` | yes |
| `site_id` | `site_id` (ptmweave ids) | yes |
| `window` | `window` (15 residues centred on the site), optional `site_id` | no |
| `entities` | a ptmweave nodes table (`id, kind, uniprot, gene, residue, position, ptm, in_input`); only `kind == site` rows are read | yes |

Without a `ptm` column every row is taken as phosphorylation and `inputs.sites.ptm_assumed` says so; an empty cell in a
`ptm` column is a refusal (`ptm_missing`), not an assumption. Sequences come as a UniProt FASTA (`sp|ACC|NAME`
headers) or as a table with `uniprot` and `sequence` columns (ptmweave's mapping table, or a UniProt download with
`Entry` and `Sequence`). Blank and whitespace-only lines in a FASTA file or a mapping table hold no data and are skipped
without being counted; every record or row that has content and cannot be used is counted with its reason.

## `sites.csv`: every input row

One row per input row, in input order, so that `read = used + unused`. Columns:
`input_row, site_id, uniprot, residue, position, ptm, status, reason, detail, links`.

- `status` is `used` or `unused`; `reason` is empty for used rows and a stable code for unused ones, `detail` a
  sentence (in ptmweave's wording where ptmweave has the same case), `links` the number of rows of `links.parquet` for
  the row.
- Reasons for a site row: `duplicate_site_id` (the first row is kept), `not_phospho`, `ptm_missing`, `ptm_unknown`,
  `residue_not_STY`, `residue_mismatch`, `position_beyond_sequence`, `position_not_integer`, `position_not_positive`,
  `position_too_large`, `unknown_protein`, `no_sequence`, `not_accession`, `isoform_not_canonical`, `site_format`,
  `id_columns_disagree`, `bad_row`, `not_site_entity`.
- `isoform_not_canonical` covers every numbered isoform of a **site**, `ACC-1` included (v0.2.0; v0.1.0 accepted `-1`):
  a `uniprot` cell `ACC-1`, a `site_id` or entities `id` `ACC-1-S-15-phospho`. `-1` is not assumed canonical because
  UniProt's canonical isoform can carry another number, so its position is not confirmed on the canonical sequence.
  A `site_id` on `-2` or higher (`ACC-2-S-15-phospho`) has the same reason; up to 0.2.1 it was `site_format`.
- Reasons for a window: `window_length` (not 15 residues), `window_centre_pad`, `window_not_acceptor` (the centre is not
  S, T or Y), `window_invalid_char`, `window_site_mismatch` (the window disagrees with its site id),
  `window_sequence_mismatch` (it differs from the sequence off-centre). They also appear as counts in the manifest
  (`counts.sites.unused_by_reason`, `counts.sites.encode_failed`).
- Sequence records that were not kept are counted under `inputs.sequences.skipped` by reason (`bad_header`,
  `no_header`, `bad_row`, `empty_sequence`, `non_letter`, `duplicate_identical`, `empty_accession`, `not_accession`,
  `isoform_not_canonical`).

## `links.parquet` (and `links.csv`)

One row per kept (site, kinase) pair; within a site in rank order, sites in input order. A value that does not exist
is null, never zero.

| column | type | meaning |
|---|---|---|
| `site_id` | string, null | ptmweave site id; null for a row given only as a window |
| `enzyme_id` | string, null | UniProt accession of the kinase; null if the kinome table has none |
| `enzyme_gene` | string, null | gene symbol |
| `matrix` | string | the matrix name |
| `kin_type` | string | `ser_thr` or `tyrosine` |
| `log2_score` | float64, null | the score, rounded in parity mode |
| `percentile` | float64, null | 0 to 100, against the kinase's reference phosphoproteome |
| `rank_percentile` | uint32, null | rank by percentile among the candidate kinases of the site, 1 is best |
| `rank_score` | uint32, null | rank by score |
| `input_row` | uint32 | 1-based data row of the input table; joins to `sites.csv` (a window-only row has no `site_id`) |

With network context (v0.2) four more columns follow `input_row`, all float64 and nullable. They are present exactly
when the manifest has a `context` block, in this order, and the schema lists them as optional (`x-context-columns`); the
format stays `ptmlink-links/1` (additive):

| column | meaning |
|---|---|
| `context_omnipath` | random walk with restart from the kinase to the site's protein in the OmniPath network (a ptmweave network): a probability in [0, 1] |
| `context_omnipath_dc` | the same divided by the stationary probability of the walk without restart at that protein (degree correction), >= 0 |
| `context_string` | as `context_omnipath` for STRING v12 |
| `context_string_dc` | as `context_omnipath_dc` for STRING v12 |

A value is null when the kinase (`enzyme_id`) or the protein (the site's UniProt accession) is not a node of the
network, when the kinase has no accession, or the site has none (a site given only by its window); a network that was not
given has both its columns null on every link. A raw value of 0 is real: the protein is in another connected component
than the kinase. The manifest counts every reason per network (below). `links.csv` has the same columns.

With an expression list (v0.2) one more column follows (after the context columns, when there are any): `gate`, boolean
and nullable. It is present exactly when the manifest has a `gate` block, and the schema lists it as optional
(`x-gate-columns`); the format stays `ptmlink-links/1` (additive). `gate` is `true` when `enzyme_id` is in the list of
proteins detected in the study, `false` when it is not, and null when the link has no kinase accession (unknown, not
"not detected"). It is a flag, not a filter: no link is removed. **Detected phosphosites are not evidence that the
kinase is expressed**: the list must be proteins detected in the study (for example a total proteome), not the proteins
whose sites were detected. `links.csv` writes `true`, `false` or an empty cell.

The input is one column, `uniprot`: a text file (`.csv`, `.tsv`, `.txt`) whose first non-blank line is exactly `uniprot`
followed by one canonical UniProt accession per line, or a parquet file with the single string column `uniprot`. Any
other column, another header, an invalid accession (the error lists the lines) or an empty list is an error; duplicates
are merged and counted.

With a calibration (v0.2) one more column follows, last: `probability`, float64 and nullable, present exactly when the
manifest has a `calibration` block (`x-calibration-columns`; additive). It is the calibrated probability in [0, 1] that the
kinase modifies the site; null when the link has no percentile or no log2 score (counted in the manifest), never zero.
`links.csv` has it too.

The meaning of the values is in [Method](method.md). `input_row` is an addition to the columns of the design (a site
given only by its window has no id).

## `edges.parquet`: ptmweave network format v1

The links as the edge rows of ptmweave network format v1 (`ptmweave-network/1`; the first ten columns, their order and
enumerations checked against ptmweave's `network.py` and `schema/network-v1.schema.json`, 2026-12-21), so that ptmweave
can take them as predicted edges, plus one column of ptmlink's own, `score_kind`. There is **one row per
(`source_id`, `target_id`)**: a kinase accession can have several matrices, and the links of a pair collapse to one edge
(below); `links.parquet` keeps one row per matrix.

| column | value written (without a calibration; with one, see below) |
|---|---|
| `source_id` | the kinase's UniProt accession |
| `target_id` | the site id |
| `edge_type` | `enzyme->site` |
| `sign` | `1` (int8) |
| `score` | the percentile (float64, null if none); with a calibration the probability; what it is says `score_kind` |
| `evidence_class` | `predicted` |
| `source_db` | `kinase_library`: the data source, the key ptmweave uses for `sources=` and `min_score=`. ptmlink's own name, version and commit are the manifest's `generator` |
| `db_version` | the Kinase Library version (null if it could not be read) |
| `reference` | `doi:10.1038/s41586-022-05575-3;doi:10.1038/s41586-024-07407-y` |
| `licence` | `CC BY-NC-SA 3.0` |
| `score_kind` | `percentile` without a calibration (as in v0.1), `probability` only when `score --calibration` was used (string). The column is ptmlink's addition to format v1, see [Integration](INTEGRATION.md) |

**With a calibration (v0.2).** `edges.parquet` has the same columns, `score` is the probability in [0, 1] and
`score_kind` is `probability`; the edge of an (enzyme, site) pair is then the link with the highest probability (ties: the
higher log2 score, then the smaller matrix name), and the manifest's `edges.dedup_rule` says so. A bundle without a
calibration never has `score_kind = probability` (`check` fails a bundle that has it without a `calibration` block). Per
ptmweave's note of 2026-12-22, ptmweave refuses edges with `score_kind = probability` until it has built its
side of the context proposal ([Integration](INTEGRATION.md)); `percentile` is what it reads today.

**Which link becomes the edge.** Among the links of one (`enzyme_id`, `site_id`) pair (one per matrix of the accession),
the link with the highest `score` (the percentile) wins; a tie goes to the higher `log2_score`, then to the smaller matrix
name in byte order; a missing value is lower than any value. The rule is the manifest's `edges.dedup_rule`, and
`counts.edges` says how many links had both ids (`links_with_ids`), how many edges were written (`written`) and how
many links lost to a better one (`collapsed`). Edges are in the order of their winning link in `links.parquet` (input
site order, then the scorer's rank order), so the same run writes the same rows; they are not sorted by ptmweave's key.

A link with no kinase accession (a kinase the kinome table gives none) has a null `enzyme_id` in `links.parquet`; a link
with no site id (a window-only row) has a null `site_id`. Neither has an edge; they are counted in
`counts.edges.not_written` (`no_enzyme_id`, `no_site_id`), never dropped silently. ptmlink does not resolve a kinase by its
gene name; that is ptmweave's job (it owns id resolution), and no consumer should join on gene names.

## `manifest.json`

| key | content |
|---|---|
| `format` | `ptmlink-links/1` |
| `generator` | `name` (`ptmlink`), `version`, `git_commit` (null when built outside a git checkout): who wrote the bundle |
| `edges` | `source_db` (`kinase_library`), `score_kind` (`percentile`; `probability` with a calibration), `dedup_rule` (the text above, with the probability for a calibrated run) |
| `created`, `timings_recorded`, `timings` | UTC time; seconds per stage (`read`, `load_cache`, `encode`, `score`, `percentile_rank`, `select`, `write`); `timings` is empty when not recorded |
| `inputs.sites` | file, sha256, rows, shape, `ptm_assumed` |
| `inputs.sequences` | file, sha256, `records_read`, `records_kept`, `skipped` by reason, `nonstandard` (kept, counted) |
| `inputs.library` | package, source (`pypi-sdist` or `installed`), version, URL, `sdist_sha256`, path, retrieved, licence, `cache_key`, `warnings` (matrices the cache build could not use, with the reason) |
| `options` | `parity`, `score_decimals`, `percentile_decimals`, `min_percentile`, `top_k`, `include_noncanonical`, `scoring_mode`, `parity_library_verified`, `known_limits` |
| `counts.sites` | `read`, `used`, `unused`, `unused_by_reason`, `scored_serthr`, `scored_tyr`, `encode_failed`, `zero_links` |
| `counts.links` | `evaluated`, `kept`, `dropped` (`min_percentile`, `no_percentile`, `top_k`, `total`), `written`, `missing_percentile` |
| `counts.edges` | `links_with_ids`, `written`, `collapsed`, `not_written` by reason (`no_enzyme_id`, `no_site_id`) |
| `counts.matrices` | per family `total`, `canonical`, `non_canonical`, `scored` |
| `outputs` | each file with rows, bytes and sha256 |
| `licences` | `licences`, `non_commercial`, `no_redistribution`, `notes`, `inputs` (licence blocks of other inputs) |
| `citations` | the two Kinase Library papers with DOIs |
| `gate` | only with an expression list: `rule` and `note` (fixed text; the caveat above), `expressed` (`file`, `sha256`, `rows_read`, `accessions`, `duplicates`, `invalid`: always 0, since a list with an invalid accession is refused), `links` (`true`, `false`, `null`, `null_by_reason`: `no_enzyme_id`, `enzyme_id_not_accession`) and `kinases` (`in_kinome`, `detected`, `not_detected`, `without_accession`, `invalid_accession`, of the kinome the run scored) |
| `calibration` | only with `--calibration`: `file`, `sha256` (of the calibration.json applied), `format`, `created`, `fitted_with` (its generator), `matrix`, `networks`, `rwr` (what it was fitted on), `features`, `isotonic`, `score_kind` (`probability`), `counts` (`links`, `with_probability`, `null`, `null_by_reason`: `no_percentile`, `no_log2_score`; `links_with_imputation`, `imputed` per feature) and `licence` (the calibration's licence block, copied) |
| `context` | only with network context: `rwr` (`restart`, `tol`, `max_iter`), `degree_correction` (in words), `networks.omnipath` and `networks.string` (null when the network was not given), `parent` (set by `ptmlink context`) |

`context.networks.<name>` records `kind`, the input `files` with sha256, `format` (a ptmweave folder) or `source_version`
(STRING), `licence`, `licence_url` and `licences_block` (the network's own licence statement, copied), `changes` (what
ptmlink did to the data), `weights` (the rule), `threshold` (STRING `combined_score`), `credit` (STRING: the credit and
changes statement CC BY 4.0 asks for), `graph` (rows read, nodes, edges, isolated nodes, skipped rows by reason, merged
duplicates), `mapping` (STRING id to UniProt: ids mapped, ambiguous, outside the known set), `rwr` (walks made,
walks that did not converge) and `counts`: `kinases` (`distinct`, `present`, `missing`, `invalid_accession`,
`without_accession`), `substrates` (`distinct`, `present`, `missing`), `links`, `links_null_context`,
`links_null_context_dc`, `null_by_reason` (`no_enzyme_id`, `enzyme_id_not_accession`, `kinase_not_in_network`,
`no_substrate_accession`, `substrate_not_in_network`), `dc_null_substrate_isolated` and `links_non_converged_source`.
`context.parent` (a bundle made by `ptmlink context`) holds the sha256 of the parent's `manifest.json`, its `created`,
its `generator` block (name, version, git_commit) and its `outputs` with their sha256. STRING asks users to credit it and indicate changes; the
STRING `credit` statement does that, and `licences.inputs` lists the licence of every network used.

Two keys tell you how far to trust the numbers:

- **`options.parity_library_verified`** is `true` only when parity mode is on and the library version is known and is
  the parity target (1.8.0). For a library whose version ptmlink could not read (a folder without its `dist-info` and
  without `provenance.json`) it is `false`, the version is recorded as null, and the run warns that parity is not
  claimed.
- **`options.known_limits`** lists, in words, the route the scores follow and the cases where they are not
  reproducible bit for bit: the batch route as the parity target (not the per-site route), cells half-way at the third
  decimal that can differ by 0.001, and windows of odd length other than 15 being refused. See
  [Method](method.md).

The counts obey identities that `check` verifies: `sites.read = used + unused = sum(unused_by_reason)`;
`sites.used = scored_serthr + scored_tyr + encode_failed`; `links.evaluated = kept + dropped.total`;
`links.kept = links.written`; `edges.links_with_ids = edges.written + edges.collapsed`;
`edges.links_with_ids + sum(edges.not_written) = links.written`. With context, per network:
`counts.links = counts.links.written`; `links_null_context = sum(null_by_reason)`;
`links_null_context_dc = links_null_context + dc_null_substrate_isolated`; `kinases.distinct = present + missing +
invalid_accession`; `substrates.distinct = present + missing`; and the nulls in each context column of
`links.parquet` equal the manifest's counts (a network that was not given has only nulls). `check` also requires the
context columns to be present exactly when `context` is, raw values to be in [0, 1], degree-corrected values to be
>= 0, and a degree-corrected value to have a raw one. With a gate: the `gate` column is present exactly when `gate`
is; `expressed.rows_read = accessions + duplicates + invalid` with `invalid = 0` and `accessions >= 1`; `links.true +
false + null = counts.links.written` and `links.null = sum(null_by_reason)`; `kinases.in_kinome = detected +
not_detected`; the counts equal those of the column in `links.parquet`, a link has a null gate exactly when it has no
canonical kinase accession, and one kinase has one value. (The bundle does not contain the list, so `check` cannot tell
whether it was the one named: its sha256 is recorded.) With a calibration: the `probability` column is present exactly
when `calibration` is; every probability is in [0, 1] and is null exactly when the link's percentile or log2 score is;
`counts.links = counts.links.written`, `with_probability + null = links`, `null = sum(null_by_reason)`, and the nulls
and their reasons equal those of the column; `edges.score_kind` is `probability`, every edge `score` is in [0, 1] and is
the probability of the winning link (the highest probability of the pair, ties by log2 score, then matrix name), so
`edges == dedupe(links)` under that score. (The bundle does not contain the calibration, so `check` cannot recompute the
probabilities: the file's sha256 is recorded, and anyone with the file can.)

## Input: curated pairs

`ptmlink calibrate --curated FILE` reads known (kinase, site) pairs from a `.csv`, `.tsv` or `.parquet` table in the
shape of ptmweave format-v1 edges **restricted to the columns needed**:

| column | |
|---|---|
| `source_id` | the kinase's UniProt accession; `ACC-n` is read as `ACC`, as in ptmweave's id rules |
| `target_id` | the site id, `UNIPROT-RESIDUE-POSITION-PTM` |
| `evidence_class` | must be `curated`; a row of another class is counted and skipped |
| `source_db` | the resource the pair comes from (needed for the licence block) |
| `reference` | the citation or identifier (the column is required, a row may leave it empty) |
| `licence` | optional: the resource's licence; empty or absent is recorded as **unknown**, never guessed |

Any other column is an error that names it (select the columns from a ptmweave edges table first). Rows are counted by
reason and never dropped silently: `bad_row`, `not_curated`, `no_source_db`, `source_id_<code>`, `target_id_<code>`;
a (kinase, site) pair given again is merged (each pair is one pair; the resources of every row are kept) and counted.
`rows_read = pairs + duplicates_merged + sum(skipped)`.

## `calibration.json`

Written by `ptmlink calibrate` (format `ptmlink-calibration/1`, JSON Schema `schema/calibration.schema.json`, a copy in
the Python package). It is **derived from Kinase Library scores (CC BY-NC-SA 3.0) and from the curated pairs' licences:
it is never part of the crate, the wheels or the repository**; it is released separately.

| key | content |
|---|---|
| `format`, `generator`, `created` | the format; ptmlink version and commit; UTC time (the only part that differs between two fits with the same inputs and seed) |
| `requires` | what a run must match: `links_format`, `matrix` (`version`, `sdist_sha256`), `scoring`, `networks` (file sha256s, version, STRING threshold), `rwr`, `gate` |
| `settings` | folds, inner folds, seed, the lambda grid and the percentile clip (`source: "user"`: no defaults), class weighting, isotonic mode, `allow_truncated`, the Newton settings, the reliability bins |
| `mask` | `mode` (`off`, `held-out` or `all`, from `--mask-curated`), the leakage statement (always written, whatever the mode), and, when a mask was used, per outer fold and network the rows recomputed, the curated pairs and the edges removed |
| `parameters` | the walk parameters and the STRING threshold, `source: "user"`, with the record they were read from (not tuned) |
| `model` | `features` in order, each with `mean`, `sd` and `coefficient` (on the standardised feature), `intercept`, `percentile_clip`, `context` (the raw or `dc` column of each network), `gate`, the imputation convention, `lambda` (chosen value, its scores, what each outer fold chose), `isotonic` (used, the decision with its Brier and log-loss numbers, the blocks), `fit` (convergence) |
| `context_selection` | the candidates, the chosen variant per network, and per split and outer fold the candidate chosen on the training rows with its scores |
| `folds` | the outer fold of every kinase and of every protein, and the algorithm |
| `metrics` | per split (`kinase`, `protein`): per fold and pooled AUROC, AUPRC, Brier, log-loss, and the reliability curve |
| `data` | rows, positives, negatives, kinases, proteins, sites used and sites without a positive, links skipped by reason, rows with an imputed feature, the curated pairs used and not used by reason, `truncated_bundles` (the bundles scored with `--min-percentile` or `--top-k`, only with `--allow-truncated`), and the closed-world statement |
| `inputs` | each links bundle (manifest sha256, outputs with sha256, expressed-list sha256) and the curated file (sha256, rows, skipped by reason) |
| `licence` | `CC BY-NC-SA 3.0`, the attribution (both Kinase Library papers with DOIs), the STRING credit and changes when STRING is used, the OmniPath licences block, every curated resource with its licence (or unknown), `no_redistribution` (true when a curated resource has no licence: a bundle scored with it gets `licences.no_redistribution = true`), warnings, and the note that the file is not for the BSD crate |

`report.md`, next to it, repeats the aggregates in words and tables (no per-link Kinase Library value).

## Schemas and `check`

JSON schemas for the three tables, the manifest and `calibration.json` ([`calibration.schema.json`](https://github.com/bibymaths/ptmlink/blob/main/schema/calibration.schema.json)) are in the repository's `schema/` folder
([`manifest.schema.json`](https://github.com/bibymaths/ptmlink/blob/main/schema/manifest.schema.json),
[`links.schema.json`](https://github.com/bibymaths/ptmlink/blob/main/schema/links.schema.json),
[`edges.schema.json`](https://github.com/bibymaths/ptmlink/blob/main/schema/edges.schema.json)) and in the crate. The
table schemas carry the Arrow type of each column (`x-arrow-type`), which the tests compare with the written files.

`ptmlink check <dir>` (or `ptmlink.check(dir)` in Python) validates a bundle and exits 1 on any error. It checks the
manifest against its schema; the size and sha256 of every output (and that no listed file is missing or unlisted); the
columns, types and nullability of the tables; the row counts and the sum identities above; the licence statements; and
the content: that `edges.parquet` equals the deduplicated links, `edges == dedupe(links)` exactly (for each pair of
accession and site id the best link by the rule above, with `score` equal to its percentile, in the order of those
links), with the constants `source_db`, `score_kind` and the manifest's `generator`, that ranks follow the values within a site, that at most `top_k` rows per site are present, that `links.csv` equals
`links.parquet`, and that `sites.csv` agrees with the links. It reports every problem it finds, each with a code
(`manifest.schema`, `file.sha256`, `counts.identity`, `links.values`, ...), and an extra file in the folder is a warning.

`ptmlink check <dir> --calibration FILE` (Python `check(dir, calibration=FILE)`) also compares the manifest's `calibration`
block with the file: its sha256 and the facts the manifest copied from it. Without the file that sha256 cannot be
checked, and the bundle does not contain the calibration, so `check` cannot recompute the probabilities.

`check` shows that a bundle is intact and consistent, not who wrote it: the manifest is not signed.

## Exit codes

All `ptmlink` commands use the same codes (checked with the built command on the invented fixtures, 2026-12-22, for
`score`, `calibrate`, `check`, `inspect`, `fetch calibration` and an unknown option):

| code | meaning |
|---|---|
| 0 | success (`check`: no error finding) |
| 1 | a problem with the input, the output or the library; a calibration that does not match the run (nothing is written, the differences are listed on stderr); `check` found an error |
| 2 | a wrong command line (an unknown or missing option) |
