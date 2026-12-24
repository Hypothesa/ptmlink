# Python

`import ptmlink` gives the same engine as the command line: the scoring runs in Rust, in parallel, with the GIL
released, and the results come back as `pyarrow` tables. The wheels are built with the stable ABI (`abi3`) for
**Python 3.11 and newer**, 3.14 included. This is the reason for the bindings: the `kinase-library` package itself
only installs on Python 3.11 to 3.13 (its pinned dependencies), while ptmlink scores with its own implementation and
reads the package's files, which need no Python at all.

!!! note "Versions"
    This page describes ptmlink 0.3.1. `pip install ptmlink` (it needs `pyarrow>=14`; `pip install "ptmlink[pandas]"` adds
    pandas) installs it; for development, build the bindings from a checkout: `cd ptmlink-py && maturin develop --release`.
    The context, gate and calibration arguments are new in 0.2.0 (0.1.0 has none of them); the [result tables](#result-tables)
    are new in 0.2.1, and `calibrate(mask_curated=...)` in 0.3.0.

```python
import ptmlink

ptmlink.fetch()                                    # once: the Kinase Library into your cache (the only network call)
links = ptmlink.score("sites.csv", "human.fasta", top_k=10)
print(links.to_pandas().head())                    # a pyarrow.Table; .to_pandas() needs pandas
```

## `score`

```python
ptmlink.score(sites, sequences=None, library=None, *, min_percentile=None, top_k=None,
              include_noncanonical=False, parity=True, out=None, csv=False, overwrite=False,
              progress=None, threads=None, verify=False, cache=None, library_version="1.8.0",
              omnipath=None, string_links=None, string_aliases=None, string_threshold=None,
              rwr=None, string_known=None, expressed=None, calibration=None) -> pyarrow.Table
```

| argument | meaning |
|---|---|
| `sites` | a path (`.csv`, `.tsv`, `.parquet`), a `pandas.DataFrame`, a `pyarrow.Table` or `RecordBatch`; the columns are those of [Formats](formats.md) (`uniprot, residue, position[, ptm]`, or `site_id`, or `window`); a site on a numbered isoform, `ACC-1` included, is an unused row with reason `isoform_not_canonical` (v0.2.0; v0.1.0 accepted `-1`) |
| `sequences` | a UniProt FASTA path, a mapping table, a dict or `pandas.Series` of accession to sequence, or a table with `uniprot` and `sequence`; not needed for window input |
| `library` | the Kinase Library `databases/` folder; default: the copy `fetch` put in the cache |
| `min_percentile`, `top_k` | keep links with percentile at least this; keep at most this many per site |
| `include_noncanonical` | also score the 15 non-canonical tyrosine matrices |
| `parity` | reproduce the package's batch-route rounding (default); `False` leaves scores unrounded and the manifest says so |
| `out`, `csv`, `overwrite` | also write the bundle to `out` (with `links.csv`, replacing an earlier bundle); without `out` a temporary bundle is used and removed |
| `progress` | a callable, see below |
| `threads`, `verify`, `cache`, `library_version` | worker threads; re-hash the library files; cache folder; version of the fetched copy |
| `omnipath` | a ptmweave network folder (the OmniPath network); adds the context columns |
| `string_links`, `string_aliases`, `string_threshold` | the STRING v12 human links and aliases files as downloaded (`.txt` or `.txt.gz`), and the `combined_score` threshold (0 to 1000, no default) |
| `rwr` | `(restart, tol, max_iter)` or a dict with those keys; no default; required with any network |
| `string_known` | a strict one-column (`uniprot`) list of UniProt accessions that resolves STRING ids with several accessions (see [Method](method.md)); needs STRING |
| `expressed` | the list of proteins detected in the study: a path, a list, a set, a pandas `Series` or a pyarrow array of accessions; adds `gate` |
| `calibration` | the path of a `calibration.json`; adds `probability` and makes the edge `score` the probability |

It returns the links table with the columns of [Formats](formats.md) (`site_id, enzyme_id, enzyme_gene, matrix,
kin_type, log2_score, percentile, rank_percentile, rank_score, input_row`, then the optional `context_*`, `gate` and
`probability` columns when the call asked for them); a value that does not exist is null. The
run's `manifest.json` text is attached in `table.schema.metadata[b"ptmlink.manifest"]` (the constant
`ptmlink.MANIFEST_METADATA_KEY`), so the licence and the counts travel with the table. Sites that could not be scored
raise a `PtmlinkWarning` with the reasons and counts; pass `out=` to keep `sites.csv`, which lists each one.

The Rust side always writes an ordinary bundle (into `out` or a temporary folder) and Python reads
`links.parquet` back, so the table is exactly what the command line writes. The cost is one local parquet round trip.
A large run with `out=None` therefore writes a temporary bundle and holds the whole table in memory; use `top_k`, or
the command line, for very large inputs.

### Network context

With a network the table has four more nullable float64 columns, `context_omnipath`, `context_omnipath_dc`,
`context_string`, `context_string_dc` (see [Formats](formats.md) and [Method](method.md)): the random-walk probability from
the kinase to the site's protein, and the degree-corrected one. A value is null, never zero, where the kinase or the
protein is not in the network or the site has no UniProt accession, and a network that was not given has null columns.
The manifest (in the table's metadata) counts every reason per network. There are no defaults for `rwr` and
`string_threshold`: a call with a network and without them raises `InputError`, with a hint.

### Expression gate

```python
links = ptmlink.score(sites, sequences, expressed=detected)     # detected: a path, an iterable of accessions, a Series
```

`expressed` is the list of proteins **detected in the study** (for example a total proteome), as UniProt accessions: a
file with one column `uniprot` (`.csv`, `.tsv`, `.txt`, `.parquet`), or the accessions in memory (a list, a set, a
generator, a pandas `Series`, a pyarrow `Array`; a table with several columns is refused). The table gets a last
nullable boolean column `gate`: true when the link's `enzyme_id` is in the list, false when it is not, null when the
link has no kinase accession. **Detected phosphosites are not evidence of expression of the kinase**: do not pass the
proteins of the sites table. The gate is a flag, not a filter: no link is dropped. The input is strict: an invalid
accession (the `InputError` names the lines), another column or an empty list is an error; duplicates are merged and
counted in the manifest's `gate` block. `ptmlink.context(bundle, ...)` keeps the `gate` column of a bundle that has one
(the context columns go in before it); it does not take an expression list.

```python
ctx = ptmlink.context(bundle, *, omnipath=None, string_links=None, string_aliases=None, string_threshold=None,
                      rwr=None, out=None, overwrite=False, progress=None, threads=None) -> pyarrow.Table
```

`context` adds the columns to an existing bundle (a folder written by `score` without context, which must pass
`check`); the bundle is not changed and the new one goes to `out` (a temporary folder when `out` is not given). The
values equal those of `score(..., omnipath=..., rwr=...)` on the same inputs, and the new manifest's `context.parent`
records the parent's sha256 values.

### Calibration

```python
links = ptmlink.score(sites, sequences, omnipath=..., rwr=..., expressed=..., calibration="calibration.json")
summary = ptmlink.calibrate(links=["study1-ctx/", "study2-ctx/"], curated="pairs.csv", out="cal/",
                            lambdas=(1e-3, 1e2, 13), percentile_clip=1e-3, folds=5, seed=1)
```

`score(..., calibration=PATH)` adds a last nullable float64 column `probability` and makes the edge `score` the
probability (`score_kind = probability`). It raises `InputError`, listing **every** difference, when the calibration's
Kinase Library version or sha256, network files, walk parameters, scoring mode or feature set (the networks and the gate
of the run must be equal to those it was fitted on) do not match; nothing is written then. A link with no percentile or
log2 score has a null probability; a missing context or gate uses the recorded imputation and is counted in the
manifest's `calibration` block.

`calibrate(links, curated, out, *, lambdas, percentile_clip, folds=5, inner_folds=3, seed=1, class_weighting="none",
isotonic="auto", overwrite=False, allow_truncated=False, progress=None, threads=None, mask_curated=None, omnipath=None,
string_links=None, string_aliases=None, string_threshold=None, rwr=None, string_known=None)` fits a calibration from links bundles (folders made by
`score(..., out=...)` with a network, which must pass `check` and have been made the same way) and a curated-pairs table
(columns `source_id`, `target_id`, `evidence_class`, `source_db`, `reference`, optionally `licence`; any other column is
an error). `lambdas=(min, max, n)` and `percentile_clip` have **no defaults**. It writes `calibration.json` and
`report.md` to `out` and returns a summary dict (counts, the raw or `dc` context chosen per network, lambda, and the
pooled out-of-fold AUROC, AUPRC, Brier and log-loss of the by-kinase and by-protein splits). Negatives are a
closed-world assumption (see [Method](method.md)): the probabilities are lower bounds. **The calibration is derived from
the Kinase Library (CC BY-NC-SA 3.0) and from the curated pairs' licences: do not put it in a package or a repository of
BSD code.** The API is additive: nothing that 0.1 or the context and gate functions accept has changed.

`ptmlink.check(dir, calibration=None)` accepts the `calibration.json` a bundle was scored with and then compares the
manifest's `calibration` block with it (sha256 included), as `ptmlink check --calibration` does.

`calibrate(..., mask_curated="held-out")` or `"all"` is `--mask-curated` of `ptmlink calibrate` (see
[Method](method.md)): it takes the direct edge between each curated pair's kinase and its protein out of the context
networks, so that the context cannot encode the label. It needs the networks again, given as in `score` (`omnipath`,
`string_links`, `string_aliases`, `string_threshold`, `rwr`, `string_known`), equal to those of the bundles; these
keywords raise `InputError` without `mask_curated`. The default (`None`) masks nothing, and `calibration.json` records
the mode in `mask`.

`fetch_calibration(version=None, cache=None, sha256=None, from_file=None, force=False, progress=None)` is the Python form
of `ptmlink fetch calibration`: it downloads the published `calibration-<version>.json` (a GitHub release asset of
`bibymaths/ptmlink`, never part of the crate or the wheels), checks its sha256 against the one pinned in ptmlink (or
`sha256`) **before** anything is cached, validates it and refuses it unless its licence block names CC BY-NC-SA 3.0, and
stores it as `<cache>/calibration/<version>/calibration.json` with a `provenance.json`. It returns a dict whose `path`
is what `score(calibration=...)` takes, and it raises a `PtmlinkWarning` with the licence terms (non-commercial,
attribution, share-alike) on every call. `from_file` installs a local file after the same checks and no network. **No
calibration is published yet**: the pin table is empty, so the call fails with `FetchError` ("no calibration is
published for this ptmlink version; fit your own with `ptmlink calibrate` or pass --sha256 <hex> for a file you trust")
unless you give `sha256` or `from_file`.

## `fetch`, `read`, `check`

```python
info = ptmlink.fetch(version="1.8.0", cache=None, from_installed=None, force=False, progress=None)  # dict
bundle = ptmlink.read("links/")      # LinksBundle: .links, .edges, .sites (pyarrow tables), .manifest (dict), .path
report = ptmlink.check("links/")     # CheckReport: .ok, .findings (Finding: severity, code, message); bool(report) is .ok
```

- `fetch` is the Python form of `ptmlink fetch kinase-library`. It returns the `databases` folder (pass it as
  `library`), whether a copy was `reused`, and the provenance (source, package, version, URL, sha256, licence,
  retrieved, cache). With `from_installed` no network is used.
- `read` needs `manifest.json` (a folder without it is an unfinished run) and raises `BundleError` for a missing or
  unreadable file or another format. It does not validate; use `check` for that.
- `check` never raises for a malformed bundle: that is a finding. It is the same validation as `ptmlink check`.

## Result tables

Four methods of the `LinksBundle` that `read` returns give its contents as `pandas.DataFrame`. They only read: nothing is
recomputed, renamed or written. pandas is optional (`pip install "ptmlink[pandas]"`); without it each method raises
`PtmlinkError` with that command.

```python
bundle = ptmlink.read("links/")
bundle.scores()      # one row per link
bundle.unmapped()    # input rows that were not scored, with the reason
bundle.licences()    # terms and citations
bundle.context()     # network context per link
```

- `scores()` has `site_id, enzyme_id, enzyme_gene, matrix, kin_type, log2_score, percentile, rank_percentile,
  rank_score, input_row`, in that order (the file's), and a last column `probability` only for a calibrated run. The rows
  are in the order of `links.parquet`.
- `unmapped()` has the rows of `sites.csv` with `status` `unused`, with all its columns (`reason` is a stable code,
  `detail` the sentence). It is empty, with the same columns, when every row was used. A used row without a link is not
  in it.
- `licences()` has one row per term or citation of `manifest.json`, with the columns `kind, name, licence, note, flag,
  url, authors, title, journal, year, volume, pages, doi`. `kind` is `licence`, `flag` (`non_commercial` and
  `no_redistribution`, the value in `flag`), `note`, `input`, `library`, `citation`; with network context also `network`,
  `network_change` and `network_licences_block`; with a calibration also the `calibration*` kinds. Cells that do not
  apply are missing. A ptmweave `licences` block and a curated resource's record are JSON text in `note`.
- `context()` has `site_id, enzyme_id, enzyme_gene, matrix, kin_type, input_row` and the four `context_*` columns. A
  bundle without network context raises `BundleError`, which says how to add it (`ptmlink context`, or
  `score(omnipath=...)`). The method reads the columns; the function `ptmlink.context` computes them.

`unmapped()` and `licences()` mean the same as `Network.unmapped()` and `Network.licences()` of ptmweave 0.3.1: the
inputs that were not resolved and why, and the terms and citations of the sources. The columns are each tool's own.

## API stability

ptmweave 0.2.0 calls `ptmlink.score` and was built against ptmlink commit 604dc15 (the v0.1.0 code). **For 0.1.x these
are frozen:**

- `ptmlink.fetch(version=, cache=, from_installed=)` returns a dict with the keys `databases`, `package`, `version`,
  `url`, `sha256`, `retrieved`, `licence`, `ptmlink_version`.
- `ptmlink.score(sites, sequences=, library=, *, min_percentile=, out=, cache=)` (a `site_id` DataFrame, a dict of
  sequences, the `databases` folder, a float, a `Path`, a folder) returns a `pyarrow.Table`.
- `ptmlink.check(out)` returns an object with `.ok` and `.findings`, each finding with `.message`.
- `ptmlink.read(out)` returns `.links`, `.edges`, `.sites` (pyarrow tables, `.to_pandas()` works) and `.manifest`.
  `edges` has the ten columns of ptmweave's format v1 in order plus `score_kind`, with `score_kind` equal to
  `percentile`, `source_db` equal to `kinase_library` and one edge per (`source_id`, `target_id`); `links` has
  `enzyme_id` and `enzyme_gene`; `sites` has `status` (`unused` for a site not used) and `reason`; the manifest keys
  `generator.version`, `generator.git_commit`, `inputs.library.sdist_sha256`, `inputs.library.version`,
  `options.parity_library_verified` and `citations[].doi`.

Later versions may only **add** keyword arguments, columns and manifest keys, never remove, rename or retype one. The v0.2
additions (`omnipath`, `string_*`, `rwr`, `expressed`, `calibration`, `ptmlink.context`, `ptmlink.calibrate`,
`ptmlink.fetch_calibration`, `check(calibration=)`, the `context_*` columns, `gate`, `probability`) are additive. The guard is
`ptmlink-py/tests/test_ptmweave_contract.py`, which runs in CI on every change and passes on 604dc15 and on 0.2.0
(2026-12-22). A change that fails it is a breaking change: fix the code, not the test.

## Errors and warnings

| class | when |
|---|---|
| `PtmlinkError` | the base class; the attribute `hint` says what to do, when there is something to say |
| `InputError` | the sites, the sequences or an option cannot be used |
| `DataError` | the Kinase Library folder or the compact cache is missing or unusable |
| `FetchError` | the download, its digest or the version failed |
| `BundleError` | the output folder cannot be used or written, or a bundle cannot be read |
| `PtmlinkWarning` | (a `UserWarning`) sites not scored, with reasons; library warnings |

The hints use the command-line wording (`--library`, `--out`); in Python read them as `library=`, `out=`.

## Progress

`progress` is called as `progress({"stage": str, "done": int, "total": int | None})` on the calling thread, once before
the first chunk and after every chunk of a stage. The stages `score` reports to Python are `read` (reading the input, one step) and `score` (`done` and `total` count sites, scored in chunks of 4 096); `fetch` reports `index`, `download`, `verify` and `extract` when it downloads (checked on a run with `from_installed`, which reports nothing). An exception raised by the callback, or Ctrl-C, stops the run: the exception is re-raised and no
`manifest.json` is written.

```python
ptmlink.score("sites.csv", "human.fasta", progress=lambda e: print(e["stage"], e["done"], e["total"]))
```

## pyarrow and pandas

The results are `pyarrow` tables with exact types (`uint32` ranks, `float64` scores, nullable strings), written and
read as Snappy-compressed parquet. Use `table.to_pandas()` for a DataFrame and `pyarrow.parquet` for the files. A
`pyarrow` built without Snappy (some distribution packages, for example Debian's) cannot read ptmlink's parquet
files; use the wheel from PyPI. `pyarrow>=14` is the declared lower bound; it was tested with the current release
only.

## Licence

The links derive from the Kinase Library and are CC BY-NC-SA 3.0; the manifest in `table.schema.metadata` and in every
bundle says so. See [Data and licences](data-and-licences.md).
