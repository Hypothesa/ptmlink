# Integration proposals

ptmlink depends on no other ecosystem repository, and none imports it. This page proposes how the ecosystem's tools
could use ptmlink, and what ptmlink needs from them. **Nothing here has been applied.** Each proposal is for the
owner of the repository concerned to accept, change or refuse. ptmlink does not change any other repository (CLAUDE.md,
rule 9).

| proposal | repository | status |
|---|---|---|
| **I-1** `kinase_library` connector calls `ptmlink.score` instead of the `kinase-library` package | ptmweave | not applied; for the owner of ptmweave to accept, change or refuse |
| **I-2** context and the expression gate through ptmlink 0.2 (answers ptmweave's plan point by point) | ptmweave | not applied; written against `feat/v0.2`, to be refreshed at plan task 11.2; for the owner of ptmweave to accept, change or refuse |
| **P-score_kind** a `score_kind` column in ptmweave's edge format, for all its sources | ptmweave | not applied; owner's proposal |
| **P-KinOpt** the v0.2 probability as an optional prior on α | KinOpt | v0.2, not applicable to v0.1 output; not applied |
| **P-phoskintime** carry the licence summary of network manifests into run bundles; report sites on non-canonical isoforms | phoskintime | not applied |
| nothing required | ptmcurve, chronosptm, TFOpt, phoskintime-models, phoskintime-vis | no proposal |

**Networks in the ecosystem are `ptmweave-network/1`.** ptmlink's own inputs are separate: v0.2 also reads STRING native
files and a generic edge list. **The join key everywhere is ptmweave's site id** (`UNIPROTACC-RES-POS-PTM`, for example
`P04637-S-15-phospho`), with readable columns (protein, gene, residue, position, ptm) beside it. Nothing here joins on
gene names.

The ptmweave facts below were read on 2026-12-21 from the local ptmweave checkout (HEAD 95ca44c, committed 2026-12-20):
`src/ptmweave/connectors/kinase_library.py`, `docs/sources/kinase_library.md`, `docs/format.md`,
`src/ptmweave/network.py` (`EDGE_COLUMNS`, `_typed_edges`, `read`, `check`), `schema/network-v1.schema.json`,
`pyproject.toml` and `tests/test_kinase_library.py`. The ptmlink facts are from this repository's `docs/formats.md`, `docs/python.md`,
`docs/method.md`, `docs/benchmarks.md` and `schema/*.json`, as they stand on this branch.

## What ptmweave's `kinase_library` connector does today

The connector is `src/ptmweave/connectors/kinase_library.py` (name `kinase_library`, licence CC BY-NC-SA 3.0, opt-in).
It is read through these functions:

- `_import()` imports the `kinase_library` package, or raises an `ImportError` with the install hint.
- `fetch(cache)` does not use the network. It records the installed package (version, licence, PyPI URL) in
  `kinase_library.json` in the cache folder.
- `window(sequence, position, flank=7)` cuts the 15-mer around a site, padded with `_` past the termini.
- `_kinase_table(kl, resolver)` calls `kl.get_kinome_info(columns=["MATRIX_NAME", "GENE_NAME", "UNIPROT_ID"])` and
  maps each matrix to a UniProt accession with `resolver.protein(UNIPROT_ID)`, falling back to `GENE_NAME`.
- `read(cache, resolver, sites=None, proteins=None, min_percentile=90.0)` does the scoring:
  - each input site on S, T or Y is checked against the canonical sequence and the reasons for refusal are counted;
  - `kl.PhosphoProteomics(data, seq_col="Sequence", pad=False, pp=False, drop_invalid_subs=True, suppress_warnings=True)`
    is built separately for the Ser/Thr and the tyrosine windows;
  - `pps.predict(metric="percentile", kin_type=..., kinases=kl.get_kinase_list(kin_type), values_only=False)` gives one
    `{KINASE}_percentile` column per kinase;
  - a kinase-site pair is kept when its percentile is at least `min_percentile` (default 90);
  - two matrices of one kinase that hit one site are reduced to the higher percentile;
  - the result has the ptmweave edge columns and two extra columns, `source_gene` and `target_gene`.

Its output rows, as the connector writes them today:

| column | value |
|---|---|
| `source_id` | the kinase's UniProt accession |
| `target_id` | the site id, e.g. `P04637-S-15-phospho` |
| `edge_type` | `enzyme->site` |
| `sign` | `1` |
| `score` | the percentile, 0 to 100 |
| `evidence_class` | `predicted` |
| `source_db` | `kinase_library` |
| `db_version` | the installed package version |
| `reference` | `None` |
| `licence` | `CC BY-NC-SA 3.0` |

Rows not used are counted by reason in the manifest (`sources.kinase_library.rows_not_used`), with the reasons listed on
[`docs/sources/kinase_library.md`](https://github.com/bibymaths/ptmweave/blob/main/docs/sources/kinase_library.md).

The connector needs the package installed in a Python 3.10 to 3.13 environment (the package's own requirement), and
ptmweave's `pyproject.toml` declares `requires-python = ">=3.11"`. Those two facts are what I-1 would remove.

## I-1: score with `ptmlink.score` instead of the package

What I-1 asks of ptmweave, as of this version of ptmlink (2026-12-21):

- **Sites on `-1` are refused (ptmlink 0.2.0, owner decision 2026-12-22).** A site on any numbered isoform, `ACC-1`
  included, is an unused row with reason `isoform_not_canonical` (v0.1.0 accepted `-1` and stripped it), because
  UniProt's canonical isoform can carry another number. ptmweave passes only its own canonical ids (ptmweave 0.3.0
  gives `-1` sites no id), so the connector is not affected; the `isoform_not_canonical` mapping below covers it.
  Protein accessions (`ACC-1` as a protein, kinase enzymes, network nodes) are unchanged: `-1` is stripped.
- **Dedupe is done in ptmlink.** `edges.parquet` has one row per (kinase accession, site id); the connector's
  `drop_duplicates` is not needed (the rule and counts are in the manifest, and `ptmlink check` verifies them).
- **`source_db` is `kinase_library`**, the key ptmweave keeps for `sources=`, `min_score=` and `filter(source_db=)`; no
  rewrite. ptmlink's name, version and commit are the manifest's `generator`.
- **`score_kind`** is an extra edge column (`percentile` in v0.1, `probability` in v0.2); see P-score_kind below.
- **Kinases without an accession** keep a null `enzyme_id` in `links.parquet`, have no edge and are counted
  (`counts.edges.not_written.no_enzyme_id`). Resolving them is ptmweave's job (it owns id resolution); nobody joins on
  gene names.
- **The two checks** of the package's `predict` and `get_kinase_list` are reported below: both pass.

### What it changes, and what it does not

- **Removed:** the `kinase-library` import and its pinned dependencies (numpy ~=1.26.4, pandas ~=2.2.3, pyarrow
  ~=18.0.0 and others, per ptmweave's `docs/sources/kinase_library.md`). The scoring runs in ptmlink's Rust core.
  ptmlink's wheels are abi3 for Python 3.11 and newer, 3.14 included, and its runtime dependency is `pyarrow>=14`
  alone (`docs/python.md`). The Python ≤ 3.13 limit goes.
- **Not removed:** the Kinase Library data itself. ptmlink reads the package's `databases/` folder without importing
  the package. `ptmlink.fetch(version="1.8.0")` downloads the sdist from PyPI into the cache (the only network call in
  ptmlink, `src/fetch.rs`), or `from_installed=` points at an installed copy. The licence is unchanged.
- **Speed:** on the same machine and day, `docs/benchmarks.md` and `docs/method.md` give the batch route
  (`PhosphoProteomics.score` and `.percentile`, the route the connector calls) at 10.6 s for 3 951 windows in one
  process, including loading its reference; ptmlink took 0.08 s for the same windows after a one-time cache build of
  2.47 s. That is about two orders of magnitude, not three. The per-site route took 0.39 s per window serially; ptmlink
  took 166 µs per window on one thread, which is about three orders of magnitude, but the connector does not use the
  per-site route. The batch figure compares 4 000 windows in one process with ptmlink's cache already built, and the
  package does more per window (it ranks every matrix, canonical or not) than ptmlink's `top_k` run; see
  `benchmarks/reports/SPEED.md`. The timings are informational and not gated.

### Code sketch (not applied; names are those of `docs/python.md` and the `ptmlink` stub)

```python
# ptmweave/connectors/kinase_library.py  -- PROPOSAL, not applied, not run
import tempfile
import pandas as pd
import ptmlink                                   # pip install ptmlink (pyarrow only)
from ..ids import parse_id

NAME = "kinase_library"
PTMLINK_VERSION_PIN = "1.8.0"                    # the Kinase Library version ptmlink is verified against

# ptmlink's reason codes -> the connector's reason strings (rows not used, counted in the manifest)
REASON = {
    "not_phospho": "site: not a phosphosite", "ptm_unknown": "site: not a phosphosite",
    "residue_not_STY": "site: residue is not S, T or Y",
    "no_sequence": "site: no canonical sequence for its protein", "unknown_protein": "site: no canonical sequence for its protein",
    "residue_mismatch": "site: residue does not match the canonical sequence",
    "position_beyond_sequence": "site: residue does not match the canonical sequence",
    "isoform_not_canonical": "site: not on the canonical isoform",           # a new reason
}

def read(cache, resolver, sites=None, proteins=None, min_percentile=90.0, **options):
    site_ids = [s for s in sites or () if parse_id(s)["kind"] == "site"]
    if not site_ids:
        return _empty({})
    lib = ptmlink.fetch(version=PTMLINK_VERSION_PIN, cache=cache.folder(NAME))["databases"]
    seqs = dict(resolver.sequence_of)            # accession -> canonical sequence
    with tempfile.TemporaryDirectory() as tmp:
        ptmlink.score(pd.DataFrame({"site_id": site_ids}), sequences=seqs, library=lib,
                      min_percentile=min_percentile, parity=True, out=tmp, overwrite=True)
        bundle = ptmlink.read(tmp)
        sites_csv = bundle.sites.to_pandas()     # every input row, used or not, with its reason
        links = bundle.links.to_pandas()
        edges = bundle.edges.to_pandas()         # ptmlink's edge rows: source_db "kinase_library", one per (enzyme, site)
    gene_of_kinase = dict(zip(links["enzyme_id"], links["enzyme_gene"]))
    edges["source_gene"] = edges["source_id"].map(gene_of_kinase)
    edges["target_gene"] = edges["target_id"].map(lambda s: resolver.gene_of.get(parse_id(s)["uniprot"]))
    # ptmlink has already kept the best matrix per (enzyme, site): no dedupe here (the connector's own drop_duplicates goes)
    edges = edges.sort_values(["target_id", "source_id"]).reset_index(drop=True)
    dropped = _reasons(sites_csv)                # count the unused rows by REASON, plus the edges not written
    df = edges
    df.attrs["dropped"] = dropped
    return df
```

Notes on the sketch:

- The `sites` argument can be the ptmweave nodes table (the `entities` shape of `docs/formats.md`): ptmlink reads its
  `kind == site` rows directly. The sketch uses the `site_id` column, which is shorter.
- `ptmlink.fetch` is called inside `read`, so the first call downloads the library. It reuses a complete copy in the cache
  afterwards (`reused` in its return value).
- `_reasons` (not shown) counts `sites_csv` rows with `status == "unused"` by `REASON`, and the kinase rows that have no
  accession by the connector's `kinase: matrix not mapped to UniProt` reason (see below).
- Nothing here has been run. The names were checked against `ptmlink-py/python/ptmlink/__init__.py` and `__init__.pyi`
  (2026-12-21), not against a call.

### Column mapping: ptmlink `edges.parquet` to ptmweave edge rows

ptmlink writes `edges.parquet` with the ten columns of ptmweave's `EDGE_COLUMNS`, in that order, with the same types, and
an eleventh column, `score_kind` (its `schema/edges.schema.json`, and `docs/formats.md`). So the mapping is nearly the
identity:

| ptmweave `EDGE_COLUMNS` | ptmlink writes (v0.1) | connector today | change for I-1 |
|---|---|---|---|
| `source_id` | kinase UniProt accession | same | none |
| `target_id` | site id | same | none |
| `edge_type` | `enzyme->site` | same | none |
| `sign` | `1` (int8) | `1` | none |
| `score` | percentile, float64, 0 to 100, null if none | same | none |
| `evidence_class` | `predicted` | same | none |
| `source_db` | `kinase_library` | `kinase_library` | none. ptmlink writes the data source, the key ptmweave uses for `sources=`, `min_score=` and `filter(source_db=)`; ptmlink's own name, version and commit are the manifest's `generator` |
| `db_version` | Kinase Library version (null if unreadable) | installed package version | none; the version comes from `ptmlink.fetch` |
| `reference` | `doi:10.1038/s41586-022-05575-3;doi:10.1038/s41586-024-07407-y` | `None` | **adopt ptmlink's value**: the same two papers are cited on ptmweave's `docs/sources/kinase_library.md`, and format v1 asks for `doi:` references where the source gives them |
| `licence` | `CC BY-NC-SA 3.0` | same | none |
| `score_kind` (not in `EDGE_COLUMNS`) | `percentile` | none | **ptmweave drops it on read** (see "Does ptmweave tolerate the extra column?"); adopting it for all sources is the proposal P-score_kind |

Columns the connector returns that `EDGE_COLUMNS` does not have:

| column | today | under I-1 |
|---|---|---|
| `source_gene` | the resolver's gene for the accession, else `GENE_NAME` | from `links.enzyme_gene` (ptmlink's symbol from the kinome table); the same value in almost all cases, to check on the real library |
| `target_gene` | `resolver.gene_of` of the site's protein | unchanged: ptmlink does not write a target gene; the adapter takes it from ptmweave's resolver |

Rows: `edges.parquet` has **one row per (`source_id`, `target_id`)**. ptmlink deduplicates: among the links of the pair
(one per matrix of the kinase accession) the highest percentile wins, a tie goes to the higher log2 score, then to the
smaller matrix name; the rule is the manifest's `edges.dedup_rule`, and `counts.edges.{links_with_ids, written,
collapsed}` count it. `ptmlink check` verifies `edges == dedupe(links)`. So the adapter does not re-implement the
connector's `drop_duplicates`. `links.parquet` keeps one row per matrix. A link with no kinase accession or no site id has
no edge and is counted in `counts.edges.not_written` (`no_enzyme_id`, `no_site_id`). Edges are in the order of their
winning link (not sorted by ptmweave's key); ptmweave sorts on read.

### Reasons: from ptmlink's `sites.csv` to the connector's `rows_not_used`

| connector reason (today) | ptmlink `sites.csv` reason (`docs/formats.md`) |
|---|---|
| `site: not a phosphosite` | `not_phospho`, `ptm_unknown` |
| `site: residue is not S, T or Y` | `residue_not_STY` |
| `site: no canonical sequence for its protein` | `no_sequence`, `unknown_protein` |
| `site: residue does not match the canonical sequence` | `residue_mismatch`, `position_beyond_sequence` |
| `site: rejected by kinase_library (invalid substrate)` | `window_invalid_char`, `window_centre_pad`, `window_not_acceptor` (ptmlink refuses these in its encoder; the reason and its wording change) |
| `kinase: matrix not mapped to UniProt (...)` | `counts.edges.not_written` `no_enzyme_id` (see below) |
| none | `isoform_not_canonical`, `position_not_positive`, `position_too_large`, `ptm_missing`, `id_columns_disagree`, and others: new to the connector; each is counted, never dropped |

**Kinase mapping differs.** The connector falls back from `UNIPROT_ID` to `GENE_NAME` through ptmweave's resolver. ptmlink
writes `enzyme_id` from the kinome table and **keeps it null when that table has none; those links are counted, not
dropped** (`links.parquet` has the null `enzyme_id` and the gene in `enzyme_gene`; `counts.edges.not_written.no_enzyme_id`
counts the links without an edge). ptmlink does not fall back to the gene name. **Resolving such a kinase is ptmweave's
job**, because ptmweave owns id resolution: its resolver may map a gene symbol to an accession, and then the adapter can
add the edge. Consumers must not join on gene names; the join key is the accession and the site id. Without a
resolution step the network can lose kinases the connector keeps today. This is a choice for the owner of ptmweave.

### Parity, and its caveat

ptmlink reproduces the batch route of `kinase-library==1.8.0`, the route the connector calls. Results of 2026-12-21 (the
release build; `docs/method.md`, "The parity gate"): 4 000 windows, of which 3 945 were compared; 9 590 994 comparisons
over every matrix with **0 mismatches**; 9 201 175 comparisons through the full pipeline with **0 mismatches**. The gate
has no tolerance.

The caveat is real, and a ptmweave test must not hide it:

- **Half-way cells.** About one cell in ten (106 834 of 1 069 281 end-to-end cells, 9.99 percent) ends in a 5 at the
  fourth decimal, so the package's 3-decimal score is a rounding choice. The package's own batch score there depends on
  the floating-point noise of its BLAS call, so it is not a function of the window. ptmlink equals one evaluation of the
  package in 98.80 percent of those cells.
- **End to end**, against the package: score equal in 99.88 percent of cells, percentile in 99.90 percent, rank by
  percentile in 99.99 percent (`docs/benchmarks.md`).
- **Stored reference file.** The package's stored reference file differs from its own live batch scores in about 2 percent
  of cells, and ptmlink equals that file in 97.99 percent of 563 717 cells. All differing cells are half-way cells, by
  0.001.

What that means for ptmweave: an edge's score can differ by 0.001 from a run of the package, and its percentile and rank
can move with it. An edge whose percentile is close to `min_percentile` can enter or leave the network. ptmweave's tests
should compare with ptmlink's own output and with the package's live batch route, and should not compare bit for bit
with a stored file. Any tolerance in such a test is ptmweave's own to set, and it should be recorded as one.

### The two checks of I-1 (run 2026-12-21)

Both ran in a Python 3.12.10 environment with `kinase-library==1.8.0` (numpy 1.26.4, pandas 2.2.3), on the 3 251
parity windows with `pp = 0` (the connector builds `PhosphoProteomics(..., pp=False)`; of the 4 000 gate windows, 49 are
dropped by the package and 700 are phospho-primed). Only aggregates are reported here: no Kinase Library value is in
this repository. The script is `chk_e.py` in the session scratch folder, not part of the repository, and it calls the
package's public API only.

1. **Does `predict(metric="percentile", values_only=False)` give the values of `.percentile`?** The call is made with
   the connector's keyword arguments: `PhosphoProteomics(data, seq_col="Sequence", pad=False, pp=False,
   drop_invalid_subs=True, suppress_warnings=True)`, then `pps.predict(metric="percentile", kin_type=kin_type,
   kinases=[k.upper() for k in get_kinase_list(kin_type)], values_only=False)`, and the `{KINASE}_percentile` columns
   are compared numerically with `pps.percentile(kin_type=..., kinases=..., values_only=True)` of the same object.
   **Result: 858 912 of 858 912 cells equal** (2 598 Ser/Thr windows x 311 kinases = 807 978, and 653 Tyr windows x 78
   = 50 934), no difference. Against the parity reference of the gate (the package's `.percentile` run on 2026-12-21, in
   another process), 858 902 of 858 912 cells are equal; the 10 that differ are Tyr cells, by 0.01 to 0.06, the
   half-way effect of `docs/method.md` ("Half-way cells") between two runs of the package. In the 1.8.0 source, `predict` fills its
   `{KINASE}_percentile` columns from the object's `{kin_type}_percentiles` table (the table `.percentile` produces); the
   numeric comparison above is what confirms it. So the gate's batch route is the connector's route.
2. **Is `get_kinase_list` ptmlink's canonical set?** `get_kinase_list("ser_thr")` gives 311 names and
   `get_kinase_list("tyrosine")` gives 78 (the connector's call, default `non_canonical=False`). ptmlink's canonical
   matrices come from `ptmlink score` over the real `databases/` folder (the `matrix` column of `links.csv`, 389 links
   for one Ser/Thr and one Tyr window). **Result: equal**, as sets of names, per family (311 and 78), with no name only
   on one side and no case difference. The 15 non-canonical Tyr matrices are in neither list.

Commands (2026-12-21; `$DB` is the package's `databases/` folder of the Python 3.12 environment):

```bash
ptmlink score --sites windows2.csv --library "$DB" --cache "$CACHE" --out out2 --csv --overwrite   # windows2.csv: a column `window`, one Ser/Thr and one Tyr 15-mer
python chk_e.py                         # Python 3.12 env with kinase-library==1.8.0; reads the gate's windows.tsv / scores.tsv
```

### Licence and manifest handling

- **Per edge:** every row keeps `licence = "CC BY-NC-SA 3.0"`. This stays under I-1, as it is today.
- **Network manifest:** ptmlink's `manifest.json` has a `licences` block in the shape of ptmweave's:
  `licences: ["CC BY-NC-SA 3.0"]`, `non_commercial: true`, `no_redistribution: false`, notes, and `inputs`
  (`schema/manifest.schema.json`). The adapter merges it into the network's `licences`: the licence lists are united,
  `non_commercial` and `no_redistribution` are OR-ed with the network's own values. ptmlink sets `no_redistribution`
  to `false` for its own output; ptmweave's owner decides whether to accept that for this source.
- **Source entry:** `sources.kinase_library` keeps its `version`, `licence` and `non_commercial` keys, and adds the
  provenance that ptmlink records: its `generator` (`name`, `version`, `git_commit`), the library's `url`, `sha256` of the sdist
  (`inputs.library.sdist_sha256`), `cache_key`, and `retrieved`, plus `options.parity_library_verified`. Before this is
  done, the adapter must check that `schema/network-v1.schema.json` allows extra keys in a source entry. That file was not
  read for this proposal.
- **A check that ptmlink's manifest says is safe to do:** `ptmlink check <bundle>` (or `ptmlink.check(dir)`) before the
  edges are merged. It verifies every output's sha256 and the sum identities.

### What ptmweave's tests would change

- `tests/test_kinase_library.py` injects a fake `kinase_library` module into `sys.modules` and asserts the fake's calls,
  the reason strings, and the `kinase_library.json` record. Those tests change. The fake-module approach goes; a
  fixture of invented data, as ptmweave already uses, goes through ptmlink's Python API instead.
- New tests: the edge columns against `EDGE_COLUMNS`; the dedupe; the reason mapping above; the kinase fallback
  (if adopted); the licence merge; a `ptmweave check` on a network built from the invented fixture.
- `test_live_score_one_site` (marked `live`, skipped unless `kinase_library` imports) becomes a live test that needs
  `ptmlink` and the network.
- `tests/test_cli.py` lists the connector names, which do not change.
- No Kinase Library value may appear in a ptmweave fixture. ptmlink's own rule is the same (CLAUDE.md, rule 1).

## I-2: context and the expression gate through ptmlink 0.2

**Proposal for ptmweave, not applied.** It answers ptmweave's plan `docs/proposals/ptmlink-context.md` (read 2026-12-22,
"Plan: network context and the expression gate through ptmlink (I-2)") point by point. It is written against ptmlink's
unreleased `feat/v0.2` branch (HEAD at the time of writing: after `cc02cc3`), and every statement below was checked on
2026-12-22 against the code and schemas of that branch and run on the invented fixtures (`tests/fixtures/fake_kl`,
`tests/fixtures/networks/context`), not on real data. **Everything in this section may still change until ptmlink 0.2.0 is
released** (see "What ptmweave must not rely on" at the end). Task 11.2 of ptmlink's plan stays open: this text must be
refreshed with the v0.2 benchmark facts.

ptmweave's connector facts used here were read on 2026-12-22 from `src/ptmweave/connectors/kinase_library.py` (the call
sites of `ptmlink.fetch`, `score`, `check`, `read`) and `docs/proposals/ptmlink-context.md`.

### (a) What the plan assumed, and what the branch has

| ptmweave's plan (2026-12-22) | `feat/v0.2` |
|---|---|
| `ptmlink.score(..., omnipath=<format v1 folder>, rwr=(restart, tol, max_iter))` or `ptmlink.context(bundle, ...)`; `rwr` has no default | correct. `rwr` is a tuple `(restart, tol, max_iter)` **or** a dict with exactly those three keys (stub: `rwr: tuple[float, float, int] \| Mapping[str, float] \| None`). Without `rwr`, a call that gives a network raises `InputError`; `rwr` without a network raises `InputError` |
| context columns `context_omnipath`, `context_omnipath_dc`, null where a protein is not in the network | correct, and the same two columns exist for STRING (`context_string`, `context_string_dc`); the four columns are present whenever any network is given, those of a network that was not given are null on every link |
| "No argument for an expressed-protein list was found in its Python page" | **it exists now** (task 9.1): `ptmlink.score(..., expressed=...)` and `ptmlink score --expressed FILE`. It adds the nullable boolean column `gate` |
| `build(..., context={...})` in ptmweave, no defaults, unknown key an error | ptmweave's own design; ptmlink's side is the dict form of `rwr` above, whose keys are exactly `restart`, `tol`, `max_iter` (a missing or unexpected key is an `InputError`) |

### (b) The answers to the plan's open questions

**Q1: how does the expression list enter?** As an argument of `score`, not as a separate step:

```python
ptmlink.score(sites, sequences=None, library=None, *, ..., expressed=None)
# stub: expressed: str | os.PathLike | Iterable[str] | pyarrow.Array | pyarrow.ChunkedArray | None
```

`expressed` is a path to a file, or the accessions in memory (a list, a set, a generator, a pandas `Series`, a pyarrow
array). The file shape is strict: **one column, named exactly `uniprot`**, as `.csv`, `.tsv`, `.txt` or `.parquet`, of
canonical UniProt accessions. Any other column, another header, an invalid accession (the `InputError` lists the lines
and the reason code), an empty list, or a table with several columns in memory is **refused**, not tolerated. Duplicates
are merged and counted. The gate column is **tri-state**: `true` when the link's `enzyme_id` is in the list, `false` when
it is not, `null` when the link has no kinase accession (counted by reason in the manifest). It is a flag, not a filter: no
link is dropped, and `ptmlink context` keeps the `gate` column of its parent bundle (it takes no expression list).

**Detected phosphosites are not evidence that the kinase is expressed.** The list must be the proteins detected in the
study (a total proteome, or ProteomicsDB's answer for the candidate kinases), never the proteins of the sites table.
ptmlink warns when none of the kinome is in the list. This also fits the plan's note that "a protein with no data is not
the same as one not expressed": ptmlink knows only the list it is given, so ptmweave must put a protein with no data
**out of the list only if it wants `gate = false` for it**; it should record the "no data" proteins in its own manifest, as
planned. ptmlink cannot tell the two cases apart.

**Q2: the whole `protein-protein` layer or another cut?** The **whole `protein-protein` layer** of the licence mode in
use, as the plan says, **not** the built subgraph. A random walk with restart is not local: the probability of reaching
the substrate depends on every path and every degree in the network. On the invented fixture
`tests/fixtures/networks/context/omnipath` (`rwr = (0.3, 1e-9, 10000)`, example values, not defaults), the walk from
`Q0FAK1` and from `Q0FAK2` to `Q0SEQ1` gives `context_omnipath` 0.200549 and 0.200376 on the whole network. On the same
network cut down to those three proteins it gives 0.219531 and 0.232664, so the **ranking of the two kinases flips**. This
was run on 2026-12-22 (`ptmlink.score` on both folders). What ptmlink's reader does with the folder
(`src/context/ptmweave.rs`, checked against ptmweave's `network.py` and `network-v1.schema.json` on 2026-12-21):

- the manifest's `format` must be `ptmweave-network/1`, any other string is refused; `nodes.parquet` and `edges.parquet`
  are read (`nodes.csv`, `edges.csv` when there is no parquet);
- every node row with `kind = protein` and a canonical accession is a node of the graph (a protein with no usable edge is
  an **isolated node**, counted); other node rows are counted (`node_not_protein`, `node_id_<code>`, `node_duplicate`);
- only edge rows whose `edge_type` is `protein-protein` are used. **Edges of any other type are counted and skipped**
  (`edge_type:enzyme->site`, `edge_type:tf->gene`, ...), so ptmweave may pass a folder that has them (the kinase-library
  edges of the same network are never read as context);
- the graph is **undirected** (ptmweave stores a `protein-protein` pair once, in one direction);
- the **weight** is the edge's `score` when it is in (0, 1], 1 when there is no score or it is above 1 (counted as
  `adjusted`, because ptmweave's scores are on each source's own scale), and an edge with a non-positive or non-numeric
  score is skipped (`bad_weight`);
- a pair given several times (both directions, or two sources) is **merged keeping the largest weight** (`duplicates_merged`);
- a **self-loop** is skipped and counted (`self_loop`); an endpoint that is not a node, is not a protein node, or is not a
  canonical accession (a site id, for example) is skipped and counted with its reason;
- nothing is dropped silently: `context.networks.omnipath.graph` has `rows_read`, `edges`, `nodes`, `isolated_nodes`,
  `duplicates_merged`, `skipped`, `adjusted`, `node_rows_read` and `node_skipped` (the last three as reason counts).

**Q3: format 2, or a bundle beside the network?** The owner's decision, not ptmlink's. ptmlink needs **nothing** from
format v1 beyond what it reads today and changes nothing in it (see (d)).

### (c) The call

```python
import ptmlink

links = ptmlink.score(
    sites, sequences=sequences, library=library,          # as in I-1
    omnipath=network_folder,                              # the whole protein-protein layer, a ptmweave-network/1 folder
    rwr={"restart": R, "tol": TOL, "max_iter": N},        # or (R, TOL, N): NO default, see below
    expressed=detected,                                   # optional: a path to a one-column `uniprot` file, or accessions
    out=out,
)
ctx = ptmlink.context(bundle, omnipath=network_folder, rwr=(R, TOL, N), out=out_ctx)   # on a bundle written without context
```

`score(..., string_links=, string_aliases=, string_threshold=)` adds STRING (its two native v12 files, both needed, and a
threshold; **no default**; ptmlink never downloads a network). `context(bundle, ...)` takes the same network and `rwr`
arguments, needs at least one network, and writes a **new** bundle to `out` (a temporary folder when not given); the
parent is not changed, and the new manifest's `context.parent` records the parent's manifest sha256, `created`, `generator`
and every output file with its sha256.

**Run for real (2026-12-22, scratch venv, the extension built from `feat/v0.2`, invented fixtures; the `rwr` values are
examples, not defaults):**

```python
import tempfile
from pathlib import Path
import pandas as pd
import ptmlink

FX = Path("tests/fixtures")
sites = pd.DataFrame({"site_id": ["Q0SEQ1-T-3-phospho", "Q0SEQ1-S-13-phospho", "Q0SEQ2-S-16-phospho"]})
seqs = {"Q0SEQ1": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT", "Q0SEQ2": "ACDEFGHIKLMNPQRSTVWY"}
lib = ptmlink.fetch(from_installed=FX / "fake_kl", cache=Path(tempfile.mkdtemp()))["databases"]
out = Path(tempfile.mkdtemp()) / "ptmlink"
links = ptmlink.score(sites, sequences=seqs, library=lib, omnipath=FX / "networks/context/omnipath",
                      rwr={"restart": 0.3, "tol": 1e-9, "max_iter": 10000},
                      expressed=["Q0FAK1", "Q0FAK3", "Q0FAK5", "Q0OTH1"], out=out)
```

gave the columns `site_id, enzyme_id, enzyme_gene, matrix, kin_type, log2_score, percentile, rank_percentile, rank_score,
input_row, context_omnipath, context_omnipath_dc, context_string, context_string_dc, gate`, with, for the first link of
`Q0SEQ1-T-3-phospho`, `enzyme_id = Q0FAK1`, `percentile = 99.5`, `context_omnipath = 0.200549`, `context_omnipath_dc =
0.755008`, `gate = True` (Q0FAK2: `gate = False`, since it is not in the list). `ptmlink.check(out).ok` was `True`, and
`ptmlink.context(base, omnipath=..., rwr=(0.3, 1e-9, 10000), out=...)` on a bundle written without context gave the same
columns without `gate`, with `context.parent` set. Errors, as run: a network without `rwr` gives `InputError: a network
was given but not the random-walk parameters; there is no default ...`; `rwr` without a network gives `InputError: random-walk
parameters given, but no network`; `expressed=["not-an-acc"]` gives `InputError: ... line 2 `not-an-acc` (not_accession)`.

**Defaults.** *No default exists for `restart`, `tol`, `max_iter` or the STRING threshold until the v0.2 benchmark (plan
task 10.2) chooses them on its training folds.* They will be published in the v0.2 release notes together with the fold
records they were chosen on (CLAUDE.md rule 5: no tuning on test data); ptmlink 0.2.0 ships them only if that run has been
made and its choice recorded, and says so in the release notes if not. ptmweave's own defaults, if it wants any, **must come
from those folds only**. **Until then the user must pass them**, and ptmweave must not invent a default (a value that looks
reasonable is still a tuning choice). The example values above are for the fixture only. This text is not changed by the
choice: when task 10.2 has run, task 11.2 refreshes this paragraph with the values and their folds.

**Two cautions for a calibration built from a ptmweave network.** (1) *The context can encode the label.* If the curated
pairs for `ptmlink calibrate` are selected from ptmweave's own edges (`evidence_class = curated`) and the context network is
the same ptmweave network's `protein-protein` layer, a positive pair tends to have a direct edge in the graph that computes
its context, so the context feature is partly the label and held-out AUROC/AUPRC are not clean estimates. `ptmlink calibrate
--mask-curated held-out|all` (opt-in, needs the network folder again) removes that direct edge while evaluating (and, for
`all`, fitting); without it a calibration says so in `mask.label_leakage`. See `docs/method.md`. (2) *The context is
heavy-tailed* (a probability over many decades; the degree-corrected value is unbounded for hubs); a log-transformed variant
is a candidate for the benchmark, not implemented.

### (d) The outputs

- **Link columns** (`links.parquet`, schema `schema/links.schema.json`, format stays `ptmlink-links/1`): `context_omnipath`
  and `context_omnipath_dc` (the random-walk probability from the kinase to the site's protein, and the same divided by the
  protein's stationary probability), and `context_string` and `context_string_dc` (null on every link when STRING was
  not given). **Null means the kinase or the protein is not a node of the network** (or the kinase or site has no
  accession); it is **never zero**. A real `0.0` is a computed value: the kinase is a node but the protein cannot be
  reached from it (another connected component; `Q0FAK3` in the fixture above has `context_omnipath = 0.0`, and its
  degree-corrected value is `0.0`). The two cases must not be merged by ptmweave. The `gate` column is the last column
  when an expression list was given.
- **Manifest `context` block** (`schema/manifest.schema.json`, `context`; present exactly when there is network
  context): `rwr` (`restart`, `tol`, `max_iter`), `degree_correction` (in words), `parent` (null, or set by `ptmlink
  context`: `manifest_sha256`, `created`, `generator`, `outputs[file, rows, bytes, sha256]`) and `networks.omnipath` /
  `networks.string` (null when not given). Each network records: `kind`, `format`, `source_version`, `files`
  (`role`, `file`, `sha256`), `licence`, `licence_url`, `licences_block`, `changes`, `parameters`, `weights`, `threshold`,
  `credit`, `graph` (the fields in (b)), `mapping` (STRING only), `rwr` (`kinases_walked`, `not_converged`) and `counts`:
  `kinases` (`distinct`, `present`, `missing`, `invalid_accession`, `without_accession`), `substrates` (`distinct`,
  `present`, `missing`), `links`, `links_null_context`, `links_null_context_dc`, `null_by_reason`
  (`no_enzyme_id`, `enzyme_id_not_accession`, `kinase_not_in_network`, `no_substrate_accession`,
  `substrate_not_in_network`), `dc_null_substrate_isolated` and `links_non_converged_source`. The identities between them
  are verified by `ptmlink check`. A walk that stopped at `max_iter` before reaching `tol` is counted, not hidden.
- **Manifest `gate` block** (present exactly when there is an expression list): `rule` and `note` (fixed text),
  `expressed` (`file`, `sha256`, `rows_read`, `accessions`, `duplicates`, `invalid`), `links` (`true`, `false`, `null`,
  `null_by_reason`) and `kinases` (`in_kinome`, `detected`, `not_detected`, `without_accession`, `invalid_accession`).
- **`edges.parquet` is not changed by context or by the gate.** Run on 2026-12-22 with both: its columns stayed the ten of
  `EDGE_COLUMNS` plus `score_kind`, and `score_kind` stayed `percentile`. `score` is the percentile. In ptmlink's design
  (spec sections 5.4 and 6) a calibrated probability, when a calibration is applied, would be written to `score` with
  `score_kind = "probability"` (the schema already allows the value), and only when a calibration is given. **Since task 9.3
  (`ptmlink score --calibration`) a run with a calibration does write it**: the edge `score` is then the probability of
  the winning link (the highest probability of the (enzyme, site) pair), `score_kind` is `probability` and the manifest
  has a `calibration` block; the links table gets a `probability` column. A ptmweave that filters on `score` must read
  `score_kind` (P-score_kind): the two scales differ.
- **The plan's bundle beside the network (`<network>/ptmlink/`) fits.** The folder holds `links.parquet`, `edges.parquet`,
  `sites.csv` and `manifest.json`; the manifest has `generator` (name, version, git commit), `inputs` with the sha256 of
  every input file, `outputs` with the sha256 of every output, `context.networks.*.files` with the sha256 of the network
  files read, and, for a bundle made by `ptmlink context`, `context.parent`. The sha256 of `manifest.json` is the value the plan
  records in `sources.kinase_library`; `ptmlink.read(folder).manifest` gives the same content as the file.
  ptmlink's own `check` (`ptmlink.check(folder)`) should be run first, as the connector does for I-1.

### (e) Licences

- `context.networks.omnipath.licences_block` is the network's own `licences` block **copied unchanged** (ptmweave's
  `licences`, `non_commercial`, `no_redistribution`, `notes`); in the code it is carried as `licences_json`. The bundle's
  top-level `licences` block merges it (`licences`, `non_commercial`) and sets **`no_redistribution` to true when the
  network says so**; `ptmlink check` verifies that. A ptmweave network in a mode with a no-redistribution resource gives a
  bundle that carries the same flag, which ptmweave should treat as it treats its own.
- **STRING is CC BY 4.0**: credit and an indication of changes. ptmlink states both in the manifest
  (`context.networks.string.licence`, `licence_url`, `credit`, `changes`). The credit text as written on the fixture run
  begins "Contains data from STRING (protein-protein links, v12.0; https://string-db.org), used under CC BY 4.0. Changes
  made by ptmlink: thresholded ...", and `changes` lists the threshold, the weight rule, the undirected merge, the mapping
  to UniProt and the use as random-walk features. ptmweave carries the credit into its own licence block if it publishes
  a network derived from the bundle.
- The Kinase Library licence (CC BY-NC-SA 3.0) is unchanged and applies to `links`, `edges` and `sites`. The context
  columns alone are derived from the network, not from the Kinase Library, but they sit in the same file, so the file as a
  whole carries the Kinase Library licence.

### (f) What ptmlink needs from ptmweave

Nothing from format v1 changes (see Q3). ptmlink reads `manifest.json`, `nodes` and `edges` as they are. ptmweave passes
the folder; ptmlink never writes into it.

### (g) The contract

- **The join key is the site id** (`UNIPROTACC-RES-POS-PTM`) for sites and the UniProt accession for proteins and kinases.
  Nobody joins on gene names. A kinase with no accession has a null `enzyme_id`, a null context and a null gate, counted
  in the manifest.
- **Inputs are strict**: the expression file has one column `uniprot`; the network folder is `ptmweave-network/1`; a
  malformed input is an error with the lines, never a silent repair.
- **Nothing is dropped silently**: every row, node, id or link not used is counted with its reason in the manifest.

### (h) What ptmweave must not rely on until ptmlink 0.2.0 is released

- Everything about context and the gate in this section is on `feat/v0.2` and **may still change**: argument names,
  column names, the manifest blocks, the error texts, and the fields of the `context` and `gate` blocks. Do not code against
  it until 0.2.0 is released and this section is refreshed (plan task 11.2).
- No default for `rwr` (or the STRING threshold) exists; the folds' values come with the v0.2 release notes.
- `score_kind = "probability"` is not written by any run yet.
- What **is** frozen: the v0.1.0 Python API that ptmweave 0.2.0 uses (built against commit 604dc15). For 0.1.x it does not
  change, and later versions may only add keyword arguments, columns and manifest keys (`docs/python.md`, "API
  stability"). The guard is `ptmlink-py/tests/test_ptmweave_contract.py`, which passes on 604dc15 and on `feat/v0.2`
  (run 2026-12-22). The v0.2 additions above are additive and do not touch it.

## P-score_kind: a `score_kind` column for all of ptmweave's sources

**Proposal for ptmweave (not applied).** `score` means different things in ptmweave's sources: a percentile (0 to 100)
from `kinase_library` in ptmlink v0.1, a calibrated probability (0 to 1) from ptmlink v0.2, other scales elsewhere.
`filter(min_score=...)` compares them on one scale. Adding a string column `score_kind` to format v1 edges, for every
source, with a small enumeration (ptmlink uses `percentile` and `probability`; other sources need their own values),
makes the unit explicit. The values for the other sources are for ptmweave's owner to name; ptmlink only knows its own.

### Does ptmweave tolerate the extra column? (checked 2026-12-21)

ptmlink v0.1 writes `score_kind` as an eleventh column. Tried against ptmweave (HEAD 95ca44c, used read-only through
`PYTHONPATH=src`, in a scratch Python 3.12 virtualenv with pandas, pyarrow, jsonschema, networkx, platformdirs and
requests; ptmweave was not installed into the checkout or changed). A network folder was built from a ptmlink bundle of
the invented fixtures (its `edges.parquet` as written, a `nodes.parquet` of its endpoints, a minimal manifest) and
checked with `ptmweave.network.check`:

- **`check` returns no problem, with or without the column**, and `read` returns the edges **without `score_kind`**:
  `network.py` `_typed_edges` does `edges.reindex(columns=EDGE_COLUMNS)`, so an extra column is **dropped silently on
  read** (the information is lost, not refused).
- **The schema itself does not tolerate it.** `schema/network-v1.schema.json` has `"additionalProperties": false` on the
  `edge` definition; validating an edge row that has `score_kind` directly against that definition fails with
  "Additional properties are not allowed ('score_kind' was unexpected)". `check` passes only because `read` has already
  removed the column.

So, today, ptmweave tolerates the column only by discarding it. A `score_kind` that survives a merge needs ptmweave to add
it to `EDGE_COLUMNS`, `_typed_edges` and the edge definition of the schema, for all sources (this proposal). Until then,
the I-1 adapter should either keep the column itself or drop it knowingly, and `min_score` on a mixed network compares
percentiles with probabilities.

## P-KinOpt: the v0.2 probability as a prior on α (v0.2, not applicable to v0.1 output)

**Proposal for KinOpt, optional, not applied.** This needs ptmlink v0.2's calibrated probability (`score_kind =
probability`). A v0.1 bundle has only motif percentiles, which are not probabilities; it is not an input for this.

What KinOpt's docs say (read 2026-12-21 from `/home/abhinav/Documents/KinOpt`, commit 60cf063, files
`docs/Documentation/kinopt/README.md` and `docs/Documentation/configuration.md`): for each phosphosite *i* in `input2`
with kinases *k*, the prediction is P_i(t) = phi(sum_k alpha_ik a_k(t)), with 0 <= alpha_ik <= 1 and sum_k alpha_ik = 1 per
site. `input2` (`GeneID`, `Psite`, `Kinase` as `{KIN1,KIN2}`) lists which kinases may act on a site; alpha has one value
per (site, kinase) pair of that list and is fitted by SLSQP with a multistart from `start_seed` (default 20260115), so
the starting values of alpha are random. A prior could be supplied in two ways, both for KinOpt's owner to weigh:

1. **Starting values:** start alpha_ik at the probability of the (kinase, site) edge, normalised to sum to 1 over the
   kinases of the site, instead of at random values. It changes where the multistart begins, not the objective.
2. **A penalty or a posterior-style term** pulling alpha toward the normalised probabilities, with a weight in the
   configuration. It changes the objective, so it needs a decision and a documented default chosen on training folds.

Joining: KinOpt's `input2` names sites by gene and phosphosite (`GeneID`, `Psite`), while ptmlink's edges are keyed by
UniProt accession and ptmweave's site id. The join must go through ptmweave's site id, never through gene names; that
mapping is outside ptmlink.

## P-phoskintime: licence summary in run bundles, and sites on non-canonical isoforms

**Proposal for phoskintime, not applied.** Read 2026-12-21 from `/home/abhinav/Documents/phoskintime` (commit c4f89ef):
`phoskintime/study/ptmweave.py`, `docs/Documentation/bundle.md` and `contracts/phoskintime/1.3/manifest.schema.json`.

- **Licence summary.** The study adapter reads a `ptmweave-network/1` folder and already keeps the manifest's licence
  summary in its record (`network_provenance`, with the sha256 of every file). The run bundle's manifest (schema 1.3)
  has no licence field of its own: the only place for it is the free-form `provenance` table copied from the run's
  `config.toml` (for example a licence id and the attribution), and `warnings`. Proposal: carry the network manifest's
  `licences` block (`licences`, `non_commercial`, `no_redistribution`, `notes`) into the run bundle, as a manifest field
  or under `provenance`, so that a bundle built from a CC BY-NC-SA 3.0 network says so. A network from ptmlink states it
  in `manifest.json` `licences` and on every edge (`licence`).
- **Sites on non-canonical isoforms.** ptmlink refuses a site whose position is not on the canonical isoform, `-1`
  included since 0.2.0 (`isoform_not_canonical` in `sites.csv`, counted, never moved). phoskintime's docs (`docs/Documentation/*.md`,
  `DATA_SCHEMA.md`) do not mention isoforms. Proposal: when a study's sites carry an isoform accession (`P04637-2`),
  report them (a count and the list, as the study record reports `unmatched`) instead of matching them to the canonical
  entry or dropping them silently.

## P-curated-resources: the OmniPath resource of each curated edge, for the calibration's pairs

**Proposal for ptmweave, not applied.** Read 2026-12-22 from `/home/abhinav/Documents/ptmweave`
(`docs/sources/omnipath.md`, `docs/sources/kinet.md`, `src/ptmweave/connectors/omnipath.py`): an OmniPath edge has
`source_db` = `omnipath`; the names of the resources behind it are in the connector's `resources` column, which is not
one of the ten columns of format v1. `ptmlink calibrate` takes the curated pairs as edges restricted to
`source_id, target_id, evidence_class, source_db, reference` (and an optional `licence`), so the owner's choice of which
resources go into the published calibration (`benchmarks/reports/CURATED_SOURCES.md`) cannot be applied per resource
from a ptmweave network folder. Proposal: ptmweave offers a way to write the resource names of a curated edge (for
example in `source_db` as the OmniPath resource, or a separate table), and says in its documentation that its `curated`
class includes text-mining resources (the ProtMapper family) and KEA.

## Other repositories

Nothing else is required of them. ptmlink depends on none of them and none imports it. They share identifiers and file
formats only (`docs/formats.md`). If a repository wants a change later, it will be proposed here first.

## Public-data note

This page contains no Kinase Library data or derived values: the figures are aggregates already published in
`docs/method.md` and `docs/benchmarks.md`, and the column names are ptmweave's and ptmlink's.
