# Integration proposals

ptmlink depends on no other ecosystem repository, and none imports it. This page proposes how the ecosystem's tools
could use ptmlink, and what ptmlink needs from them. **Every proposal here is proposal only; not applied by ptmlink; for
the owner of that repository to accept, change or refuse.** ptmlink does not change any other repository (CLAUDE.md,
rule 9). One proposal, I-1, has since been applied by ptmweave's owner (ptmweave's own records say so); this page says
where its text and ptmweave's connector differ.

| proposal | repository | status |
|---|---|---|
| **I-1** `kinase_library` connector calls `ptmlink.score` instead of the `kinase-library` package | ptmweave | proposal only; for the owner of ptmweave. ptmweave's `docs/INTEGRATION.md` and its connector at `main` (0.3.0) record it as applied on 2026-12-21; ptmlink did not apply or review that change, and refreshed the text below against it on 2026-12-22 |
| **I-2** context and the expression gate through ptmlink 0.2 (answers ptmweave's plan point by point) | ptmweave | proposal only; not applied; refreshed 2026-12-22 against `feat/v0.2` (HEAD 7917487), ptmweave 0.3.0 and the v0.2 benchmark; for the owner of ptmweave. Question 3 (a bundle beside the network, or format 2) is decided: format 2, released in ptmweave 0.4.0 (its issue #15; see Q3 below) |
| **P-score_kind** a `score_kind` column in ptmweave's edge format, for all its sources | ptmweave | proposal only; superseded in part: ptmweave 0.3.0 keeps `score_kind` per source in the manifest and format v1 stays closed; for the owner of ptmweave |
| **P-curated-resources** the OmniPath resource names of each curated edge, for the calibration's pairs | ptmweave | superseded: ptmweave 0.4.0 writes them in an opt-in `edge_resources.parquet` beside the network, format 1 unchanged (its issue #16; ptmlink issue #10); nothing left to propose |
| **P-KinOpt** the v0.2 probability as an optional prior on α | KinOpt | proposal only; not applied; v0.2 (not applicable to v0.1 output); for the owner of KinOpt |
| **P-phoskintime** carry the licence summary of network manifests into run bundles; report sites on non-canonical isoforms | phoskintime | proposal only; not applied; the isoform half is largely overtaken by phoskintime's own rules (see below); for the owner of phoskintime |
| nothing required | ptmcurve, chronosptm, TFOpt, phoskintime-models, phoskintime-vis | no proposal |

**Networks in the ecosystem are `ptmweave-network/1`.** ptmlink's own inputs are separate: v0.2 also reads STRING native
files and a generic edge list. **The join key everywhere is ptmweave's site id** (`UNIPROTACC-RES-POS-PTM`, for example
`P04637-S-15-phospho`), with readable columns (protein, gene, residue, position, ptm) beside it. **Nobody joins on gene
names.** Inputs are strict: a malformed file is an error, never a silent repair.

The ptmweave facts in the I-1 sections were first read on 2026-12-21 from the local ptmweave checkout (HEAD 95ca44c):
`src/ptmweave/connectors/kinase_library.py`, `docs/sources/kinase_library.md`, `docs/format.md`,
`src/ptmweave/network.py` (`EDGE_COLUMNS`, `_typed_edges`, `read`, `check`), `schema/network-v1.schema.json`,
`pyproject.toml` and `tests/test_kinase_library.py`; the connector, `docs/format.md`, `docs/INTEGRATION.md` and
`docs/proposals/` were read again on 2026-12-22 at `main` 67c08e4 (release 0.3.0), and where they differ the later reading
is used. The ptmlink facts are from this repository's `docs/formats.md`, `docs/python.md`, `docs/method.md`,
`docs/benchmarks.md`, `schema/*.json` and `benchmarks/reports/BENCHMARK_v0.2.md`, as they stood on `feat/v0.2` when ptmlink 0.2.0 was prepared (the branch is merged and deleted; they are on `main`).

## What ptmweave's `kinase_library` connector did before I-1

This section describes the connector as it was on 2026-12-21, before ptmweave applied I-1 (ptmweave 0.2.0). It now calls
ptmlink; see "I-1" below for what ptmweave 0.3.0 does.

The connector was `src/ptmweave/connectors/kinase_library.py` (name `kinase_library`, licence CC BY-NC-SA 3.0, opt-in).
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

**Proposal only; for the owner of ptmweave.** ptmweave's records (its `docs/INTEGRATION.md`, and the connector at `main`,
release 0.3.0, read 2026-12-22) say that I-1 was applied on 2026-12-21. ptmlink did not apply it. The text below is the
proposal as written, refreshed on 2026-12-22. Where the connector at `main` does something else, the next list says so:

- It does not pass `parity=` (the default is `True`; the sketch below no longer passes it), passes `cache=` and
  `min_percentile=` to `score`, and runs `ptmlink.check` on the bundle before it reads it, as proposed.
- It checks the edges strictly (`_checked`): the ten format v1 columns plus `score_kind`, `source_db = kinase_library`, one
  edge per (kinase, site), `score_kind` only `percentile`; anything else is a `ValueError`. It returns the ten columns.
- It resolves a kinase that ptmlink gives no accession by gene name **inside ptmweave, with its own resolver** (ptmlink did
  not do this and its output still has a null `enzyme_id` there), and counts the kinases it cannot resolve.
- It builds `reference` from the manifest's `citations` and `db_version` from the manifest's `inputs.library.version`.
- It records ptmlink's version and commit, the Kinase Library sha256 and `parity_library_verified` as provenance.
- It maps ptmlink's reason `isoform_not_canonical` to "site: not on the canonical isoform", as proposed.

What I-1 asked of ptmweave, as of this version of ptmlink:

- **Sites on `-1` are refused (ptmlink 0.2.0, commit d5fbff5, owner decision 2026-12-22).** A site `ACC-1-RES-POS-PTM` is
  an unused row with reason `isoform_not_canonical` (v0.1.0 accepted `-1` and stripped it), because UniProt's canonical
  isoform can carry another number (ptmweave W-4; run 2026-12-22 on an invented id). A site id on `-2` or higher is refused
  too: with reason `site_format` up to ptmlink 0.2.1, and with `isoform_not_canonical` from 0.3.0 (checked
  2026-12-24); ptmweave's connector already maps that code. ptmweave passes only its own canonical ids
  (ptmweave 0.3.0 gives `-1` sites no id), so the connector is not affected.
  Protein accessions (`ACC-1` as a protein, kinase enzymes, network nodes) are unchanged: `-1` is stripped.
- **Dedupe is done in ptmlink.** `edges.parquet` has one row per (kinase accession, site id); the connector's
  `drop_duplicates` is not needed (the rule and counts are in the manifest, and `ptmlink check` verifies them).
- **`source_db` is `kinase_library`**, the key ptmweave keeps for `sources=`, `min_score=` and `filter(source_db=)`; no
  rewrite. ptmlink's name, version and commit are the manifest's `generator`.
- **`score_kind`** is an extra edge column: `percentile` without a calibration, `probability` only with `score --calibration` (v0.2); ptmweave 0.3.0 keeps it per source in its manifest and refuses `probability` edges (see I-2, (d), and P-score_kind below).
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
    lib = ptmlink.fetch(version=PTMLINK_VERSION_PIN, cache=cache.folder(NAME))["databases"]   # the only network call
    seqs = dict(resolver.sequence_of)            # accession -> canonical sequence
    with tempfile.TemporaryDirectory() as tmp:
        ptmlink.score(pd.DataFrame({"site_id": site_ids}), sequences=seqs, library=lib,
                      min_percentile=min_percentile, out=tmp, overwrite=True, cache=cache.folder(NAME))
        report = ptmlink.check(tmp)              # verifies every sha256 and the sum identities
        if not report.ok:
            raise ValueError("; ".join(f.message for f in report.findings[:5]))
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
- The `score`, `check` and `read` calls of the sketch were run on 2026-12-22 on the invented fixtures (`tests/fixtures/fake_kl`
  through `ptmlink.fetch(from_installed=...)`, five invented site ids, `min_percentile=90.0`, an extension built from
  `feat/v0.2`): `check(...).ok` was `True`, `edges` had the ten format v1 columns plus `score_kind`, every `score_kind`
  was `percentile`, every `source_db` was `kinase_library`, and `sites` listed the two unusable ids with their reasons. The
  download inside `ptmlink.fetch(version=...)` was **not** run here (it is the only network call of ptmlink and needs
  about 70 MB); the sketch is not code from ptmweave.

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
resolution step the network can lose kinases the connector kept before. ptmweave's connector at `main` resolves them
this way, inside ptmweave (see the list at the top of I-1).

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

The proposal was: keep the licence on every edge, merge ptmlink's `licences` block into the network's, add ptmlink's
provenance to `sources.kinase_library`, and run `ptmlink check` before the edges are merged. ptmweave has since built its
connector. What it does, checked 2026-12-24 in the local ptmweave checkout (`main` 89064d3, release 0.3.1; files
`src/ptmweave/connectors/kinase_library.py`, `src/ptmweave/build.py`, `src/ptmweave/sources.toml`,
`schema/network-v1.schema.json`; read, not run):

- **Per edge:** ptmlink's rows keep their `licence` (`CC BY-NC-SA 3.0`); the rows ptmweave adds for kinases it resolves
  by gene name get the same text from its source registry.
- **Network manifest:** the connector does not read ptmlink's `licences` block. `build.py` (`licence_summary`) makes the
  network's `licences` from each source's own entry; for `kinase_library` the flags come from `sources.toml`
  (`non_commercial = true`, `redistribution = "share-alike"`, so no `no_redistribution`), which agrees with what ptmlink
  writes.
- **Source entry:** `sources.kinase_library` gets `ptmlink_version`, `ptmlink_commit`, `kinase_library_sha256` and
  `parity_library_verified` (the connector's `provenance`). The source definition of `schema/network-v1.schema.json` does
  not forbid other keys. ptmlink's library `url`, `cache_key` and `retrieved` are not among the copied fields.
- **`ptmlink check`:** the connector runs `ptmlink.check` on the bundle and refuses one that does not pass, before it
  reads the edges.

### What ptmweave's tests would change

This list is the proposal as written. ptmweave has since rewritten `tests/test_kinase_library.py` against ptmlink (read
2026-12-24 at `main` 89064d3, not run here), so it is history, not a request.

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

**Proposal only; not applied; for the owner of ptmweave.** It answers ptmweave's plan `docs/proposals/ptmlink-context.md`
(read again 2026-12-22 at ptmweave `main` 67c08e4, release 0.3.0) point by point. It is written against ptmlink's
`feat/v0.2` branch before ptmlink 0.2.0 was released (HEAD 7917487). Every API statement below was run on 2026-12-22 against an extension built
from that tree, on the invented fixtures (`tests/fixtures/fake_kl`, `tests/fixtures/networks/context`,
`tests/fixtures/calibration`), not on real data. The benchmark facts come from `benchmarks/reports/BENCHMARK_v0.2.md` and
are copied from it. ptmlink 0.2.0 has since been released (2026-12-22), and 0.2.1 after it; see "What ptmweave must not
rely on" at the end. As of ptmweave 0.3.1 (`main` 89064d3, read 2026-12-24) its connector passes no network, expression
list or calibration to `ptmlink.score`, so I-2 is not built.

ptmweave's side, as read on 2026-12-22: the connector `src/ptmweave/connectors/kinase_library.py` at `main` (the call sites
of `ptmlink.fetch`, `score`, `check`, `read`), the plan above, `docs/format.md` ("format at 1. Changing or removing a
column needs format 2") and `docs/INTEGRATION.md`. The ecosystem contract points (`phoskintime/docs/ecosystem/CONTRACTS.md`
sections 1 and 5, and the ecosystem log up to the ptmlink note at d5fbff5) were read the same day.

### (a) What the plan assumed, and what the branch has

| ptmweave's plan | `feat/v0.2` (run 2026-12-22) |
|---|---|
| `ptmlink.score(..., omnipath=<format v1 folder>, rwr=(restart, tol, max_iter))` or `ptmlink.context(bundle, ...)`; `rwr` has no default | correct. The stub is `rwr: tuple[float, float, int] \| Mapping[str, float] \| None`: a tuple `(restart, tol, max_iter)` **or** a dict with exactly the keys `restart`, `tol`, `max_iter`. The two forms gave identical `context_omnipath` values. Without `rwr`, a call that gives a network raises `InputError` ("there is no default for the restart probability, the tolerance ..."); `rwr` without a network raises `InputError` ("random-walk parameters given, but no network"); a dict with a missing or unexpected key raises `InputError` ("a dict needs the keys restart, tol and max_iter") |
| context columns `context_omnipath`, `context_omnipath_dc`, null where a protein is not in the network | correct. The same two columns exist for STRING (`context_string`, `context_string_dc`). The four columns are all present whenever any network is given; those of a network that was not given are null on every link |
| "No argument for an expressed-protein list was found in its Python page" | **it exists**: `ptmlink.score(..., expressed=...)` and `ptmlink score --expressed FILE`. It adds the nullable boolean column `gate` |
| `build(..., context={...})` in ptmweave, no defaults, unknown key an error | ptmweave's own design. ptmlink's side is the dict form of `rwr`, whose keys are exactly `restart`, `tol`, `max_iter` |

### (b) The answers to the plan's three open questions

**Q1 (answered by ptmlink): how does the expression list enter?** As an argument of `score`, not as a separate step:

```python
ptmlink.score(sites, sequences=None, library=None, *, ..., expressed=None)
# stub: expressed: str | os.PathLike | Iterable[str] | pyarrow.Array | pyarrow.ChunkedArray | None
```

`expressed` is a path to a file, or the accessions in memory (a list, a set, a generator, a pandas `Series`, a pyarrow
array). The file shape is strict: **one column, named exactly `uniprot`**, as `.csv`, `.tsv`, `.txt` or `.parquet`, of
canonical UniProt accessions. Any other column, another header, an invalid accession (the `InputError` lists the lines and
the reason code: run with `["not-an-acc"]`, it names "line 2 `not-an-acc` (not_accession)"), an empty list, or a table with
several columns in memory is **refused**, not tolerated. Duplicates are merged and counted. A file with the header
`uniprot` was accepted by `score(expressed=path)`. The `gate` column is **tri-state**: `true` when the link's `enzyme_id`
is in the list, `false` when it is not, `null` when the link has no kinase accession (counted by reason in the manifest).
It is a flag, not a filter: no link is dropped, and `ptmlink context` keeps the `gate` column of its parent bundle (it takes
no expression list).

**Detected phosphosites are not evidence that the kinase is expressed.** The list must be the proteins detected in the
study (a total proteome, or ProteomicsDB's answer for the candidate kinases), never the proteins of the sites table.
ptmlink warns when none of the kinome is in the list. About the plan's note that "a protein with no data is not the same as
one not expressed": ptmlink knows only the list it is given and cannot tell the two cases apart. ptmweave puts a protein
with no data **out of the list only if it wants `gate = false` for it**, and records the "no data" proteins in its own
manifest, as planned.

**The expression gate was not benchmarked.** Arm A5 was not run, because no defensible public expression list exists in
the benchmark's setting (the report says so); nothing in the benchmark supports a default or an effect size for the gate.

**Q2 (answered by ptmlink): the whole `protein-protein` layer or another cut?** The **whole `protein-protein` layer** of the
licence mode in use, as the plan says, **not** the built subgraph. A random walk with restart is not local: the
probability of reaching the substrate depends on every path and every degree in the network. On the invented fixture
`tests/fixtures/networks/context/omnipath` (`rwr = (0.3, 1e-9, 10000)`, example values, not defaults), the walk from
`Q0FAK1` and from `Q0FAK2` to `Q0SEQ1` gives `context_omnipath` 0.200549 and 0.200376 on the whole network. On the same
network cut down to those three proteins it gives 0.219531 and 0.232664, so the **ranking of the two kinases flips**. This
was run again on 2026-12-22 (`ptmlink.score` on both folders). What ptmlink's reader does with the folder
(`src/context/ptmweave.rs`):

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
- a pair given several times (both directions, or two sources) is **merged keeping the largest weight**
  (`duplicates_merged`);
- a **self-loop** is skipped and counted (`self_loop`); an endpoint that is not a node, is not a protein node, or is not a
  canonical accession (a site id, for example) is skipped and counted with its reason;
- nothing is dropped silently: `context.networks.omnipath.graph` has `rows_read`, `edges`, `nodes`, `isolated_nodes`,
  `duplicates_merged`, `skipped`, `adjusted`, `node_rows_read` and `node_skipped` (the last three as reason counts).

**Q3 (the owner's, not ptmlink's): a bundle beside the network, or format 2 for context columns?** ptmlink needs
**nothing** from format v1 beyond what it reads today and changes nothing in it (see (d)). Two facts for the owner's choice:

- **Format v1 has no context columns** (ptmweave `docs/format.md`: the format stays at 1 and changing a column needs format
  2), so, as ptmweave planned, the context values live in ptmlink's bundle beside the network (`<network>/ptmlink/`), with
  the manifest's sha256 recorded in `sources.kinase_library`. Nothing was changed in ptmlink for either choice.
- **Nothing in context reaches phoskintime until ptmweave decides.** phoskintime reads only `enzyme->site` edges with sign
  +1 and gives every used edge weight 1 (CONTRACTS.md section 5). `protein-protein` edges are "reported and not used", and
  scores are "recorded per source and never weights". A context column in a bundle beside the network is not read by
  phoskintime at all, and a context value in `score` would be read as a weight 1 edge anyway.

**Q3, decided (ptmweave 0.4.0, released 2026-12-24, its issue #15): format 2.** Read at the tag v0.4.0 (bdcb63c) on
2026-12-24: `docs/format.md`, `src/ptmweave/build.py` and `src/ptmweave/connectors/kinase_library.py`. Only a build with `context=` writes
`ptmweave-network/2`, which is format 1 plus five edge columns (`context_omnipath`, `context_omnipath_dc`,
`context_string`, `context_string_dc`, `gate`, filled on `kinase_library` edges only) and a manifest key `context`;
every other build stays `ptmweave-network/1`. ptmweave computes the values by calling `ptmlink.score` with
`omnipath`, `string_links`, `string_aliases`, `string_threshold`, `expressed` and `rwr` (a dict of `restart`, `tol` and
`max_iter`); ptmlink 0.3.0 accepts each of them as given, and the columns it reads back are the four context columns
and `gate` of `links.parquet`. The OmniPath network ptmweave passes to ptmlink is a format 1 folder, so **ptmlink's
reader (`src/context/ptmweave.rs`, format 1 only) needs no change**. `score` stays the percentile; ptmweave still
refuses `score_kind = probability`. phoskintime refuses format 2 by design.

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

`score(..., string_links=, string_aliases=, string_threshold=, string_known=)` adds STRING (its two native v12 files, both
needed, and a threshold; **no default**; ptmlink never downloads a network). `context(bundle, ...)` takes the same network
and `rwr` arguments, needs at least one network, and writes a **new** bundle to `out` (a temporary folder when not given);
the parent is not changed, and the new manifest's `context.parent` records the parent's manifest sha256, `created`,
`generator` and every output file with its sha256 (run: `context.parent` has `created`, `generator`, `manifest_sha256`,
`outputs`).

**Run for real (2026-12-22, scratch venv with Python 3.14, the extension built from `feat/v0.2`, invented fixtures; the
`rwr` values are examples, not defaults):**

```python
import tempfile
from pathlib import Path
import pandas as pd
import ptmlink

FX = Path("tests/fixtures")
sites = pd.DataFrame({"site_id": ["Q0SEQ1-T-3-phospho", "Q0SEQ1-S-13-phospho", "Q0SEQ2-S-16-phospho"]})
seqs = {"Q0SEQ1": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGT", "Q0SEQ2": "ACDEFGHIKLMNPQRSTVWY"}
cache = Path(tempfile.mkdtemp())
lib = ptmlink.fetch(from_installed=FX / "fake_kl", cache=cache)["databases"]
out = Path(tempfile.mkdtemp()) / "ptmlink"
links = ptmlink.score(sites, sequences=seqs, library=lib, omnipath=FX / "networks/context/omnipath",
                      rwr={"restart": 0.3, "tol": 1e-9, "max_iter": 10000},
                      expressed=["Q0FAK1", "Q0FAK3", "Q0FAK5", "Q0OTH1"], out=out, cache=cache)
```

gave the columns `site_id, enzyme_id, enzyme_gene, matrix, kin_type, log2_score, percentile, rank_percentile, rank_score,
input_row, context_omnipath, context_omnipath_dc, context_string, context_string_dc, gate`, with, for the first link of
`Q0SEQ1-T-3-phospho`, `enzyme_id = Q0FAK1`, `percentile = 99.5`, `context_omnipath = 0.200549`, `context_omnipath_dc =
0.755008`, `gate = True` (Q0FAK2: `gate = False`, since it is not in the list). `ptmlink.check(out).ok` was `True`, the
edges had `score_kind = percentile`, and `ptmlink.context(base, omnipath=..., rwr=(0.3, 1e-9, 10000), out=...)` on a bundle
written without context gave the four context columns, without `gate`, with `context.parent` set.

**Defaults.** *There are no published defaults* for `restart`, `tol`, `max_iter` or the STRING threshold. The v0.2
benchmark ran (see below) but its choices are weakly determined, and ptmlink 0.2.0 was released with no default for them
(`release-notes/v0.2.0.md` says so; 0.2.1 added none). **ptmweave must therefore
pass the walk parameters explicitly** and must not invent a default (a value that looks reasonable is still a tuning
choice, CLAUDE.md rule 5). Any default ptmweave wants must come from those folds only. The example values above are for
the fixture only.

### What ptmweave can expect from context (v0.2 benchmark, 2026-12-22)

All of this is from `benchmarks/reports/BENCHMARK_v0.2.md`, which reads it from the harness `results.json` files; numbers
are copied there, not computed. Setting: SIGNOR curated pairs as labels (11,414 sites; 1,178,547 rows, 6,465 positives,
prevalence 0.0055), five folds that hold out whole kinases, OmniPath context from the whole `protein-protein` layer of a
ptmweave 0.2.1 `build` (commercial mode), STRING v12.0, and **the held-out pairs' own network edges masked** in every
reported run (`--mask-curated held-out`, owner decision).

| arm (held-out kinases, masked) | AUPRC pooled | AUROC pooled | folds better than motif only |
|---|---:|---:|---|
| A1 motif only | 0.0305 | 0.8131 | |
| A2 motif + OmniPath | 0.0308 | 0.8088 | 1 of 5 by change in AUPRC over folds |
| A3 motif + STRING | 0.0348 | 0.8316 | 5 of 5 |
| A4 both | 0.0308 | 0.8157 | 2 of 5 |

- **STRING context helps slightly.** AUPRC +0.0042 and AUROC +0.0185 pooled over motif only, better in 5 of 5 folds in both
  splits. The gain is small against the fold spread of motif only itself (sd 0.0198 in the kinase split): consistent in
  direction, not large.
- **OmniPath context adds nothing once the held-out pairs' own edges are masked** (AUPRC +0.0003 pooled), and both
  networks together do not beat STRING alone.
- **Unmasked numbers are inflated by leakage, and ptmweave must not quote them.** Unmasked, A2 reached AUPRC 0.0504 and A4
  0.0975 (against 0.0308 masked), and OmniPath held a direct edge for 3,779 of the 3,794 curated pairs it masked: the
  OmniPath `protein-protein` layer and the SIGNOR pairs share their source. Any gain of a context arm that was not measured
  with this mask is at least partly this leak. The mask removes only the direct edge: indirect paths through other edges of
  the same literature remain.
- **The walk parameters are weakly determined, and the values below are not defaults.** The restart r = 0.1, the lower edge
  of the grid fixed before the run, was chosen in 5 of 5 folds for every context arm; a post-hoc run with the grid extended
  (labelled as such) chose 0.01, 0.03 and 0.01, and the run that masks the training folds too chose 0.7, 0.3, 0.3. STRING
  threshold 900 was chosen in 5 of 5 folds for A3 and 400 for A4. The inner scores are nearly flat (5 percent relative in
  the report's example fold). The report's one defensible reading is: if ptmweave calls ptmlink with context, STRING at
  threshold 900 with r = 0.1 and raw context is what was chosen unanimously for the one arm that improved. It is a
  candidate to call with, not a ptmlink default.
- **The gain is not uniform:** largest for the CMGC, CAMK and STE families, absent or negative for several tyrosine
  families. The benchmark has no expression-gate arm (above).

**Two cautions for a calibration built from a ptmweave network.** (1) *The context can encode the label.* If the curated
pairs for `ptmlink calibrate` are selected from ptmweave's own edges (`evidence_class = curated`) and the context network is
the same ptmweave network's `protein-protein` layer, a positive pair tends to have a direct edge in the graph that computes
its context, so the context feature is partly the label and held-out AUROC/AUPRC are not clean estimates. `ptmlink calibrate
--mask-curated held-out|all` (opt-in, needs the network folder again) removes that direct edge while evaluating (and, for
`all`, fitting); without it a calibration says so in `mask.label_leakage`. See `docs/method.md`. (2) *The context is
heavy-tailed* (a probability over many decades; the degree-corrected value is unbounded for hubs); a log-transformed variant
is not implemented; the benchmark harness evaluated it on 2026-12-24 (AUROC up, AUPRC not clearly, probabilities worse; see
`benchmarks/reports/BENCHMARK_v0.2.md`).

### (d) The outputs

- **Link columns** (`links.parquet`, schema `schema/links.schema.json`, format stays `ptmlink-links/1`): `context_omnipath`
  and `context_omnipath_dc` (the random-walk probability from the kinase to the site's protein, and the same divided by the
  protein's stationary probability), and `context_string` and `context_string_dc` (null on every link when STRING was
  not given). **Null means the kinase or the protein is not a node of the network** (or the kinase or site has no
  accession); it is **never zero**. A real `0.0` is a computed value: the kinase is a node but the protein cannot be
  reached from it (another connected component; `Q0FAK3` in the fixture above has `context_omnipath = 0.0`, and its
  degree-corrected value is `0.0`). The two cases must not be merged by ptmweave. The `gate` column comes after the context
  columns when an expression list was given, and `probability` is last when a calibration was given.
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
- **`edges.parquet`: `score_kind` is `percentile` without a calibration and `probability` only with `score --calibration`.**
  Context and the gate alone do not change it (run 2026-12-22 with both: the ten columns of `EDGE_COLUMNS` plus
  `score_kind`, `score_kind = percentile`, `score` the percentile). With a calibration (`ptmlink.score(...,
  calibration=PATH)`, run 2026-12-22 on the invented calibration fixtures with a calibration made by `ptmlink.calibrate`)
  the edge `score` is the probability of the winning link (the highest probability of the (enzyme, site) pair), every edge
  has `score_kind = probability`, the links table gets a nullable `probability` column as its last column, the manifest gets
  a `calibration` block, and `ptmlink.check(out, calibration=...)` passed. A consumer that filters on `score` must read
  `score_kind`: the two scales differ (0 to 100 against 0 to 1).
- **ptmweave 0.3.0 keeps `score_kind` per source in its manifest and refuses `probability` edges until I-2 is built.** Its
  connector (`_checked`, at `main`) raises `ValueError` when an edge has a `score_kind` other than `percentile`, and
  returns only the ten format v1 columns, so the per-edge column is checked and not kept (owner decision recorded in the
  ecosystem log: format v1 is closed). The connector does not pass `calibration=`. **ptmweave must not enable calibrated
  scoring yet:** no calibration is published (the pinned-sha256 table of `ptmlink fetch calibration` is empty), and a
  calibrated bundle would be refused by the connector as it stands. ptmlink keeps the per-edge column (additive), and
  ptmweave's manifest form (`sources.kinase_library.score_kind = "percentile"`, `score_range [0, 100]`) is the one
  CONTRACTS.md section 5 requires of every `source_db`.
- **The plan's bundle beside the network (`<network>/ptmlink/`) fits.** The folder holds `links.parquet`, `edges.parquet`,
  `sites.csv` and `manifest.json`; the manifest has `generator` (name, version, git commit), `inputs` with the sha256 of
  every input file, `outputs` with the sha256 of every output, `context.networks.*.files` with the sha256 of the network
  files read, and, for a bundle made by `ptmlink context`, `context.parent`. The sha256 of `manifest.json` is the value the plan
  records in `sources.kinase_library`; `ptmlink.read(folder).manifest` gives the same content as the file. ptmlink's own
  `check` (`ptmlink.check(folder)`) should be run first, as the connector does for I-1.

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
the folder; ptmlink never writes into it. For the calibration's curated pairs ptmlink needs per-resource names; since
0.4.0 ptmweave writes them, opt-in, in `edge_resources.parquet` (see "P-curated-resources" below).

### (g) The contract

- **The join key is the site id** (`UNIPROTACC-RES-POS-PTM`) for sites and the UniProt accession for proteins and kinases.
  **Nobody joins on gene names.** A kinase with no accession has a null `enzyme_id`, a null context and a null gate, counted
  in the manifest. A site on any numbered isoform, `ACC-1` included, is refused (`isoform_not_canonical`), as in ptmcurve,
  phoskintime and ptmweave 0.3.0. A protein id in a list (the expression list, network nodes and edges, a curated
  pair's kinase) follows ptmweave's id rules (`schema/id-rules-v1.json`, ptmweave 0.4.0): `ACC-n`, whatever `n`, is the
  protein `ACC` (owner decision 2026-12-24; ptmlink 0.3.0 stripped only `-1`). `tests/id_rules.rs` checks `src/ids.rs`
  against a copy of that file (ptmlink #21).
- **Inputs are strict**: the expression file has one column `uniprot`; the network folder is `ptmweave-network/1`; a
  malformed input is an error with the lines, never a silent repair.
- **Nothing is dropped silently**: every row, node, id or link not used is counted with its reason in the manifest.

### (h) What ptmweave must not rely on (ptmlink 0.2.0 is released)

- Context and the gate are new in ptmlink 0.2.0, which is released. They follow the API-stability rule (only additions
  from here), but the error texts and the fields of the `context` and `gate` blocks were checked against the branch
  before release (HEAD 7917487); re-check them against the released 0.2.0 before relying on a wording.
- **No default exists** for `rwr` or the STRING threshold: ptmlink 0.2.0 and 0.2.1 publish none. ptmweave passes them
  explicitly.
- **Unmasked benchmark numbers are leaked** and are not to be quoted; the masked numbers are one benchmark on one label
  set (SIGNOR) and are small.
- **Calibrated scoring (`score_kind = "probability"`) is not to be enabled** in ptmweave yet (above).
- What **is** frozen: the v0.1.0 Python API that ptmweave uses (built against commit 604dc15). For 0.1.x it does not
  change, and later versions may only add keyword arguments, columns and manifest keys (`docs/python.md`, "API
  stability"). The guard is `ptmlink-py/tests/test_ptmweave_contract.py`. The v0.2 additions above are additive and do not
  touch it. One change is not additive and ships in 0.2.0: sites on `-1` are refused (ptmweave 0.3.0 passes none).

## P-score_kind: a `score_kind` column for all of ptmweave's sources

**Proposal for ptmweave (superseded in part; not applied as proposed; for the owner of ptmweave).** `score` means different
things in ptmweave's sources: a percentile (0 to 100) from `kinase_library`, a calibrated probability (0 to 1) from ptmlink
0.2 when a calibration is applied, other scales elsewhere. The proposal was a per-edge `score_kind` column in format v1 for
every source. **ptmweave decided otherwise (0.3.0, the owner's decision in the ecosystem log): format v1 is closed**
(`docs/format.md`: changing or removing a column needs format 2), and `score_kind` and `score_range` are recorded **per
source in the manifest** (`sources.<db>.score_kind`, `score_range`; `kinase_library` has `percentile` and `[0, 100]`),
which is also what CONTRACTS.md section 5 requires. ptmlink keeps its per-edge column, so the two agree, and ptmweave's
connector checks the column and does not keep it (read 2026-12-22: `src/ptmweave/connectors/kinase_library.py`
`_checked`). What remains open is only the one in the previous section: a `probability` edge from ptmlink is refused by
that check until ptmweave builds I-2.

(Earlier text, kept for the record: on 2026-12-21, against ptmweave HEAD 95ca44c, `ptmweave.network.check` returned no
problem with or without the column because `read` dropped it silently, while the edge definition of
`schema/network-v1.schema.json` has `"additionalProperties": false`. ptmweave 0.3.0 does not rely on either: the
connector drops the column itself after checking it.)

## P-KinOpt: the v0.2 probability as a prior on α (v0.2, not applicable to v0.1 output)

**Proposal only; not applied; for the owner of KinOpt; optional; v0.2.** This needs ptmlink v0.2's calibrated probability
(`score_kind = probability`, written only when `score --calibration` is used, and no calibration is published yet). A v0.1
bundle, or a v0.2 bundle without a calibration, has only motif percentiles, which are not probabilities; it is not an input
for this. The v0.2 benchmark gives no number for the effect of a prior on α, and its pooled AUPRC of 0.03 (prevalence 0.0055)
says that absolute probabilities from the motif are low-precision; nothing here claims a gain for KinOpt.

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

**Proposal only; not applied; for the owner of phoskintime.** Read 2026-12-21 from `/home/abhinav/Documents/phoskintime` (commit c4f89ef):
`phoskintime/study/ptmweave.py`, `docs/Documentation/bundle.md` and `contracts/phoskintime/1.3/manifest.schema.json`.

- **Licence summary.** The study adapter reads a `ptmweave-network/1` folder and already keeps the manifest's licence
  summary in its record (`network_provenance`, with the sha256 of every file). The run bundle's manifest (schema 1.3)
  has no licence field of its own: the only place for it is the free-form `provenance` table copied from the run's
  `config.toml` (for example a licence id and the attribution), and `warnings`. Proposal: carry the network manifest's
  `licences` block (`licences`, `non_commercial`, `no_redistribution`, `notes`) into the run bundle, as a manifest field
  or under `provenance`, so that a bundle built from a CC BY-NC-SA 3.0 network says so. A network from ptmlink states it
  in `manifest.json` `licences` and on every edge (`licence`).
- **Sites on non-canonical isoforms (largely overtaken).** ptmlink refuses a site on a numbered isoform, `-1` included since
  0.2.0 (`isoform_not_canonical` in `sites.csv`, counted, never moved). When this was written phoskintime's docs did not
  mention isoforms. Since then phoskintime's own CONTRACTS.md (sections 1 and 3, read 2026-12-22) gives a numbered isoform,
  `ACC-1` included, the status `isoform`, leaves the row out and lists it in the study record (`ids.unmapped`), which is
  what was proposed. Nothing remains to propose here except that ptmlink agrees with that rule.

## P-curated-resources: the OmniPath resource names of each curated edge, for the calibration's pairs

**Superseded; nothing left to propose.** ptmweave 0.4.0 (released 2026-12-24, its issue #16; ptmlink issue #10) answers
the problem in its own way. Read at the tag v0.4.0 (bdcb63c) on 2026-12-24: `docs/format.md` ("Optional:
`edge_resources.parquet`"), `docs/sources/omnipath.md` ("The resources behind each edge") and `src/ptmweave/build.py`.

**Problem (as proposed).** ptmweave's `source_db` is `omnipath` for every OmniPath edge, whatever the resources behind
it. So the owner's choice of which resources go into the published calibration (`benchmarks/reports/CURATED_SOURCES.md`)
could not be applied per resource to a ptmweave network folder. The v0.2 benchmark built its pairs from OmniPath's
`enzsub` table instead (`benchmarks/prep/make_pairs.py`), which names the resources in its `sources` column,
`;`-separated.

**What ptmweave did.** A build with `edge_resources=True` (`ptmweave build --edge-resources`) also writes
`edge_resources.parquet` beside the network: one row per edge and resource, with the columns `source_id`, `target_id`,
`edge_type`, `source_db` (the edge, as in `edges`) and `resource` (as OmniPath names it: `SIGNOR`, `PhosphoSite`, ...),
after the licence mode and the exclusions. The manifest gets a new optional key `edge_resources` (file, option, rows,
columns, sources, sha256), which `ptmweave check` verifies. The edges and their `source_db` are the same with or without
the file, and **the format stays `ptmweave-network/1`**. ptmlink first proposed a new `resources` edge column with a
format bump (commit 79b21d0); ptmweave's side file needs neither, so no reader has to change. ptmlink's own network
reader (`src/context/ptmweave.rs`) reads the manifest, nodes and edges only and ignores the file; ptmweave's note in
the ecosystem log (2026-12-24) records the same for phoskintime's reader. KinOpt's reader was not checked for it.

**Using the file for a calibration.** `ptmlink calibrate` takes a curated-pairs table with exactly `source_id,
target_id, evidence_class, source_db, reference` (and an optional `licence`); the strict reader refuses any other
column. A per-resource rule is applied when that table is made: take the edges with `edge_type = enzyme->site`,
`sign = +1` and `evidence_class = curated`, join them to `edge_resources.parquet` on `source_id, target_id, edge_type,
source_db`, keep the rows whose `resource` is accepted (`SIGNOR` only, for the published calibration:
`docs/calibration-release.md`), and write one row per accepted resource with the resource as `source_db`, as
`make_pairs.py` does. `reference` in ptmweave is not split by resource, so this gives no per-resource references.
ptmweave's `curated` class still includes text-mining resources (the ProtMapper family) and KEA; the rule of the
published calibration leaves them out by name.

## Other repositories

Nothing else is required of them. ptmlink depends on none of them and none imports it. They share identifiers and file
formats only (`docs/formats.md`). If a repository wants a change later, it will be proposed here first.

## Public-data note

This page contains no Kinase Library data or derived values: the figures are aggregates already published in
`docs/method.md` and `docs/benchmarks.md`, and the column names are ptmweave's and ptmlink's.
