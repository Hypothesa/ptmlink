# Quick start

## 1. Install

!!! note "Versions"
    This page describes ptmlink 0.2.0. Everything marked **(v0.2)** below (network context, the expression gate,
    calibration, `ptmlink context`, `ptmlink calibrate`, `fetch calibration`) is new in 0.2.0; 0.1.0 has none of it. Once
    0.2.0 is published, `cargo install ptmlink --features cli` and `pip install ptmlink` install it; before that, and for
    development, build from a checkout. No calibration is published, so `fetch calibration` has nothing to download yet.

From a checkout of <https://github.com/bibymaths/ptmlink> (Rust 1.85 or newer):

```bash
cargo install --path . --features cli                          # the `ptmlink` command
python -m pip install maturin pyarrow && (cd ptmlink-py && maturin develop --release)       # `import ptmlink`
```

From the registries (once 0.2.0 is published; 0.1.0 is there now and lacks the v0.2 features):

```bash
cargo install ptmlink --features cli     # the command line
pip install ptmlink                      # the Python bindings (wheels for Python 3.11 to 3.14, abi3)
```

The Python package needs `pyarrow` (installed with it); `pandas` is optional (`pip install "ptmlink[pandas]"`).

## 2. Get the Kinase Library

ptmlink ships none of the Kinase Library's data (they are CC BY-NC-SA 3.0, see [Data and licences](data-and-licences.md)).
Fetch them once into your cache:

```bash
ptmlink fetch kinase-library                     # downloads kinase-library 1.8.0 from PyPI, checks its sha256
# or, with the package already installed (no network):
ptmlink fetch kinase-library --from-installed .venv/lib/python3.12/site-packages/kinase_library
```

The copy goes to `PTMLINK_CACHE` (or `--cache`), else your platform's cache folder. The first `score` converts it to
ptmlink's compact cache (2.47 s on the machine of [Benchmarks](benchmarks.md)); later runs load it in about
0.2 seconds.

## 3. Describe your sites

A CSV, TSV or parquet table, in one of three shapes:

```text
uniprot,residue,position,ptm        # or: site_id (P04637-S-15-phospho)   # or: window (15 residues, centre = the site)
P04637,S,15,phospho
```

A column `ptm` is optional (without it every row is taken as phosphorylation, and the manifest says so). Sites given by
protein need the canonical sequences, as a UniProt FASTA (`>sp|P04637|P53_HUMAN ...`) or a table with `uniprot` and
`sequence` columns (ptmweave's mapping table works as is). A ptmweave entities table is accepted too: only its `site`
rows are read. Ask first what would not be scored:

```bash
ptmlink inspect sites.csv --sequences human.fasta
```

Every row that cannot be scored is counted with its reason (residue not at that position, isoform, unknown protein,
not phosphorylation, ...). Nothing is dropped silently; `inspect` writes nothing.

## 4. Score

```bash
ptmlink score --sites sites.csv --sequences human.fasta --out links/ --top-k 10
ptmlink score --sites sites.csv --sequences human.fasta --out links/ --min-percentile 90 --csv --overwrite
```

| flag | meaning |
|---|---|
| `--top-k K` | keep at most K links per site, the best by percentile (default: keep all) |
| `--min-percentile P` | keep a link only if its percentile is at least P (0 to 100) |
| `--csv` | also write `links.csv` |
| `--include-noncanonical` | also score the 15 non-canonical tyrosine matrices |
| `--no-parity` | do not reproduce the package's rounding (see [Method](method.md)); the manifest says so |
| `--library DIR` | a `databases/` folder instead of the fetched copy; `--library-version` picks another fetched version |
| `--threads N`, `--cache DIR` | worker threads (default: one per core); cache folder |
| `--overwrite` | replace the five files of an earlier bundle in a non-empty folder; nothing else is deleted |
| `--verify` | re-hash every Kinase Library file instead of trusting the cache stamp |
| `-q`, `-v`, `--progress terminal\|json\|none` | quiet, more log, progress style (bars only on a terminal; JSON lines for tools) |

The output folder must be empty unless `--overwrite` is set. Exit codes: 0 success, 1 a problem with the input, the
output or the library, 2 a wrong command line.

## 5. Check the result

```bash
ptmlink check links/        # manifest against its schema, sizes, sha256, counts, tables; exit 1 on errors
```

The bundle holds `links.parquet` (one row per site and kinase kept), `edges.parquet` (ptmweave
network format v1 edges, one per kinase accession and site, with a `score_kind` column), `sites.csv` (every input row, used or not, and why) and `manifest.json`; see
[Formats](formats.md).

## 6. Add network context (v0.2)

Context says how close a kinase is to the site's protein in a protein network: a random walk with restart from the
kinase. It needs a network you bring (ptmlink never downloads one) and the walk parameters, which have **no default in
0.2.0** (the benchmark's candidate values are weakly determined, see [Benchmarks](benchmarks.md)), so you give them:

```bash
# a ptmweave network folder (OmniPath) and/or the STRING v12 human files as downloaded
ptmlink score --sites sites.csv --sequences human.fasta --out links/ \
    --omnipath omnipath-net/ \
    --string-links 9606.protein.links.v12.0.txt.gz --string-aliases 9606.protein.aliases.v12.0.txt.gz \
    --string-threshold N --string-known reviewed.txt \
    --rwr-restart R --rwr-tol T --rwr-max-iter M

# or add it to a bundle you already have; the bundle given is not changed, a new one is written
ptmlink context --links links/ --omnipath omnipath-net/ \
    --rwr-restart R --rwr-tol T --rwr-max-iter M --out links-ctx/
ptmlink check links-ctx/
```

(`N`, `R`, `T` and `M` stand for the values you choose: ptmlink states none. `reviewed.txt` is optional: a list of UniProt
accessions, one column `uniprot`, that resolves STRING ids with several accessions; [Method](method.md) says how to get it.)
Pass the **whole** `protein-protein` layer of the OmniPath network, not a subgraph: a walk on a cut network gives other
values.

The links get four more columns, `context_omnipath`, `context_omnipath_dc`, `context_string`, `context_string_dc`. A value
is **null**, never zero, where the kinase or the site's protein is not in the network, or the site has no UniProt
accession; a network you did not give has null columns. The summary and `manifest.json` count each reason per network.
STRING is CC BY 4.0: the manifest credits it and lists the changes ptmlink made. **Read the leakage warning before you
trust the numbers**: a context value can encode the curated label ([Limitations](limitations.md)).

## 7. Flag the kinases your study detected (v0.2)

The gate marks each link by whether its **kinase** is in a list of the proteins detected in your study. The list is one
column, `uniprot`, of UniProt accessions (the header is exactly `uniprot`; `.csv`, `.tsv`, `.txt` or `.parquet`):

```bash
head -3 proteome.csv      # uniprot / P04637 / Q9Y243 ...
ptmlink score --sites sites.csv --sequences human.fasta --out links/ --expressed proteome.csv
```

`gate` is `true` when the kinase is in the list, `false` when it is not, and null when the link has no kinase accession.
**Detected phosphosites are not evidence that the kinase is expressed**: the list must be proteins detected in the study
(for example a total proteome), not the proteins of your sites table. The gate is a flag, not a filter: every link stays
in the table. Any other column or an accession that is not canonical stops the run with the line numbers. The gate was
**not benchmarked** (no defensible public expression list; [Benchmarks](benchmarks.md)). See [Method](method.md).

## 8. Fit and apply a calibration (v0.2)

A calibration gives each link a **probability**, learned from curated kinase-site pairs you bring (a table with the columns
`source_id`, `target_id`, `evidence_class` = `curated`, `source_db`, `reference` and optionally `licence`; any other
column is an error). It needs links bundles that carry the context (and gate) columns, scored without `--top-k` or
`--min-percentile` (a truncated bundle is refused unless `--allow-truncated`):

```bash
ptmlink calibrate --links links-ctx/ --curated curated-pairs.csv --out cal/ \
    --lambda-min L1 --lambda-max L2 --lambda-n N --percentile-clip C        # no defaults for these four
ptmlink score --sites other-sites.csv --sequences human.fasta --out links-p/ \
    --omnipath omnipath-net/ --rwr-restart R --rwr-tol T --rwr-max-iter M --calibration cal/calibration.json
ptmlink check links-p/ --calibration cal/calibration.json
```

`calibrate` writes `calibration.json` and `report.md` (aggregate metrics for kinases and proteins held out as whole
groups, no per-link value). `score --calibration` adds a `probability` column and puts the probability in `edges.parquet`
as the edge `score` (`score_kind = probability`); it **refuses** a calibration fitted on other matrices, networks, walk
parameters or features than the run has, lists every difference and writes nothing (exit code 1). Other options of
`calibrate`: `--folds`, `--inner-folds`, `--seed`, `--class-weighting`, `--isotonic`, `--allow-truncated`, `--overwrite`.

**Label leakage.** `--mask-curated held-out|all` (off by default) removes the direct kinase-protein edge of the curated
pairs from the context networks, and needs the same network files and walk parameters again (`--omnipath`,
`--string-*`, `--rwr-*`, `--string-known`):

```bash
ptmlink calibrate --links links-ctx/ --curated curated-pairs.csv --out cal-masked/ \
    --lambda-min L1 --lambda-max L2 --lambda-n N --percentile-clip C \
    --mask-curated held-out --omnipath omnipath-net/ --rwr-restart R --rwr-tol T --rwr-max-iter M
```

Without the mask the held-out AUROC and AUPRC of a model with context are **not clean estimates** (in the benchmark,
OmniPath context looked 1.6 times better without the mask and motif plus both networks 3.2 times better, and the gain was
gone with it); see [Method](method.md) and [Benchmarks](benchmarks.md). Negatives are the scored kinases that are not
curated for a site, a closed-world assumption: some are real substrates nobody curated, so the probabilities are lower
bounds. A calibration is derived from the Kinase Library (CC BY-NC-SA 3.0) and from the curated pairs' licences: keep it out
of any BSD package or repository.

## 9. Get a published calibration (v0.2)

**No calibration is published.** `ptmlink fetch calibration` downloads the `calibration-<version>.json` that the owner
attaches to a release, and checks it against a sha256 pinned in ptmlink (or given with `--sha256`) before it is cached:

```bash
ptmlink fetch calibration --version 0.2.0                  # fails now: no calibration is published for this version
ptmlink fetch calibration --version 0.2.0 --sha256 HEX     # a file you trust, by its hash
ptmlink fetch calibration --from-file my-calibration.json  # install a local file after the same checks (no network)
```

Today the first command stops with `error: no calibration is published for this ptmlink version` and exit code 1 (the pin
table is empty). The licence terms (CC BY-NC-SA 3.0: non-commercial, attribution, share-alike) are printed on every call.
The file is stored as `<cache>/calibration/<version>/calibration.json`; pass that path to `score --calibration`. The
owner's procedure for publishing one is [Calibration release](calibration-release.md).

## Try it on the invented fixtures (from a checkout)

These commands were run with a build of this tree on 2026-12-22. Every input is **invented** (`tests/fixtures/README.md`):
five made-up kinases `Q0FAK1` to `Q0FAK5`, 31 made-up proteins, a made-up library with a made-up provenance file. The walk
parameters, the STRING threshold and the grid are values chosen for this demo, not recommendations.

```bash
D=$(mktemp -d); F=tests/fixtures; export PTMLINK_CACHE=$D/cache
mkdir -p $D/kl && cp -r $F/fake_kl $D/kl/databases
echo '{"source":"pypi-sdist","package":"kinase-library","version":"1.8.0","url":"https://example.invalid/invented.tar.gz","sha256":"abababababababababababababababababababababababababababababababab","path":null,"retrieved":"2026-12-22"}' > $D/kl/provenance.json
C=$F/calibration
NET="--omnipath $C/omnipath --string-links $C/string/9606.protein.links.v12.0.txt \
     --string-aliases $C/string/9606.protein.aliases.v12.0.txt --string-threshold 400 \
     --rwr-restart 0.3 --rwr-tol 1e-12 --rwr-max-iter 100000"
ptmlink score --sites $C/sites.csv --sequences $C/sequences.fasta --library $D/kl/databases --out $D/links/ $NET --expressed $C/expressed.csv
ptmlink calibrate --links $D/links/ --curated $C/curated.csv --out $D/cal/ --lambda-min 0.001 --lambda-max 100 --lambda-n 5 --percentile-clip 0.001
ptmlink score --sites $C/sites.csv --sequences $C/sequences.fasta --library $D/kl/databases --out $D/links-p/ $NET --expressed $C/expressed.csv --calibration $D/cal/calibration.json
ptmlink check $D/links-p/ --calibration $D/cal/calibration.json     # links-p/: ok (0 warning(s))
```

The last `score` printed `probability for 174 of 174 links` and `imputed context_string: 4 links (missing indicator set,
never silent zero)`: four links have no STRING value because their protein is not in the invented STRING file, so the
model used its recorded imputation and counted it. The numbers a fit on invented data prints mean nothing.

## The same in Python

```python
import ptmlink

links = ptmlink.score("sites.csv", "human.fasta", top_k=10, out="links/")   # a pyarrow.Table; needs the fetched library
print(links.to_pandas().head())                                              # needs pandas
print(ptmlink.check("links/").ok, ptmlink.read("links/").manifest["counts"]["sites"])
```

`ptmlink.fetch()` does what `ptmlink fetch kinase-library` does. With v0.2:
`ptmlink.score(..., omnipath="omnipath-net/", rwr=(R, T, M))` returns the links with the context columns;
`ptmlink.context("links/", omnipath=..., rwr=...)` adds them to an existing bundle;
`ptmlink.score(..., expressed=detected_accessions)` adds the `gate` column (a path, a list or a pandas Series of the
proteins detected in the study); `ptmlink.calibrate(links=[...], curated=..., out=..., lambdas=(lo, hi, n),
percentile_clip=c)` fits a calibration; `ptmlink.score(..., calibration=...)` applies it; `ptmlink.check(dir,
calibration=...)` and `ptmlink.fetch_calibration(...)` are the other two. `--mask-curated` is command line only. See
[Python](python.md).

## Licence of the outputs

Every link derives from the Kinase Library. Results are **CC BY-NC-SA 3.0**: non-commercial, share-alike, with
attribution to Johnson et al. 2023 and Yaron-Barir et al. 2024. The manifest and every edge record it (`licence`),
and the manifest lists both citations. The code is BSD-3-Clause; the outputs are not covered by that licence. This is
not legal advice.
