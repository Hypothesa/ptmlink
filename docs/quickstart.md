# Quick start

## 1. Install

!!! note "Not published yet"
    ptmlink 0.1.0 is not on crates.io or PyPI yet; the owner publishes it with a GitHub release. Until then, build
    from a checkout (below). The commands under "After the release" are the ones that will work afterwards.

From a checkout of <https://github.com/bibymaths/ptmlink> (Rust 1.85 or newer):

```bash
cargo install --path . --features cli                          # the `ptmlink` command
python -m pip install maturin pyarrow && (cd ptmlink-py && maturin develop --release)       # `import ptmlink`
```

After the release:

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

## The same in Python

```python
import ptmlink

links = ptmlink.score("sites.csv", "human.fasta", top_k=10, out="links/")   # a pyarrow.Table; needs the fetched library
print(links.to_pandas().head())                                              # needs pandas
print(ptmlink.check("links/").ok, ptmlink.read("links/").manifest["counts"]["sites"])
```

`ptmlink.fetch()` does what `ptmlink fetch kinase-library` does. See [Python](python.md).

## Licence of the outputs

Every link derives from the Kinase Library. Results are **CC BY-NC-SA 3.0**: non-commercial, share-alike, with
attribution to Johnson et al. 2023 and Yaron-Barir et al. 2024. The manifest and every edge record it (`licence`),
and the manifest lists both citations. The code is BSD-3-Clause; the outputs are not covered by that licence. This is
not legal advice.
