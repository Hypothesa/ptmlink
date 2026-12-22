# benchmarks/prep

Data preparation for the v0.2 benchmark (task 10.2). Python tooling only: **no data lives in this repository** and these
scripts are not product code (CLAUDE.md rule 6 covers `src/`). Everything they download or write goes to a scratch
folder outside the repository; only aggregate results are committed (`benchmarks/results/`).

| script | what it does |
|---|---|
| `fetch_inputs.py OUTDIR` | downloads the public inputs (UniProt reviewed human FASTA and accession list, STRING v12.0 human links and aliases, OmniPath `about`, `resources`, `enzsub` and `omnipath` interactions) and prints URL, date read, size and sha256 of each |
| `make_pairs.py --enzsub .. --fasta .. --resources .. --out DIR` | builds the strict curated-pairs files (`pairs_signor.csv`, `pairs_dbptm.csv`, `pairs_sensitivity.csv`), the site list for `ptmlink score` (`sites_union.csv`) and `pairs_counts.json` (every row counted by reason) |

Tests: `tools/tests/test_bench_prep.py` (invented rows, accessions and sequences).

## The order of a run

1. `fetch_inputs.py` into a scratch folder.
2. `make_pairs.py`: phospho S/T/Y rows whose residue matches the UniProt sequence at the stated position (positions are
   never moved), kinase = UniProt accession; every other row is counted with its reason.
3. The OmniPath network (the whole `protein-protein` layer, commercial licence mode) is built with ptmweave's own CLI,
   not by a script of ours: `ptmweave fetch uniprot` and `ptmweave fetch omnipath -o datasets=omnipath` into a scratch
   cache, then `ptmweave build entities.csv --sources omnipath --option omnipath.datasets=omnipath --option
   omnipath.licence=commercial --offline -o NET`, where `entities.csv` (one column `uniprot`) lists every reviewed human
   protein, so the "subgraph" is the whole layer (ptmweave's I-2 plan asks for the whole layer). ptmweave was run from its
   own source tree and virtual environment with `PYTHONPATH=src PYTHONDONTWRITEBYTECODE=1`, its cache in the scratch
   folder; nothing was written into its tree.
4. `ptmlink score --sites sites_union.csv --sequences human_reviewed.fasta --library <kinase_library databases>`: every
   site with at least one curated pair in any label set, all kinases, no `--min-percentile`, no `--top-k`.
5. `ptmlink-bench` with the grids of `benchmarks/results/GRIDS.toml`, once for each label set and for masked
   (`--mask-curated held-out`) and unmasked.
