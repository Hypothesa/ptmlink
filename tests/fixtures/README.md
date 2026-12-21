# Test fixtures

Every file here is **invented**: it copies a source's file layout, never its values. No Kinase Library matrix,
reference score or annotation is in this folder (see `DATA_LICENSE.md`). Each fixture gets a row below.

| path | what | how it was made |
|---|---|---|
| `make_fake_kl.py` | seeded generator of `fake_kl/` (needs numpy, pandas, pyarrow; run with `uvx --with numpy --with pandas --with pyarrow python tests/fixtures/make_fake_kl.py`) | invented: code only, no source data read or copied; the output is committed |
| `fake_kl/matrices/**` | 3 Ser/Thr (FAKA..FAKC) and 2 Tyr (FAKY1, FAKY2) matrices in the Kinase Library sdist layout (`raw`, `norm`, `log2`, `densitometry`, concatenated `*_all_*` files, `st_favorability.tsv`), residue column order shuffled per file | invented: random values from a fixed seed, layout and number formatting only |
| `fake_kl/kinase_data/**` | `kinome_information.tsv` for the five invented kinases, accessions `Q0FAK1`..`Q0FAK5` | invented: names, accessions and PDB ids made up |
| `fake_kl/substrates/**` | reference phosphoproteome text files (400 Ser/Thr and 120 Tyr invented sites, accessions `Q0FR..`, `Q0FT..`) and their scored parquet files | invented: random 15-mers, scores computed from the invented log2 matrices by the generator |
