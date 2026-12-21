# Test fixtures

Every file here is **invented**: it copies a source's file layout, never its values. No Kinase Library matrix,
reference score or annotation is in this folder (see `DATA_LICENSE.md`). Each fixture gets a row below.

| path | what | how it was made |
|---|---|---|
| `make_fake_kl.py` | seeded generator of `fake_kl/` (needs numpy, pandas, pyarrow; run with `uvx --with numpy --with pandas --with pyarrow python tests/fixtures/make_fake_kl.py`) | invented: code only, no source data read or copied; the output is committed |
| `fake_kl/matrices/**` | 3 Ser/Thr (FAKA..FAKC) and 2 Tyr (FAKY1, FAKY2) matrices in the Kinase Library sdist layout (`raw`, `norm`, `log2`, `densitometry`, concatenated `*_all_*` files, `st_favorability.tsv`), residue column order shuffled per file | invented: random values from a fixed seed, layout and number formatting only |
| `fake_kl/kinase_data/**` | `kinome_information.tsv` for the five invented kinases, accessions `Q0FAK1`..`Q0FAK5` | invented: names, accessions and PDB ids made up |
| `fake_kl/substrates/**` | reference phosphoproteome text files (400 Ser/Thr and 120 Tyr invented sites, accessions `Q0FR..`, `Q0FT..`) and their scored parquet files | invented: random 15-mers, scores computed from the invented log2 matrices by the generator |
| `seq/invented.fasta` | 10 UniProt-style FASTA records (`sp|`, `tr|` and bare headers, multi-line sequences) covering each refusal: isoform `-2`, empty sequence, unknown database, a stop symbol, an identical duplicate; the accessions `Q0SEQ1`..`Q0SEQ9` | invented: made-up letter strings and names, UniProt header layout only |
| `seq/conflict.fasta` | two records for `Q0SEQ0` with different sequences (the conflict error) | invented: made-up letter strings |
| `seq/mapping_ptmweave.csv` | ptmweave's normalised mapping table (`uniprot, entry_name, gene, synonyms, sequence`) with an empty sequence and a short row | invented: made-up sequences and names, ptmweave column layout only |
| `seq/uniprot_raw.tsv` | UniProt download columns (`Entry, Entry Name, Gene Names (primary), Gene Names (synonym), Sequence`) for four invented entries | invented: made-up sequences and names, UniProt column layout only |
| `seq/no_sequence.tsv` | a table without a sequence column (the missing-column error) | invented: header cells only |
| `seq/bad_row.tsv` | a table with a short row (the bad-row count) | invented: made-up cells |
| `sites/shape1.csv` | 14 rows of the `uniprot, residue, position, ptm` shape against `seq/invented.fasta`: 5 usable, the rest one row per refusal (duplicate, acetyl, K, residue mismatch, beyond, unknown protein, isoform 2, non-integer position, unknown PTM) | invented: made-up accessions and positions chosen by hand against the invented sequences |
| `sites/shape2.tsv` | the `site_id` shape, tab separated (usable, duplicate, not phospho, mismatch, beyond the sequence, not an id) | invented: ids built by hand against the invented sequences |
| `sites/shape3.csv` | the `window` shape with an optional `site_id`: short window, window with a site id, padded window, 16-mer, bad letter, window whose centre disagrees with its site id, window that differs from the sequence off-centre | invented: windows cut by hand from the invented sequences |
| `sites/entities.csv` | a ptmweave entities (nodes) table layout (`id, kind, uniprot, gene, residue, position, ptm, in_input`) with two proteins and four sites | invented: made-up rows in ptmweave's column layout only |
