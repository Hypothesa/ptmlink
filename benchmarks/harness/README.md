# ptmlink-bench

The v0.2 benchmark harness (spec 5.5, task 10.1). Development material: `publish = false`, outside the crate package
and the wheels. `cargo run --release -p ptmlink-bench -- --help` documents every option; the arms, the selection on
training folds and the metrics are described in `src/arms.rs` and `src/eval.rs`. Results are aggregates only.

## Test data: all of it invented

| path | what | how it was made |
|---|---|---|
| `src/invented.rs` | the seeded generator of the test tables and networks (a planted signal, or noise) | invented: code only, random draws from a fixed seed; no Kinase Library, OmniPath, STRING, curated-pair or pynetworkin value is read or copied |
| `tests/fixtures/pynetworkin_invented.tsv` | twelve rows in pynetworkin's 18-column result layout, one for each way a row is mapped or refused | invented: made-up accessions, gene names, scores and descriptions; only the column layout of pynetworkin's `output.py` was read |
| `tests/bundle_e2e.rs` | end to end from a links bundle made by `ptmlink score` | uses the invented fixtures of the repository's `tests/fixtures/` (fake Kinase Library, invented sequences, networks, expressed list and curated pairs) |

## Label leakage and `--mask-curated`

The curated pairs and the context networks can share their sources, so `context_*` can encode the label and the arms with
context are **not clean estimates** unless the direct kinase-protein edge of the curated pairs is taken out of the network.
`--mask-curated held-out` does that for the pairs being evaluated in each outer fold, `--mask-curated all` for every
curated pair (training too); off by default. `results.json` records the mode (`mask_curated`) and carries the leakage
statement either way. Which mode is the headline is the owner's decision (`benchmarks/reports/CURATED_SOURCES.md`,
question 7). `--string-known FILE` gives the one-column `uniprot` list that resolves STRING ids with several accessions.
