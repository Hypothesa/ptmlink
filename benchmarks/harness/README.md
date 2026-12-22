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
