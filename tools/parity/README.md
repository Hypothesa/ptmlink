# Parity reference generator

`make_reference.py` asks `kinase-library==1.8.0` what it answers for 4 000 windows and writes the answers to a
directory **outside the repository**, where `tests/parity.rs` reads them. The files hold Kinase Library derived values
(CC BY-NC-SA 3.0): they are never committed, packaged or uploaded (`tools/check_public_safe.py` and `.gitignore`
guard the repository; the script refuses an output path inside it).

## Run it

```sh
uv venv --python 3.13 /tmp/ptmlink-parity-venv
uv pip install --python /tmp/ptmlink-parity-venv/bin/python "kinase-library==1.8.0"

export PTMLINK_PARITY_DIR=/tmp/ptmlink-parity            # must be outside this repository
/tmp/ptmlink-parity-venv/bin/python tools/parity/make_reference.py   # about 3 minutes with 16 workers

export PTMLINK_KL_DIR="$(/tmp/ptmlink-parity-venv/bin/python -c 'import kinase_library, pathlib; print(pathlib.Path(kinase_library.__file__).parent / "databases")')"
cargo test --release --test parity -- --include-ignored --nocapture
```

The test prints one `PARITY RESULT:` line (windows, matrices, comparisons, mismatches, seconds). Without the two
environment variables it prints a message and compares nothing (and fails if `PTMLINK_PARITY_REQUIRE` is set, as in CI).

## What is generated

| file | content |
|---|---|
| `windows.tsv` | id, set (`invented` or `proteome`), window, `pp`, kind, status (`ok` or `rejected`), category, the package's message for a rejection |
| `scores.tsv` | per window and matrix: log2 score, percentile, rank by percentile, rank by score, and the same ranks over every matrix (including the non-canonical tyrosine ones) |
| `meta.json` | package, Python, numpy, pandas versions, seed, sha256 of every input and output, counts, the package's timing, and the comparison of the package's two public paths |

Windows: 2 000 invented (seeded: random 15-mers, padding, `X`, `x - *`, lower case, phospho-primed with `pp=True`,
invalid ones) and 2 000 sampled from the package's own reference phosphoproteome (seeded). The seed and everything else
needed to reproduce the files is in `meta.json`. The reference is the single-site API (`kl.Substrate`), with the
package defaults (score to 4 decimals, percentile to 2).

The script only calls the package's public API; it contains no Kinase Library data.
