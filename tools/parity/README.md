# Parity reference generator

`make_reference.py` asks `kinase-library==1.8.0` what its **batch route** answers for 4 000 windows and writes the
answers to a directory **outside the repository**, where `tests/parity.rs` reads them. The batch route is
`PhosphoProteomics(df, seq_col="Sequence", pad=False, pp=pp, drop_invalid_subs=True)` followed by
`.score(values_only=True)` and `.percentile(values_only=True)`, the way ptmweave calls it (owner decision of
2026-12-21, spec section 4). The files hold Kinase Library derived values (CC BY-NC-SA 3.0): they are never committed,
packaged or uploaded (`tools/check_public_safe.py` and `.gitignore` guard the repository; the script refuses an output
path inside it).

## Run it

```sh
uv venv --python 3.12 /tmp/ptmlink-parity-venv
uv pip install --python /tmp/ptmlink-parity-venv/bin/python "kinase-library==1.8.0"

export PTMLINK_PARITY_DIR=/tmp/ptmlink-parity            # must be outside this repository
/tmp/ptmlink-parity-venv/bin/python tools/parity/make_reference.py   # about 20 seconds

export PTMLINK_KL_DIR="$(/tmp/ptmlink-parity-venv/bin/python -c 'import kinase_library, pathlib; print(pathlib.Path(kinase_library.__file__).parent / "databases")')"
PTMLINK_PARITY_REQUIRE=1 cargo test --release --test parity -- --include-ignored --nocapture
```

Python 3.12 is used because `kinase-library==1.8.0` pins matplotlib 3.8.4, which has no Python 3.13 wheel.

The test prints one `PARITY RESULT:` line (windows, matrices, comparisons, mismatches, seconds), the half-way cells,
the end-to-end agreement per quantity and the agreement with the package's stored reference file (the last two are
informational and not asserted). Without the two environment variables it prints a message and compares nothing
(and fails if `PTMLINK_PARITY_REQUIRE` is set, as in CI).

## What is generated

| file | content |
|---|---|
| `windows.tsv` | id, set (`invented` or `proteome`), window, `pp`, kind, status (`ok` or `rejected`: dropped by `drop_invalid_subs=True`), category, message |
| `scores.tsv` | per window and matrix: log2 score, percentile, rank by percentile, rank by score, the same ranks over every matrix (including the non-canonical tyrosine ones), and the score and percentile of the call over the canonical kinases from which the canonical ranks come |
| `stored.tsv` | the package's *stored* reference score of each proteome window whose key is unique in the stored file (informational comparison only) |
| `meta.json` | package, Python, numpy, pandas versions, seed, sha256 of every input and output, counts, timing, and how often the package's live batch scores equal its stored reference file |
| `known_difference.json` | only with `--route substrate`: how the package's per-site route differs from its batch route on the same windows |

Windows: 2 000 invented (seeded: random 15-mers, padding, `X`, `x - *`, lower case, phospho-primed with `pp=True`,
invalid ones) and 2 000 sampled from the package's own reference phosphoproteome (seeded). The seed and everything
else needed to reproduce the files is in `meta.json`.

Why the canonical ranks have their own score columns: the package scores the canonical tyrosine kinases in a second
call, and at half-way cells (a matrix sum ending in 5 at the 4th decimal) its rounded score depends on the floating
point noise of that call, so the two calls can differ by 0.001 in a few cells. Each rank is checked against the
scores of its own call. The full explanation is in `docs/method.md` ("Half-way cells").

## `--route substrate`

By default only the batch route is run. With `--route substrate` the script also runs the package's per-site route
(`kl.Substrate(window, pp=...)`, its defaults; about 3 minutes with 24 workers) over the same windows and writes the
number of cells where the two routes differ (scores, percentiles, ranks, top-percentile kinases) and the agreement
of the per-site route with the stored file to `known_difference.json`. This is documentation of a known difference
(`docs/method.md`), not a parity target, and nothing in the gate reads it.

The script only calls the package's public API; it contains no Kinase Library data.
