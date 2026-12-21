## What and why

<!-- One change per PR. Link the issue or the plan task (docs/superpowers/plans/...). -->

## How it was verified

<!-- Tests added or changed, and their output. For new column names, versions, licences or citations: the file,
     documentation or paper that confirms them. -->

## What was not run

<!-- Say it plainly, e.g. "parity job not run locally", "no real network tested". -->

## Checklist

- [ ] `cargo fmt --all` and `cargo clippy --all-targets --all-features -- -D warnings` are clean
- [ ] `cargo test --all-features` passes (and `pytest` in `ptmlink-py/` if bindings changed)
- [ ] Parity gate passes if scoring, percentiles or data reading changed
- [ ] `python3 tools/check_public_safe.py` passes: no Kinase Library data or derived per-link values committed
- [ ] Nothing is dropped without being counted and reported
- [ ] Public items are documented; Conventional Commit messages
