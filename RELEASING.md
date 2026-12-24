# Releasing ptmlink

A release is cut from a green `main`. Nothing in this file is run by a script or a pull request: the owner merges, tags,
publishes the GitHub release and sets up the accounts. Publishing happens only when a GitHub release is **published**
for the tag: `release.yml` (PyPI wheels, GitHub assets) and `publish.yml` (crates.io) start then. Adapted from
ptmcurve's `RELEASING.md` and ptmweave's release notes.

Every check below runs on the release commit, from a clean checkout of it, on Linux. The parity gate is mandatory: a
release without a green parity gate is not a release. A failing check is a finding to report, never a reason to widen a
test or a tolerance.

## 1. Checks

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets -- -D warnings                     # no features
cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
cargo clippy --locked -p ptmlink --lib --no-default-features -- -D warnings
tools/check_features.sh                                                 # each cargo feature alone (the CI job `features`)
cargo test --locked --workspace --all-features --no-fail-fast
cargo test --locked --no-fail-fast                                      # default features
cargo bench --locked --no-run                                           # the benchmark compiles; it is run by hand
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps --all-features
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps
cargo deny check                                                        # advisories, bans, licences, sources
cargo +1.85 check --locked --workspace                                  # MSRV (rust-version in Cargo.toml)
cargo +1.85 check --locked -p ptmlink --all-targets --all-features
cargo +1.85 check --locked -p ptmlink --lib --no-default-features
python3 tools/check_public_safe.py --history                           # no Kinase Library data in git or its history
python3 tools/check_release.py --strict-release                         # one version everywhere, dated CHANGELOG heading
```

If `cargo deny check advisories` cannot take the advisory database lock (it fails on some network file systems), run it
with an empty cargo home: `CARGO_HOME="$(mktemp -d)" cargo deny check`.

### 1a. The crate as crates.io will hold it

```sh
cargo package --locked -p ptmlink                                       # builds the package (cargo's own check)
cargo package --locked --list -p ptmlink | python3 tools/check_package.py -
cargo test --locked --all-features --no-fail-fast --manifest-path target/package/ptmlink-<version>/Cargo.toml
cargo publish --locked --dry-run -p ptmlink
```

`cargo publish` always needs `-p ptmlink`: the workspace also has `ptmlink-py`, which is `publish = false`.

### 1b. Python bindings and tools (Python 3.11 and 3.14)

```sh
cd ptmlink-py && maturin develop --extras test && cd ..                 # in a venv of the same Python
pytest -q ptmlink-py/tests
uvx --python 3.11 --with pytest --with pyarrow --with numpy --with pandas --with jsonschema pytest -q tools/tests
uvx --python 3.14 --with pytest --with pyarrow --with numpy --with pandas --with jsonschema pytest -q tools/tests
```

The wheels are built by `.github/workflows/wheels.yml` (also run by `release.yml`); check that run before the release.

### 1c. Documentation

```sh
uv run --locked --only-group docs --python 3.14 zensical build --strict
```

## 2. The parity gate (mandatory)

`tests/parity.rs` compares ptmlink with `kinase-library==1.8.0` on 4 000 windows, every matrix, the batch route (spec
section 9). The reference files hold Kinase Library derived values: they are written **outside the repository** and
never committed, packaged or uploaded. The package is installed on Python 3.12 (it pins matplotlib 3.8.4, which has no
3.13 wheel).

```sh
uv venv --python 3.12 /tmp/ptmlink-parity-venv
uv pip install --python /tmp/ptmlink-parity-venv/bin/python "kinase-library==1.8.0"

export PTMLINK_PARITY_DIR=/tmp/ptmlink-parity                           # must be outside the repository
/tmp/ptmlink-parity-venv/bin/python tools/parity/make_reference.py       # about 20 seconds
export PTMLINK_KL_DIR="$(/tmp/ptmlink-parity-venv/bin/python -c 'import kinase_library, pathlib; print(pathlib.Path(kinase_library.__file__).parent / "databases")')"

PTMLINK_PARITY_REQUIRE=1 cargo test --locked --release --test parity -- --include-ignored --nocapture
```

The gate passes when both tests pass (`2 passed`) and the output has `PARITY RESULT: ... mismatches=0` and
`PARITY LINKS RESULT: ... mismatches=0`. The informational lines (half-way cells, end-to-end agreement, the stored
reference file) are printed, not asserted; record them in the release notes if they change. The same job runs in CI
(`parity`) on the pull request and must be green before the merge. A mismatch is a finding: stop, report it, fix the
cause in the scorer. Do not change a tolerance or a rule to pass. `PTMLINK_PARITY_REQUIRE=1` makes a missing environment
a failure instead of a skip.

## 3. Version, changelog, metadata

- [ ] `version` in `Cargo.toml` and in `ptmlink-py/Cargo.toml` (`pyproject.toml` takes it from there, dynamic), and in
      `benchmarks/harness/Cargo.toml` (`publish = false`; `check_release.py` does not check it, keep it equal), then
      `cargo update --workspace --offline` so that `Cargo.lock` follows. No workflow names the version (`ci.yml` reads it
      from `Cargo.toml` for the package path).
- [ ] `CHANGELOG.md`: a `## [X.Y.Z] - YYYY-MM-DD` heading, the first released heading, with an empty `## [Unreleased]`
      above it.
- [ ] `CITATION.cff`: `version` and `date-released`, the same date as the CHANGELOG heading. Add the Zenodo DOIs only
      after the Zenodo record exists (step 6); never invent one.
- [ ] `.zenodo.json`: `version`.
- [ ] The status texts that name a version: the README tagline and status table, `zensical.toml`, `CITATION.cff` abstract,
      `.zenodo.json` description, the Cargo and `pyproject` descriptions, and `ptmlink --help` (its snapshot
      `tests/cli_snapshots/top.txt`).
- [ ] `release-notes/vX.Y.Z.md`: what ships, the parity and speed numbers, what was run, **what was not run**, limitations,
      licences, open questions.
- [ ] `python3 tools/check_release.py --strict-release` passes.

The release date is the owner's. 0.1.0 used 2026-12-21; 0.2.0 uses 2026-12-22, 0.2.1, 0.3.0 and 0.3.1 use 2026-12-24. If the tag is cut later, change the CHANGELOG heading and
`date-released` together (the check fails when they differ).

## 4. Merge and tag (owner)

```sh
gh pr view <PR> --json statusCheckRollup,mergeStateStatus      # every check green, including the parity job (also re-run on the tag, section 5)
gh pr merge <PR> --merge                                        # keeps the Conventional Commits
git switch main && git pull --ff-only
git tag -a vX.Y.Z -m "ptmlink X.Y.Z"                            # on the merge commit of main, annotated
git push origin vX.Y.Z
```

Tags are never moved or deleted once pushed. Use a new version instead.

## 5. GitHub release (owner)

Create the release as a draft first, check the assets, then publish it. Publishing starts `release.yml` and
`publish.yml`.

```sh
gh release create vX.Y.Z --verify-tag --draft --title "ptmlink X.Y.Z" --notes-file release-notes/vX.Y.Z.md
gh release edit vX.Y.Z --draft=false                            # publish: release.yml and publish.yml start
```

`release.yml` and `publish.yml` run on the **published** release, not on the draft. Once published, `release.yml` runs the
strict metadata check, then `ci.yml` and `checks.yml` on the tag, then the wheels, the GitHub assets and PyPI;
`publish.yml` runs the tag check, `ci.yml` and `checks.yml` on the tag, the tests and the crates.io publish.

**The release gate is automatic.** Both workflows call `ci.yml` and `checks.yml` as reusable workflows (`workflow_call`) on
the tag, so the whole suite, the parity gate against `kinase-library==1.8.0` included, runs again on the tagged commit.
The wheel builds, PyPI, the GitHub assets and the crates.io publish all `need` those jobs: a red parity job, or any other
red job, on the tag stops both publications. Nothing is checked from an earlier pull request run, because a merge or a
squash can change the commit. The cost is that the suite runs once more per workflow (the tag push itself also starts
`ci.yml` and `checks.yml`). If the gate fails, fix it on `main` and cut a new version; never move the tag.

Checked for 0.2.0 on 2026-12-22 (read, not run): `release.yml` and `publish.yml` read the version only from `Cargo.toml` and
`tools/check_release.py`, and both need `ci.yml` and `checks.yml` green on the tag, so they need no change. The only version
literal in a workflow was then the package path in `ci.yml` (`ptmlink-<version>`); since 2026-12-24 that step reads the
version from `[package]` in `Cargo.toml`, so a version bump changes no workflow.

## 6. One-time setup (owner, before the first release)

These are accounts and settings. Nothing in the repository does them.

- **PyPI trusted publishing.** On PyPI, add a trusted publisher to the project `ptmlink`: owner `bibymaths`, repository
  `ptmlink`, workflow file `release.yml`, environment `pypi`. In GitHub, create the environment `pypi` with a required
  reviewer. No API token is stored.
- **crates.io token.** Create a crates.io API token with publish rights for `ptmlink`, then store it as the repository
  secret `CARGO_REGISTRY_TOKEN` (`gh secret set CARGO_REGISTRY_TOKEN --repo bibymaths/ptmlink`, and paste the value at the
  prompt; do not paste it in a chat or a file).
- **Zenodo.** Turn on the GitHub integration for `bibymaths/ptmlink` in Zenodo's GitHub settings. Zenodo archives each
  published release and reads `.zenodo.json`. After the first record exists, add its version DOI and the concept DOI to
  `CITATION.cff` (and the README badge) in a follow-up commit. *Done:* the integration is on; Zenodo archived 0.1.0,
  0.2.0 and 0.2.1 (checked through the Zenodo API on 2026-12-24) and the DOIs are in `CITATION.cff` and the README. For
  each new release, add its version DOI to `CITATION.cff` once Zenodo shows the record.
- **GitHub Pages.** (Until this is done every `bibymaths.github.io/ptmlink` link in the README and docs is dead.) Settings → Pages → Source: GitHub Actions. `docs-deploy.yml` deploys the site on pushes to `main`
  and skips itself until Pages is enabled.

## 7. After the release (verification)

```sh
gh run list --workflow release.yml --limit 3          # check, wheels, github-assets, pypi: all green
gh run list --workflow publish.yml --limit 3          # crates.io publish: green
curl -s https://pypi.org/pypi/ptmlink/X.Y.Z/json | python3 -c 'import json,sys; print(json.load(sys.stdin)["info"]["version"])'
curl -s https://crates.io/api/v1/crates/ptmlink | python3 -c 'import json,sys; print(json.load(sys.stdin)["crate"]["max_version"])'
```

Then check by hand: the docs site (`https://bibymaths.github.io/ptmlink/`) shows the new version; docs.rs has built
`https://docs.rs/ptmlink/X.Y.Z` (the crate's `docs.rs` build uses default features); the Zenodo record has the version
and its files; `pip install ptmlink==X.Y.Z` works in a fresh venv on Linux, and `cargo install ptmlink --version X.Y.Z
--features cli --locked` installs the command line into a temporary root.

## 8. The fitted calibration is not in any release artifact

**0.2.0 is released without a calibration**: `CALIBRATION_PINS` in `src/fetch.rs` is empty, no calibration asset exists, and the
release notes say so (`release-notes/v0.2.0.md`). Skip `calibration-assets.yml` and the steps below for it; they apply to a
later calibration, which can be published for 0.2.0 (as assets of the 0.2.0 GitHub release) or for a later version, and its
pin is code, so a pin merged after the tag ships with the next version (users of 0.2.0 then pass `--sha256`).

The calibration that ptmlink fits is published separately, under CC BY-NC-SA 3.0 (it is derived from the Kinase Library and
from curated resources), as a GitHub release asset with its own Zenodo record. It is never inside the crate, the wheels
or the repository. A release of ptmlink must not contain it. No workflow builds or attaches it: the owner fits it,
writes its licence and attribution files, uploads the three assets by hand, pins its sha256 in `src/fetch.rs` and runs
the read-only check `.github/workflows/calibration-assets.yml` afterwards. The steps, the Zenodo record and the
release-notes sentence are in [`docs/calibration-release.md`](docs/calibration-release.md).

## 9. API stability (the contract test)

ptmweave 0.2.0 was built against the v0.1.0 code (604dc15). Since 0.1.0 (and in 0.2.0) the Python calls it uses are frozen: `fetch`,
`score` (`sites`, `sequences`, `library`, `min_percentile`, `out`, `cache`), `check`, `read`, the edge columns (format v1
plus `score_kind`), the link and site columns and the manifest keys listed in `docs/python.md` ("API stability"). Later
versions may only add keyword arguments, columns and manifest keys; never remove, rename or retype one. Before a
release: `pytest ptmlink-py/tests/test_ptmweave_contract.py` passes (it is part of the normal `pytest -q`). If it fails,
the release is blocked; fix the code additively, never the test.

## Never

- Publish or tag from a dirty tree, or from a branch other than `main`.
- Move, delete or re-create a pushed tag. Publish a new version.
- Run `cargo publish` without `-p ptmlink`.
- Commit anything from the parity reference, or any Kinase Library value, to the repository.
