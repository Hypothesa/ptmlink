# Kickstart prompt

Paste this into Claude Code, started in the root of a fresh clone of `bibymaths/ptmlink`, with the Superpowers plugin
installed.

---

Build ptmlink v0.1.0 and v0.2.0 end to end, in this session, at release quality.

1. Read `CLAUDE.md`, then `docs/superpowers/specs/2026-12-21-ptmlink-design.md` (the authority) and
   `docs/superpowers/plans/2026-12-21-ptmlink-implementation.md` (the task list). The design is approved: skip
   brainstorming and plan-writing, and execute the plan with `superpowers:subagent-driven-development`, one fresh
   subagent per task, test-first (`superpowers:test-driven-development`), with a code review after each phase
   (`superpowers:requesting-code-review`) and `superpowers:verification-before-completion` before anything is called
   done.
2. Clone the reference repositories read-only next to this one, shallow: `bibymaths/ptmcurve` (Rust conventions, CI,
   publish, progress) and `bibymaths/ptmweave` (identifiers, format v1, licence handling, Zensical docs, brand,
   community files, check tools). Copy their patterns, not their content.
3. Work phases 0–7 on branch `feat/v0.1`, one Conventional Commit per task. Keep the plan's checkboxes and the
   CHANGELOG current as you go. At the end of phase 7, push the branch and open a PR to `main` whose description has
   the verification evidence (real command output), what was not run, and the exact release commands for me. Do not
   wait for my review: continue with phases 8–11 on `feat/v0.2` (branched from `feat/v0.1`), and open its PR the same
   way at the end.
4. Gates you must not bypass: the parity gate against `kinase-library==1.8.0` (spec section 9; the CI `parity` job
   must pass on the PR), `tools/check_public_safe.py` (no Kinase Library data or derived per-link values anywhere in
   git), clippy with `-D warnings`, docs with `-D warnings`, cargo-deny, the Python tests on 3.11 and 3.14. A gate that
   fails is a finding: report it in the PR and fix the cause; never loosen a test or a tolerance to pass.
5. Monitor yourself: after each phase, post a short status (done, evidence, next, risks) as a PR comment once the
   PR exists, and keep `docs/superpowers/plans/…` ticked. If CI fails on the pushed branch, read the logs and fix it
   before moving on.
6. Decided, do not ask again: network context uses **both** OmniPath (via ptmweave) and STRING v12 as separate
   features; the fitted calibration is **published separately** under CC BY-NC-SA 3.0 as a GitHub release asset and
   its own Zenodo record, never inside the BSD crate, wheels or repository (spec 5.4). Stop and ask me only for the
   remaining **open** decision (which curated-pair resources go into the published calibration, from
   `benchmarks/reports/CURATED_SOURCES.md`), for a real dataset for the benchmark (plan 10.2), or if a hard rule in
   `CLAUDE.md` would otherwise be broken. Never push to `main`, tag, publish or deploy.
7. Finish with a final report: what shipped in each PR, the parity and benchmark results with their numbers, speed,
   what was not run, open questions, and the commands for me to merge, tag `v0.1.0` and `v0.2.0`, and publish.
