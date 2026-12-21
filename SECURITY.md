# Security policy

## Supported versions

Only the latest released version gets fixes.

## Reporting a vulnerability

Please **do not open a public issue**. Use GitHub's private vulnerability reporting instead: *Security* tab of
[bibymaths/ptmlink](https://github.com/bibymaths/ptmlink) → *Report a vulnerability*. Include the version, the input
that triggers the problem (or a minimal synthetic one), and what happens.

You should get an acknowledgement within 7 days. Once a fix is released, the advisory is published, credited to you
unless you prefer otherwise.

## Scope

ptmlink reads files produced by other software (CSV, TSV, parquet, FASTA, JSON) and downloads and unpacks one archive
(`ptmlink fetch`). Relevant problems include crashes, unbounded memory or time on malformed input, an archive entry
that would be written outside the cache directory, a download whose checksum is not checked, and any path where a
malformed file could make the program write outside the requested output directory. Dependencies are checked in CI
with `cargo deny` (RustSec advisories, licences, sources).
