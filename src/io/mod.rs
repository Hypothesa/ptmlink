//! The result bundle: `links.parquet` (and `links.csv`), `edges.parquet`, `sites.csv` and `manifest.json` (spec
//! section 6), written as the links are produced.
//!
//! # Use
//!
//! ```text
//! let mut w = BundleWriter::create(dir, spec)?;                 // checks the folder, opens the files
//! let stats = links::score_stream(&cache, &sites, &opts, &ctl, |c| w.write_chunk(c))?;
//! w.finish(&stats, &timings)?;                                  // sites.csv, then manifest.json last
//! ```
//!
//! [`BundleWriter`] holds one chunk of links at a time: `links.parquet` and `edges.parquet` get a row group each time
//! 131 072 rows have collected, so the memory is a chunk plus a row group, not the run. [`write_bundle`] does the same
//! for links that are already in memory. **`manifest.json` is written last**: a folder without it is an
//! unfinished run. The writer refuses a folder that already holds anything unless `overwrite` is set, and `overwrite`
//! replaces only the five files of a bundle.
//!
//! # Files
//!
//! * `links.parquet`: the columns of [`LINKS_COLUMNS`], one row per kept (site, enzyme) pair, in the order the scorer
//!   gives (input-site order, within a site rank order). Compression is **Snappy**: every parquet reader supports it
//!   (pyarrow, pandas, R, DuckDB, ptmweave's pandas) with no optional codec library, and the `snap` codec is the only
//!   one this crate enables, which keeps the build small and the MSRV at 1.85. Zstd would be about a third smaller; it
//!   is not worth a C dependency. `links.csv` (with [`BundleSpec::csv`]) has the same columns and rows.
//!   A value that does not exist is null (empty in the CSV): a percentile or score that is NaN, a rank of 0 (not
//!   taken), an enzyme without an accession. Missing is never zero. `input_row` is the one column added to the
//!   spec's list: a site given only by its window has no `site_id`, and `input_row` joins every link to `sites.csv`.
//! * `edges.parquet`: the same links as edges of **ptmweave network format v1**. Columns, order, types and
//!   enumerations are those of ptmweave `EDGE_COLUMNS` and `schema/network-v1.schema.json` (read 2026-12-21):
//!   `source_id` = the enzyme's UniProt accession, `target_id` = the site id, `edge_type` `enzyme->site`, `sign` +1
//!   (int8), `score` = the percentile (v0.1; null when none), `evidence_class` `predicted`, `source_db`
//!   `kinase_library` (the data source; ptmlink's own name, version and commit are the manifest's `generator`),
//!   `db_version` = the library version of the manifest (null when it could not be read), `reference` = the two
//!   papers' DOIs as `doi:...;doi:...`, `licence` `CC BY-NC-SA 3.0`, and `score_kind` (ptmlink's eleventh column;
//!   `percentile` in v0.1, `probability` in v0.2). A link needs both ids to be an edge: one without an enzyme
//!   accession or without a site id is not written to `edges.parquet` and is counted in the manifest
//!   (`counts.edges.not_written`, by reason). **One row per (`source_id`, `target_id`)**: the links of a pair (one per
//!   matrix of the kinase accession) collapse to the one with the highest `score`, then the higher `log2_score`, then
//!   the smaller matrix name (`src/io/dedup.rs`); the rule is the manifest's `edges.dedup_rule` and the counts are
//!   `counts.edges.links_with_ids`, `written` and `collapsed`. Edges are in the order of their winning link in
//!   `links.parquet` (input-site order, then the scorer's rank order), so the same run writes the same rows; they are
//!   not sorted by ptmweave's key (the writer streams; ptmweave sorts on read). `links.parquet` keeps one row per
//!   matrix.
//! * With a calibration (`BundleWriter::create_calibrated`, `ptmlink score --calibration`) `links.parquet` has a last
//!   nullable `probability` column, and the edge of each pair is the link with the highest probability (ties: the higher
//!   `log2_score`, then the smaller matrix name; `DEDUP_RULE_PROBABILITY`), with `score` = that probability and
//!   `score_kind` `probability`. `ptmlink check` verifies the derivation under that score.
//! * `sites.csv`: **every** input row, used or not, with `status`, `reason` (stable code), `detail` (a sentence) and the
//!   number of links kept for it.
//! * `manifest.json`: see [`manifest`]; its JSON Schema is `schema/manifest.schema.json`.
//!
//! The schemas of the tables are `schema/links.schema.json` and `schema/edges.schema.json` (a copy ships in the
//! Python package); tests compare the written parquet files with them.

pub mod check;
mod content;
mod csvw;
pub(crate) mod dedup;
pub(crate) mod derive;
pub mod manifest;
mod tables;
mod writer;

pub use check::{CheckReport, Finding, Severity, check_bundle, check_bundle_against};
pub use tables::{EDGE_COLUMNS, GATE_COLUMN, LINKS_COLUMNS, PROBABILITY_COLUMN};
pub use writer::{
    BundleError, BundleSpec, BundleSummary, BundleWriter, InputFile, InputLicence, LibraryInfo,
    SequenceInfo, write_bundle,
};

/// The manifest's `format` value.
pub const MANIFEST_FORMAT: &str = "ptmlink-links/1";
/// `edges.parquet` `source_db`: the data source, which is the key ptmweave uses for `sources=` and `min_score=`.
/// ptmlink itself is named in the manifest's `generator`.
pub const EDGE_SOURCE_DB: &str = "kinase_library";
/// `edges.parquet` `score_kind` of v0.1: `score` is the percentile (v0.2 writes `probability`).
pub const EDGE_SCORE_KIND: &str = "percentile";
/// `edges.parquet` `score_kind` of a run with a calibration: `score` is the calibrated probability of the winning link.
pub const EDGE_SCORE_KIND_PROBABILITY: &str = "probability";
/// Licence of the Kinase Library data (and so of every edge), spec section 3.
pub const KL_LICENCE: &str = "CC BY-NC-SA 3.0";
/// Git commit this crate was built from, when the build ran in a git checkout of it; `None` for a crate from
/// crates.io or a source archive (see `build.rs`).
pub const GIT_COMMIT: Option<&str> = option_env!("PTMLINK_GIT_COMMIT");

/// The current UTC time as `YYYY-MM-DDTHH:MM:SSZ`, for [`BundleSpec::created`]. A clock before 1970 gives the
/// epoch.
pub fn utc_now() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    utc_from_unix(secs)
}

/// `YYYY-MM-DDTHH:MM:SSZ` of a Unix time (proleptic Gregorian calendar, after H. Hinnant's days-from-civil).
pub fn utc_from_unix(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

#[cfg(test)]
mod tests {
    use super::utc_from_unix;

    #[test]
    fn unix_time_to_utc_text() {
        assert_eq!(utc_from_unix(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_from_unix(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(utc_from_unix(1_797_814_861), "2026-12-21T01:01:01Z");
    }
}
