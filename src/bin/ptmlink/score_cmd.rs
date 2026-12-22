//! `ptmlink score`: read sites, score them against the Kinase Library, write the bundle.

use crate::args::{ScoreArgs, score_options};
use crate::util::{Fail, Reporter};
use ptmlink::data::cache::Origin;
use ptmlink::io::BundleSummary;
use ptmlink::links::ScoreStats;
use ptmlink::pipeline::{ScoreRequest, run_score};
use ptmlink::sites::SiteTable;
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

/// The text printed at the end of a run (stdout).
pub fn summary(
    out: &Path,
    table: &SiteTable,
    stats: &ScoreStats,
    bundle: &BundleSummary,
    mode: &str,
    timings: &[(String, f64)],
) -> String {
    let r = &table.report;
    let (links, edges_not_written, edges_collapsed) = (
        bundle.links,
        bundle.edges_not_written,
        bundle.edges_collapsed,
    );
    let mut s = String::new();
    let _ = writeln!(
        s,
        "sites: {} rows, {} scored, {} not scored",
        r.input_rows,
        r.used,
        r.unused_total()
    );
    for (reason, n) in &r.unused {
        let _ = writeln!(s, "  not scored: {n:>6}  {reason}");
    }
    let _ = writeln!(
        s,
        "links: {} scored, {} kept, {} removed: by min-percentile {}, by no percentile {}, by top-k {}",
        stats.links_evaluated,
        links,
        stats.dropped_min_percentile + stats.dropped_no_percentile + stats.dropped_top_k,
        stats.dropped_min_percentile,
        stats.dropped_no_percentile,
        stats.dropped_top_k,
    );
    let _ = writeln!(
        s,
        "  scored sites with no kept link: {}",
        stats.sites_zero_links
    );
    if edges_not_written > 0 {
        let _ = writeln!(
            s,
            "  links without an edge (no enzyme accession or site id): {edges_not_written}"
        );
    }
    if edges_collapsed > 0 {
        let _ = writeln!(
            s,
            "  links collapsed into the better link of the same enzyme accession and site (one edge per pair): {edges_collapsed}"
        );
    }
    let _ = writeln!(s, "{mode}");
    let t: Vec<String> = timings
        .iter()
        .map(|(k, v)| format!("{k} {v:.2}s"))
        .collect();
    let _ = writeln!(s, "timings: {}", t.join(", "));
    let _ = writeln!(s, "bundle: {}", out.display());
    let _ = writeln!(
        s,
        "licence: the links derive from the Kinase Library (CC BY-NC-SA 3.0: non-commercial, share-alike, attribution); see manifest.json"
    );
    s
}

/// The scoring mode, the library version and the known limits, as one stdout line (review phase 4+5, I3).
pub fn mode_line(no_parity: bool, version: Option<&str>, verified: bool) -> String {
    if no_parity {
        return "scoring: exact (not rounded); no parity claim".to_string();
    }
    let claim = if verified {
        "parity claimed".to_string()
    } else {
        "parity NOT claimed".to_string()
    };
    format!(
        "scoring: batch route of kinase-library {} (parity target); library version: {} ({claim}); known limits: half-way cells can differ by 0.001, windows other than 15 residues are refused; see docs/method.md",
        ptmlink::percentile::PARITY_TARGET_VERSION,
        version.unwrap_or("unknown"),
    )
}

/// The gate lines of the summary.
pub fn gate_summary(g: &ptmlink::expression::GateCounts) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "gate: links with the kinase detected {}, not detected {}, unknown (null) {}; kinases of the kinome detected {}, not {} (a flag, no link is dropped)",
        g.links_true,
        g.links_false,
        g.links_null_total(),
        g.kinases_detected,
        g.kinases_not_detected,
    );
    for (reason, n) in &g.links_null {
        let _ = writeln!(s, "  null gate: {n:>6}  {reason}");
    }
    s
}

/// The calibration lines of the summary.
pub fn calibration_summary(c: &ptmlink::calibrate::model::CalibrationCounts, file: &str) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "calibration {file}: probability for {} of {} links, null for {} (edges.parquet score is the probability)",
        c.with_probability,
        c.links,
        c.null_total()
    );
    for (reason, n) in &c.null_by_reason {
        let _ = writeln!(s, "  null probability: {n:>6}  {reason}");
    }
    for (feature, n) in &c.imputed {
        let _ = writeln!(
            s,
            "  imputed {feature}: {n:>6} links (missing indicator set, never silent zero)"
        );
    }
    s
}

/// The context lines of the summary, per network.
pub fn context_summary(counts: &ptmlink::context::ContextCounts) -> String {
    let mut s = String::new();
    for (name, c) in [("omnipath", counts.omnipath()), ("string", counts.string())] {
        match c {
            None => {
                let _ = writeln!(s, "context {name}: not given, its columns are null");
            }
            Some(c) => {
                let (sp, sm) = c.substrates();
                let _ = writeln!(
                    s,
                    "context {name}: kinases in the network {}, not {}; substrates in the network {}, not {}; links with null context {} of {}",
                    c.kinases_present(),
                    c.kinases_missing(),
                    sp,
                    sm,
                    c.null_raw(),
                    c.links(),
                );
                for (reason, n) in c.null_by_reason() {
                    let _ = writeln!(s, "  null context: {n:>6}  {reason}");
                }
                if c.not_converged() > 0 {
                    let _ = writeln!(
                        s,
                        "  walks that did not converge: {} ({} links); values written, see manifest.json",
                        c.not_converged(),
                        c.links_non_converged_source()
                    );
                }
            }
        }
    }
    s
}

pub fn run(a: &ScoreArgs, reporter: &Reporter, quiet: bool) -> Result<(), Fail> {
    let started = Instant::now();
    let context = a.network.to_options().map_err(|m| {
        Fail::new(m).hint("give a network (--omnipath DIR, or --string-links with --string-aliases and --string-threshold) with --rwr-restart, --rwr-tol and --rwr-max-iter")
    })?;
    if let Some(n) = a.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| Fail::new(format!("cannot set {n} threads: {e}")))?;
    }
    let req = ScoreRequest {
        sites: a.sites.clone(),
        sites_label: None,
        sequences: a.sequences.clone(),
        sequences_label: None,
        library: a.library.clone(),
        library_version: a.library_version.clone(),
        cache: a.cache.clone(),
        out: a.out.clone(),
        options: score_options(a),
        csv: a.csv,
        overwrite: a.overwrite,
        verify: a.verify,
        context,
        expressed: a.expressed.clone(),
        expressed_label: None,
        calibration: a.calibration.clone(),
    };
    let done = run_score(&req, reporter)?;
    tracing::info!(library = %done.databases.display(), "Kinase Library read");
    match &done.origin {
        Origin::Loaded => tracing::info!("compact cache loaded"),
        Origin::Rebuilt { reason: None } => tracing::info!("compact cache built"),
        _ => {}
    }
    for w in &done.warnings {
        tracing::warn!("{w}");
    }
    reporter.finish();
    if !quiet {
        let mut all = done.timings.clone();
        all.push(("total".to_string(), started.elapsed().as_secs_f64()));
        let text = summary(
            &a.out,
            &done.table,
            &done.stats,
            &done.summary,
            &mode_line(
                a.no_parity,
                done.library_version.as_deref(),
                done.parity_library_verified,
            ),
            &all,
        );
        let mut text = text;
        if let Some(c) = &done.summary.context {
            text.push_str(&context_summary(c));
        }
        if let Some(g) = &done.summary.gate {
            text.push_str(&gate_summary(g));
        }
        if let (Some(c), Some(p)) = (&done.summary.calibration, &a.calibration) {
            text.push_str(&calibration_summary(c, &p.display().to_string()));
        }
        crate::util::out(&text)
            .map_err(|f| f.hint("the bundle was written; only the summary could not be printed"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_summary_lists_every_reason_and_the_licence() {
        use ptmlink::sites::{SiteOptions, read};
        let fx = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
        let (st, _) =
            ptmlink::seq::SequenceStore::read_fasta(&fx.join("seq/invented.fasta")).unwrap();
        let t = read(
            &fx.join("sites/shape1.csv"),
            Some(&st),
            &SiteOptions::default(),
        )
        .unwrap();
        let s = summary(
            Path::new("out"),
            &t,
            &ScoreStats::default(),
            &BundleSummary {
                dir: Path::new("out").to_path_buf(),
                links: 0,
                edges: 0,
                sites: 0,
                edges_not_written: 0,
                edges_collapsed: 0,
                context: None,
                gate: None,
                calibration: None,
            },
            "scoring: x",
            &[("read".into(), 0.5)],
        );
        for (reason, n) in &t.report.unused {
            assert!(s.contains(&format!("{n:>6}  {reason}")));
        }
        assert!(
            s.contains("CC BY-NC-SA 3.0") && s.contains("read 0.50s") && s.contains("bundle: out")
        );
    }

    #[test]
    fn the_mode_line_claims_parity_only_for_a_verified_library() {
        let known = mode_line(false, Some("1.8.0"), true);
        assert!(
            known.contains("library version: 1.8.0 (parity claimed)"),
            "{known}"
        );
        let unknown = mode_line(false, None, false);
        assert!(
            unknown.contains("library version: unknown (parity NOT claimed)"),
            "{unknown}"
        );
        assert!(unknown.contains("half-way") && unknown.contains("docs/method.md"));
        assert!(mode_line(true, None, false).contains("no parity claim"));
    }
}
