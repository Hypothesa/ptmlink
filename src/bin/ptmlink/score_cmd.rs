//! `ptmlink score`: read sites, score them against the Kinase Library, write the bundle.

use crate::args::{ScoreArgs, score_options};
use crate::util::{
    Fail, Reporter, cache_dir, check_out_dir, fail, read_sequences, resolve_library,
};
use ptmlink::data::KinaseLibrary;
use ptmlink::data::cache::{Origin, load_or_build_verified, load_or_build_with_progress};
use ptmlink::io::{BundleSpec, BundleWriter, LibraryInfo, SequenceInfo, utc_now};
use ptmlink::links::{ScoreControl, ScoreStats, score_stream};
use ptmlink::progress::{Progress, ProgressUpdate, Stage};
use ptmlink::sites::{self, SiteOptions, SiteTable};
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

/// Where the library came from, for the manifest: the `provenance.json` that `fetch` wrote next to `databases/`, else
/// the folder itself as an installed copy.
pub fn library_info(databases: &Path) -> LibraryInfo {
    let prov = databases.parent().map(|p| p.join("provenance.json"));
    if let Some(p) = prov.filter(|p| p.is_file()) {
        match LibraryInfo::read_provenance(&p) {
            Ok(info) => return info,
            Err(e) => tracing::warn!(
                "cannot read {}: {e}; recording the folder only",
                p.display()
            ),
        }
    }
    LibraryInfo {
        source: Some("installed".into()),
        path: Some(databases.display().to_string()),
        ..LibraryInfo::default()
    }
}

/// The text printed at the end of a run (stdout).
pub fn summary(
    out: &Path,
    table: &SiteTable,
    stats: &ScoreStats,
    links: u64,
    edges_not_written: u64,
    timings: &[(String, f64)],
) -> String {
    let r = &table.report;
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
        "links: {} scored, {} kept, {} removed (min-percentile {}, no percentile {}, top-k {})",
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

pub fn run(a: &ScoreArgs, reporter: &Reporter, quiet: bool) -> Result<(), Fail> {
    let started = Instant::now();
    check_out_dir(&a.out, a.overwrite)?;
    let cache = cache_dir(a.cache.as_deref())?;
    let databases = resolve_library(a.library.as_deref(), &cache, &a.library_version)?;
    if let Some(n) = a.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| Fail::new(format!("cannot set {n} threads: {e}")))?;
    }
    let options = score_options(a);

    // Library and compact cache.
    let t0 = Instant::now();
    let lib = KinaseLibrary::open(&databases).map_err(|e| {
        fail(e).hint("--library takes the Kinase Library `databases/` folder; `ptmlink fetch kinase-library` makes one")
    })?;
    tracing::info!(library = %databases.display(), "reading the Kinase Library");
    let loaded = if a.verify {
        reporter.update(&ProgressUpdate {
            stage: Stage::BuildCache,
            done: 0,
            total: None,
        });
        load_or_build_verified(&lib, &cache)
    } else {
        load_or_build_with_progress(&lib, &cache, reporter)
    };
    let (kl_cache, origin) = loaded.map_err(|e| {
        fail(e).hint("the cache folder must be writable (--cache DIR or PTMLINK_CACHE); the library files must be complete: try `ptmlink fetch kinase-library --force`")
    })?;
    match &origin {
        Origin::Loaded => tracing::info!("compact cache loaded"),
        Origin::Rebuilt { reason: None } => tracing::info!("compact cache built"),
        Origin::Rebuilt { reason: Some(why) } => {
            tracing::warn!("compact cache rebuilt, the old file was not usable: {why}");
        }
        _ => {}
    }
    for w in kl_cache.warnings() {
        tracing::warn!("library: {} {:?}: {}", w.subject, w.kind, w.reason);
    }
    let t_load = t0.elapsed().as_secs_f64();

    // Sequences and sites.
    let t1 = Instant::now();
    reporter.update(&ProgressUpdate {
        stage: Stage::Read,
        done: 0,
        total: None,
    });
    let seqs = match &a.sequences {
        Some(p) => Some((p, read_sequences(p)?)),
        None => None,
    };
    let table = sites::read(&a.sites, seqs.as_ref().map(|(_, (s, _))| s), &SiteOptions::default())
        .map_err(|e| {
            fail(e).hint("a sites table has uniprot, residue, position (and ptm), or site_id, or window columns; `ptmlink inspect` shows how a file is read")
        })?;
    reporter.update(&ProgressUpdate {
        stage: Stage::Read,
        done: 1,
        total: Some(1),
    });
    let t_read = t1.elapsed().as_secs_f64();
    if table.report.used == 0 {
        tracing::warn!(
            "no row can be scored ({} rows, all unused); the bundle will list them in sites.csv. Run `ptmlink inspect` for the reasons",
            table.report.input_rows
        );
    }

    let spec = BundleSpec {
        sites: &table,
        sites_file: Some(a.sites.display().to_string()),
        sequences: seqs
            .as_ref()
            .map(|(p, (st, rep))| SequenceInfo::from_read(p.display().to_string(), st, rep)),
        cache: &kl_cache,
        library: library_info(&databases),
        options,
        input_licences: Vec::new(),
        csv: a.csv,
        overwrite: a.overwrite,
        created: utc_now(),
        deterministic: false,
    };
    let mut writer = BundleWriter::create(&a.out, spec).map_err(|e| {
        fail(e).hint("the --out folder must be writable and empty (or pass --overwrite)")
    })?;
    let mut control = ScoreControl::default();
    control.progress = reporter;
    let stats = score_stream(&kl_cache, &table, &options, &control, |chunk| {
        writer.write_chunk(chunk)
    })
    .map_err(|e| Fail::new(e.to_string()).hint("this is a scoring or writing failure; the output folder holds no manifest.json and is not a complete bundle"))?;
    let timings = vec![
        ("load_cache".to_string(), t_load),
        ("read".to_string(), t_read),
    ];
    let summary_timings_extra = timings.clone();
    let done = writer.finish(&stats, &timings).map_err(|e| {
        Fail::new(e.to_string())
            .hint("the output folder holds no manifest.json and is not a complete bundle")
    })?;
    reporter.finish();
    if !quiet {
        let mut all = summary_timings_extra;
        all.push(("total".to_string(), started.elapsed().as_secs_f64()));
        print!(
            "{}",
            summary(
                &a.out,
                &table,
                &stats,
                done.links,
                done.edges_not_written,
                &all
            )
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_folder_without_provenance_is_recorded_as_installed() {
        let d = tempfile::tempdir().unwrap();
        let info = library_info(d.path());
        assert_eq!(info.source.as_deref(), Some("installed"));
        assert_eq!(info.path.as_deref(), d.path().to_str());
        assert!(info.version.is_none() && info.sdist_sha256.is_none());
    }

    #[test]
    fn the_provenance_next_to_databases_is_used() {
        let d = tempfile::tempdir().unwrap();
        let db = d.path().join("databases");
        std::fs::create_dir(&db).unwrap();
        std::fs::write(
            d.path().join("provenance.json"),
            r#"{"source":"pypi-sdist","package":"kinase-library","version":"1.8.0","url":"https://x/y.tgz","sha256":null,"path":null,"retrieved":"2026-12-21"}"#,
        )
        .unwrap();
        let info = library_info(&db);
        assert_eq!(info.source.as_deref(), Some("pypi-sdist"));
        assert_eq!(info.version.as_deref(), Some("1.8.0"));
    }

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
            0,
            0,
            &[("read".into(), 0.5)],
        );
        for (reason, n) in &t.report.unused {
            assert!(s.contains(&format!("{n:>6}  {reason}")));
        }
        assert!(
            s.contains("CC BY-NC-SA 3.0") && s.contains("read 0.50s") && s.contains("bundle: out")
        );
    }
}
