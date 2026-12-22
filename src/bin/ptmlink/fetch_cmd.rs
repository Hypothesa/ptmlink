//! `ptmlink fetch kinase-library`: the only command that uses the network (through `ptmlink::fetch`).

use crate::args::{CalibrationFetchArgs, FetchArgs, ProgressMode};
use crate::util::{Display, Fail, cache_dir, choose_display, fail};
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};
use ptmlink::fetch::{self, Fetched, FetchedCalibration, Progress, Stage};
use std::io::{IsTerminal, Write};
use std::path::PathBuf;
use std::time::{Duration, Instant};

/// The stage name of a JSON progress line and the label of a bar.
pub fn stage_name(stage: Stage) -> &'static str {
    match stage {
        Stage::Index => "index",
        Stage::Download => "download",
        Stage::Verify => "verify",
        Stage::Extract => "extract",
    }
}

/// Renders the fetch progress: a bar with bytes on a terminal, JSON lines, or nothing.
struct FetchProgress {
    display: Display,
    stage: Option<Stage>,
    bar: Option<ProgressBar>,
    last_json: Option<Instant>,
}

impl FetchProgress {
    fn new(display: Display) -> Self {
        FetchProgress {
            display,
            stage: None,
            bar: None,
            last_json: None,
        }
    }

    fn update(&mut self, p: Progress) {
        match self.display {
            Display::Off => {}
            Display::Json => {
                let changed = self.stage != Some(p.stage);
                let due = self
                    .last_json
                    .is_none_or(|t| t.elapsed() > Duration::from_millis(250));
                let end = p.total == Some(p.done);
                if changed || due || end {
                    self.stage = Some(p.stage);
                    self.last_json = Some(Instant::now());
                    let line = serde_json::json!({
                        "stage": stage_name(p.stage), "done": p.done, "total": p.total,
                    });
                    let _ = writeln!(std::io::stderr(), "{line}");
                }
            }
            Display::Terminal => {
                if self.stage != Some(p.stage) {
                    self.finish();
                    self.stage = Some(p.stage);
                    let target = if std::io::stderr().is_terminal() {
                        ProgressDrawTarget::stderr()
                    } else {
                        ProgressDrawTarget::hidden()
                    };
                    let bar = ProgressBar::with_draw_target(p.total, target);
                    let style = if p.total.is_some() {
                        "{msg} {wide_bar} {bytes}/{total_bytes} [{elapsed_precise} < {eta_precise}]"
                    } else {
                        "{spinner} {msg} [{elapsed_precise}]"
                    };
                    if let Ok(st) = ProgressStyle::with_template(style) {
                        bar.set_style(st);
                    }
                    if p.total.is_none() {
                        bar.enable_steady_tick(Duration::from_millis(120));
                    }
                    bar.set_message(stage_name(p.stage));
                    self.bar = Some(bar);
                }
                if let Some(b) = &self.bar {
                    b.set_position(p.done);
                }
            }
        }
    }

    fn finish(&mut self) {
        if let Some(b) = self.bar.take() {
            b.finish_and_clear();
        }
    }
}

/// Text printed when the fetch is done (stdout).
pub fn summary(f: &Fetched, cache: &std::path::Path) -> String {
    let p = &f.provenance;
    let mut s = String::new();
    let how = match (p.source.as_str(), f.reused) {
        ("installed", _) => {
            "using the installed package (nothing was downloaded or copied)".to_string()
        }
        (_, true) => "already in the cache; nothing was downloaded".to_string(),
        _ => "downloaded and extracted".to_string(),
    };
    s.push_str(&format!("kinase-library: {how}\n"));
    s.push_str(&format!("  databases: {}\n", f.databases.display()));
    if let Some(v) = &p.version {
        s.push_str(&format!("  version: {v}\n"));
    }
    if let Some(h) = &p.sha256 {
        s.push_str(&format!("  sdist sha256: {h}\n"));
    }
    s.push_str(&format!(
        "  licence of the data: {} (non-commercial, share-alike, attribution)\n",
        p.licence
    ));
    if p.source == "installed" {
        s.push_str(&format!(
            "next: ptmlink score --library {} --sites ... --out ...\n",
            f.databases.display()
        ));
    } else {
        s.push_str(&format!(
            "next: ptmlink score --sites ... --out ...   (finds this copy in {})\n",
            cache.display()
        ));
    }
    s
}

pub fn run(a: &FetchArgs, mode: ProgressMode, quiet: bool) -> Result<(), Fail> {
    let cache: PathBuf = cache_dir(a.cache.as_deref())?;
    let fetched = match &a.from_installed {
        Some(path) => fetch::use_installed(path).map_err(|e| {
            fail(e).hint("--from-installed takes the installed `kinase_library` package folder (or its databases/ folder)")
        })?,
        None => {
            let mut bar = FetchProgress::new(choose_display(mode, quiet));
            let opts = fetch::FetchOptions {
                force: a.force,
                ..fetch::FetchOptions::default()
            };
            tracing::info!(version = %a.version, cache = %cache.display(), "fetching kinase-library");
            let r = fetch::fetch_with(&a.version, &cache, &opts, &mut |p| bar.update(p));
            bar.finish();
            r.map_err(|e| {
                fail(e).hint(
                    "check the network, the version (see https://pypi.org/project/kinase-library/), and that the cache folder is writable; or use --from-installed",
                )
            })?
        }
    };
    if !quiet {
        crate::util::out(&summary(&fetched, &cache))?;
    }
    Ok(())
}

/// Text printed when a calibration is installed (stdout): where it is, where it came from, the licence terms.
pub fn calibration_summary(f: &FetchedCalibration) -> String {
    let p = &f.provenance;
    let how = match (p.source.as_str(), f.reused) {
        (_, true) => "already installed; nothing was downloaded or written",
        ("file", _) => "installed from a local file",
        _ => "downloaded and installed",
    };
    let mut s = format!("calibration {}: {how}\n", p.version);
    s.push_str(&format!("  file: {}\n", f.path.display()));
    s.push_str(&format!(
        "  sha256: {} ({})\n",
        p.sha256,
        match p.sha256_from.as_str() {
            "pinned" => "checked against the sha256 pinned in ptmlink",
            "given" => "checked against the --sha256 given",
            _ => "computed here: not checked against any pin",
        }
    ));
    if let Some(u) = &p.url {
        s.push_str(&format!("  url: {u}\n"));
    }
    s.push_str(&format!("  fitted by ptmlink {}\n", p.generator_version));
    s.push_str(&format!(
        "  licence: {} (non-commercial, share-alike, attribution)\n",
        p.licence
    ));
    s.push_str(&format!(
        "next: ptmlink score ... --calibration {}\n",
        f.path.display()
    ));
    s
}

/// `ptmlink fetch calibration`.
pub fn run_calibration(
    a: &CalibrationFetchArgs,
    mode: ProgressMode,
    quiet: bool,
) -> Result<(), Fail> {
    let cache: PathBuf = cache_dir(a.cache.as_deref())?;
    let opts = fetch::CalibrationOptions {
        sha256: a.sha256.clone(),
        force: a.force,
        ..fetch::CalibrationOptions::default()
    };
    // The licence is said first, on stderr, whatever else happens (and also with --quiet: it is not progress).
    let _ = writeln!(std::io::stderr(), "{}", fetch::CALIBRATION_NOTICE);
    let fetched = match &a.from_file {
        Some(file) => fetch::install_calibration_file(file, a.version.as_deref(), &cache, &opts)
            .map_err(|e| {
                fail(e).hint("--from-file takes a calibration.json written by `ptmlink calibrate` (or a release asset)")
            })?,
        None => {
            let version = a
                .version
                .clone()
                .unwrap_or_else(|| ptmlink::VERSION.to_owned());
            let mut bar = FetchProgress::new(choose_display(mode, quiet));
            tracing::info!(version = %version, cache = %cache.display(), "fetching the calibration");
            let r = fetch::fetch_calibration(&version, &cache, &opts, &mut |p| bar.update(p));
            bar.finish();
            r.map_err(|e| {
                fail(e).hint(
                    "see docs/calibration-release.md; or fit your own with `ptmlink calibrate`, or install a file with --from-file",
                )
            })?
        }
    };
    if !quiet {
        crate::util::out(&calibration_summary(&fetched))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ptmlink::fetch::Provenance;

    fn fetched(source: &str, reused: bool) -> Fetched {
        Fetched {
            databases: "/c/kinase-library/1.8.0/databases".into(),
            provenance: Provenance {
                source: source.into(),
                package: "kinase-library".into(),
                version: (source != "installed").then(|| "1.8.0".to_string()),
                url: None,
                sha256: None,
                path: None,
                licence: fetch::LICENCE.into(),
                retrieved: "2026-12-21".into(),
                ptmlink_version: "0.1.0".into(),
            },
            reused,
        }
    }

    #[test]
    fn the_summary_names_the_licence_and_the_next_step() {
        let s = summary(&fetched("pypi-sdist", false), std::path::Path::new("/c"));
        assert!(
            s.contains("downloaded")
                && s.contains("CC BY-NC-SA 3.0")
                && s.contains("version: 1.8.0")
        );
        let s = summary(&fetched("pypi-sdist", true), std::path::Path::new("/c"));
        assert!(s.contains("nothing was downloaded"));
        let s = summary(&fetched("installed", true), std::path::Path::new("/c"));
        assert!(s.contains("--library /c/kinase-library/1.8.0/databases"));
    }

    #[test]
    fn stage_names_are_stable() {
        assert_eq!(stage_name(Stage::Index), "index");
        assert_eq!(stage_name(Stage::Download), "download");
        assert_eq!(stage_name(Stage::Verify), "verify");
        assert_eq!(stage_name(Stage::Extract), "extract");
    }
}
