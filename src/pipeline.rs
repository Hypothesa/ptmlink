//! The score pipeline shared by the command line and the Python bindings: resolve the Kinase Library, load the
//! compact cache, read the sequences and the sites, score, and write the bundle.
//!
//! [`run_score`] is the one place this wiring lives. It prints nothing and logs nothing: what a caller may want to
//! show comes back in [`ScoreOutcome`] (the warnings, how the cache was obtained, the counts) and failures are a
//! [`PipelineError`] with a [`ErrorKind`] (so a front end can pick an exception type or an exit code) and an optional
//! hint that says what to do. Thread pools, progress rendering and the summary text are the caller's.

use crate::calibrate::facts::RunFacts;
use crate::calibrate::model::Calibration;
use crate::context::{ContextOptions, ContextTable, KinaseSet};
use crate::data::cache::{
    Origin, cache_dir as default_cache_dir, load_or_build_verified, load_or_build_with_progress,
};
use crate::data::{DataError, KinaseLibrary};
use crate::expression::{ExpressionError, ExpressionTable};
use crate::io::BundleError;
use crate::io::{BundleSpec, BundleSummary, BundleWriter, LibraryInfo, SequenceInfo, utc_now};
use crate::links::{ScoreControl, ScoreStats, StreamError, score_stream};
use crate::progress::{Progress, ProgressUpdate, Stage};
use crate::score::{Options, ScoreError};
use crate::seq::{ReadReport, SequenceStore};
use crate::sites::{self, SiteOptions, SiteTable};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// PyPI name of the Kinase Library; a folder of the fetched copy is `<cache>/kinase-library/<version>/databases`.
/// Equal to `fetch::PACKAGE` (a test checks that when the `fetch` feature is on).
const PACKAGE: &str = "kinase-library";

/// What kind of problem stopped the run, for a front end that maps failures to exception types or exit codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ErrorKind {
    /// The sites or sequences the caller gave, or an option value, cannot be used.
    Input,
    /// The Kinase Library folder or the compact cache is missing or unusable.
    Data,
    /// Fetching the Kinase Library failed (network, digest, version). [`run_score`] never returns it; front ends that
    /// call `crate::fetch` (feature `fetch`) use it.
    Fetch,
    /// The output folder cannot be used, or the bundle could not be written.
    Bundle,
    /// Scoring failed.
    Score,
    /// The progress reporter asked for the run to stop ([`Progress::cancelled`]); no `manifest.json` was written.
    Cancelled,
}

/// A failure the user can act on: what went wrong, and what to do about it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PipelineError {
    /// What stopped the run.
    pub kind: ErrorKind,
    /// What went wrong.
    pub message: String,
    /// What to do about it, when there is something to say.
    pub hint: Option<String>,
}

impl PipelineError {
    /// An error without a hint.
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> Self {
        PipelineError {
            kind,
            message: message.into(),
            hint: None,
        }
    }

    /// Add the hint.
    pub fn hint(mut self, hint: impl Into<String>) -> Self {
        self.hint = Some(hint.into());
        self
    }
}

impl std::fmt::Display for PipelineError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for PipelineError {}

/// The cache folder: `arg` if given, else `PTMLINK_CACHE`, else the platform folder.
pub fn cache_dir(arg: Option<&Path>) -> Result<PathBuf, PipelineError> {
    match arg {
        Some(p) => Ok(p.to_path_buf()),
        None => default_cache_dir().ok_or_else(|| {
            PipelineError::new(ErrorKind::Data, "no cache folder could be determined")
                .hint("pass --cache DIR, or set PTMLINK_CACHE (or HOME)")
        }),
    }
}

/// The `databases/` folder to score with: `library` as given, else the copy `fetch` put in the cache.
pub fn resolve_library(
    library: Option<&Path>,
    cache: &Path,
    version: &str,
) -> Result<PathBuf, PipelineError> {
    match library {
        Some(p) if p.is_dir() => Ok(p.to_path_buf()),
        Some(p) => Err(PipelineError::new(
            ErrorKind::Data,
            format!("{}: not a folder", p.display()),
        )
        .hint("--library takes the Kinase Library `databases/` folder; or run `ptmlink fetch kinase-library` and omit --library")),
        None => {
            let p = cache.join(PACKAGE).join(version).join("databases");
            if p.is_dir() {
                Ok(p)
            } else {
                Err(PipelineError::new(
                    ErrorKind::Data,
                    format!("no Kinase Library found at {}", p.display()),
                )
                .hint("run `ptmlink fetch kinase-library` first (or point --library at a databases/ folder, or set --cache)"))
            }
        }
    }
}

/// Refuse a non-empty output folder before any work is done, unless `overwrite`.
pub fn check_out_dir(out: &Path, overwrite: bool) -> Result<(), PipelineError> {
    if overwrite {
        return Ok(());
    }
    let busy = match std::fs::read_dir(out) {
        Ok(mut it) => it.next().is_some(),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
        Err(e) => {
            return Err(PipelineError::new(
                ErrorKind::Bundle,
                format!("{}: {e}", out.display()),
            ));
        }
    };
    if busy {
        Err(
            PipelineError::new(ErrorKind::Bundle, format!("{} is not empty", out.display()))
                .hint("choose another --out folder, or pass --overwrite to replace the files of an earlier bundle"),
        )
    } else {
        Ok(())
    }
}

/// Refuse an input (sites, sequences or the library folder) that lies inside the output folder. Paths are compared
/// after resolving `..` and symlinks, so `out/sub/../sites.csv` is caught. Without this, `--overwrite` could replace
/// the user's own `sites.csv` with ptmlink's, and the manifest would describe a file that no longer exists.
pub fn check_inputs_outside_out(out: &Path, inputs: &[(&str, &Path)]) -> Result<(), PipelineError> {
    let Ok(out_c) = std::fs::canonicalize(out) else {
        // The folder does not exist yet, so nothing can be inside it.
        return Ok(());
    };
    for (what, path) in inputs {
        if let Ok(p) = std::fs::canonicalize(path) {
            if p.starts_with(&out_c) {
                return Err(PipelineError::new(
                    ErrorKind::Bundle,
                    format!(
                        "the {what} {} is inside the output folder {}",
                        path.display(),
                        out.display()
                    ),
                )
                .hint("write the bundle to a folder that holds none of the inputs; --overwrite replaces the bundle files of that folder (links.parquet, links.csv, edges.parquet, sites.csv, manifest.json)"));
            }
        }
    }
    Ok(())
}

/// True when the first non-blank byte is `>` (a FASTA file).
pub fn looks_like_fasta(head: &[u8]) -> bool {
    head.iter()
        .find(|b| !b.is_ascii_whitespace())
        .is_some_and(|&b| b == b'>')
}

/// A sequences file read as FASTA or as a table, by looking at its first bytes (not its name).
pub fn read_sequences(path: &Path) -> Result<(SequenceStore, ReadReport), PipelineError> {
    use std::io::Read;
    let mut head = [0u8; 4096];
    let n = std::fs::File::open(path)
        .and_then(|mut f| f.read(&mut head))
        .map_err(|e| PipelineError::new(ErrorKind::Input, format!("{}: {e}", path.display())))?;
    let r = if looks_like_fasta(&head[..n]) {
        SequenceStore::read_fasta(path)
    } else {
        SequenceStore::read_table(path)
    };
    r.map_err(|e| {
        PipelineError::new(ErrorKind::Input, e.to_string())
            .hint("--sequences takes a UniProt FASTA (>sp|ACC|NAME) or a table with uniprot and sequence columns")
    })
}

/// Where the library came from, for the manifest: the `provenance.json` that `fetch` wrote next to `databases/`, else
/// the folder itself as an installed copy. The second value is a warning when the provenance file was there but
/// could not be read.
pub fn library_info(databases: &Path) -> (LibraryInfo, Option<String>) {
    let prov = databases.parent().map(|p| p.join("provenance.json"));
    let mut warning = None;
    if let Some(p) = prov.filter(|p| p.is_file()) {
        match LibraryInfo::read_provenance(&p) {
            Ok(info) => return (info, None),
            Err(e) => {
                warning = Some(format!(
                    "cannot read {}: {e}; recording the folder only",
                    p.display()
                ));
            }
        }
    }
    (
        LibraryInfo {
            source: Some("installed".into()),
            version: installed_version(databases),
            path: Some(databases.display().to_string()),
            ..LibraryInfo::default()
        },
        warning,
    )
}

/// The version of an installed `kinase_library` package, read from the `Version:` line of the `METADATA` file of its
/// `kinase_library-<version>.dist-info` folder next to the package (`site-packages/kinase_library/databases` has
/// `site-packages/kinase_library-1.8.0.dist-info`; checked against the pip install on 2026-12-21). `None` when the
/// folder is not laid out like that, when there is not exactly one such `dist-info`, or when the line is missing or
/// odd: a version is never guessed (review phase 4+5, I3).
pub fn installed_version(databases: &Path) -> Option<String> {
    let package = databases.parent()?;
    if package.file_name()?.to_str()? != "kinase_library" {
        return None;
    }
    let site = package.parent()?;
    let mut found = Vec::new();
    for e in std::fs::read_dir(site).ok()? {
        let name = e.ok()?.file_name().to_string_lossy().into_owned();
        if let Some(rest) = name
            .strip_prefix("kinase_library-")
            .and_then(|r| r.strip_suffix(".dist-info"))
        {
            found.push((name.clone(), rest.to_string()));
        }
    }
    let [(dir, _)] = found.as_slice() else {
        return None;
    };
    let text = std::fs::read_to_string(site.join(dir).join("METADATA")).ok()?;
    let version = text
        .lines()
        .take_while(|l| !l.is_empty())
        .find_map(|l| l.strip_prefix("Version:"))?
        .trim();
    (!version.is_empty()
        && version
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'+' | b'-' | b'!' | b'_')))
    .then(|| version.to_string())
}

/// A [`ContextError`](crate::context::ContextError) as a pipeline error: the options and the network files are input.
pub fn context_err(e: crate::context::ContextError) -> PipelineError {
    use crate::context::ContextError as C;
    let hint = match &e {
        C::RwrMissing => {
            "give --rwr-restart, --rwr-tol and --rwr-max-iter (Python: rwr=(restart, tol, max_iter)); there are no defaults until the calibration phase has chosen them on training folds"
        }
        C::StringThresholdUnset => {
            "give --string-threshold N (0 to 1000; Python: string_threshold=N)"
        }
        C::StringPair => "give both --string-links and --string-aliases",
        C::NoNetwork(_) => {
            "give a network (--omnipath DIR, or --string-links and --string-aliases), or drop the parameter"
        }
        C::Network { .. } => {
            "the files are read as downloaded: a ptmweave network directory (manifest.json, nodes and edges as parquet or csv), the STRING v12 human links and aliases (.txt or .txt.gz); ptmlink never downloads them"
        }
        C::KnownFile { .. } => {
            "--string-known is one column `uniprot` of canonical UniProt accessions (for example the accessions of the reviewed human proteome, see docs/method.md); .csv, .tsv, .txt or .parquet"
        }
        C::Unavailable(_) => "build ptmlink with the default features",
    };
    PipelineError::new(ErrorKind::Input, e.to_string()).hint(hint)
}

/// An [`ExpressionError`] as a pipeline error: the expression list is input.
pub fn expression_err(e: ExpressionError) -> PipelineError {
    PipelineError::new(ErrorKind::Input, e.to_string()).hint(
        "the expressed list is one column `uniprot` of canonical UniProt accessions, the proteins detected in the study (for example a total proteome; detected phosphosites are not evidence that the kinase is expressed): .csv, .tsv, .txt or .parquet",
    )
}

/// The network files of `options` as `(what, path)` for [`check_inputs_outside_out`].
pub fn context_inputs(options: &ContextOptions) -> Vec<(&'static str, &Path)> {
    let mut v: Vec<(&'static str, &Path)> = Vec::new();
    if let Some(p) = &options.omnipath {
        v.push(("OmniPath network folder", p));
    }
    if let Some(p) = &options.string_links {
        v.push(("STRING links file", p));
    }
    if let Some(p) = &options.string_aliases {
        v.push(("STRING aliases file", p));
    }
    if let Some(p) = &options.string_known {
        v.push(("STRING known-accession list", p));
    }
    v
}

/// Everything [`run_score`] needs.
#[derive(Debug, Clone)]
pub struct ScoreRequest {
    /// The sites table (`.csv`, `.tsv`, `.parquet`).
    pub sites: PathBuf,
    /// Recorded in the manifest as the sites file instead of the path (for a table that was given in memory and
    /// written to a temporary file). `None`: the path.
    pub sites_label: Option<String>,
    /// A UniProt FASTA or a mapping table.
    pub sequences: Option<PathBuf>,
    /// Recorded in the manifest instead of the sequences path.
    pub sequences_label: Option<String>,
    /// A `databases/` folder; `None`: the copy `fetch` made in the cache.
    pub library: Option<PathBuf>,
    /// Version of the fetched copy to look for when `library` is `None`.
    pub library_version: String,
    /// Cache folder; `None`: `PTMLINK_CACHE`, else the platform one.
    pub cache: Option<PathBuf>,
    /// The bundle folder.
    pub out: PathBuf,
    /// Scoring options.
    pub options: Options,
    /// Also write `links.csv`.
    pub csv: bool,
    /// Replace the files of an earlier bundle.
    pub overwrite: bool,
    /// Rebuild the compact cache and compare it with a stored one before use.
    pub verify: bool,
    /// Network context (v0.2): the networks and the walk parameters. Empty (`ContextOptions::default()`): no context
    /// columns. With a network, the restart probability, tolerance and iteration limit and, for STRING, the
    /// threshold are required (there are no defaults).
    pub context: ContextOptions,
    /// Expression gate (v0.2): a file with one column `uniprot` of the proteins detected in the study (`.csv`, `.tsv`,
    /// `.txt` or `.parquet`; see [`crate::expression`]). `None`: no `gate` column. The list is read strictly; detected
    /// phosphosites are not evidence of expression of the kinase.
    pub expressed: Option<PathBuf>,
    /// Recorded in the manifest (and named in errors) instead of the expressed path, for a list given in memory and
    /// written to a temporary file.
    pub expressed_label: Option<String>,
    /// A `calibration.json` to apply (v0.2): the links get a `probability` column and `edges.parquet` carries the
    /// probability as `score`. Refused, with every difference listed, when the calibration's matrix version, network
    /// files, walk parameters or feature set do not match this run (see [`crate::calibrate::facts`]). `None`: no
    /// probability.
    pub calibration: Option<PathBuf>,
}

/// What a finished run returns.
#[derive(Debug)]
pub struct ScoreOutcome {
    /// The sites as read, with the report of unused rows.
    pub table: SiteTable,
    /// The counts of the run.
    pub stats: ScoreStats,
    /// What the bundle holds.
    pub summary: BundleSummary,
    /// `load_cache` and `read` timings in seconds (the writer adds its own to the manifest).
    pub timings: Vec<(String, f64)>,
    /// The `databases/` folder used.
    pub databases: PathBuf,
    /// How the compact cache was obtained.
    pub origin: Origin,
    /// Things worth telling the user: library warnings, a cache that had to be rebuilt, no scorable row.
    pub warnings: Vec<String>,
    /// The library version recorded in the manifest; `None` when it could not be read.
    pub library_version: Option<String>,
    /// Whether the manifest claims parity with the target version (see
    /// [`parity_library_verified`](crate::percentile::parity_library_verified)).
    pub parity_library_verified: bool,
}

/// Everything [`run_context`] needs (`ptmlink context`).
#[derive(Debug, Clone)]
pub struct ContextRequest {
    /// The bundle folder to read (`ptmlink score` without context; never changed).
    pub bundle: PathBuf,
    /// The new bundle folder.
    pub out: PathBuf,
    /// Replace the files of an earlier bundle in `out`.
    pub overwrite: bool,
    /// The networks and parameters (at least one network).
    pub context: ContextOptions,
}

/// What [`run_context`] returns.
#[derive(Debug)]
pub struct ContextOutcome {
    /// The new bundle folder.
    pub out: PathBuf,
    /// Links written.
    pub links: u64,
    /// Per-network counts (null context by reason).
    pub counts: crate::context::ContextCounts,
    /// Seconds per stage.
    pub timings: Vec<(String, f64)>,
    /// Things worth telling the user (STRING ids left ambiguous).
    pub warnings: Vec<String>,
}

/// `ptmlink context`: read a bundle and write a new one with the network context columns added; see
/// [`crate::io::derive`](crate::io).
pub fn run_context(
    req: &ContextRequest,
    progress: &dyn Progress,
) -> Result<ContextOutcome, PipelineError> {
    crate::io::derive::derive_context_bundle(req, progress)
}

/// What the sink of the scoring stream can fail with.
#[derive(Debug, thiserror::Error)]
enum SinkError {
    #[error(transparent)]
    Bundle(BundleError),
    #[error("cancelled")]
    Cancelled,
}

fn data_err(e: impl std::fmt::Display) -> PipelineError {
    PipelineError::new(ErrorKind::Data, e.to_string())
}

/// Run the whole pipeline of `ptmlink score`: see the module docs. Progress goes to `progress`: the compact cache
/// build, `read`, then the `score` stage. The bundle is complete (with `manifest.json`) only when this returns `Ok`.
pub fn run_score(
    req: &ScoreRequest,
    progress: &dyn Progress,
) -> Result<ScoreOutcome, PipelineError> {
    req.context.validate().map_err(context_err)?;
    check_out_dir(&req.out, req.overwrite)?;
    let cache = cache_dir(req.cache.as_deref())?;
    let databases = resolve_library(req.library.as_deref(), &cache, &req.library_version)?;
    let mut inputs: Vec<(&str, &Path)> =
        vec![("sites file", &req.sites), ("library folder", &databases)];
    if let Some(p) = &req.sequences {
        inputs.push(("sequences file", p));
    }
    inputs.extend(context_inputs(&req.context));
    if let Some(p) = &req.expressed {
        inputs.push(("expressed list", p));
    }
    check_inputs_outside_out(&req.out, &inputs)?;
    let mut warnings = Vec::new();
    // The expression list is read first: a malformed list is refused before any heavy work.
    let expressed = match &req.expressed {
        Some(p) => {
            let label = req
                .expressed_label
                .clone()
                .unwrap_or_else(|| p.display().to_string());
            Some(ExpressionTable::read_labeled(p, &label).map_err(expression_err)?)
        }
        None => None,
    };

    // A calibration that cannot be read is refused before any heavy work.
    let calibration = match &req.calibration {
        Some(p) => Some(Calibration::read(p).map_err(|e| {
            PipelineError::new(ErrorKind::Input, e.to_string()).hint(
                "give a calibration.json written by `ptmlink calibrate` (or the released one); its format is ptmlink-calibration/1",
            )
        })?),
        None => None,
    };

    let t0 = Instant::now();
    let lib = KinaseLibrary::open(&databases).map_err(|e: DataError| {
        data_err(e).hint("--library takes the Kinase Library `databases/` folder; `ptmlink fetch kinase-library` makes one")
    })?;
    let loaded = if req.verify {
        progress.update(&ProgressUpdate {
            stage: Stage::BuildCache,
            done: 0,
            total: None,
        });
        load_or_build_verified(&lib, &cache)
    } else {
        load_or_build_with_progress(&lib, &cache, progress)
    };
    let (kl_cache, origin) = loaded.map_err(|e| {
        data_err(e).hint("the cache folder must be writable (--cache DIR or PTMLINK_CACHE); the library files must be complete: try `ptmlink fetch kinase-library --force`")
    })?;
    if let Origin::Rebuilt { reason: Some(why) } = &origin {
        warnings.push(format!(
            "compact cache rebuilt, the old file was not usable: {why}"
        ));
    }
    for w in kl_cache.warnings() {
        warnings.push(format!("library: {} {:?}: {}", w.subject, w.kind, w.reason));
    }
    let t_load = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    progress.update(&ProgressUpdate {
        stage: Stage::Read,
        done: 0,
        total: None,
    });
    let seqs = match &req.sequences {
        Some(p) => Some((p, read_sequences(p)?)),
        None => None,
    };
    let table = sites::read(&req.sites, seqs.as_ref().map(|(_, (s, _))| s), &SiteOptions::default())
        .map_err(|e| {
            PipelineError::new(ErrorKind::Input, e.to_string())
                .hint("a sites table has uniprot, residue, position (and ptm), or site_id, or window columns; `ptmlink inspect` shows how a file is read")
        })?;
    progress.update(&ProgressUpdate {
        stage: Stage::Read,
        done: 1,
        total: Some(1),
    });
    let t_read = t1.elapsed().as_secs_f64();
    let mut t_context = 0.0;
    if table.report.used == 0 {
        warnings.push(format!(
            "no row can be scored ({} rows, all unused); the bundle will list them in sites.csv. Run `ptmlink inspect` for the reasons",
            table.report.input_rows
        ));
    }

    let (library, lib_warning) = library_info(&databases);
    warnings.extend(lib_warning);
    let library_version = library.version.clone();
    let parity_verified =
        crate::percentile::parity_library_verified(&req.options, library_version.as_deref());
    if req.options.parity && !parity_verified {
        warnings.push(match &library_version {
            Some(v) => format!(
                "the library is version {v}, not {}: the manifest does not claim parity with it",
                crate::percentile::PARITY_TARGET_VERSION
            ),
            None => format!(
                "the library version could not be read (not an installed kinase_library folder with its dist-info, and no provenance.json): the manifest records version null and does not claim parity with kinase-library {}",
                crate::percentile::PARITY_TARGET_VERSION
            ),
        });
    }
    // The context is computed before scoring: it needs only the kinase set (the kinome) and the networks, so the links
    // can stream through the writer afterwards (task 8.3).
    let context = if req.context.is_empty() {
        None
    } else {
        let t2 = Instant::now();
        let kinases = KinaseSet::new(
            [crate::data::Kind::SerThr, crate::data::Kind::Tyrosine]
                .into_iter()
                .filter_map(|k| kl_cache.kind(k))
                .flat_map(|kc| kc.kinases().iter().map(|k| Some(k.uniprot_id.as_str()))),
        );
        let known: std::collections::BTreeSet<crate::ids::Accession> = seqs
            .as_ref()
            .map(|(_, (st, _))| st.iter().map(|(a, _)| a.clone()).collect())
            .unwrap_or_default();
        let table =
            ContextTable::build(&req.context, &kinases, &known, progress).map_err(context_err)?;
        warnings.extend(table.warnings());
        t_context = t2.elapsed().as_secs_f64();
        Some(table)
    };
    // The calibration must match this run in every respect it recorded; every difference is listed.
    if let Some(cal) = &calibration {
        let probe = serde_json::json!({
            "format": crate::io::MANIFEST_FORMAT,
            "inputs": {"library": {"version": library_version, "sdist_sha256": library.sdist_sha256}},
            "options": {
                "parity": req.options.parity,
                "score_decimals": req.options.score_decimals,
                "percentile_decimals": req.options.percentile_decimals,
                "include_noncanonical": req.options.include_noncanonical,
            },
            "context": context.as_ref().map(|t| t.manifest_block(&t.counts(), None)),
            "gate": expressed.as_ref().map(|_| serde_json::json!(true)),
        });
        let run = RunFacts::from_manifest(&probe);
        let diff = cal.mismatches(&run);
        if !diff.is_empty() {
            return Err(PipelineError::new(
                ErrorKind::Input,
                format!(
                    "the calibration {} does not match this run:\n  {}",
                    cal.path(),
                    diff.join("\n  ")
                ),
            )
            .hint("use a calibration fitted on the same matrices, networks and features (`ptmlink calibrate` fits your own), or change the run to match; nothing was written"));
        }
    }
    if progress.cancelled() {
        return Err(
            PipelineError::new(ErrorKind::Cancelled, "the run was cancelled")
                .hint("the output folder holds no manifest.json and is not a complete bundle"),
        );
    }
    let label = |label: &Option<String>, p: &Path| label.clone().unwrap_or(p.display().to_string());
    let spec = BundleSpec {
        sites: &table,
        sites_file: Some(label(&req.sites_label, &req.sites)),
        sequences: seqs
            .as_ref()
            .map(|(p, (st, rep))| SequenceInfo::from_read(label(&req.sequences_label, p), st, rep)),
        cache: &kl_cache,
        library,
        options: req.options,
        input_licences: Vec::new(),
        csv: req.csv,
        overwrite: req.overwrite,
        created: utc_now(),
        deterministic: false,
    };
    let mut writer =
        BundleWriter::create_calibrated(&req.out, spec, context, expressed, calibration).map_err(
            |e| {
                PipelineError::new(ErrorKind::Bundle, e.to_string())
                    .hint("the --out folder must be writable and empty (or pass --overwrite)")
            },
        )?;
    let control = ScoreControl {
        progress,
        ..ScoreControl::default()
    };
    let cancelled = || {
        PipelineError::new(ErrorKind::Cancelled, "the run was cancelled")
            .hint("the output folder holds no manifest.json and is not a complete bundle")
    };
    let stats = score_stream(&kl_cache, &table, &req.options, &control, |chunk| {
        if progress.cancelled() {
            return Err(SinkError::Cancelled);
        }
        writer.write_chunk(chunk).map_err(SinkError::Bundle)
    })
    .map_err(|e| match e {
        StreamError::Sink(SinkError::Cancelled) => cancelled(),
        StreamError::Score(ScoreError::BadOptions(m)) => {
            PipelineError::new(ErrorKind::Input, format!("bad option: {m}"))
        }
        e => PipelineError::new(ErrorKind::Score, e.to_string())
            .hint("this is a scoring or writing failure; the output folder holds no manifest.json and is not a complete bundle"),
    })?;
    if progress.cancelled() {
        return Err(cancelled());
    }
    let mut timings = vec![
        ("load_cache".to_string(), t_load),
        ("read".to_string(), t_read),
    ];
    if !req.context.is_empty() {
        timings.push(("context".to_string(), t_context));
    }
    let summary = writer.finish(&stats, &timings).map_err(|e| {
        PipelineError::new(ErrorKind::Bundle, e.to_string())
            .hint("the output folder holds no manifest.json and is not a complete bundle")
    })?;
    if let Some(g) = &summary.gate {
        if g.kinases_detected == 0 {
            warnings.push(
                "gate: no kinase of the kinome is in the expressed list, so every gate is false (or null); the list must be the proteins detected in the study, for example a total proteome, in canonical UniProt accessions"
                    .to_string(),
            );
        }
    }
    Ok(ScoreOutcome {
        table,
        stats,
        summary,
        timings,
        databases,
        origin,
        warnings,
        library_version,
        parity_library_verified: parity_verified,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_package_name_is_the_fetch_one() {
        #[cfg(feature = "fetch")]
        assert_eq!(PACKAGE, crate::fetch::PACKAGE);
    }

    #[test]
    fn a_missing_library_says_what_to_run() {
        let d = tempfile::tempdir().unwrap();
        let e = resolve_library(None, d.path(), "1.8.0").unwrap_err();
        assert_eq!(e.kind, ErrorKind::Data);
        assert!(e.message.contains("no Kinase Library found"));
        assert!(e.hint.unwrap().contains("ptmlink fetch kinase-library"));
        let e = resolve_library(Some(&d.path().join("nope")), d.path(), "1.8.0").unwrap_err();
        assert!(e.message.contains("not a folder"));
    }

    #[test]
    fn the_fetched_library_is_found_in_the_cache() {
        let d = tempfile::tempdir().unwrap();
        let db = d.path().join("kinase-library/1.8.0/databases");
        std::fs::create_dir_all(&db).unwrap();
        assert_eq!(resolve_library(None, d.path(), "1.8.0").unwrap(), db);
        assert!(resolve_library(None, d.path(), "9.9.9").is_err());
        let other = d.path().join("elsewhere");
        std::fs::create_dir(&other).unwrap();
        assert_eq!(
            resolve_library(Some(&other), d.path(), "1.8.0").unwrap(),
            other
        );
    }

    #[test]
    fn output_folder_checks() {
        let d = tempfile::tempdir().unwrap();
        assert!(check_out_dir(&d.path().join("new"), false).is_ok());
        assert!(check_out_dir(d.path(), false).is_ok());
        std::fs::write(d.path().join("x"), "1").unwrap();
        let e = check_out_dir(d.path(), false).unwrap_err();
        assert_eq!(e.kind, ErrorKind::Bundle);
        assert!(e.hint.unwrap().contains("--overwrite"));
        assert!(check_out_dir(d.path(), true).is_ok());
    }

    #[test]
    fn fasta_is_recognised_by_content() {
        assert!(looks_like_fasta(b"\n  >sp|P1|X\nAAA"));
        assert!(!looks_like_fasta(b"uniprot,sequence\n"));
        assert!(!looks_like_fasta(b""));
    }

    #[test]
    fn a_folder_without_provenance_is_recorded_as_installed() {
        let d = tempfile::tempdir().unwrap();
        let (info, warn) = library_info(d.path());
        assert!(warn.is_none());
        assert_eq!(info.source.as_deref(), Some("installed"));
        assert_eq!(info.path.as_deref(), d.path().to_str());
        assert!(info.version.is_none() && info.sdist_sha256.is_none());
    }

    #[test]
    fn an_installed_package_version_is_read_from_its_dist_info() {
        let d = tempfile::tempdir().unwrap();
        let db = d.path().join("kinase_library/databases");
        std::fs::create_dir_all(&db).unwrap();
        // No dist-info: unknown, never guessed.
        assert_eq!(installed_version(&db), None);
        let di = d.path().join("kinase_library-9.9.9.dist-info");
        std::fs::create_dir(&di).unwrap();
        std::fs::write(
            di.join("METADATA"),
            "Metadata-Version: 2.1\nName: kinase-library\nVersion: 9.9.9\n\nVersion: 0.0\n",
        )
        .unwrap();
        assert_eq!(installed_version(&db).as_deref(), Some("9.9.9"));
        assert_eq!(library_info(&db).0.version.as_deref(), Some("9.9.9"));
        // Two dist-info folders are ambiguous.
        std::fs::create_dir(d.path().join("kinase_library-1.0.0.dist-info")).unwrap();
        assert_eq!(installed_version(&db), None);
        // A folder that is not named like the package is not looked at.
        let other = d.path().join("elsewhere/databases");
        std::fs::create_dir_all(&other).unwrap();
        assert_eq!(installed_version(&other), None);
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
        let (info, _) = library_info(&db);
        assert_eq!(info.source.as_deref(), Some("pypi-sdist"));
        assert_eq!(info.version.as_deref(), Some("1.8.0"));
    }

    #[test]
    fn an_unreadable_provenance_is_a_warning_not_silence() {
        let d = tempfile::tempdir().unwrap();
        let db = d.path().join("databases");
        std::fs::create_dir(&db).unwrap();
        std::fs::write(d.path().join("provenance.json"), "not json").unwrap();
        let (info, warn) = library_info(&db);
        assert_eq!(info.source.as_deref(), Some("installed"));
        assert!(warn.unwrap().contains("recording the folder only"));
    }

    #[test]
    fn a_nonempty_out_folder_fails_before_any_work() {
        let d = tempfile::tempdir().unwrap();
        std::fs::write(d.path().join("x"), "1").unwrap();
        let req = ScoreRequest {
            sites: "nope.csv".into(),
            sites_label: None,
            sequences: None,
            sequences_label: None,
            library: None,
            library_version: "1.8.0".into(),
            cache: Some(d.path().to_path_buf()),
            out: d.path().to_path_buf(),
            options: Options::default(),
            csv: false,
            overwrite: false,
            verify: false,
            context: ContextOptions::default(),
            expressed: None,
            expressed_label: None,
            calibration: None,
        };
        let e = run_score(&req, &crate::progress::NoProgress).unwrap_err();
        assert_eq!(e.kind, ErrorKind::Bundle);
    }
}
