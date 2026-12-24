//! The compiled half of the `ptmlink` Python package (`ptmlink._ptmlink`).
//!
//! This layer is thin on purpose: it converts arguments, releases the GIL while the core runs, forwards progress to a
//! Python callable and turns errors into exceptions. The scoring, the bundle and every message come from the core
//! crate (`ptmlink::pipeline`, `ptmlink::fetch`, `ptmlink::io::check_bundle`), so the Python API and the command line
//! cannot drift apart. The tables are not built here: the pipeline writes the bundle and the Python half reads
//! `links.parquet` with pyarrow (see `python/ptmlink/__init__.py` for why).

use ptmlink::fetch::{self, FetchOptions};
use ptmlink::io::Severity;
use ptmlink::pipeline::{self, ErrorKind, PipelineError, ScoreRequest};
use ptmlink::progress::{Progress, ProgressUpdate};
use pyo3::create_exception;
use pyo3::exceptions::PyException;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::PathBuf;
use std::sync::Mutex;

create_exception!(
    ptmlink,
    PtmlinkError,
    PyException,
    "Base class of every error ptmlink raises on purpose."
);
create_exception!(
    ptmlink,
    InputError,
    PtmlinkError,
    "The sites, the sequences or an option cannot be used."
);
create_exception!(
    ptmlink,
    DataError,
    PtmlinkError,
    "The Kinase Library folder or the compact cache is missing or unusable."
);
create_exception!(
    ptmlink,
    FetchError,
    PtmlinkError,
    "The Kinase Library could not be fetched."
);
create_exception!(
    ptmlink,
    BundleError,
    PtmlinkError,
    "The output folder cannot be used, or a bundle cannot be read or written."
);

/// An exception of the right class, with the CLI's message and its hint in `.hint` (or `None`).
fn raise(py: Python<'_>, kind: Kind, message: &str, hint: Option<&str>) -> PyErr {
    let err = match kind {
        Kind::Input => InputError::new_err(message.to_owned()),
        Kind::Data => DataError::new_err(message.to_owned()),
        Kind::Fetch => FetchError::new_err(message.to_owned()),
        Kind::Bundle => BundleError::new_err(message.to_owned()),
        Kind::Other => PtmlinkError::new_err(message.to_owned()),
    };
    // Setting an attribute on a fresh exception instance cannot fail in practice; if it does, the message is still there.
    let _ = err.value(py).setattr("hint", hint);
    err
}

#[derive(Clone, Copy)]
enum Kind {
    Input,
    Data,
    Fetch,
    Bundle,
    Other,
}

impl From<ErrorKind> for Kind {
    fn from(k: ErrorKind) -> Kind {
        match k {
            ErrorKind::Input => Kind::Input,
            ErrorKind::Data => Kind::Data,
            ErrorKind::Bundle => Kind::Bundle,
            ErrorKind::Fetch => Kind::Fetch,
            _ => Kind::Other,
        }
    }
}

fn pipeline_err(py: Python<'_>, e: &PipelineError) -> PyErr {
    raise(py, e.kind.into(), &e.message, e.hint.as_deref())
}

/// Calls a Python callable with `{stage, done, total}` on the thread that runs the operation, with the GIL taken
/// again for the call. An exception the callable raises (or a Ctrl-C) is kept, the run is asked to stop through
/// [`Progress::cancelled`], and the exception is raised when the run has stopped.
struct PyProgress {
    callback: Option<Py<PyAny>>,
    error: Mutex<Option<PyErr>>,
}

impl PyProgress {
    fn new(callback: Option<Py<PyAny>>) -> Self {
        PyProgress {
            callback,
            error: Mutex::new(None),
        }
    }

    fn report(&self, stage: &str, done: u64, total: Option<u64>) {
        let Some(cb) = &self.callback else { return };
        if self.cancelled() {
            return;
        }
        let r: PyResult<()> = Python::attach(|py| {
            let d = PyDict::new(py);
            d.set_item("stage", stage)?;
            d.set_item("done", done)?;
            d.set_item("total", total)?;
            cb.call1(py, (d,))?;
            py.check_signals()
        });
        if let Err(e) = r {
            if let Ok(mut slot) = self.error.lock() {
                slot.get_or_insert(e);
            }
        }
    }

    fn take_error(&self) -> Option<PyErr> {
        self.error.lock().ok().and_then(|mut s| s.take())
    }
}

impl Progress for PyProgress {
    fn update(&self, u: &ProgressUpdate) {
        self.report(u.stage.name(), u.done, u.total);
    }

    fn cancelled(&self) -> bool {
        self.error.lock().map(|s| s.is_some()).unwrap_or(true)
    }
}

/// Run `f`, turning a panic into an error value instead of letting it cross into Python.
fn no_panic<T>(f: impl FnOnce() -> Result<T, PipelineError>) -> Result<T, PipelineError> {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or_else(|p| {
        let what = p
            .downcast_ref::<&str>()
            .map(|s| (*s).to_owned())
            .or_else(|| p.downcast_ref::<String>().cloned())
            .unwrap_or_else(|| "unknown".into());
        Err(PipelineError::new(
            ErrorKind::Score,
            format!("internal error (a bug in ptmlink, please report it): {what}"),
        ))
    })
}

/// The network options of a call, validated before any work is done.
fn context_options(
    py: Python<'_>,
    omnipath: Option<PathBuf>,
    string_links: Option<PathBuf>,
    string_aliases: Option<PathBuf>,
    string_threshold: Option<u32>,
    rwr: Option<(f64, f64, usize)>,
    string_known: Option<PathBuf>,
) -> PyResult<ptmlink::context::ContextOptions> {
    let rwr = match rwr {
        None => None,
        Some((r, tol, max_iter)) => Some(
            ptmlink::context::RwrParams::new(r, tol, max_iter)
                .map_err(|e| raise(py, Kind::Input, &format!("rwr: {e}"), None))?,
        ),
    };
    let options = ptmlink::context::ContextOptions {
        omnipath,
        string_links,
        string_aliases,
        string_threshold,
        string_known,
        rwr,
    };
    options.validate().map_err(|e| {
        let pe = pipeline::context_err(e);
        pipeline_err(py, &pe)
    })?;
    Ok(options)
}

/// A rayon pool of `threads` workers, or `None` for the global one.
fn thread_pool(py: Python<'_>, threads: Option<usize>) -> PyResult<Option<rayon::ThreadPool>> {
    match threads {
        Some(0) => Err(raise(py, Kind::Input, "threads must be at least 1", None)),
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .map(Some)
            .map_err(|e| {
                raise(
                    py,
                    Kind::Input,
                    &format!("cannot set {n} threads: {e}"),
                    None,
                )
            }),
        None => Ok(None),
    }
}

/// Score `sites` and write the bundle to `out`; returns a dict of counts. See `ptmlink.score`.
#[pyfunction]
#[pyo3(signature = (
    sites, sites_label, sequences, sequences_label, library, library_version, cache, out,
    min_percentile, top_k, include_noncanonical, parity, csv, overwrite, verify, threads, progress,
    omnipath, string_links, string_aliases, string_threshold, rwr, string_known, expressed, expressed_label, calibration
))]
#[allow(clippy::too_many_arguments)]
fn run_score<'py>(
    py: Python<'py>,
    sites: PathBuf,
    sites_label: Option<String>,
    sequences: Option<PathBuf>,
    sequences_label: Option<String>,
    library: Option<PathBuf>,
    library_version: String,
    cache: Option<PathBuf>,
    out: PathBuf,
    min_percentile: Option<f64>,
    top_k: Option<usize>,
    include_noncanonical: bool,
    parity: bool,
    csv: bool,
    overwrite: bool,
    verify: bool,
    threads: Option<usize>,
    progress: Option<Py<PyAny>>,
    omnipath: Option<PathBuf>,
    string_links: Option<PathBuf>,
    string_aliases: Option<PathBuf>,
    string_threshold: Option<u32>,
    rwr: Option<(f64, f64, usize)>,
    string_known: Option<PathBuf>,
    expressed: Option<PathBuf>,
    expressed_label: Option<String>,
    calibration: Option<PathBuf>,
) -> PyResult<Bound<'py, PyDict>> {
    let context = context_options(
        py,
        omnipath,
        string_links,
        string_aliases,
        string_threshold,
        rwr,
        string_known,
    )?;
    let mut options = ptmlink::score::Options::default();
    options.parity = parity;
    options.min_percentile = min_percentile;
    options.top_k = top_k;
    options.include_noncanonical = include_noncanonical;
    let req = ScoreRequest {
        sites,
        sites_label,
        sequences,
        sequences_label,
        library,
        library_version,
        cache,
        out,
        options,
        csv,
        overwrite,
        verify,
        context,
        expressed,
        expressed_label,
        calibration,
    };
    let reporter = PyProgress::new(progress);
    let pool = thread_pool(py, threads)?;
    // The GIL is released while the core runs; the reporter takes it again for each callback.
    let result = py.detach(|| {
        no_panic(|| match &pool {
            Some(p) => p.install(|| pipeline::run_score(&req, &reporter)),
            None => pipeline::run_score(&req, &reporter),
        })
    });
    // A callback's exception is the cause of a cancelled run: raise it, not the generic message.
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    let done = result.map_err(|e| pipeline_err(py, &e))?;
    let r = &done.table.report;
    let d = PyDict::new(py);
    d.set_item("out", req.out.display().to_string())?;
    d.set_item("links", done.summary.links)?;
    d.set_item("edges", done.summary.edges)?;
    d.set_item("edges_not_written", done.summary.edges_not_written)?;
    d.set_item("edges_collapsed", done.summary.edges_collapsed)?;
    d.set_item("sites_input", r.input_rows)?;
    d.set_item("sites_used", r.used)?;
    d.set_item("sites_unused", r.unused_total())?;
    let unused = PyDict::new(py);
    for (reason, n) in &r.unused {
        unused.set_item(reason, n)?;
    }
    d.set_item("unused", unused)?;
    d.set_item("warnings", PyList::new(py, &done.warnings)?)?;
    let t = PyDict::new(py);
    for (k, v) in &done.timings {
        t.set_item(k, v)?;
    }
    d.set_item("timings", t)?;
    d.set_item("context", context_dict(py, done.summary.context.as_ref())?)?;
    d.set_item("gate", gate_dict(py, done.summary.gate.as_ref())?)?;
    d.set_item(
        "calibration",
        calibration_dict(py, done.summary.calibration.as_ref())?,
    )?;
    Ok(d)
}

/// The probability counts of a run as a dict, or `None` when no calibration was applied.
fn calibration_dict<'py>(
    py: Python<'py>,
    c: Option<&ptmlink::calibrate::model::CalibrationCounts>,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some(c) = c else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    d.set_item("links", c.links)?;
    d.set_item("with_probability", c.with_probability)?;
    d.set_item("null", c.null_total())?;
    let r = PyDict::new(py);
    for (k, v) in &c.null_by_reason {
        r.set_item(k, v)?;
    }
    d.set_item("null_by_reason", r)?;
    let i = PyDict::new(py);
    for (k, v) in &c.imputed {
        i.set_item(k, v)?;
    }
    d.set_item("imputed", i)?;
    d.set_item("links_with_imputation", c.links_with_imputation)?;
    Ok(Some(d))
}

/// The gate counts of a run as a dict, or `None` when no expression list was given.
fn gate_dict<'py>(
    py: Python<'py>,
    counts: Option<&ptmlink::expression::GateCounts>,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some(g) = counts else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    d.set_item("links_true", g.links_true)?;
    d.set_item("links_false", g.links_false)?;
    d.set_item("links_null", g.links_null_total())?;
    let reasons = PyDict::new(py);
    for (k, v) in &g.links_null {
        reasons.set_item(k, v)?;
    }
    d.set_item("links_null_by_reason", reasons)?;
    d.set_item("kinases_in_kinome", g.kinases_in_kinome)?;
    d.set_item("kinases_detected", g.kinases_detected)?;
    d.set_item("kinases_not_detected", g.kinases_not_detected)?;
    d.set_item("kinases_without_accession", g.kinases_without_accession)?;
    d.set_item("kinases_invalid_accession", g.kinases_invalid_accession)?;
    Ok(Some(d))
}

/// The per-network counts of a run as a dict (`omnipath` and `string`, each a dict or `None` when omitted).
fn context_dict<'py>(
    py: Python<'py>,
    counts: Option<&ptmlink::context::ContextCounts>,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some(counts) = counts else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    for (name, c) in [("omnipath", counts.omnipath()), ("string", counts.string())] {
        match c {
            None => d.set_item(name, py.None())?,
            Some(c) => {
                let n = PyDict::new(py);
                n.set_item("links", c.links())?;
                n.set_item("links_null_context", c.null_raw())?;
                n.set_item("links_null_context_dc", c.null_dc())?;
                n.set_item("kinases_present", c.kinases_present())?;
                n.set_item("kinases_missing", c.kinases_missing())?;
                let (sp, sm) = c.substrates();
                n.set_item("substrates_present", sp)?;
                n.set_item("substrates_missing", sm)?;
                let r = PyDict::new(py);
                for (k, v) in c.null_by_reason() {
                    r.set_item(k, v)?;
                }
                n.set_item("null_by_reason", r)?;
                n.set_item("walks_not_converged", c.not_converged())?;
                d.set_item(name, n)?;
            }
        }
    }
    Ok(Some(d))
}

/// Add network context columns to a bundle; returns a dict of counts. See `ptmlink.context`.
#[pyfunction]
#[pyo3(signature = (
    bundle, out, overwrite, omnipath, string_links, string_aliases, string_threshold, rwr, string_known, threads, progress
))]
#[allow(clippy::too_many_arguments)]
fn run_context<'py>(
    py: Python<'py>,
    bundle: PathBuf,
    out: PathBuf,
    overwrite: bool,
    omnipath: Option<PathBuf>,
    string_links: Option<PathBuf>,
    string_aliases: Option<PathBuf>,
    string_threshold: Option<u32>,
    rwr: Option<(f64, f64, usize)>,
    string_known: Option<PathBuf>,
    threads: Option<usize>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let context = context_options(
        py,
        omnipath,
        string_links,
        string_aliases,
        string_threshold,
        rwr,
        string_known,
    )?;
    let req = pipeline::ContextRequest {
        bundle,
        out,
        overwrite,
        context,
    };
    let reporter = PyProgress::new(progress);
    let pool = thread_pool(py, threads)?;
    let result = py.detach(|| {
        no_panic(|| match &pool {
            Some(p) => p.install(|| pipeline::run_context(&req, &reporter)),
            None => pipeline::run_context(&req, &reporter),
        })
    });
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    let done = result.map_err(|e| pipeline_err(py, &e))?;
    let d = PyDict::new(py);
    d.set_item("out", done.out.display().to_string())?;
    d.set_item("links", done.links)?;
    d.set_item("context", context_dict(py, Some(&done.counts))?)?;
    let t = PyDict::new(py);
    for (k, v) in &done.timings {
        t.set_item(k, v)?;
    }
    d.set_item("timings", t)?;
    d.set_item("warnings", PyList::new(py, &done.warnings)?)?;
    Ok(d)
}

/// The metrics of one split as a dict.
fn split_dict<'py>(
    py: Python<'py>,
    s: &ptmlink::calibrate::run::SplitSummary,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    let m = &s.pooled;
    d.set_item("folds", s.folds)?;
    d.set_item("n", m.n)?;
    d.set_item("n_positive", m.n_pos)?;
    d.set_item("auroc", m.auroc)?;
    d.set_item("auprc", m.auprc)?;
    d.set_item("brier", m.brier)?;
    d.set_item("log_loss", m.log_loss)?;
    Ok(d)
}

/// Fit a calibration; returns a summary dict. See `ptmlink.calibrate`.
#[pyfunction]
#[pyo3(signature = (
    links, curated, out, folds, inner_folds, seed, lambdas, percentile_clip, class_weighting, isotonic, overwrite,
    allow_truncated, threads, progress, mask_curated, omnipath, string_links, string_aliases, string_threshold, rwr,
    string_known
))]
#[allow(clippy::too_many_arguments)]
fn run_calibrate<'py>(
    py: Python<'py>,
    links: Vec<PathBuf>,
    curated: PathBuf,
    out: PathBuf,
    folds: usize,
    inner_folds: usize,
    seed: u64,
    lambdas: (f64, f64, usize),
    percentile_clip: f64,
    class_weighting: String,
    isotonic: String,
    overwrite: bool,
    allow_truncated: bool,
    threads: Option<usize>,
    progress: Option<Py<PyAny>>,
    mask_curated: Option<String>,
    omnipath: Option<PathBuf>,
    string_links: Option<PathBuf>,
    string_aliases: Option<PathBuf>,
    string_threshold: Option<u32>,
    rwr: Option<(f64, f64, usize)>,
    string_known: Option<PathBuf>,
) -> PyResult<Bound<'py, PyDict>> {
    use ptmlink::calibrate::mask::{MaskMode, MaskRequest};
    use ptmlink::calibrate::{ClassWeighting, IsotonicMode};
    let weighting = match class_weighting.as_str() {
        "none" => ClassWeighting::None,
        "balanced" => ClassWeighting::Balanced,
        o => {
            return Err(raise(
                py,
                Kind::Input,
                &format!("class_weighting: {o:?} is not \"none\" or \"balanced\""),
                None,
            ));
        }
    };
    let isotonic = match isotonic.as_str() {
        "auto" => IsotonicMode::Auto,
        "off" => IsotonicMode::Off,
        o => {
            return Err(raise(
                py,
                Kind::Input,
                &format!("isotonic: {o:?} is not \"auto\" or \"off\""),
                None,
            ));
        }
    };
    let mask = match mask_curated {
        Some(m) => {
            let mode = MaskMode::parse(&m).ok_or_else(|| {
                raise(
                    py,
                    Kind::Input,
                    &format!("mask_curated: {m:?} is not \"held-out\" or \"all\""),
                    None,
                )
            })?;
            let context = context_options(
                py,
                omnipath,
                string_links,
                string_aliases,
                string_threshold,
                rwr,
                string_known,
            )?;
            Some(MaskRequest { mode, context })
        }
        None => {
            if omnipath.is_some()
                || string_links.is_some()
                || string_aliases.is_some()
                || string_threshold.is_some()
                || rwr.is_some()
                || string_known.is_some()
            {
                return Err(raise(
                    py,
                    Kind::Input,
                    "network options were given without mask_curated; calibrate reads the context from the bundles and uses the network files only to mask",
                    None,
                ));
            }
            None
        }
    };
    let req = ptmlink::calibrate::run::CalibrateRequest {
        links,
        curated,
        out,
        folds,
        inner_folds,
        seed,
        lambda: lambdas,
        percentile_clip,
        weighting,
        isotonic,
        overwrite,
        mask,
        allow_truncated,
    };
    let reporter = PyProgress::new(progress);
    let pool = thread_pool(py, threads)?;
    let result = py.detach(|| {
        no_panic(|| match &pool {
            Some(p) => p.install(|| ptmlink::calibrate::run::run_calibrate(&req, &reporter)),
            None => ptmlink::calibrate::run::run_calibrate(&req, &reporter),
        })
    });
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    let o = result.map_err(|e| pipeline_err(py, &e))?;
    let d = PyDict::new(py);
    d.set_item("out", o.out.display().to_string())?;
    d.set_item("calibration", o.calibration.display().to_string())?;
    d.set_item("report", o.report.display().to_string())?;
    d.set_item("rows", o.rows)?;
    d.set_item("positives", o.positives)?;
    d.set_item("negatives", o.negatives)?;
    d.set_item("sites_used", o.sites_used)?;
    d.set_item("sites_without_positive", o.sites_without_positive)?;
    d.set_item("kinases", o.kinases)?;
    d.set_item("proteins", o.proteins)?;
    let v = PyDict::new(py);
    for (n, variant) in &o.variants {
        v.set_item(n, variant)?;
    }
    d.set_item("context_variants", v)?;
    d.set_item("lambda", o.lambda)?;
    d.set_item("isotonic", o.isotonic)?;
    d.set_item("kinase", split_dict(py, &o.kinase_split)?)?;
    d.set_item("protein", split_dict(py, &o.protein_split)?)?;
    d.set_item("warnings", PyList::new(py, &o.warnings)?)?;
    Ok(d)
}

/// Fetch (or reuse) the Kinase Library; returns the provenance as a dict. See `ptmlink.fetch`.
#[pyfunction]
#[pyo3(signature = (version, cache, from_installed, force, progress))]
fn run_fetch<'py>(
    py: Python<'py>,
    version: String,
    cache: Option<PathBuf>,
    from_installed: Option<PathBuf>,
    force: bool,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let reporter = PyProgress::new(progress);
    let cache_dir = pipeline::cache_dir(cache.as_deref()).map_err(|e| pipeline_err(py, &e))?;
    let fetched = py.detach(|| {
        no_panic(|| match &from_installed {
            Some(p) => fetch::use_installed(p).map_err(|e| {
                PipelineError::new(ErrorKind::Data, e.to_string()).hint("from_installed takes the installed `kinase_library` package folder (or its databases/ folder)")
            }),
            None => {
                let opts = FetchOptions {
                    force,
                    ..FetchOptions::default()
                };
                fetch::fetch_with(&version, &cache_dir, &opts, &mut |p| {
                    reporter.report(
                        match p.stage {
                            fetch::Stage::Index => "index",
                            fetch::Stage::Download => "download",
                            fetch::Stage::Verify => "verify",
                            fetch::Stage::Extract => "extract",
                        },
                        p.done,
                        p.total,
                    )
                })
                .map_err(|e| {
                    PipelineError::new(ErrorKind::Fetch, e.to_string()).hint("check the network, the version (see https://pypi.org/project/kinase-library/), and that the cache folder is writable; or use from_installed")
                })
            }
        })
    });
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    let f = fetched.map_err(|e| pipeline_err(py, &e))?;
    let p = &f.provenance;
    let d = PyDict::new(py);
    d.set_item("databases", f.databases.display().to_string())?;
    d.set_item("reused", f.reused)?;
    d.set_item("source", &p.source)?;
    d.set_item("package", &p.package)?;
    d.set_item("version", &p.version)?;
    d.set_item("url", &p.url)?;
    d.set_item("sha256", &p.sha256)?;
    d.set_item("path", &p.path)?;
    d.set_item("licence", &p.licence)?;
    d.set_item("retrieved", &p.retrieved)?;
    d.set_item("ptmlink_version", &p.ptmlink_version)?;
    d.set_item("cache", cache_dir.display().to_string())?;
    Ok(d)
}

/// Fetch (or install from a file) the published calibration; returns the provenance as a dict. See
/// `ptmlink.fetch_calibration`.
#[pyfunction]
#[pyo3(signature = (version, cache, sha256, from_file, force, progress))]
fn run_fetch_calibration<'py>(
    py: Python<'py>,
    version: Option<String>,
    cache: Option<PathBuf>,
    sha256: Option<String>,
    from_file: Option<PathBuf>,
    force: bool,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let reporter = PyProgress::new(progress);
    let cache_dir = pipeline::cache_dir(cache.as_deref()).map_err(|e| pipeline_err(py, &e))?;
    let opts = fetch::CalibrationOptions {
        sha256,
        force,
        ..fetch::CalibrationOptions::default()
    };
    let fetched = py.detach(|| {
        no_panic(|| {
            let hint = "see docs/calibration-release.md; or fit your own with `ptmlink calibrate`, or install a file with from_file";
            match &from_file {
                Some(file) => {
                    fetch::install_calibration_file(file, version.as_deref(), &cache_dir, &opts)
                        .map_err(|e| PipelineError::new(ErrorKind::Fetch, e.to_string()).hint(hint))
                }
                None => {
                    let v = version.unwrap_or_else(|| ptmlink::VERSION.to_owned());
                    fetch::fetch_calibration(&v, &cache_dir, &opts, &mut |p| {
                        reporter.report(
                            match p.stage {
                                fetch::Stage::Index => "index",
                                fetch::Stage::Download => "download",
                                fetch::Stage::Verify => "verify",
                                fetch::Stage::Extract => "extract",
                            },
                            p.done,
                            p.total,
                        )
                    })
                    .map_err(|e| PipelineError::new(ErrorKind::Fetch, e.to_string()).hint(hint))
                }
            }
        })
    });
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    let f = fetched.map_err(|e| pipeline_err(py, &e))?;
    let p = &f.provenance;
    let d = PyDict::new(py);
    d.set_item("path", f.path.display().to_string())?;
    d.set_item("reused", f.reused)?;
    d.set_item("source", &p.source)?;
    d.set_item("version", &p.version)?;
    d.set_item("url", &p.url)?;
    d.set_item("file", &p.path)?;
    d.set_item("sha256", &p.sha256)?;
    d.set_item("sha256_from", &p.sha256_from)?;
    d.set_item("licence", &p.licence)?;
    d.set_item("generator_version", &p.generator_version)?;
    d.set_item("retrieved", &p.retrieved)?;
    d.set_item("ptmlink_version", &p.ptmlink_version)?;
    d.set_item("cache", cache_dir.display().to_string())?;
    d.set_item("notice", fetch::CALIBRATION_NOTICE)?;
    Ok(d)
}

/// `(severity, code, message)` of one finding.
type FindingTuple = (String, String, String);

/// Validate a bundle; returns `(ok, [(severity, code, message), ...])`. See `ptmlink.check`.
#[pyfunction]
fn run_check(
    py: Python<'_>,
    dir: PathBuf,
    calibration: Option<PathBuf>,
) -> PyResult<(bool, Vec<FindingTuple>)> {
    let report = py
        .detach(|| {
            catch_unwind(AssertUnwindSafe(|| {
                ptmlink::io::check_bundle_against(&dir, calibration.as_deref())
            }))
        })
        .map_err(|_| {
            raise(
                py,
                Kind::Other,
                "internal error while checking the bundle (a bug in ptmlink, please report it)",
                None,
            )
        })?;
    let findings = report
        .findings
        .iter()
        .map(|f| {
            let sev = match f.severity {
                Severity::Error => "error",
                Severity::Warning => "warning",
                _ => "finding",
            };
            (sev.to_owned(), f.code.to_owned(), f.message.clone())
        })
        .collect();
    Ok((report.ok, findings))
}

#[pymodule]
fn _ptmlink(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    // Class-level default, so `e.hint` always exists; `raise` sets the instance attribute when there is a hint.
    py.get_type::<PtmlinkError>().setattr("hint", py.None())?;
    m.add("PtmlinkError", py.get_type::<PtmlinkError>())?;
    m.add("InputError", py.get_type::<InputError>())?;
    m.add("DataError", py.get_type::<DataError>())?;
    m.add("FetchError", py.get_type::<FetchError>())?;
    m.add("BundleError", py.get_type::<BundleError>())?;
    m.add_function(wrap_pyfunction!(run_score, m)?)?;
    m.add_function(wrap_pyfunction!(run_context, m)?)?;
    m.add_function(wrap_pyfunction!(run_calibrate, m)?)?;
    m.add_function(wrap_pyfunction!(run_fetch, m)?)?;
    m.add_function(wrap_pyfunction!(run_fetch_calibration, m)?)?;
    m.add_function(wrap_pyfunction!(run_check, m)?)?;
    Ok(())
}
