//! The compiled half of the `ptmlink` Python package (`ptmlink._ptmlink`).
//!
//! This layer is thin on purpose: it converts arguments, releases the GIL while the core runs, forwards progress to a
//! Python callable and turns errors into exceptions. The scoring, the bundle and every message come from the core
//! crate (`ptmlink::pipeline`, `ptmlink::fetch`, `ptmlink::io::check_bundle`), so the Python API and the command line
//! cannot drift apart. The tables are not built here: the pipeline writes the bundle and the Python half reads
//! `links.parquet` with pyarrow (see `python/ptmlink/__init__.py` for why).

use ptmlink::fetch::{self, FetchOptions};
use ptmlink::io::{Severity, check_bundle};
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

/// Score `sites` and write the bundle to `out`; returns a dict of counts. See `ptmlink.score`.
#[pyfunction]
#[pyo3(signature = (
    sites, sites_label, sequences, sequences_label, library, library_version, cache, out,
    min_percentile, top_k, include_noncanonical, parity, csv, overwrite, verify, threads, progress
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
) -> PyResult<Bound<'py, PyDict>> {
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
    };
    let reporter = PyProgress::new(progress);
    let pool = match threads {
        Some(0) => return Err(raise(py, Kind::Input, "threads must be at least 1", None)),
        Some(n) => Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .map_err(|e| {
                    raise(
                        py,
                        Kind::Input,
                        &format!("cannot set {n} threads: {e}"),
                        None,
                    )
                })?,
        ),
        None => None,
    };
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

/// `(severity, code, message)` of one finding.
type FindingTuple = (String, String, String);

/// Validate a bundle; returns `(ok, [(severity, code, message), ...])`. See `ptmlink.check`.
#[pyfunction]
fn run_check(py: Python<'_>, dir: PathBuf) -> PyResult<(bool, Vec<FindingTuple>)> {
    let report = py
        .detach(|| catch_unwind(AssertUnwindSafe(|| check_bundle(&dir))))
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
    m.add_function(wrap_pyfunction!(run_fetch, m)?)?;
    m.add_function(wrap_pyfunction!(run_check, m)?)?;
    Ok(())
}
