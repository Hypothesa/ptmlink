//! Fetch the Kinase Library source distribution from PyPI and extract its `databases/` folder.
//!
//! This is the only module of ptmlink that touches the network (hard rule 6); it is compiled with the `fetch`
//! feature (enabled by `cli` and by the Python bindings, off in a bare library build). Nothing it downloads is
//! ever bundled: the data is CC BY-NC-SA 3.0 and goes to the user's cache folder only.
//!
//! # What was checked (2026-12-21, by hand with `curl` against the live service)
//!
//! `GET https://pypi.org/pypi/kinase-library/1.8.0/json` returns an object with the keys `info`, `last_serial`,
//! `ownership`, `urls` and `vulnerabilities`. `urls` is a list of release files; each has `packagetype`
//! (`"sdist"` or `"bdist_wheel"`), `url`, `size` and `digests` (an object with `sha256`, `md5`, `blake2b_256`).
//! For 1.8.0 the sdist is `kinase_library-1.8.0.tar.gz`, 70 027 403 bytes. Only `packagetype`, `url` and
//! `digests.sha256` are read; a response without an sdist entry carrying all three is an error, never a guess.
//!
//! # Steps
//!
//! 1. Read the JSON; take the sdist `url` and `digests.sha256` (both recorded in `provenance.json`).
//! 2. Stream the archive to a temporary file in the cache folder, hashing as it goes, reporting progress.
//! 3. Compare the digest with PyPI's **before** anything is extracted; a mismatch deletes the download.
//! 4. Extract only entries under `<root>/src/kinase_library/databases/` into a temporary folder: regular files and
//!    folders only; a `..` or absolute component, a link entry, or more than [`DEFAULT_MAX_EXTRACT_BYTES`] is an
//!    error and nothing is kept.
//! 5. Move the folder into `<cache>/kinase-library/<version>/databases/` and write `provenance.json` last, so a
//!    folder with a provenance file is complete.
//!
//! A second call finds a complete extraction of the same package and version and reuses it (no network) unless
//! [`FetchOptions::force`] is set. [`use_installed`] takes an installed package instead and writes nothing.

use crate::data::{DataError, KinaseLibrary, cache::hex};
use sha2::{Digest, Sha256};
use std::path::{Component, Path, PathBuf};
use std::time::Duration;

/// The version fetched when none is asked for.
pub const DEFAULT_VERSION: &str = "1.8.0";
/// Licence recorded in the provenance (spec section 3).
pub const LICENCE: &str = "CC BY-NC-SA 3.0";
/// PyPI package name.
pub const PACKAGE: &str = "kinase-library";
/// Default base URL of the PyPI JSON API.
pub const PYPI_BASE: &str = "https://pypi.org";
/// Upper bound on the extracted bytes and on the download (1 GiB); the 1.8.0 sdist is about 70 MB.
pub const DEFAULT_MAX_EXTRACT_BYTES: u64 = 1 << 30;

/// Why a fetch failed. Every variant says what and where; nothing is retried or skipped silently.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum FetchError {
    /// A request failed (connection, TLS, HTTP status).
    #[error("{url}: {reason}")]
    Http {
        /// The URL requested.
        url: String,
        /// What went wrong.
        reason: String,
    },
    /// The index response is not usable (bad JSON, no sdist, missing field).
    #[error("PyPI index {url}: {reason}")]
    Index {
        /// The index URL.
        url: String,
        /// What is wrong.
        reason: String,
    },
    /// A URL that is not `https` (and plain http was not allowed).
    #[error("{url}: refusing a non-https URL")]
    InsecureUrl {
        /// The URL.
        url: String,
    },
    /// The downloaded archive does not match the digest PyPI published. Nothing was extracted.
    #[error(
        "sha256 mismatch for {url}: PyPI says {expected}, downloaded {actual}; nothing was extracted"
    )]
    Sha256Mismatch {
        /// The archive URL.
        url: String,
        /// Digest from the index.
        expected: String,
        /// Digest of the bytes received.
        actual: String,
    },
    /// An archive entry is unsafe or the archive is not what it should be. Nothing was kept.
    #[error("archive entry {entry:?}: {reason}")]
    Archive {
        /// The entry path as written in the archive.
        entry: String,
        /// Why it was refused.
        reason: String,
    },
    /// The archive holds no `databases/` folder under `src/kinase_library/`.
    #[error("the archive has no src/kinase_library/databases/ entries")]
    NoDatabases,
    /// A size bound was exceeded.
    #[error("{what} exceeds the limit of {limit} bytes")]
    TooLarge {
        /// What was too large.
        what: &'static str,
        /// The limit.
        limit: u64,
    },
    /// A local file or folder could not be read or written.
    #[error("{}: {source}", path.display())]
    Io {
        /// The path.
        path: PathBuf,
        /// The underlying error.
        #[source]
        source: std::io::Error,
    },
    /// `--from-installed` path has no usable `databases/` folder.
    #[error(transparent)]
    Data(#[from] DataError),
    /// The version string is empty or has characters other than letters, digits and `. + - _`.
    #[error("bad version {0:?}")]
    BadVersion(String),
    /// The system clock is before 1970-01-01, so the retrieval date cannot be written.
    #[error("the system clock is before 1970-01-01: cannot date the provenance")]
    Clock,
    /// No cache folder could be determined (set `PTMLINK_CACHE`).
    #[error("no cache folder: set PTMLINK_CACHE or HOME")]
    NoCacheDir,
}

/// Where the data came from, written to `provenance.json` and returned.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Provenance {
    /// `"pypi-sdist"` for a download, `"installed"` for [`use_installed`].
    pub source: String,
    /// Package name, `kinase-library`.
    pub package: String,
    /// Package version (downloads only; an installed package's version is not read, so it is not guessed).
    pub version: Option<String>,
    /// Sdist URL from PyPI (downloads only).
    pub url: Option<String>,
    /// Sdist sha256 from PyPI, lower-case hex (downloads only).
    pub sha256: Option<String>,
    /// The path used (installed packages only).
    pub path: Option<String>,
    /// Licence of the data, [`LICENCE`].
    pub licence: String,
    /// UTC date of retrieval, `YYYY-MM-DD`.
    pub retrieved: String,
    /// Version of ptmlink that wrote it.
    pub ptmlink_version: String,
}

/// A fetched or reused copy.
#[derive(Debug, Clone)]
pub struct Fetched {
    /// The `databases/` folder; pass it to [`KinaseLibrary::open`].
    pub databases: PathBuf,
    /// Its provenance.
    pub provenance: Provenance,
    /// `true` when an existing extraction was reused and no network was used.
    pub reused: bool,
}

/// Stages reported to the progress callback.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    /// Reading the PyPI index.
    Index,
    /// Downloading the archive.
    Download,
    /// Checking the digest.
    Verify,
    /// Extracting `databases/`.
    Extract,
}

/// One progress report.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Progress {
    /// Current stage.
    pub stage: Stage,
    /// Bytes (download) or files (extract) done so far.
    pub done: u64,
    /// Total, when known.
    pub total: Option<u64>,
}

/// Options of [`fetch_with`].
#[derive(Debug, Clone)]
pub struct FetchOptions {
    /// Base URL of the PyPI JSON API.
    pub index_base: String,
    /// Fetch again even if a complete extraction exists.
    pub force: bool,
    /// Accept `http://` URLs (tests against a local stub only).
    pub allow_http: bool,
    /// Bound on the download and on the extracted bytes.
    pub max_bytes: u64,
}

impl Default for FetchOptions {
    fn default() -> Self {
        Self {
            index_base: PYPI_BASE.to_owned(),
            force: false,
            allow_http: false,
            max_bytes: DEFAULT_MAX_EXTRACT_BYTES,
        }
    }
}

/// Fetch `kinase-library==version` into `cache_dir` (default options). See the module docs.
pub fn fetch_kinase_library(
    version: &str,
    cache_dir: &Path,
    progress: &mut dyn FnMut(Progress),
) -> Result<Fetched, FetchError> {
    fetch_with(version, cache_dir, &FetchOptions::default(), progress)
}

/// [`fetch_kinase_library`] with explicit options.
pub fn fetch_with(
    version: &str,
    cache_dir: &Path,
    opts: &FetchOptions,
    progress: &mut dyn FnMut(Progress),
) -> Result<Fetched, FetchError> {
    if version.is_empty()
        || !version
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '+' | '-' | '_'))
    {
        return Err(FetchError::BadVersion(version.to_owned()));
    }
    let ver_dir = cache_dir.join(PACKAGE).join(version);
    if !opts.force {
        if let Some(done) = reuse(&ver_dir, version) {
            return Ok(done);
        }
    }
    let index_url = format!(
        "{}/pypi/{PACKAGE}/{version}/json",
        opts.index_base.trim_end_matches('/')
    );
    check_scheme(&index_url, opts)?;
    let tls = ureq::tls::TlsConfig::builder()
        .unversioned_rustls_crypto_provider(std::sync::Arc::new(ring_provider()))
        .build();
    let agent: ureq::Agent = ureq::Agent::config_builder()
        .tls_config(tls)
        // Redirects are followed by `http_get`, one at a time, so each target is checked (hard rule: https only).
        .max_redirects(0)
        .https_only(!opts.allow_http)
        .timeout_connect(Some(Duration::from_secs(30)))
        .timeout_global(Some(Duration::from_secs(1800)))
        .build()
        .into();

    progress(Progress {
        stage: Stage::Index,
        done: 0,
        total: None,
    });
    let json = http_get_bytes(&agent, &index_url, 16 << 20, opts)?;
    let (url, sha256) = parse_index(&json, &index_url, version)?;
    check_scheme(&url, opts)?;

    std::fs::create_dir_all(&ver_dir).map_err(|source| FetchError::Io {
        path: ver_dir.clone(),
        source,
    })?;
    let pid = std::process::id();
    let part = Scratch(ver_dir.join(format!(".download-{pid}.part")));
    let staging = Scratch(ver_dir.join(format!(".staging-{pid}")));

    let actual = download(&agent, &url, &part.0, opts, progress)?;
    progress(Progress {
        stage: Stage::Verify,
        done: 0,
        total: None,
    });
    if actual != sha256 {
        return Err(FetchError::Sha256Mismatch {
            url,
            expected: sha256,
            actual,
        });
    }

    let staged_db = staging.0.join("databases");
    extract(&part.0, &staged_db, opts.max_bytes, progress)?;
    // A truncated or odd archive that left some `databases/` files must not be marked complete.
    KinaseLibrary::open(&staged_db)?;

    let db = ver_dir.join("databases");
    let prov_path = ver_dir.join("provenance.json");
    remove_file_if_exists(&prov_path)?;
    if db.exists() {
        std::fs::remove_dir_all(&db).map_err(|source| FetchError::Io {
            path: db.clone(),
            source,
        })?;
    }
    std::fs::rename(&staged_db, &db).map_err(|source| FetchError::Io {
        path: db.clone(),
        source,
    })?;
    let provenance = Provenance {
        source: "pypi-sdist".into(),
        package: PACKAGE.into(),
        version: Some(version.to_owned()),
        url: Some(url),
        sha256: Some(sha256),
        path: None,
        licence: LICENCE.into(),
        retrieved: today_utc()?,
        ptmlink_version: crate::VERSION.into(),
    };
    // Written last: a folder with provenance.json is a complete extraction.
    let tmp = ver_dir.join(format!(".provenance-{pid}.tmp"));
    std::fs::write(&tmp, provenance_json(&provenance)).map_err(|source| FetchError::Io {
        path: tmp.clone(),
        source,
    })?;
    std::fs::rename(&tmp, &prov_path).map_err(|source| FetchError::Io {
        path: prov_path,
        source,
    })?;
    Ok(Fetched {
        databases: db,
        provenance,
        reused: false,
    })
}

/// Use an installed `kinase_library` package (or a `databases/` folder): no network, nothing written.
///
/// The returned provenance has `source = "installed"` and the path; version, URL and sha256 are `None` because
/// nothing here read them from the package.
pub fn use_installed(path: &Path) -> Result<Fetched, FetchError> {
    let lib = KinaseLibrary::open(path)?;
    Ok(Fetched {
        databases: lib.root().to_path_buf(),
        provenance: Provenance {
            source: "installed".into(),
            package: PACKAGE.into(),
            version: None,
            url: None,
            sha256: None,
            path: Some(path.display().to_string()),
            licence: LICENCE.into(),
            retrieved: today_utc()?,
            ptmlink_version: crate::VERSION.into(),
        },
        reused: true,
    })
}

/// Deletes its path (file or folder) on drop, so a failed fetch leaves no partial download or extraction.
struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        if self.0.is_dir() {
            let _ = std::fs::remove_dir_all(&self.0);
        } else {
            let _ = std::fs::remove_file(&self.0);
        }
    }
}

fn remove_file_if_exists(p: &Path) -> Result<(), FetchError> {
    match std::fs::remove_file(p) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(source) => Err(FetchError::Io {
            path: p.to_path_buf(),
            source,
        }),
    }
}

/// The `ring` TLS provider. rustls 0.23.48 deprecates `ring::default_provider` because the `ring` provider has no
/// post-quantum key exchange; that matters for long-term secrecy of what is sent, and here only a public package
/// index and a public archive are read, whose bytes are checked against the sha256 PyPI publishes. The
/// alternative (`aws-lc-rs`) needs cmake and a C toolchain, which breaks wheel and `cargo install` builds on
/// several targets (checked in the phase 1 review).
#[allow(deprecated)]
fn ring_provider() -> rustls::crypto::CryptoProvider {
    rustls::crypto::ring::default_provider()
}

fn check_scheme(url: &str, opts: &FetchOptions) -> Result<(), FetchError> {
    if url.starts_with("https://") || (opts.allow_http && url.starts_with("http://")) {
        Ok(())
    } else {
        Err(FetchError::InsecureUrl {
            url: url.to_owned(),
        })
    }
}

/// An existing complete extraction of this package and version, if `provenance.json` and `databases/` agree.
fn reuse(ver_dir: &Path, version: &str) -> Option<Fetched> {
    let text = std::fs::read_to_string(ver_dir.join("provenance.json")).ok()?;
    let v: serde_json::Value = serde_json::from_str(&text).ok()?;
    let get = |k: &str| v.get(k).and_then(|x| x.as_str()).map(str::to_owned);
    if get("source")? != "pypi-sdist" || get("package")? != PACKAGE || get("version")? != version {
        return None;
    }
    let lib = KinaseLibrary::open(ver_dir.join("databases")).ok()?;
    Some(Fetched {
        databases: lib.root().to_path_buf(),
        provenance: Provenance {
            source: get("source")?,
            package: get("package")?,
            version: get("version"),
            url: get("url"),
            sha256: get("sha256"),
            path: None,
            licence: get("licence")?,
            retrieved: get("retrieved")?,
            ptmlink_version: get("ptmlink_version")?,
        },
        reused: true,
    })
}

fn provenance_json(p: &Provenance) -> String {
    let v = serde_json::json!({
        "source": p.source,
        "package": p.package,
        "version": p.version,
        "url": p.url,
        "sha256": p.sha256,
        "path": p.path,
        "licence": p.licence,
        "retrieved": p.retrieved,
        "ptmlink_version": p.ptmlink_version,
    });
    // `{:#}` is serde_json's pretty printer through `Display`, which cannot fail.
    format!("{v:#}\n")
}

fn http_error(url: &str, e: ureq::Error) -> FetchError {
    FetchError::Http {
        url: url.to_owned(),
        reason: e.to_string(),
    }
}

/// At most this many redirects are followed.
const MAX_REDIRECTS: usize = 10;

/// May a redirect go from `from` to `to`? Only to `https`, or to `http` when plain http was allowed and the
/// request was not already on https: a redirect never leaves https (review phase 1, I5).
fn check_redirect(from: &str, to: &str, opts: &FetchOptions) -> Result<(), FetchError> {
    if to.starts_with("https://")
        || (to.starts_with("http://") && opts.allow_http && !from.starts_with("https://"))
    {
        Ok(())
    } else {
        Err(FetchError::InsecureUrl { url: to.to_owned() })
    }
}

/// The absolute URL a `Location` header names, relative to `base` (absolute URL or absolute path only).
fn resolve_location(base: &str, location: &str) -> Option<String> {
    if location.contains("://") {
        return Some(location.to_owned());
    }
    if location.starts_with('/') && !location.starts_with("//") {
        let after_scheme = base.find("://")? + 3;
        let end = base[after_scheme..]
            .find('/')
            .map_or(base.len(), |i| after_scheme + i);
        return Some(format!("{}{location}", &base[..end]));
    }
    None
}

/// GET `url`, following redirects by hand so that every target passes [`check_redirect`].
fn http_get(
    agent: &ureq::Agent,
    url: &str,
    opts: &FetchOptions,
) -> Result<ureq::http::Response<ureq::Body>, FetchError> {
    let mut current = url.to_owned();
    for _ in 0..=MAX_REDIRECTS {
        let resp = agent
            .get(&current)
            .call()
            .map_err(|e| http_error(&current, e))?;
        let status = resp.status().as_u16();
        if !(300..400).contains(&status) {
            return Ok(resp);
        }
        let http = |reason: String| FetchError::Http {
            url: current.clone(),
            reason,
        };
        if !matches!(status, 301 | 302 | 303 | 307 | 308) {
            return Err(http(format!("unexpected status {status}")));
        }
        let location = resp
            .headers()
            .get("location")
            .and_then(|v| v.to_str().ok())
            .ok_or_else(|| http(format!("status {status} without a usable Location")))?;
        let next = resolve_location(&current, location).unwrap_or_else(|| location.to_owned());
        check_redirect(&current, &next, opts)?;
        current = next;
    }
    Err(FetchError::Http {
        url: url.to_owned(),
        reason: format!("more than {MAX_REDIRECTS} redirects"),
    })
}

fn http_get_bytes(
    agent: &ureq::Agent,
    url: &str,
    limit: u64,
    opts: &FetchOptions,
) -> Result<Vec<u8>, FetchError> {
    use std::io::Read;
    let mut resp = http_get(agent, url, opts)?;
    let mut buf = Vec::new();
    resp.body_mut()
        .as_reader()
        .take(limit + 1)
        .read_to_end(&mut buf)
        .map_err(|e| FetchError::Http {
            url: url.to_owned(),
            reason: e.to_string(),
        })?;
    if buf.len() as u64 > limit {
        return Err(FetchError::TooLarge {
            what: "index response",
            limit,
        });
    }
    Ok(buf)
}

/// The sdist `url` and `digests.sha256` (lower-case) from the PyPI JSON; never guessed.
fn parse_index(
    json: &[u8],
    index_url: &str,
    version: &str,
) -> Result<(String, String), FetchError> {
    let bad = |reason: &str| FetchError::Index {
        url: index_url.to_owned(),
        reason: reason.to_owned(),
    };
    let v: serde_json::Value =
        serde_json::from_slice(json).map_err(|e| bad(&format!("not JSON: {e}")))?;
    // The index must be the one asked for (a redirected or confused index would name another release).
    match v
        .get("info")
        .and_then(|i| i.get("version"))
        .and_then(|x| x.as_str())
    {
        Some(found) if found == version => {}
        Some(found) => {
            return Err(bad(&format!(
                "the index is for version {found:?}, not the requested {version:?}"
            )));
        }
        None => return Err(bad("no `info.version` in the index")),
    }
    let urls = v
        .get("urls")
        .and_then(|u| u.as_array())
        .ok_or_else(|| bad("no `urls` list"))?;
    let sdist = urls
        .iter()
        .find(|u| u.get("packagetype").and_then(|p| p.as_str()) == Some("sdist"))
        .ok_or_else(|| bad("no file with packagetype \"sdist\""))?;
    let url = sdist
        .get("url")
        .and_then(|x| x.as_str())
        .ok_or_else(|| bad("the sdist has no `url`"))?;
    let sha = sdist
        .get("digests")
        .and_then(|d| d.get("sha256"))
        .and_then(|x| x.as_str())
        .ok_or_else(|| bad("the sdist has no `digests.sha256`"))?
        .to_ascii_lowercase();
    if sha.len() != 64 || !sha.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(bad("`digests.sha256` is not 64 hex digits"));
    }
    Ok((url.to_owned(), sha))
}

/// Stream `url` to `dest`, hashing and reporting progress; returns the hex sha256 of the bytes.
fn download(
    agent: &ureq::Agent,
    url: &str,
    dest: &Path,
    opts: &FetchOptions,
    progress: &mut dyn FnMut(Progress),
) -> Result<String, FetchError> {
    let max = opts.max_bytes;
    use std::io::{Read, Write};
    let io = |source| FetchError::Io {
        path: dest.to_path_buf(),
        source,
    };
    let mut resp = http_get(agent, url, opts)?;
    let total = resp.body().content_length();
    let mut reader = resp.body_mut().as_reader();
    let mut out = std::fs::File::create(dest).map_err(io)?;
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 64 * 1024];
    let mut done = 0u64;
    let mut last_report = 0u64;
    loop {
        let n = reader.read(&mut buf).map_err(|e| FetchError::Http {
            url: url.to_owned(),
            reason: e.to_string(),
        })?;
        if n == 0 {
            break;
        }
        done += n as u64;
        if done > max {
            return Err(FetchError::TooLarge {
                what: "download",
                limit: max,
            });
        }
        hasher.update(&buf[..n]);
        out.write_all(&buf[..n]).map_err(io)?;
        if done - last_report >= 256 * 1024 {
            last_report = done;
            progress(Progress {
                stage: Stage::Download,
                done,
                total,
            });
        }
    }
    out.flush().map_err(io)?;
    progress(Progress {
        stage: Stage::Download,
        done,
        total: Some(done),
    });
    Ok(hex(&hasher.finalize()))
}

/// Fails with an I/O error once more than `left` bytes were read, and says so in `hit`.
struct Limited<R> {
    inner: R,
    left: u64,
    hit: std::rc::Rc<std::cell::Cell<bool>>,
}

impl<R: std::io::Read> std::io::Read for Limited<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n as u64 > self.left {
            self.hit.set(true);
            return Err(std::io::Error::other("decompressed size limit exceeded"));
        }
        self.left -= n as u64;
        Ok(n)
    }
}

fn archive_err(entry: &str, reason: &str) -> FetchError {
    FetchError::Archive {
        entry: entry.to_owned(),
        reason: reason.to_owned(),
    }
}

/// Extract the `<root>/src/kinase_library/databases/` entries of the gzip tar `archive` into `dest`.
///
/// Only regular files and folders are written, every path component below `databases/` must be a plain name, and
/// every other entry is skipped without being read into memory. `dest` is created lazily; on error the caller
/// removes the staging folder.
fn extract(
    archive: &Path,
    dest: &Path,
    max: u64,
    progress: &mut dyn FnMut(Progress),
) -> Result<(), FetchError> {
    let io = |path: &Path| {
        let path = path.to_path_buf();
        move |source| FetchError::Io { path, source }
    };
    let file = std::fs::File::open(archive).map_err(io(archive))?;
    let hit = std::rc::Rc::new(std::cell::Cell::new(false));
    let limited = Limited {
        inner: flate2::read::GzDecoder::new(file),
        left: max,
        hit: hit.clone(),
    };
    let too_large = |what| FetchError::TooLarge { what, limit: max };
    let mut tar = tar::Archive::new(limited);
    let mut total = 0u64;
    let mut files = 0u64;
    let entries = tar.entries().map_err(|e| {
        if hit.get() {
            too_large("decompressed archive")
        } else {
            archive_err("(archive)", &e.to_string())
        }
    })?;
    for entry in entries {
        let mut entry = entry.map_err(|e| {
            if hit.get() {
                too_large("decompressed archive")
            } else {
                archive_err("(archive)", &e.to_string())
            }
        })?;
        let raw = entry
            .path()
            .map_err(|e| archive_err("(unreadable name)", &e.to_string()))?;
        let name = raw.to_string_lossy().into_owned();
        let comps: Vec<Component> = raw
            .components()
            .filter(|c| *c != Component::CurDir)
            .collect();
        let under = comps.len() >= 4
            && matches!(comps[0], Component::Normal(_))
            && comps[1].as_os_str() == "src"
            && comps[2].as_os_str() == "kinase_library"
            && comps[3].as_os_str() == "databases"
            && comps[1..4]
                .iter()
                .all(|c| matches!(c, Component::Normal(_)));
        if !under {
            continue;
        }
        let mut rel = PathBuf::new();
        for c in &comps[4..] {
            match c {
                Component::Normal(n) => rel.push(n),
                _ => {
                    return Err(archive_err(
                        &name,
                        "path has a `..`, root or prefix component",
                    ));
                }
            }
        }
        let kind = entry.header().entry_type();
        let target = dest.join(&rel);
        match kind {
            tar::EntryType::Directory => {
                std::fs::create_dir_all(&target).map_err(io(&target))?;
            }
            tar::EntryType::Regular | tar::EntryType::Continuous => {
                if rel.as_os_str().is_empty() {
                    return Err(archive_err(&name, "the databases folder is a file"));
                }
                let size = entry.size();
                total = total.saturating_add(size);
                if total > max {
                    return Err(too_large("extracted databases"));
                }
                if let Some(parent) = target.parent() {
                    std::fs::create_dir_all(parent).map_err(io(parent))?;
                }
                let mut out = std::fs::File::create(&target).map_err(io(&target))?;
                std::io::copy(&mut entry, &mut out).map_err(|e| {
                    if hit.get() {
                        too_large("decompressed archive")
                    } else {
                        io(&target)(e)
                    }
                })?;
                files += 1;
                progress(Progress {
                    stage: Stage::Extract,
                    done: files,
                    total: None,
                });
            }
            tar::EntryType::Symlink | tar::EntryType::Link => {
                return Err(archive_err(&name, "link entries are not extracted"));
            }
            other => {
                return Err(archive_err(
                    &name,
                    &format!("unsupported entry type {other:?}"),
                ));
            }
        }
    }
    if files == 0 {
        return Err(FetchError::NoDatabases);
    }
    Ok(())
}

fn today_utc() -> Result<String, FetchError> {
    date_at(std::time::SystemTime::now())
}

/// `YYYY-MM-DD` (UTC) of `t`; a time before the epoch is an error, never 1970-01-01.
fn date_at(t: std::time::SystemTime) -> Result<String, FetchError> {
    let secs = t
        .duration_since(std::time::UNIX_EPOCH)
        .map_err(|_| FetchError::Clock)?
        .as_secs();
    Ok(civil_date(
        i64::try_from(secs / 86_400).map_err(|_| FetchError::Clock)?,
    ))
}

/// `YYYY-MM-DD` (UTC) for a count of days since 1970-01-01 (proleptic Gregorian calendar).
fn civil_date(days: i64) -> String {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;
    use std::io::{Read, Write};
    use std::net::TcpListener;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};

    // Every file in these tests is INVENTED (tests/fixtures/README.md); nothing comes from the Kinase Library.
    const ROOT: &str = "kinase_library-9.9.9";
    const PREFIX: &str = "kinase_library-9.9.9/src/kinase_library/databases";

    type Routes = Arc<Mutex<HashMap<String, (u16, Vec<u8>)>>>;

    struct Stub {
        base: String,
        routes: Routes,
        hits: Arc<AtomicUsize>,
    }

    impl Stub {
        fn start() -> Stub {
            let listener = TcpListener::bind("127.0.0.1:0").unwrap();
            let base = format!("http://{}", listener.local_addr().unwrap());
            let routes: Routes = Arc::default();
            let hits = Arc::new(AtomicUsize::new(0));
            let (r, h) = (routes.clone(), hits.clone());
            std::thread::spawn(move || {
                for stream in listener.incoming() {
                    let Ok(mut s) = stream else { continue };
                    let mut buf = [0u8; 4096];
                    let n = s.read(&mut buf).unwrap_or(0);
                    let req = String::from_utf8_lossy(&buf[..n]).into_owned();
                    let path = req.split_whitespace().nth(1).unwrap_or("/").to_owned();
                    h.fetch_add(1, Ordering::SeqCst);
                    let (code, body) = r
                        .lock()
                        .unwrap()
                        .get(&path)
                        .cloned()
                        .unwrap_or((404, b"not found".to_vec()));
                    // For a 3xx the "body" given to `route` is the Location and is not sent as a body.
                    let (extra, body) = if (300..400).contains(&code) {
                        (
                            format!("Location: {}\r\n", String::from_utf8_lossy(&body)),
                            Vec::new(),
                        )
                    } else {
                        (String::new(), body)
                    };
                    let head = format!(
                        "HTTP/1.1 {code} X\r\n{extra}Content-Length: {}\r\nConnection: close\r\n\r\n",
                        body.len()
                    );
                    let _ = s.write_all(head.as_bytes());
                    let _ = s.write_all(&body);
                }
            });
            Stub { base, routes, hits }
        }

        fn route(&self, path: &str, code: u16, body: Vec<u8>) {
            self.routes
                .lock()
                .unwrap()
                .insert(path.to_owned(), (code, body));
        }

        fn opts(&self) -> FetchOptions {
            FetchOptions {
                index_base: self.base.clone(),
                allow_http: true,
                ..FetchOptions::default()
            }
        }

        /// Serve `archive` as the sdist of 9.9.9 with the given digest in the index.
        fn serve(&self, archive: &[u8], sha: &str) {
            self.route("/files/sdist.tar.gz", 200, archive.to_vec());
            let json = format!(
                r#"{{"info":{{"version":"9.9.9"}},"urls":[
                {{"packagetype":"bdist_wheel","url":"{b}/files/wheel.whl","digests":{{"sha256":"{w}"}}}},
                {{"packagetype":"sdist","url":"{b}/files/sdist.tar.gz","digests":{{"sha256":"{sha}"}}}}]}}"#,
                b = self.base,
                w = "0".repeat(64)
            );
            self.route("/pypi/kinase-library/9.9.9/json", 200, json.into_bytes());
        }
    }

    fn sha_of(b: &[u8]) -> String {
        hex(&Sha256::digest(b))
    }

    fn append(
        b: &mut tar::Builder<Vec<u8>>,
        name: &str,
        kind: tar::EntryType,
        data: &[u8],
        link: Option<&str>,
    ) {
        let mut h = tar::Header::new_gnu();
        h.set_entry_type(kind);
        h.set_size(data.len() as u64);
        h.set_mode(0o644);
        {
            // Write the name bytes directly: `set_path` would refuse `..`, which is what some tests need.
            let old = h.as_old_mut();
            old.name = [0; 100];
            old.name[..name.len()].copy_from_slice(name.as_bytes());
            if let Some(l) = link {
                old.linkname[..l.len()].copy_from_slice(l.as_bytes());
            }
        }
        h.set_cksum();
        b.append(&h, data).unwrap();
    }

    fn targz(entries: &[(&str, tar::EntryType, &[u8], Option<&str>)]) -> Vec<u8> {
        let mut b = tar::Builder::new(Vec::new());
        for (n, k, d, l) in entries {
            append(&mut b, n, *k, d, *l);
        }
        let raw = b.into_inner().unwrap();
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(&raw).unwrap();
        e.finish().unwrap()
    }

    fn good_entries() -> Vec<(String, tar::EntryType, Vec<u8>, Option<&'static str>)> {
        let f = tar::EntryType::Regular;
        vec![
            (format!("{ROOT}/setup.py"), f, b"# invented".to_vec(), None),
            (
                format!("{ROOT}/src/kinase_library/__init__.py"),
                f,
                b"# invented".to_vec(),
                None,
            ),
            (
                format!("{PREFIX}/matrices/ser_thr/log2/AAA.tsv"),
                f,
                b"invented 1".to_vec(),
                None,
            ),
            (
                format!("{PREFIX}/kinase_data/kinome_information.tsv"),
                f,
                b"invented 2".to_vec(),
                None,
            ),
        ]
    }

    fn build(entries: &[(String, tar::EntryType, Vec<u8>, Option<&'static str>)]) -> Vec<u8> {
        let v: Vec<(&str, tar::EntryType, &[u8], Option<&str>)> = entries
            .iter()
            .map(|(n, k, d, l)| (n.as_str(), *k, d.as_slice(), *l))
            .collect();
        targz(&v)
    }

    fn noop(_: Progress) {}

    fn run(_stub: &Stub, cache: &Path, opts: &FetchOptions) -> Result<Fetched, FetchError> {
        fetch_with("9.9.9", cache, opts, &mut noop)
    }

    #[test]
    fn success_extracts_only_databases_and_records_provenance() {
        let archive = build(&good_entries());
        let sha = sha_of(&archive);
        let stub = Stub::start();
        stub.serve(&archive, &sha);
        let tmp = tempfile::tempdir().unwrap();
        let mut seen = Vec::new();
        let got = fetch_with("9.9.9", tmp.path(), &stub.opts(), &mut |p| seen.push(p)).unwrap();
        assert!(!got.reused);
        assert_eq!(
            got.databases,
            tmp.path().join("kinase-library/9.9.9/databases")
        );
        assert_eq!(
            std::fs::read(got.databases.join("matrices/ser_thr/log2/AAA.tsv")).unwrap(),
            b"invented 1"
        );
        assert!(!tmp.path().join("kinase-library/9.9.9/setup.py").exists());
        assert!(!got.databases.join("__init__.py").exists());
        let p = &got.provenance;
        assert_eq!(
            (p.package.as_str(), p.version.as_deref()),
            ("kinase-library", Some("9.9.9"))
        );
        assert_eq!(p.sha256.as_deref(), Some(sha.as_str()));
        assert_eq!(
            p.url.as_deref(),
            Some(format!("{}/files/sdist.tar.gz", stub.base).as_str())
        );
        assert_eq!(p.licence, "CC BY-NC-SA 3.0");
        assert_eq!(p.ptmlink_version, crate::VERSION);
        assert_eq!(p.retrieved.len(), 10);
        let file = std::fs::read_to_string(tmp.path().join("kinase-library/9.9.9/provenance.json"))
            .unwrap();
        let v: serde_json::Value = serde_json::from_str(&file).unwrap();
        assert_eq!(v["sha256"], sha.as_str());
        assert_eq!(v["licence"], "CC BY-NC-SA 3.0");
        assert_eq!(v["source"], "pypi-sdist");
        // Progress: the download ends at its total and extraction reports files.
        let last_dl = seen.iter().rfind(|p| p.stage == Stage::Download).unwrap();
        assert_eq!(Some(last_dl.done), last_dl.total);
        assert_eq!(last_dl.done, archive.len() as u64);
        assert!(seen.iter().any(|p| p.stage == Stage::Extract));
        // The layout is one the reader accepts.
        assert!(KinaseLibrary::open(&got.databases).is_ok());
        // No download left behind.
        let left: Vec<_> = std::fs::read_dir(tmp.path().join("kinase-library/9.9.9"))
            .unwrap()
            .collect();
        assert_eq!(
            left.len(),
            2,
            "only databases/ and provenance.json: {left:?}"
        );
    }

    #[test]
    fn sha_mismatch_extracts_nothing() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &"a".repeat(64));
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Sha256Mismatch { .. }), "{err}");
        let dir = tmp.path().join("kinase-library/9.9.9");
        assert!(!dir.join("databases").exists());
        assert!(!dir.join("provenance.json").exists());
        assert!(!dir.exists() || std::fs::read_dir(&dir).unwrap().next().is_none());
    }

    #[test]
    fn path_traversal_is_refused_and_nothing_is_kept() {
        let mut e = good_entries();
        e.push((
            format!("{PREFIX}/../../../../../evil.txt"),
            tar::EntryType::Regular,
            b"x".to_vec(),
            None,
        ));
        let archive = build(&e);
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let cache = tmp.path().join("c");
        let err = run(&stub, &cache, &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Archive { .. }), "{err}");
        assert!(!tmp.path().join("evil.txt").exists());
        assert!(!cache.join("kinase-library/9.9.9/databases").exists());
        assert!(!cache.join("kinase-library/9.9.9/provenance.json").exists());
    }

    #[test]
    fn links_are_refused() {
        for kind in [tar::EntryType::Symlink, tar::EntryType::Link] {
            let mut e = good_entries();
            e.push((
                format!("{PREFIX}/matrices/link"),
                kind,
                Vec::new(),
                Some("/etc/passwd"),
            ));
            let archive = build(&e);
            let stub = Stub::start();
            stub.serve(&archive, &sha_of(&archive));
            let tmp = tempfile::tempdir().unwrap();
            let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
            assert!(matches!(err, FetchError::Archive { .. }), "{kind:?}: {err}");
            assert!(!tmp.path().join("kinase-library/9.9.9/databases").exists());
        }
    }

    #[test]
    fn entries_outside_databases_are_never_written_even_if_odd() {
        let mut e = good_entries();
        e.push((
            "/etc/ptmlink-evil".to_owned(),
            tar::EntryType::Regular,
            b"x".to_vec(),
            None,
        ));
        e.push((
            format!("{ROOT}/../outside.txt"),
            tar::EntryType::Regular,
            b"x".to_vec(),
            None,
        ));
        let archive = build(&e);
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let cache = tmp.path().join("c");
        run(&stub, &cache, &stub.opts()).unwrap();
        assert!(!Path::new("/etc/ptmlink-evil").exists());
        assert!(!tmp.path().join("outside.txt").exists());
        assert!(!cache.join("outside.txt").exists());
    }

    #[test]
    fn archive_without_databases_is_an_error() {
        let archive = targz(&[(
            &format!("{ROOT}/setup.py"),
            tar::EntryType::Regular,
            b"x",
            None,
        )]);
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::NoDatabases), "{err}");
    }

    #[test]
    fn extraction_size_is_bounded() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let mut o = stub.opts();
        o.max_bytes = 12; // the two invented files hold 20 bytes
        let err = run(&stub, tmp.path(), &o).unwrap_err();
        assert!(matches!(err, FetchError::TooLarge { .. }), "{err}");
        assert!(!tmp.path().join("kinase-library/9.9.9/databases").exists());
    }

    #[test]
    fn index_without_sdist_is_an_error() {
        let stub = Stub::start();
        let json = format!(
            r#"{{"info":{{"version":"9.9.9"}},"urls":[{{"packagetype":"bdist_wheel","url":"{}/w.whl","digests":{{"sha256":"{}"}}}}]}}"#,
            stub.base,
            "0".repeat(64)
        );
        stub.route("/pypi/kinase-library/9.9.9/json", 200, json.into_bytes());
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Index { .. }), "{err}");
    }

    /// Review phase 1, M6 and M1.
    #[test]
    fn an_archive_without_kinase_data_is_not_marked_complete() {
        let entries: Vec<_> = good_entries()
            .into_iter()
            .filter(|e| !e.0.contains("kinase_data"))
            .collect();
        let archive = build(&entries);
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Data(_)), "{err}");
        let ver = tmp.path().join("kinase-library/9.9.9");
        assert!(!ver.join("provenance.json").exists());
        assert!(!ver.join("databases").exists());
    }

    #[test]
    fn index_for_another_version_is_an_error() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let json = String::from_utf8(
            stub.routes.lock().unwrap()["/pypi/kinase-library/9.9.9/json"]
                .1
                .clone(),
        )
        .unwrap()
        .replace(r#""version":"9.9.9""#, r#""version":"8.8.8""#);
        stub.route("/pypi/kinase-library/9.9.9/json", 200, json.into_bytes());
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Index { .. }), "{err}");
        assert!(err.to_string().contains("8.8.8"), "{err}");
        assert_eq!(stub.hits.load(Ordering::SeqCst), 1); // the archive was never requested
    }

    #[test]
    fn a_clock_before_the_epoch_is_an_error_not_1970() {
        let before = std::time::UNIX_EPOCH - Duration::from_secs(1);
        assert!(matches!(date_at(before), Err(FetchError::Clock)));
        assert_eq!(
            date_at(std::time::UNIX_EPOCH + Duration::from_secs(86_400 * 365)).unwrap(),
            "1971-01-01"
        );
    }

    #[test]
    fn index_sdist_without_digest_is_an_error() {
        let stub = Stub::start();
        let json = format!(
            r#"{{"info":{{"version":"9.9.9"}},"urls":[{{"packagetype":"sdist","url":"{}/s.tar.gz","digests":{{}}}}]}}"#,
            stub.base
        );
        stub.route("/pypi/kinase-library/9.9.9/json", 200, json.into_bytes());
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::Index { .. }), "{err}");
    }

    #[test]
    fn http_error_is_reported_with_the_url() {
        let stub = Stub::start(); // no routes: 404
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        match err {
            FetchError::Http { url, reason } => {
                assert!(url.contains("/pypi/kinase-library/9.9.9/json"), "{url}");
                assert!(reason.contains("404"), "{reason}");
            }
            e => panic!("{e}"),
        }
    }

    #[test]
    fn plain_http_is_refused_by_default() {
        let stub = Stub::start();
        let tmp = tempfile::tempdir().unwrap();
        let o = FetchOptions {
            index_base: stub.base.clone(),
            ..FetchOptions::default()
        };
        let err = run(&stub, tmp.path(), &o).unwrap_err();
        assert!(matches!(err, FetchError::InsecureUrl { .. }), "{err}");
        assert_eq!(stub.hits.load(Ordering::SeqCst), 0);
    }

    fn opts_http() -> FetchOptions {
        FetchOptions {
            allow_http: true,
            ..FetchOptions::default()
        }
    }

    /// Review phase 1, I5: a redirect may never leave https, and never leave http/https.
    #[test]
    fn redirect_rules() {
        let strict = FetchOptions::default();
        let lax = opts_http();
        let ok = |o: &FetchOptions, from: &str, to: &str| check_redirect(from, to, o).is_ok();
        assert!(ok(&strict, "https://a/x", "https://b/y"));
        // https -> http is refused even when plain http is allowed (a stub test option must not weaken this).
        assert!(!ok(&strict, "https://a/x", "http://b/y"));
        assert!(!ok(&lax, "https://a/x", "http://b/y"));
        // http -> http only where http was allowed; http -> https is an upgrade.
        assert!(ok(&lax, "http://a/x", "http://b/y"));
        assert!(!ok(&strict, "http://a/x", "http://b/y"));
        assert!(ok(&lax, "http://a/x", "https://b/y"));
        // Anything else is refused.
        for to in [
            "ftp://b/y",
            "file:///etc/passwd",
            "//b/y",
            "javascript:x",
            "",
        ] {
            let e = check_redirect("https://a/x", to, &lax).unwrap_err();
            assert!(matches!(e, FetchError::InsecureUrl { .. }), "{to}: {e}");
        }
    }

    #[test]
    fn locations_are_resolved_against_the_current_url() {
        assert_eq!(
            resolve_location("https://a.example/p/q?x=1", "/z").as_deref(),
            Some("https://a.example/z")
        );
        assert_eq!(
            resolve_location("http://127.0.0.1:80/p", "https://b/c").as_deref(),
            Some("https://b/c")
        );
        assert_eq!(resolve_location("https://a/p", "relative/path"), None);
    }

    #[test]
    fn redirects_within_the_rules_are_followed() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        // The index moved: 302 to the real route.
        let json = stub.routes.lock().unwrap()["/pypi/kinase-library/9.9.9/json"]
            .1
            .clone();
        stub.route("/moved/index.json", 200, json);
        stub.route(
            "/pypi/kinase-library/9.9.9/json",
            302,
            b"/moved/index.json".to_vec(),
        );
        let tmp = tempfile::tempdir().unwrap();
        let got = run(&stub, tmp.path(), &stub.opts()).unwrap();
        assert!(!got.reused);
    }

    #[test]
    fn redirect_to_another_scheme_is_refused_before_it_is_requested() {
        let stub = Stub::start();
        stub.route(
            "/pypi/kinase-library/9.9.9/json",
            302,
            b"ftp://x/y".to_vec(),
        );
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(matches!(err, FetchError::InsecureUrl { .. }), "{err}");
        assert_eq!(stub.hits.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn redirect_loop_is_an_error() {
        let stub = Stub::start();
        stub.route(
            "/pypi/kinase-library/9.9.9/json",
            302,
            b"/pypi/kinase-library/9.9.9/json".to_vec(),
        );
        let tmp = tempfile::tempdir().unwrap();
        let err = run(&stub, tmp.path(), &stub.opts()).unwrap_err();
        assert!(err.to_string().contains("redirect"), "{err}");
        assert_eq!(stub.hits.load(Ordering::SeqCst), MAX_REDIRECTS + 1);
    }

    /// Review phase 1, I6: the download is cut off at `max_bytes`, whatever the server sends.
    #[test]
    fn download_is_bounded_by_max_bytes() {
        let stub = Stub::start();
        let big = vec![7u8; 5000];
        stub.serve(&big, &sha_of(&big));
        let tmp = tempfile::tempdir().unwrap();
        let mut o = stub.opts();
        o.max_bytes = 4999;
        let err = run(&stub, tmp.path(), &o).unwrap_err();
        assert!(
            matches!(
                err,
                FetchError::TooLarge {
                    what: "download",
                    limit: 4999
                }
            ),
            "{err}"
        );
        // Exactly max_bytes is allowed to download (it then fails as not-an-archive, a different error).
        let mut o = stub.opts();
        o.max_bytes = 5000;
        let err = run(&stub, tmp.path(), &o).unwrap_err();
        assert!(!matches!(err, FetchError::TooLarge { .. }), "{err}");
        // No partial download is left.
        let left: Vec<_> = listing(&tmp.path().join("kinase-library"));
        assert!(
            left.iter()
                .all(|(p, _)| !p.to_string_lossy().contains(".part")),
            "{left:?}"
        );
    }

    #[test]
    fn second_call_reuses_without_network_and_force_refetches() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let first = run(&stub, tmp.path(), &stub.opts()).unwrap();
        let after_first = stub.hits.load(Ordering::SeqCst);
        assert_eq!(after_first, 2);
        let second = run(&stub, tmp.path(), &stub.opts()).unwrap();
        assert!(second.reused);
        assert_eq!(second.provenance, first.provenance);
        assert_eq!(stub.hits.load(Ordering::SeqCst), after_first);
        let mut o = stub.opts();
        o.force = true;
        let third = run(&stub, tmp.path(), &o).unwrap();
        assert!(!third.reused);
        assert_eq!(stub.hits.load(Ordering::SeqCst), after_first + 2);
    }

    #[test]
    fn incomplete_extraction_is_not_reused() {
        let archive = build(&good_entries());
        let stub = Stub::start();
        stub.serve(&archive, &sha_of(&archive));
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("kinase-library/9.9.9");
        std::fs::create_dir_all(dir.join("databases")).unwrap(); // no provenance.json
        let got = run(&stub, tmp.path(), &stub.opts()).unwrap();
        assert!(!got.reused);
        assert!(
            got.databases
                .join("matrices/ser_thr/log2/AAA.tsv")
                .is_file()
        );
    }

    fn listing(p: &Path) -> Vec<(PathBuf, u64)> {
        let mut out = Vec::new();
        let mut stack = vec![p.to_path_buf()];
        while let Some(d) = stack.pop() {
            for e in std::fs::read_dir(&d).unwrap() {
                let e = e.unwrap();
                let m = e.metadata().unwrap();
                out.push((e.path(), m.len()));
                if m.is_dir() {
                    stack.push(e.path());
                }
            }
        }
        out.sort();
        out
    }

    #[test]
    fn from_installed_writes_nothing_and_needs_no_network() {
        let tmp = tempfile::tempdir().unwrap();
        let pkg = tmp.path().join("site-packages/kinase_library");
        std::fs::create_dir_all(pkg.join("databases/matrices")).unwrap();
        std::fs::create_dir_all(pkg.join("databases/kinase_data")).unwrap();
        std::fs::write(pkg.join("databases/matrices/x.tsv"), "invented").unwrap();
        let before = listing(tmp.path());
        let got = use_installed(&pkg).unwrap();
        assert_eq!(listing(tmp.path()), before);
        assert!(got.reused);
        assert!(got.databases.ends_with("databases"));
        assert_eq!(got.provenance.source, "installed");
        assert_eq!(got.provenance.licence, "CC BY-NC-SA 3.0");
        assert!(
            got.provenance.url.is_none()
                && got.provenance.sha256.is_none()
                && got.provenance.version.is_none()
        );
        assert_eq!(got.provenance.path.as_deref(), Some(pkg.to_str().unwrap()));
        // The databases folder itself is also accepted.
        assert!(use_installed(&pkg.join("databases")).is_ok());
    }

    #[test]
    fn from_installed_rejects_a_folder_without_databases() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(matches!(
            use_installed(tmp.path()),
            Err(FetchError::Data(_))
        ));
        assert!(matches!(
            use_installed(&tmp.path().join("missing")),
            Err(FetchError::Data(_))
        ));
    }

    #[test]
    fn civil_dates() {
        assert_eq!(civil_date(0), "1970-01-01");
        assert_eq!(civil_date(11016), "2000-02-29");
        assert_eq!(civil_date(20808), "2026-12-21");
        assert_eq!(civil_date(-1), "1969-12-31");
    }

    /// Live: the real PyPI sdist (about 70 MB). Run by hand: `cargo test --features fetch -- --ignored live`.
    #[test]
    #[ignore = "network: downloads the real kinase-library sdist"]
    fn live_fetch_real_sdist() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = std::env::var_os("PTMLINK_LIVE_DIR")
            .map(PathBuf::from)
            .unwrap_or_else(|| tmp.path().to_owned());
        let t = std::time::Instant::now();
        let got = fetch_kinase_library(DEFAULT_VERSION, &dir, &mut noop).unwrap();
        eprintln!(
            "live fetch took {:?}; sha256 {:?}",
            t.elapsed(),
            got.provenance.sha256
        );
        assert_eq!(got.provenance.version.as_deref(), Some(DEFAULT_VERSION));
        assert_eq!(got.provenance.sha256.as_deref().map(str::len), Some(64));
        assert!(
            got.provenance
                .url
                .as_deref()
                .unwrap()
                .starts_with("https://")
        );
        let lib = KinaseLibrary::open(&got.databases).unwrap();
        eprintln!("opened {:?}", lib.root());
        // Smoke check of the reader and the compact cache on the real layout (counts only, no values).
        let kinome = lib.read_kinome().unwrap();
        let st = lib.read_matrices(crate::data::Kind::SerThr).unwrap();
        let tyr = lib.read_matrices(crate::data::Kind::Tyrosine).unwrap();
        eprintln!(
            "kinome rows {}, ser_thr matrices {}, tyrosine matrices {}",
            kinome.len(),
            st.len(),
            tyr.len()
        );
        let t = std::time::Instant::now();
        let cache = crate::data::cache::Cache::compile(&lib).unwrap();
        eprintln!(
            "cache compile took {:?}; kinds {}",
            t.elapsed(),
            [crate::data::Kind::SerThr, crate::data::Kind::Tyrosine]
                .iter()
                .filter(|k| cache.kind(**k).is_some())
                .count()
        );
    }
}
