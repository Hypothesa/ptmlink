//! Compact cache: the Kinase Library files converted once into flat arrays for fast scoring.
//!
//! The cache is derived data. It lives in the user's cache folder (see [`default_cache_dir`]), never in git,
//! packages or binaries, and is keyed by a digest of the source files it was built from.
//!
//! # Layout in memory (per [`Kind`])
//!
//! * Residues use the fixed internal order [`RESIDUES`] (`ACDEFGHIKLMNPQRSTVWYsty`, 23 symbols). The files list
//!   their columns in another order; the cache maps them by header, so the internal index of a residue is its
//!   place in [`RESIDUES`] whatever the file order was.
//! * Positions are those of the files, in the order of the first matrix (by name); every matrix of a kind must
//!   have the same position set, otherwise the build fails (it never pads or drops).
//! * `matrix` is `f64`, position-major, then residue, then kinase-contiguous:
//!   `matrix[(pos_idx * 23 + res_idx) * n_kinases + k]`. Scoring a site is a gather-sum over positions with the
//!   inner loop over kinases ([`KindCache::row`]). Kinases are in matrix-name order.
//! * `reference` holds, per kinase, its reference scores sorted ascending (`f64`, [`f64::total_cmp`]), kinase
//!   after kinase; all kinases of a kind have the same count.
//!
//! # Precision (ruling, measured 2026-12-21, review-phase1)
//!
//! The matrix is stored as `f64`, not `f32`. The spec (5.1) names `f32` as a convention; measurement on the
//! real Ser/Thr matrices showed that summing `f32`-rounded cells and adding `log2(favorability)` in `f64`
//! changes the 4-decimal result of about 1 in 7 000 (site, kinase) pairs, and parity with the package (which
//! rounds to 4 decimals) is a hard gate, so the cells are kept exactly as read (515 KB for Ser/Thr). The
//! reference scores are `f64` too; nothing is downcast.
//!
//! # Reference encoding (measured 2026-12-21, review-phase1)
//!
//! The real 1.8.0 reference scores are rounded to 3 decimals (measured 2026-12-21: every one of the 26 235 668 values
//! equals `numpy.round(v, 3)`), so they are exactly `k / 1e3`, a subset of the grid `k / 1e4` used here, which is
//! kept so that the format does not change (and a 4-decimal reference would still be stored exactly). When every
//! value of a family satisfies `(v * 1e4).round() / 1e4 == v` (f64 equality) with `|k|` below 2e9, the file holds
//! `k` as `i32` and decoding divides by `1e4`, which reproduces the f64 exactly; otherwise (one inexact value is
//! enough) the family is stored as `f64`. `-0.0` (which the package's rounding produces for tiny negatives) is
//! kept by the sentinel `i32::MIN`, so decoding is bit-exact. On the real 1.8.0 reference file all 26 235 668 values were lossless.
//! In memory the scores are always `f64`.
//!
//! # File format (little endian)
//!
//! ```text
//! magic "PTMLCACH" | u32 format version | str ptmlink version | [u8;32] source sha256 | u8 kind count
//! per kind: u8 tag (0 ser_thr, 1 tyrosine) | u32 n_pos | u32 n_res (23) | u32 n_kin | u64 n_ref
//!           i32 * n_pos positions | 23 bytes residues | per kinase: 9 str (matrix name, kinase, gene, uniprot,
//!           family, subtype, uniprot entry name, kl_library, display name) | u8 has_pdb_id [str pdb_id] |
//!           u8 dual_specificity | u8 has_favorability | f64 * 2 * n_kin (s, t) if set
//!           f64 * (n_pos * n_res * n_kin) matrix | u8 reference encoding (0 f64, 1 scaled i32) |
//!           reference: f64 * (n_kin * n_ref), or i32 * (n_kin * n_ref) holding score x 1e4
//! warnings: u32 count | per warning: u8 kind tag (0, 1, 255 = none) | str subject | str reason
//! trailer: u32 CRC-32 (IEEE) of every byte before it
//! ```
//! The trailer is a CRC-32 (`crc32fast`), chosen over SHA-256 on 2026-12-21 (review-phase1, I2): it detects
//! accidental damage (every single-bit flip and every burst up to 32 bits; about 1 in 4 x 10^9 of other
//! damage passes), is not a defence against someone who edits the file on purpose (a SHA-256 trailer would not
//! be either, as anyone can recompute it), and costs about 20 ms instead of about 0.5 s for the 105 MB file on a
//! CPU without SHA extensions. The cache is derived data keyed by the source digest, so a doubtful file is
//! simply rebuilt.
//!
//! `str` is `u32` length then UTF-8 bytes. Loading checks magic, version, size claims, checksum and the
//! source digest; every failure is a [`CacheError`], never a panic.
//!
//! # Source digest
//!
//! SHA-256 over the sorted list of `(path relative to databases/, sha256 of the file)` of every source file the
//! build reads (per-kinase log2 matrices, `st_favorability.tsv`, `kinome_information.tsv` and, with feature
//! `parquet`, the scored reference parquet files), each entry as `u32 path length, path (with `/`), file digest`,
//! followed by one byte telling whether reference scores were included.

use super::{DataError, KinaseLibrary, Kind, RESIDUES};
use crate::progress::{NoProgress, Progress, ProgressUpdate, Stage};
use sha2::{Digest, Sha256};
use std::ffi::OsString;
use std::io::Read;
use std::path::{Path, PathBuf};

/// Version of the cache file layout. Bump on any change; older files then load as [`CacheError::FormatVersion`].
pub const FORMAT_VERSION: u32 = 6;

/// Environment variable that overrides the cache folder.
pub const CACHE_ENV: &str = "PTMLINK_CACHE";

const MAGIC: &[u8; 8] = b"PTMLCACH";
const N_RES: usize = 23;
const REF_F64: u8 = 0;
const REF_I32: u8 = 1;
const REF_SCALE: f64 = 1e4;
/// In the scaled encoding, `i32::MIN` stands for `-0.0` (|k| < 2e9 never reaches it).
const NEG_ZERO: i32 = i32::MIN;

/// The scores as `score x 1e4` integers if that is exactly reversible for every value, else `None`.
fn scaled_reference(values: &[f64]) -> Option<Vec<i32>> {
    let mut out = Vec::with_capacity(values.len());
    for &v in values {
        let s = (v * REF_SCALE).round();
        if s.is_nan() || s.abs() >= 2e9 {
            return None;
        }
        let k = s as i32;
        if v == 0.0 && v.is_sign_negative() {
            // numpy's round leaves -0.0 for tiny negatives (287 + 57 values in 1.8.0); keep the sign bit.
            out.push(NEG_ZERO);
        } else if f64::from(k) / REF_SCALE == v && !(k == 0 && v.is_sign_negative()) {
            out.push(k);
        } else {
            return None;
        }
    }
    Some(out)
}

/// Why a cache could not be built, saved or loaded.
///
/// Everything except [`CacheError::Data`] and [`CacheError::Io`] on build means "the file cannot be trusted,
/// rebuild it"; [`load_or_build`] does that and reports the reason.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum CacheError {
    /// A source file could not be read.
    #[error(transparent)]
    Data(#[from] DataError),
    /// The cache file or folder could not be read or written.
    #[error("{}: {source}", path.display())]
    Io {
        /// The path.
        path: PathBuf,
        /// The underlying error.
        #[source]
        source: std::io::Error,
    },
    /// The source files are inconsistent (for example differing positions, or a matrix with no kinome row).
    #[error("source data: {0}")]
    Source(String),
    /// The file does not start with the cache magic.
    #[error("not a ptmlink cache file")]
    BadMagic,
    /// The file was written with another layout version.
    #[error("cache format version {found}, this build reads {FORMAT_VERSION}")]
    FormatVersion {
        /// Version found in the file.
        found: u32,
    },
    /// The file ends before the layout says it should, or a size claim does not fit the file.
    #[error("cache file truncated or size fields inconsistent")]
    Truncated,
    /// The trailing checksum does not match the content.
    #[error("cache checksum mismatch (file corrupted)")]
    Checksum,
    /// The cache was built from other source files than the ones now on disk.
    #[error("cache was built from different source files")]
    SourceMismatch,
    /// The content passes the checksum but is not valid (bad UTF-8, impossible shape).
    #[error("cache content invalid: {0}")]
    Malformed(String),
}

/// Something the build left out or could not use, with the reason. Never a silent drop: the list is stored in
/// the cache file and the manifest reports it (hard rule 4).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Warning {
    /// The family it concerns, when it concerns one.
    pub kind: Option<Kind>,
    /// What was left out: a kinase (matrix) name or a column name.
    pub subject: String,
    /// Why.
    pub reason: String,
}

/// One kinase of a [`KindCache`]: matrix name plus metadata from the kinome table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KinaseMeta {
    /// `MATRIX_NAME`.
    pub matrix_name: String,
    /// `KINASE`.
    pub kinase: String,
    /// `GENE_NAME`.
    pub gene_name: String,
    /// `UNIPROT_ID`.
    pub uniprot_id: String,
    /// `FAMILY`.
    pub family: String,
    /// `SUBTYPE`, for example STK or RTK.
    pub subtype: String,
    /// `UNIPROT_ENTRY_NAME`.
    pub uniprot_entry_name: String,
    /// `PDB_ID`; `None` when the cell is empty.
    pub pdb_id: Option<String>,
    /// `KL_LIBRARY` as written (which library the matrix is part of; it can differ from the `TYPE` folder).
    pub kl_library: String,
    /// `DUAL_SPECIFICITY`.
    pub dual_specificity: bool,
    /// `DISPLAY_NAME`.
    pub display_name: String,
}

impl KinaseMeta {
    /// True unless the matrix is one of the package's non-canonical tyrosine matrices: `kinase-library==1.8.0`
    /// treats a matrix as non-canonical when its name contains `_TYR` (`modules/data.py`, `get_kinase_list`, read
    /// 2026-12-21; `TYRO3` is canonical). The package leaves them out of its default kinase list, and so does
    /// ptmlink's default.
    pub fn is_canonical(&self) -> bool {
        !self.matrix_name.contains("_TYR")
    }
}

/// The converted data of one kinase family. See the module docs for the layout.
#[derive(Debug, Clone, PartialEq)]
pub struct KindCache {
    kind: Kind,
    positions: Vec<i32>,
    kinases: Vec<KinaseMeta>,
    matrix: Vec<f64>,
    /// `(s, t)` per kinase for Ser/Thr, empty for Tyr.
    favorability: Vec<(f64, f64)>,
    n_ref: usize,
    reference: Vec<f64>,
}

impl KindCache {
    /// Build a cache from raw parts, for tests of code that reads a `KindCache` (the scorer). Not part of the API.
    /// `matrix` must hold `positions.len() * 23 * kinases.len()` values; the reference is left empty.
    #[cfg(test)]
    pub(crate) fn from_parts_for_tests(
        kind: Kind,
        positions: Vec<i32>,
        kinases: Vec<KinaseMeta>,
        matrix: Vec<f64>,
        favorability: Vec<(f64, f64)>,
    ) -> Self {
        assert_eq!(matrix.len(), positions.len() * N_RES * kinases.len());
        KindCache {
            kind,
            positions,
            kinases,
            matrix,
            favorability,
            n_ref: 0,
            reference: Vec::new(),
        }
    }

    /// Attach sorted per-kinase reference scores to a test cache (one `Vec` per kinase, equal lengths).
    #[cfg(test)]
    pub(crate) fn with_reference_for_tests(mut self, reference: Vec<Vec<f64>>) -> Self {
        assert_eq!(reference.len(), self.kinases.len());
        let n = reference.first().map_or(0, Vec::len);
        assert!(reference.iter().all(|r| r.len() == n));
        assert!(reference.iter().all(|r| r.is_sorted()));
        self.n_ref = n;
        self.reference = reference.concat();
        self
    }

    /// The family.
    pub fn kind(&self) -> Kind {
        self.kind
    }
    /// Positions relative to the phosphosite, in array order.
    pub fn positions(&self) -> &[i32] {
        &self.positions
    }
    /// The internal residue order, the same for every cache: [`RESIDUES`].
    pub fn residues(&self) -> &'static str {
        RESIDUES
    }
    /// Kinases in array order (matrix-name order).
    pub fn kinases(&self) -> &[KinaseMeta] {
        &self.kinases
    }
    /// The whole `f64` array, `(pos_idx * 23 + res_idx) * n_kinases + k`.
    pub fn matrix(&self) -> &[f64] {
        &self.matrix
    }
    /// The values of all kinases for one position index and one residue index (index in [`RESIDUES`]), or
    /// `None` when either is out of range.
    pub fn row(&self, pos_idx: usize, res_idx: usize) -> Option<&[f64]> {
        if pos_idx >= self.positions.len() || res_idx >= N_RES {
            return None;
        }
        let n = self.kinases.len();
        let start = (pos_idx * N_RES + res_idx) * n;
        self.matrix.get(start..start + n)
    }
    /// `(s, t)` favorability per kinase; empty for tyrosine kinases.
    pub fn favorability(&self) -> &[(f64, f64)] {
        &self.favorability
    }
    /// Reference scores of kinase index `k`, sorted ascending; empty when built without feature `parquet`.
    pub fn reference(&self, k: usize) -> Option<&[f64]> {
        if k >= self.kinases.len() {
            return None;
        }
        self.reference.get(k * self.n_ref..(k + 1) * self.n_ref)
    }
    /// Number of reference scores per kinase.
    pub fn reference_len(&self) -> usize {
        self.n_ref
    }
}

/// The compiled library: Ser/Thr and Tyr.
#[derive(Debug, Clone, PartialEq)]
pub struct Cache {
    source_sha256: [u8; 32],
    kinds: Vec<KindCache>,
    warnings: Vec<Warning>,
}

impl Cache {
    /// A cache from ready-made family caches, for tests of code that reads a `Cache`. Not part of the API.
    #[cfg(test)]
    pub(crate) fn from_kinds_for_tests(kinds: Vec<KindCache>) -> Self {
        Cache {
            source_sha256: [0; 32],
            kinds,
            warnings: Vec::new(),
        }
    }

    /// An INVENTED library of a chosen size, for the speed benchmark (`benches/score.rs`) and the real-size timing
    /// example. Not part of the API. It exists because the benchmark must measure scoring at the size of the real
    /// library (311 Ser/Thr and 93 Tyr matrices) without any Kinase Library value: every number here comes from a
    /// seeded xorshift generator. It is built in memory rather than written as files and read back, because the
    /// scorer only sees a `Cache`; the reader and the cache build are timed separately, on the real library, by
    /// `examples/speed_real.rs`. Reference scores are `n_ref` per kinase, sorted ascending.
    #[doc(hidden)]
    pub fn invented_for_benches(n_serthr: usize, n_tyr: usize, n_ref: usize, seed: u64) -> Cache {
        let mut x = seed | 1;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut make = |kind: Kind, positions: Vec<i32>, n: usize| {
            let kinases: Vec<KinaseMeta> = (0..n)
                .map(|i| KinaseMeta {
                    matrix_name: format!("INV{i}"),
                    kinase: format!("INV{i}"),
                    gene_name: format!("INV{i}"),
                    uniprot_id: format!("Q{i:05}"),
                    family: "invented".into(),
                    subtype: "invented".into(),
                    uniprot_entry_name: format!("INV{i}_INVENTED"),
                    pdb_id: None,
                    kl_library: "invented".into(),
                    dual_specificity: false,
                    display_name: format!("INV{i}"),
                })
                .collect();
            let matrix: Vec<f64> = (0..positions.len() * N_RES * n)
                .map(|_| next() * 4.0 - 2.0)
                .collect();
            let favorability = if kind == Kind::SerThr {
                (0..n).map(|_| (0.1 + next(), 0.1 + next())).collect()
            } else {
                Vec::new()
            };
            let reference: Vec<f64> = (0..n)
                .flat_map(|_| {
                    let mut r: Vec<f64> = (0..n_ref)
                        .map(|_| (next() + next() + next() - 1.5) * 4.0)
                        .collect();
                    r.sort_by(f64::total_cmp);
                    r
                })
                .collect();
            KindCache {
                kind,
                positions,
                kinases,
                matrix,
                favorability,
                n_ref,
                reference,
            }
        };
        let st = make(Kind::SerThr, vec![-5, -4, -3, -2, -1, 1, 2, 3, 4], n_serthr);
        let ty = make(
            Kind::Tyrosine,
            vec![-5, -4, -3, -2, -1, 1, 2, 3, 4, 5],
            n_tyr,
        );
        Cache {
            source_sha256: [0; 32],
            kinds: vec![st, ty],
            warnings: Vec::new(),
        }
    }

    /// The digest of the source files this cache was built from.
    pub fn source_sha256(&self) -> &[u8; 32] {
        &self.source_sha256
    }
    /// What the build left out, with reasons (empty for a consistent library): kinome rows without a matrix and
    /// reference columns that were not used.
    pub fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
    /// The converted data of `kind`.
    pub fn kind(&self, kind: Kind) -> Option<&KindCache> {
        self.kinds.iter().find(|k| k.kind == kind)
    }

    /// Convert the files of `lib`. Reference scores are included with feature `parquet`. Nothing is dropped:
    /// a matrix without a kinome row, a Ser/Thr kinase without favorability or a reference column, or
    /// differing positions is an error naming it.
    pub fn compile(lib: &KinaseLibrary) -> Result<Self, CacheError> {
        let source_sha256 = source_sha256(lib)?;
        let kinome = lib.read_kinome()?;
        let fav = lib.read_favorability()?;
        let mut kinds = Vec::new();
        let mut warnings = Vec::new();
        for kind in [Kind::SerThr, Kind::Tyrosine] {
            kinds.push(compile_kind(lib, kind, &kinome, &fav, &mut warnings)?);
        }
        Ok(Self {
            source_sha256,
            kinds,
            warnings,
        })
    }

    /// Write to `path` atomically (temp file in the same folder, then rename).
    pub fn save(&self, path: &Path) -> Result<(), CacheError> {
        let io = |source| CacheError::Io {
            path: path.to_path_buf(),
            source,
        };
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir).map_err(io)?;
        }
        let mut tmp = path.as_os_str().to_owned();
        tmp.push(format!(".tmp{}", std::process::id()));
        let tmp = PathBuf::from(tmp);
        if let Err(e) = std::fs::write(&tmp, self.to_bytes()) {
            let _ = std::fs::remove_file(&tmp);
            return Err(io(e));
        }
        std::fs::rename(&tmp, path).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            io(e)
        })
    }

    /// Load `path` and require it to have been built from the source digest `expected`.
    pub fn load(path: &Path, expected: &[u8; 32]) -> Result<Self, CacheError> {
        let bytes = std::fs::read(path).map_err(|source| CacheError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        let c = Self::from_bytes(&bytes)?;
        if &c.source_sha256 != expected {
            return Err(CacheError::SourceMismatch);
        }
        Ok(c)
    }

    /// Serialise to the documented layout.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut w = Vec::new();
        w.extend_from_slice(MAGIC);
        w.extend_from_slice(&FORMAT_VERSION.to_le_bytes());
        put_str(&mut w, crate::VERSION);
        w.extend_from_slice(&self.source_sha256);
        w.push(self.kinds.len() as u8);
        for k in &self.kinds {
            w.push(match k.kind {
                Kind::SerThr => 0,
                Kind::Tyrosine => 1,
            });
            w.extend_from_slice(&(k.positions.len() as u32).to_le_bytes());
            w.extend_from_slice(&(N_RES as u32).to_le_bytes());
            w.extend_from_slice(&(k.kinases.len() as u32).to_le_bytes());
            w.extend_from_slice(&(k.n_ref as u64).to_le_bytes());
            for p in &k.positions {
                w.extend_from_slice(&p.to_le_bytes());
            }
            w.extend_from_slice(RESIDUES.as_bytes());
            for m in &k.kinases {
                for s in [
                    &m.matrix_name,
                    &m.kinase,
                    &m.gene_name,
                    &m.uniprot_id,
                    &m.family,
                    &m.subtype,
                    &m.uniprot_entry_name,
                    &m.kl_library,
                    &m.display_name,
                ] {
                    put_str(&mut w, s);
                }
                w.push(u8::from(m.pdb_id.is_some()));
                if let Some(p) = &m.pdb_id {
                    put_str(&mut w, p);
                }
                w.push(u8::from(m.dual_specificity));
            }
            w.push(u8::from(!k.favorability.is_empty()));
            for (s, t) in &k.favorability {
                w.extend_from_slice(&s.to_le_bytes());
                w.extend_from_slice(&t.to_le_bytes());
            }
            w.reserve(k.matrix.len() * 8);
            for v in &k.matrix {
                w.extend_from_slice(&v.to_le_bytes());
            }
            match scaled_reference(&k.reference) {
                Some(ints) => {
                    w.push(REF_I32);
                    for v in ints {
                        w.extend_from_slice(&v.to_le_bytes());
                    }
                }
                None => {
                    w.push(REF_F64);
                    for v in &k.reference {
                        w.extend_from_slice(&v.to_le_bytes());
                    }
                }
            }
        }
        w.extend_from_slice(&(self.warnings.len() as u32).to_le_bytes());
        for x in &self.warnings {
            w.push(match x.kind {
                Some(Kind::SerThr) => 0,
                Some(Kind::Tyrosine) => 1,
                None => 255,
            });
            put_str(&mut w, &x.subject);
            put_str(&mut w, &x.reason);
        }
        let sum = crc32fast::hash(&w);
        w.extend_from_slice(&sum.to_le_bytes());
        w
    }

    /// Parse and verify bytes written by [`Cache::to_bytes`]. The source digest is returned, not checked.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, CacheError> {
        if bytes.len() < MAGIC.len() || &bytes[..MAGIC.len()] != MAGIC {
            return Err(CacheError::BadMagic);
        }
        let mut r = Reader { b: bytes, at: 8 };
        let version = r.u32()?;
        if version != FORMAT_VERSION {
            return Err(CacheError::FormatVersion { found: version });
        }
        if bytes.len() < 8 + 4 + 4 {
            return Err(CacheError::Truncated);
        }
        let (body, sum) = bytes.split_at(bytes.len() - 4);
        if crc32fast::hash(body).to_le_bytes() != sum {
            // Distinguish a short file from a damaged one only by what the parse below finds; the checksum
            // covers both, so report it first.
            return Err(CacheError::Checksum);
        }
        let mut r = Reader { b: body, at: 12 };
        let _ptmlink_version = r.str()?;
        let source_sha256: [u8; 32] = r.take(32)?.try_into().map_err(|_| CacheError::Truncated)?;
        let n_kinds = r.u8()?;
        let mut kinds = Vec::new();
        for _ in 0..n_kinds {
            let kind = match r.u8()? {
                0 => Kind::SerThr,
                1 => Kind::Tyrosine,
                t => return Err(CacheError::Malformed(format!("unknown kind tag {t}"))),
            };
            let n_pos = r.u32()? as usize;
            let n_res = r.u32()? as usize;
            let n_kin = r.u32()? as usize;
            let n_ref = usize::try_from(r.u64()?).map_err(|_| CacheError::Truncated)?;
            if n_res != N_RES {
                return Err(CacheError::Malformed(format!(
                    "{n_res} residues, need {N_RES}"
                )));
            }
            // Size claims must fit in what is left before anything is allocated.
            let cells = n_pos
                .checked_mul(N_RES)
                .and_then(|x| x.checked_mul(n_kin))
                .ok_or(CacheError::Truncated)?;
            let refs = n_kin.checked_mul(n_ref).ok_or(CacheError::Truncated)?;
            // The least the arrays can take: the reference may be 4 bytes a value.
            let need = n_pos
                .checked_mul(4)
                .and_then(|x| x.checked_add(cells.checked_mul(8)?))
                .and_then(|x| x.checked_add(refs.checked_mul(4)?))
                .ok_or(CacheError::Truncated)?;
            if need > r.left() {
                return Err(CacheError::Truncated);
            }
            let positions: Vec<i32> = r
                .take(n_pos.checked_mul(4).ok_or(CacheError::Truncated)?)?
                .chunks_exact(4)
                .map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]))
                .collect();
            if r.take(N_RES)? != RESIDUES.as_bytes() {
                return Err(CacheError::Malformed("residue order differs".into()));
            }
            let mut kinases = Vec::new();
            for _ in 0..n_kin {
                let matrix_name = r.str()?;
                let kinase = r.str()?;
                let gene_name = r.str()?;
                let uniprot_id = r.str()?;
                let family = r.str()?;
                let subtype = r.str()?;
                let uniprot_entry_name = r.str()?;
                let kl_library = r.str()?;
                let display_name = r.str()?;
                let pdb_id = match r.u8()? {
                    0 => None,
                    1 => Some(r.str()?),
                    t => return Err(CacheError::Malformed(format!("bad pdb flag {t}"))),
                };
                let dual_specificity = match r.u8()? {
                    0 => false,
                    1 => true,
                    t => return Err(CacheError::Malformed(format!("bad dual flag {t}"))),
                };
                kinases.push(KinaseMeta {
                    matrix_name,
                    kinase,
                    gene_name,
                    uniprot_id,
                    family,
                    subtype,
                    uniprot_entry_name,
                    pdb_id,
                    kl_library,
                    dual_specificity,
                    display_name,
                });
            }
            let favorability = if r.u8()? == 1 {
                let mut f = Vec::with_capacity(n_kin.min(r.left() / 16));
                for _ in 0..n_kin {
                    f.push((r.f64()?, r.f64()?));
                }
                f
            } else {
                Vec::new()
            };
            let matrix = r.f64s(cells)?;
            let reference = match r.u8()? {
                REF_F64 => r.f64s(refs)?,
                REF_I32 => r.scaled_i32s(refs)?,
                t => {
                    return Err(CacheError::Malformed(format!(
                        "unknown reference encoding {t}"
                    )));
                }
            };
            if kinds.iter().any(|k: &KindCache| k.kind == kind) {
                return Err(CacheError::Malformed(format!(
                    "kind {} appears twice",
                    kind.dir_name()
                )));
            }
            kinds.push(KindCache {
                kind,
                positions,
                kinases,
                matrix,
                favorability,
                n_ref,
                reference,
            });
        }
        let n_warn = r.u32()? as usize;
        // Each warning takes at least 9 bytes.
        if n_warn > r.left() / 9 {
            return Err(CacheError::Truncated);
        }
        let mut warnings = Vec::with_capacity(n_warn);
        for _ in 0..n_warn {
            let kind = match r.u8()? {
                0 => Some(Kind::SerThr),
                1 => Some(Kind::Tyrosine),
                255 => None,
                t => return Err(CacheError::Malformed(format!("unknown warning kind {t}"))),
            };
            warnings.push(Warning {
                kind,
                subject: r.str()?,
                reason: r.str()?,
            });
        }
        if r.left() != 0 {
            return Err(CacheError::Malformed("trailing bytes".into()));
        }
        Ok(Self {
            source_sha256,
            kinds,
            warnings,
        })
    }
}

fn put_str(w: &mut Vec<u8>, s: &str) {
    w.extend_from_slice(&(s.len() as u32).to_le_bytes());
    w.extend_from_slice(s.as_bytes());
}

struct Reader<'a> {
    b: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn left(&self) -> usize {
        self.b.len() - self.at
    }
    fn take(&mut self, n: usize) -> Result<&'a [u8], CacheError> {
        let end = self.at.checked_add(n).ok_or(CacheError::Truncated)?;
        let s = self.b.get(self.at..end).ok_or(CacheError::Truncated)?;
        self.at = end;
        Ok(s)
    }
    fn arr<const N: usize>(&mut self) -> Result<[u8; N], CacheError> {
        self.take(N)?.try_into().map_err(|_| CacheError::Truncated)
    }
    fn u8(&mut self) -> Result<u8, CacheError> {
        Ok(self.arr::<1>()?[0])
    }
    fn u32(&mut self) -> Result<u32, CacheError> {
        Ok(u32::from_le_bytes(self.arr()?))
    }
    fn u64(&mut self) -> Result<u64, CacheError> {
        Ok(u64::from_le_bytes(self.arr()?))
    }
    fn f64(&mut self) -> Result<f64, CacheError> {
        Ok(f64::from_le_bytes(self.arr()?))
    }
    /// `n` little-endian `f64`, size checked against what is left before allocating.
    fn f64s(&mut self, n: usize) -> Result<Vec<f64>, CacheError> {
        let bytes = self.take(n.checked_mul(8).ok_or(CacheError::Truncated)?)?;
        Ok(bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
            .collect())
    }
    /// `n` little-endian `i32` divided by [`REF_SCALE`].
    fn scaled_i32s(&mut self, n: usize) -> Result<Vec<f64>, CacheError> {
        let bytes = self.take(n.checked_mul(4).ok_or(CacheError::Truncated)?)?;
        Ok(bytes
            .chunks_exact(4)
            .map(|c| match i32::from_le_bytes([c[0], c[1], c[2], c[3]]) {
                NEG_ZERO => -0.0,
                k => f64::from(k) / REF_SCALE,
            })
            .collect())
    }
    fn str(&mut self) -> Result<String, CacheError> {
        let n = self.u32()? as usize;
        String::from_utf8(self.take(n)?.to_vec())
            .map_err(|_| CacheError::Malformed("invalid UTF-8".into()))
    }
}

fn file_sha256(path: &Path) -> Result<[u8; 32], CacheError> {
    let io = |source| CacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut f = std::fs::File::open(path).map_err(io)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let n = f.read(&mut buf).map_err(io)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize().into())
}

/// Paths (relative to `databases/`, `/`-separated, sorted) of every file the build reads.
fn source_files(lib: &KinaseLibrary) -> Result<Vec<String>, CacheError> {
    let mut rel: Vec<String> = Vec::new();
    for kind in [Kind::SerThr, Kind::Tyrosine] {
        for n in lib.matrix_names(kind)? {
            rel.push(format!("matrices/{}/log2/{n}.tsv", kind.dir_name()));
        }
        #[cfg(feature = "parquet")]
        rel.push(format!(
            "substrates/ochoa/scored_phosprots/{}_phosphoproteome_scored.parquet",
            kind.dir_name()
        ));
    }
    rel.push("matrices/ser_thr/st_favorability.tsv".into());
    rel.push("kinase_data/kinome_information.tsv".into());
    rel.sort();
    Ok(rel)
}

fn source_path(lib: &KinaseLibrary, rel: &str) -> PathBuf {
    rel.split('/')
        .fold(lib.root().to_path_buf(), |a, s| a.join(s))
}

/// The source digest of `lib` (see the module docs): what keys the cache file.
pub fn source_sha256(lib: &KinaseLibrary) -> Result<[u8; 32], CacheError> {
    let mut h = Sha256::new();
    for r in &source_files(lib)? {
        h.update((r.len() as u32).to_le_bytes());
        h.update(r.as_bytes());
        h.update(file_sha256(&source_path(lib, r))?);
    }
    h.update([u8::from(cfg!(feature = "parquet"))]);
    Ok(h.finalize().into())
}

/// A cheap stand-in for [`source_sha256`]: SHA-256 over the folder path and the size and modification time
/// (nanoseconds) of the same files. `None` when the platform gives no modification time. It reads no file
/// content, so a change that keeps both size and time is invisible to it.
fn source_stamp(lib: &KinaseLibrary) -> Result<Option<[u8; 32]>, CacheError> {
    let mut h = Sha256::new();
    let root = lib.root().to_string_lossy();
    h.update((root.len() as u32).to_le_bytes());
    h.update(root.as_bytes());
    for r in &source_files(lib)? {
        let p = source_path(lib, r);
        let md = std::fs::metadata(&p).map_err(|source| CacheError::Io {
            path: p.clone(),
            source,
        })?;
        let Ok(t) = md.modified() else {
            return Ok(None);
        };
        let ns = t.duration_since(std::time::UNIX_EPOCH).map_or_else(
            |e| -(e.duration().as_nanos() as i128),
            |d| d.as_nanos() as i128,
        );
        h.update((r.len() as u32).to_le_bytes());
        h.update(r.as_bytes());
        h.update(md.len().to_le_bytes());
        h.update(ns.to_le_bytes());
    }
    h.update([u8::from(cfg!(feature = "parquet"))]);
    Ok(Some(h.finalize().into()))
}

fn compile_kind(
    lib: &KinaseLibrary,
    kind: Kind,
    kinome: &[super::KinomeEntry],
    fav: &[super::Favorability],
    warnings: &mut Vec<Warning>,
) -> Result<KindCache, CacheError> {
    let mats = lib.read_matrices(kind)?;
    // A matrix name must be unique within the kinome table of its family: the first match is not a choice.
    let mut seen: Vec<&str> = Vec::new();
    for e in kinome.iter().filter(|e| e.kind == kind) {
        if seen.contains(&e.matrix_name.as_str()) {
            return Err(CacheError::Source(format!(
                "matrix name {} appears twice in the {} kinome table",
                e.matrix_name,
                kind.dir_name()
            )));
        }
        seen.push(&e.matrix_name);
    }
    for e in kinome.iter().filter(|e| e.kind == kind) {
        if !mats.iter().any(|m| m.name() == e.matrix_name) {
            warnings.push(Warning {
                kind: Some(kind),
                subject: e.matrix_name.clone(),
                reason: format!(
                    "kinome table row with no matrix file in matrices/{}/log2; kinase not scored",
                    kind.dir_name()
                ),
            });
        }
    }
    let first = mats
        .first()
        .ok_or_else(|| CacheError::Source(format!("no {} matrices", kind.dir_name())))?;
    let positions = first.positions().to_vec();
    let n_kin = mats.len();
    let mut matrix = vec![0f64; positions.len() * N_RES * n_kin];
    let mut kinases = Vec::with_capacity(n_kin);
    let mut favorability = Vec::new();
    for (k, m) in mats.iter().enumerate() {
        let mut sorted = m.positions().to_vec();
        let mut want = positions.clone();
        sorted.sort_unstable();
        want.sort_unstable();
        if sorted != want {
            return Err(CacheError::Source(format!(
                "matrix {} has positions {:?}, {} has {:?}",
                m.name(),
                m.positions(),
                first.name(),
                positions
            )));
        }
        for (pi, &p) in positions.iter().enumerate() {
            for (ri, c) in RESIDUES.chars().enumerate() {
                let v = m.get(p, c).ok_or_else(|| {
                    CacheError::Source(format!("matrix {}: no value at {p} {c}", m.name()))
                })?;
                matrix[(pi * N_RES + ri) * n_kin + k] = v;
            }
        }
        let e = kinome
            .iter()
            .find(|e| e.matrix_name == m.name() && e.kind == kind)
            .ok_or_else(|| {
                CacheError::Source(format!(
                    "matrix {} has no {} row in the kinome table",
                    m.name(),
                    kind.dir_name()
                ))
            })?;
        kinases.push(KinaseMeta {
            matrix_name: m.name().to_owned(),
            kinase: e.kinase.clone(),
            gene_name: e.gene_name.clone(),
            uniprot_id: e.uniprot_id.clone(),
            family: e.family.clone(),
            subtype: e.subtype.clone(),
            uniprot_entry_name: e.uniprot_entry_name.clone(),
            pdb_id: e.pdb_id.clone(),
            kl_library: e.kl_library.clone(),
            dual_specificity: e.dual_specificity,
            display_name: e.display_name.clone(),
        });
        if kind == Kind::SerThr {
            let f = fav.iter().find(|f| f.name == m.name()).ok_or_else(|| {
                CacheError::Source(format!(
                    "Ser/Thr matrix {} has no favorability row",
                    m.name()
                ))
            })?;
            favorability.push((f.s, f.t));
        }
    }
    #[cfg(feature = "parquet")]
    let (n_ref, reference) = {
        let refs = lib.read_reference_scores(kind, None)?;
        for (name, why) in refs.skipped_columns() {
            warnings.push(Warning {
                kind: Some(kind),
                subject: name.clone(),
                reason: format!("reference column {why}"),
            });
        }
        for name in refs.kinases() {
            if !kinases.iter().any(|m| &m.matrix_name == name) {
                warnings.push(Warning {
                    kind: Some(kind),
                    subject: name.clone(),
                    reason: "reference column with no matrix; not used".into(),
                });
            }
        }
        let mut reference = Vec::new();
        let mut n_ref = None;
        for m in &kinases {
            let col = refs.column(&m.matrix_name).ok_or_else(|| {
                CacheError::Source(format!("no reference column for {}", m.matrix_name))
            })?;
            if *n_ref.get_or_insert(col.len()) != col.len() {
                return Err(CacheError::Source(
                    "reference columns differ in length".into(),
                ));
            }
            let start = reference.len();
            reference.extend_from_slice(col);
            reference[start..].sort_by(f64::total_cmp);
        }
        (n_ref.unwrap_or(0), reference)
    };
    #[cfg(not(feature = "parquet"))]
    let (n_ref, reference) = (0usize, Vec::new());
    Ok(KindCache {
        kind,
        positions,
        kinases,
        matrix,
        favorability,
        n_ref,
        reference,
    })
}

/// The platform cache folder for `ptmlink`, from the environment values given (so it can be tested without
/// touching the process environment): Linux and other Unix `$XDG_CACHE_HOME` (absolute) or `$HOME/.cache`,
/// macOS `$HOME/Library/Caches`, Windows `%LOCALAPPDATA%`; always followed by `ptmlink`. `None` when the
/// variable it needs is unset or empty. (Written by hand rather than with the `directories` crate, whose
/// dependency `option-ext` is MPL-2.0, which `deny.toml` does not allow.)
pub fn platform_cache_dir(
    os: &str,
    xdg_cache_home: Option<OsString>,
    home: Option<OsString>,
    local_app_data: Option<OsString>,
) -> Option<PathBuf> {
    let nonempty = |v: Option<OsString>| v.filter(|v| !v.is_empty()).map(PathBuf::from);
    let base = match os {
        "windows" => nonempty(local_app_data)?,
        "macos" => nonempty(home)?.join("Library").join("Caches"),
        _ => match nonempty(xdg_cache_home) {
            // `has_root`, not `is_absolute`: the XDG rule is "starts with /", and on Windows (where this function is
            // also exercised for the other platforms) `/x` has a root but no drive.
            Some(x) if x.has_root() => x,
            _ => nonempty(home)?.join(".cache"),
        },
    };
    Some(base.join("ptmlink"))
}

/// The default cache folder for this process (see [`platform_cache_dir`]).
pub fn default_cache_dir() -> Option<PathBuf> {
    platform_cache_dir(
        std::env::consts::OS,
        std::env::var_os("XDG_CACHE_HOME"),
        std::env::var_os("HOME"),
        std::env::var_os("LOCALAPPDATA"),
    )
}

/// Resolve the cache folder from the value of [`CACHE_ENV`] (`None` when unset): a non-empty value wins,
/// otherwise [`default_cache_dir`]. Takes the value as a parameter so it can be tested without touching the
/// process environment; [`cache_dir`] reads the variable.
pub fn resolve_cache_dir(env: Option<OsString>) -> Option<PathBuf> {
    match env {
        Some(v) if !v.is_empty() => Some(PathBuf::from(v)),
        _ => default_cache_dir(),
    }
}

/// The cache folder for this process: `PTMLINK_CACHE` if set and non-empty, else the platform default.
pub fn cache_dir() -> Option<PathBuf> {
    resolve_cache_dir(std::env::var_os(CACHE_ENV))
}

/// The cache file for a source digest inside `dir`: `ptmlink-<hex>.cache`.
pub fn cache_path(dir: &Path, source: &[u8; 32]) -> PathBuf {
    dir.join(format!("ptmlink-{}.cache", hex(source)))
}

/// Lower-case hex of a digest.
pub fn hex(d: &[u8]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

/// Where [`load_or_build`] got the cache from.
#[derive(Debug)]
#[non_exhaustive]
pub enum Origin {
    /// Loaded from an existing, valid file.
    Loaded,
    /// Built from the sources and saved; `reason` says why no existing file was used (`None`: there was none).
    Rebuilt {
        /// Why an existing file was rejected.
        reason: Option<CacheError>,
    },
}

/// Load the cache for `lib` from `dir`, or build and save it. A missing file is a plain build; a file that is
/// stale, truncated, corrupted or of another format version is rebuilt and the reason is returned, so the
/// caller can put it in the manifest. Failure to read the sources or to write the new file is an error.
///
/// This is the quick start: it takes the source digest from a small sidecar file (`ptmlink-<hex>.digest`) keyed
/// on the size and modification time of the source files, so a warm start reads no source content (the real
/// 63 MB parquet would otherwise be hashed every time). A change that keeps both size and modification time is
/// not noticed; [`load_or_build_verified`] re-hashes the files and does not have this gap.
pub fn load_or_build(lib: &KinaseLibrary, dir: &Path) -> Result<(Cache, Origin), CacheError> {
    load_or_build_with(lib, dir, true, &NoProgress)
}

/// [`load_or_build`] reporting [`Stage::BuildCache`] when it has to compile the library: one spinner update
/// (`done` 0, no total) before the compile, and `done` 1 of 1 after the file is saved. A warm start reports nothing.
pub fn load_or_build_with_progress(
    lib: &KinaseLibrary,
    dir: &Path,
    progress: &dyn Progress,
) -> Result<(Cache, Origin), CacheError> {
    load_or_build_with(lib, dir, true, progress)
}

/// [`load_or_build`] that always re-hashes every source file (slower; for `--verify`).
pub fn load_or_build_verified(
    lib: &KinaseLibrary,
    dir: &Path,
) -> Result<(Cache, Origin), CacheError> {
    load_or_build_with(lib, dir, false, &NoProgress)
}

fn sidecar_path(dir: &Path, stamp: &[u8; 32]) -> PathBuf {
    dir.join(format!("ptmlink-{}.digest", hex(stamp)))
}

fn read_sidecar(path: &Path) -> Option<[u8; 32]> {
    let t = std::fs::read_to_string(path).ok()?;
    let t = t.trim();
    if t.len() != 64 || !t.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    let mut d = [0u8; 32];
    for (i, b) in d.iter_mut().enumerate() {
        *b = u8::from_str_radix(&t[2 * i..2 * i + 2], 16).ok()?;
    }
    Some(d)
}

fn write_sidecar(path: &Path, digest: &[u8; 32]) -> Result<(), CacheError> {
    let io = |source| CacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(format!(".tmp{}", std::process::id()));
    let tmp = PathBuf::from(tmp);
    std::fs::create_dir_all(dir_of(path)).map_err(io)?;
    std::fs::write(&tmp, format!("{}\n", hex(digest))).map_err(io)?;
    std::fs::rename(&tmp, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        io(e)
    })
}

fn dir_of(p: &Path) -> &Path {
    p.parent().unwrap_or_else(|| Path::new("."))
}

fn load_or_build_with(
    lib: &KinaseLibrary,
    dir: &Path,
    quick: bool,
    progress: &dyn Progress,
) -> Result<(Cache, Origin), CacheError> {
    // The sidecar is read only on the quick path but refreshed on both, so a verified start also repairs it.
    let sidecar = source_stamp(lib)?.map(|s| sidecar_path(dir, &s));
    if quick {
        if let Some(d) = sidecar.as_deref().and_then(read_sidecar) {
            if let Ok(c) = Cache::load(&cache_path(dir, &d), &d) {
                return Ok((c, Origin::Loaded));
            }
        }
    }
    let sha = source_sha256(lib)?;
    if let Some(sc) = &sidecar {
        write_sidecar(sc, &sha)?;
    }
    let path = cache_path(dir, &sha);
    let reason = match Cache::load(&path, &sha) {
        Ok(c) => return Ok((c, Origin::Loaded)),
        Err(CacheError::Io { source, .. }) if source.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => Some(e),
    };
    progress.update(&ProgressUpdate {
        stage: Stage::BuildCache,
        done: 0,
        total: None,
    });
    let c = Cache::compile(lib)?;
    c.save(&path)?;
    progress.update(&ProgressUpdate {
        stage: Stage::BuildCache,
        done: 1,
        total: Some(1),
    });
    Ok((c, Origin::Rebuilt { reason }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kind_cache(kind: Kind) -> KindCache {
        KindCache {
            kind,
            positions: vec![0],
            kinases: Vec::new(),
            matrix: Vec::new(),
            favorability: Vec::new(),
            n_ref: 0,
            reference: Vec::new(),
        }
    }

    #[test]
    fn canonical_follows_the_package_name_rule() {
        let meta = |name: &str| KinaseMeta {
            matrix_name: name.to_string(),
            kinase: String::new(),
            gene_name: String::new(),
            uniprot_id: String::new(),
            family: String::new(),
            subtype: String::new(),
            uniprot_entry_name: String::new(),
            pdb_id: None,
            kl_library: String::new(),
            dual_specificity: false,
            display_name: String::new(),
        };
        assert!(meta("TYRO3").is_canonical());
        assert!(meta("SRC").is_canonical());
        assert!(!meta("WEE1_TYR").is_canonical());
        assert!(!meta("PINK1_TYR").is_canonical());
    }

    /// Review phase 1, M4: a file that lists one family twice is refused; `Cache::kind` would silently use the
    /// first.
    #[test]
    fn duplicate_kind_tags_are_malformed() {
        let c = Cache {
            source_sha256: [0; 32],
            kinds: vec![kind_cache(Kind::SerThr), kind_cache(Kind::SerThr)],
            warnings: Vec::new(),
        };
        let e = Cache::from_bytes(&c.to_bytes()).unwrap_err();
        assert!(
            matches!(e, CacheError::Malformed(ref m) if m.contains("twice")),
            "{e}"
        );
        // The same two families once each are fine.
        let ok = Cache {
            kinds: vec![kind_cache(Kind::SerThr), kind_cache(Kind::Tyrosine)],
            ..c
        };
        assert_eq!(Cache::from_bytes(&ok.to_bytes()).unwrap(), ok);
    }
}
