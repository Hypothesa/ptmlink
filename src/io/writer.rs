//! The streaming bundle writer (see the [module docs](super)).

use super::dedup::{Cand, beats};
use super::tables::{GATE_COLUMN, PROBABILITY_COLUMN, SITES_COLUMNS, edges_schema, links_schema};
use super::{
    EDGE_SCORE_KIND, EDGE_SCORE_KIND_PROBABILITY, EDGE_SOURCE_DB, KL_LICENCE, csvw, manifest,
};
use crate::calibrate::model::{Calibration, CalibrationCounts, LinkInput};
use crate::context::{CONTEXT_COLUMNS, ContextCounts, ContextTable};
use crate::data::Kind;
use crate::data::cache::{Cache, hex};
use crate::expression::{ExpressionTable, GateCounts};
use crate::links::{Links, LinksChunk, ScoreStats};
use crate::score::Options;
use crate::seq::{ReadReport, SequenceStore};
use crate::sites::{SiteStatus, SiteTable};
use arrow_array::builder::{
    BooleanBuilder, Float64Builder, Int8Builder, StringBuilder, UInt32Builder,
};
use arrow_array::{ArrayRef, RecordBatch};
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

/// Rows per parquet row group (the writer flushes a row group when this many have collected).
const ROW_GROUP_ROWS: usize = 131_072;

/// The five files of a bundle.
const FILES: [&str; 5] = [
    "links.parquet",
    "links.csv",
    "edges.parquet",
    "sites.csv",
    "manifest.json",
];

/// Why a bundle could not be written. A failure leaves the files written so far and no `manifest.json`.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum BundleError {
    /// A file or folder could not be read or written.
    #[error("{path}: {source}")]
    Io {
        /// The file or folder.
        path: PathBuf,
        /// The cause.
        source: std::io::Error,
    },
    /// The output folder holds files and `overwrite` is off.
    #[error("{path} is not empty; choose another folder or allow overwriting")]
    OutputNotEmpty {
        /// The folder.
        path: PathBuf,
    },
    /// `overwrite` was asked for, but the folder's `manifest.json` is not a ptmlink manifest: the folder is not a
    /// bundle, and nothing was removed.
    #[error("{path} is not a ptmlink bundle manifest; refusing to overwrite in this folder")]
    NotABundle {
        /// The `manifest.json`.
        path: PathBuf,
    },
    /// The parquet or Arrow layer refused.
    #[error("{path}: {message}")]
    Parquet {
        /// The file.
        path: PathBuf,
        /// The message.
        message: String,
    },
    /// A chunk does not fit the site table it was scored from.
    #[error("bad chunk: {0}")]
    BadChunk(String),
    /// The counts of the run disagree with what was written (a bug in the caller or in ptmlink).
    #[error("inconsistent counts: {0}")]
    Inconsistent(String),
}

/// An input file as named in the manifest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputFile {
    /// The path as the user gave it (not made absolute, not canonicalised).
    pub path: String,
    /// Lower-case hex sha256 of the file.
    pub sha256: String,
}

/// What reading the sequences did, for the manifest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceInfo {
    /// The sequence file.
    pub file: InputFile,
    /// Records seen.
    pub records_read: usize,
    /// Records kept.
    pub records_kept: usize,
    /// Records not kept, by reason code.
    pub skipped: Vec<(String, usize)>,
    /// Kept sequences with a non-standard letter.
    pub nonstandard: usize,
}

impl SequenceInfo {
    /// From the store and report of [`SequenceStore::read_fasta`] or [`SequenceStore::read_table`]; the sha256 is the
    /// store's own file digest.
    pub fn from_read(path: impl Into<String>, store: &SequenceStore, report: &ReadReport) -> Self {
        SequenceInfo {
            file: InputFile {
                path: path.into(),
                sha256: store.source_sha256().to_string(),
            },
            records_read: report.read,
            records_kept: report.kept(),
            skipped: report.skipped.clone(),
            nonstandard: report.nonstandard,
        }
    }
}

/// Where the Kinase Library copy came from (the content of its `provenance.json`; nothing here is a library value).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LibraryInfo {
    /// Package name (`kinase-library`).
    pub package: String,
    /// `pypi-sdist` or `installed`.
    pub source: Option<String>,
    /// Package version: from `provenance.json`, or for an installed copy from its `dist-info` `METADATA`; `None` when it
    /// cannot be read (never guessed, and then the manifest does not claim parity).
    pub version: Option<String>,
    /// URL of the sdist.
    pub url: Option<String>,
    /// sha256 of the sdist.
    pub sdist_sha256: Option<String>,
    /// Folder of an installed copy.
    pub path: Option<String>,
    /// Retrieval date.
    pub retrieved: Option<String>,
}

impl Default for LibraryInfo {
    fn default() -> Self {
        LibraryInfo {
            package: "kinase-library".into(),
            source: None,
            version: None,
            url: None,
            sdist_sha256: None,
            path: None,
            retrieved: None,
        }
    }
}

impl LibraryInfo {
    /// Read a `provenance.json` as written by `ptmlink fetch kinase-library` (keys `source, package, version, url,
    /// sha256, path, retrieved`; checked against `src/fetch.rs`). Missing or null keys stay `None`.
    pub fn read_provenance(path: &Path) -> Result<Self, BundleError> {
        let io = |source| BundleError::Io {
            path: path.to_path_buf(),
            source,
        };
        let text = std::fs::read_to_string(path).map_err(io)?;
        let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| {
            io(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                e.to_string(),
            ))
        })?;
        let s = |k: &str| v.get(k).and_then(|x| x.as_str()).map(str::to_owned);
        Ok(LibraryInfo {
            package: s("package").unwrap_or_else(|| "kinase-library".into()),
            source: s("source"),
            version: s("version"),
            url: s("url"),
            sdist_sha256: s("sha256"),
            path: s("path"),
            retrieved: s("retrieved"),
        })
    }
}

/// The licence of another input (for example a network or an expression table in later versions), passed in by the
/// caller and copied to the manifest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputLicence {
    /// What the input is.
    pub name: String,
    /// Its licence, as its source states it.
    pub licence: String,
    /// A note, if any.
    pub note: Option<String>,
}

/// Everything about a run that the manifest records and the links do not carry.
pub struct BundleSpec<'a> {
    /// The sites table the links were scored from (every row goes to `sites.csv`).
    pub sites: &'a SiteTable,
    /// The sites file as the user named it, for the manifest.
    pub sites_file: Option<String>,
    /// The sequences, when a sequence file was read.
    pub sequences: Option<SequenceInfo>,
    /// The compact cache the run scored with (matrix counts, cache key, build warnings).
    pub cache: &'a Cache,
    /// Provenance of the library.
    pub library: LibraryInfo,
    /// The scoring options of the run.
    pub options: Options,
    /// Licences of other inputs.
    pub input_licences: Vec<InputLicence>,
    /// Also write `links.csv`.
    pub csv: bool,
    /// Replace the files of an earlier bundle in a non-empty folder.
    pub overwrite: bool,
    /// UTC time of the run, `YYYY-MM-DDTHH:MM:SSZ` ([`utc_now`](super::utc_now), or a fixed value for tests).
    pub created: String,
    /// Reproducible bytes: `timings` is left empty (and `timings_recorded` is false). With a fixed `created`, the same
    /// run writes identical files.
    pub deterministic: bool,
}

/// Counters kept while writing.
#[derive(Debug, Default)]
pub(crate) struct Counters {
    pub links: u64,
    pub missing_percentile: u64,
    /// Edges written (one per (enzyme, site)).
    pub edges: u64,
    /// Links that have both ids (`edges` + `edges_collapsed`).
    pub links_with_ids: u64,
    /// Links that lost to a better link of the same (enzyme, site).
    pub edges_collapsed: u64,
    pub edges_no_enzyme: u64,
    pub edges_no_site: u64,
}

/// What [`BundleWriter::finish`] reports.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BundleSummary {
    /// The folder.
    pub dir: PathBuf,
    /// Rows of `links.parquet`.
    pub links: u64,
    /// Rows of `edges.parquet`.
    pub edges: u64,
    /// Rows of `sites.csv`.
    pub sites: usize,
    /// Links that have no edge (no enzyme accession or no site id).
    pub edges_not_written: u64,
    /// The counts of the network context (per network, null links by reason), when the run had context.
    pub context: Option<ContextCounts>,
    /// The counts of the expression gate (links by value, kinases detected), when the run had one.
    pub gate: Option<GateCounts>,
    /// The counts of the probabilities (links with and without one, imputed features), when a calibration was applied.
    pub calibration: Option<CalibrationCounts>,
    /// Links that share an (enzyme, site) with a better link and so are not an edge of their own.
    pub edges_collapsed: u64,
}

pub(crate) struct Pq {
    w: ArrowWriter<BufWriter<File>>,
}

impl Pq {
    pub(crate) fn create(
        path: &Path,
        schema: Arc<arrow_schema::Schema>,
    ) -> Result<Pq, BundleError> {
        let file = File::create(path).map_err(|source| BundleError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        let props = WriterProperties::builder()
            .set_compression(Compression::SNAPPY)
            .set_max_row_group_row_count(Some(ROW_GROUP_ROWS))
            .build();
        let w = ArrowWriter::try_new(BufWriter::new(file), schema, Some(props)).map_err(|e| {
            BundleError::Parquet {
                path: path.to_path_buf(),
                message: e.to_string(),
            }
        })?;
        Ok(Pq { w })
    }
    pub(crate) fn write(&mut self, path: &Path, batch: &RecordBatch) -> Result<(), BundleError> {
        self.w.write(batch).map_err(|e| BundleError::Parquet {
            path: path.to_path_buf(),
            message: e.to_string(),
        })
    }
    pub(crate) fn close(self, path: &Path) -> Result<(), BundleError> {
        let mut inner = self.w.into_inner().map_err(|e| BundleError::Parquet {
            path: path.to_path_buf(),
            message: e.to_string(),
        })?;
        inner.flush().map_err(|source| BundleError::Io {
            path: path.to_path_buf(),
            source,
        })
    }
}

/// Writes a bundle as chunks of links arrive. See the [module docs](super).
pub struct BundleWriter<'a> {
    dir: PathBuf,
    spec: BundleSpec<'a>,
    links: Pq,
    edges: Pq,
    csv: Option<BufWriter<File>>,
    per_site: Vec<u32>,
    /// The last input row whose links were written: a site's links must arrive in one chunk and in input order, because
    /// the edge of an (enzyme, site) is chosen among the links of the site.
    last_row: Option<usize>,
    counters: Counters,
    reference: String,
    write_time: f64,
    context: Option<(ContextTable, ContextCounts)>,
    gate: Option<(ExpressionTable, GateCounts)>,
    calibration: Option<(Calibration, CalibrationCounts)>,
}

fn io_err(path: &Path) -> impl FnOnce(std::io::Error) -> BundleError + '_ {
    move |source| BundleError::Io {
        path: path.to_path_buf(),
        source,
    }
}

impl<'a> BundleWriter<'a> {
    /// Prepare `dir` (created when missing) and open `links.parquet`, `edges.parquet` and, with `spec.csv`,
    /// `links.csv`. Fails with [`BundleError::OutputNotEmpty`] when the folder holds anything and `spec.overwrite` is
    /// off; with it on, exactly the five bundle files (`links.parquet`, `links.csv`, `edges.parquet`, `sites.csv`,
    /// `manifest.json`) are removed first and nothing else is touched; a `manifest.json` that is not a ptmlink manifest
    /// ([`BundleError::NotABundle`]) stops the run before anything is removed.
    pub fn create(dir: &Path, spec: BundleSpec<'a>) -> Result<Self, BundleError> {
        Self::create_with_context(dir, spec, None)
    }

    /// As [`BundleWriter::create`], with the network context of the run: `links.parquet` (and `links.csv`) then have
    /// the four context columns, and the manifest has the `context` block. The columns are present, null where a
    /// network was omitted, whenever a [`ContextTable`] is given.
    pub fn create_with_context(
        dir: &Path,
        spec: BundleSpec<'a>,
        context: Option<ContextTable>,
    ) -> Result<Self, BundleError> {
        Self::create_with(dir, spec, context, None)
    }

    /// As [`BundleWriter::create_with_context`], with the expression gate of the run: `links.parquet` (and `links.csv`)
    /// then have the nullable boolean `gate` column, last, and the manifest has the `gate` block. The kinome counts
    /// of the block are those of the matrices this run scores (canonical ones unless `include_noncanonical`).
    pub fn create_with(
        dir: &Path,
        spec: BundleSpec<'a>,
        context: Option<ContextTable>,
        gate: Option<ExpressionTable>,
    ) -> Result<Self, BundleError> {
        Self::create_calibrated(dir, spec, context, gate, None)
    }

    /// As [`BundleWriter::create_with`], with a calibration to apply: `links.parquet` (and `links.csv`) then have the
    /// nullable `probability` column, last; `edges.parquet` has the probability as `score` with `score_kind`
    /// `probability` (the edge of a pair is the link with the highest probability, see `docs/formats.md`); and the
    /// manifest has the `calibration` block. The caller has already checked the calibration against the run
    /// ([`Calibration::mismatches`]).
    pub fn create_calibrated(
        dir: &Path,
        spec: BundleSpec<'a>,
        context: Option<ContextTable>,
        gate: Option<ExpressionTable>,
        calibration: Option<Calibration>,
    ) -> Result<Self, BundleError> {
        std::fs::create_dir_all(dir).map_err(io_err(dir))?;
        let busy = std::fs::read_dir(dir)
            .map_err(io_err(dir))?
            .next()
            .is_some();
        if busy && !spec.overwrite {
            return Err(BundleError::OutputNotEmpty {
                path: dir.to_path_buf(),
            });
        }
        // `overwrite` removes the five bundle files and nothing else. A `manifest.json` that is not ptmlink's means the
        // folder is someone else's: refuse before removing anything.
        let m = dir.join("manifest.json");
        if m.is_file() {
            let ours = std::fs::read_to_string(&m)
                .ok()
                .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok())
                .is_some_and(|v| {
                    v.get("format").and_then(|f| f.as_str()) == Some(super::MANIFEST_FORMAT)
                });
            if !ours {
                return Err(BundleError::NotABundle { path: m });
            }
        }
        for f in FILES {
            let p = dir.join(f);
            if p.exists() {
                std::fs::remove_file(&p).map_err(io_err(&p))?;
            }
        }
        let links = Pq::create(
            &dir.join("links.parquet"),
            links_schema(context.is_some(), gate.is_some(), calibration.is_some()),
        )?;
        let edges = Pq::create(&dir.join("edges.parquet"), edges_schema())?;
        let csv = if spec.csv {
            let p = dir.join("links.csv");
            let mut w = BufWriter::new(File::create(&p).map_err(io_err(&p))?);
            let mut header: Vec<&str> = super::LINKS_COLUMNS.to_vec();
            if context.is_some() {
                header.extend(CONTEXT_COLUMNS);
            }
            if gate.is_some() {
                header.push(GATE_COLUMN);
            }
            if calibration.is_some() {
                header.push(PROBABILITY_COLUMN);
            }
            csvw::row(&mut w, &header).map_err(io_err(&p))?;
            Some(w)
        } else {
            None
        };
        let n = spec.sites.records.len();
        let gate = gate.map(|t| {
            let o = &spec.options;
            let ids = [Kind::SerThr, Kind::Tyrosine]
                .into_iter()
                .filter_map(|k| spec.cache.kind(k))
                .flat_map(|kc| {
                    kc.kinases()
                        .iter()
                        .filter(|k| o.include_noncanonical || k.is_canonical())
                        .map(|k| Some(k.uniprot_id.as_str()))
                })
                .collect::<Vec<_>>();
            let counts = GateCounts::for_kinome(&t, ids);
            (t, counts)
        });
        Ok(BundleWriter {
            dir: dir.to_path_buf(),
            spec,
            links,
            edges,
            csv,
            per_site: vec![0; n],
            last_row: None,
            counters: Counters::default(),
            reference: manifest::edge_reference(),
            write_time: 0.0,
            context: context.map(|t| {
                let c = t.counts();
                (t, c)
            }),
            gate,
            calibration: calibration.map(|c| (c, CalibrationCounts::default())),
        })
    }

    /// Append a chunk of links (as handed to the sink of [`score_stream`](crate::links::score_stream)).
    pub fn write_chunk(&mut self, c: &LinksChunk) -> Result<(), BundleError> {
        let started = Instant::now();
        let n = c.len();
        if [
            c.kinase.len(),
            c.log2_score.len(),
            c.percentile.len(),
            c.rank_percentile.len(),
            c.rank_score.len(),
        ]
        .iter()
        .any(|&l| l != n)
        {
            return Err(BundleError::BadChunk("columns of different length".into()));
        }
        let sites = &self.spec.sites.records;
        for i in 0..n {
            if c.site[i] >= sites.len() {
                return Err(BundleError::BadChunk(format!(
                    "link {i} names site row {} but the table has {} rows",
                    c.site[i],
                    sites.len()
                )));
            }
            if c.kinase[i] as usize >= c.kinases.len() {
                return Err(BundleError::BadChunk(format!(
                    "link {i} names enzyme {} but the chunk lists {}",
                    c.kinase[i],
                    c.kinases.len()
                )));
            }
        }
        // Context, gate and probability of every link, in link order, before the edges are chosen: the edge of a pair
        // is the link with the best edge score, which is the probability when a calibration is applied.
        let mut ctx_vals: Vec<Option<[Option<f64>; 4]>> = Vec::with_capacity(n);
        let mut gate_vals: Vec<Option<Option<bool>>> = Vec::with_capacity(n);
        let mut probs: Vec<Option<f64>> = Vec::with_capacity(n);
        for i in 0..n {
            let row = c.site[i];
            let eid = c.enzyme_id(i);
            let ctx: Option<[Option<f64>; 4]> = self.context.as_mut().map(|(t, counts)| {
                t.link(counts, eid, self.spec.sites.records[row].uniprot.as_ref())
            });
            let gate: Option<Option<bool>> = self.gate.as_mut().map(|(t, counts)| {
                let g = t.gate(eid);
                counts.count_link(g);
                g.ok()
            });
            let prob = self.calibration.as_mut().and_then(|(cal, counts)| {
                cal.probability(
                    &LinkInput {
                        percentile: Some(c.percentile[i]).filter(|x| !x.is_nan()),
                        log2_score: Some(c.log2_score[i]).filter(|x| !x.is_nan()),
                        context: ctx.unwrap_or([None; 4]),
                        gate: gate.flatten(),
                    },
                    counts,
                )
            });
            ctx_vals.push(ctx);
            gate_vals.push(gate);
            probs.push(prob);
        }
        let calibrated = self.calibration.is_some();
        // The edge of each (enzyme, site): the best link among the links of the site (see `dedup`).
        let mut is_edge = vec![false; n];
        let mut at = 0;
        while at < n {
            let row = c.site[at];
            let end = (at..n).find(|&i| c.site[i] != row).unwrap_or(n);
            if self.last_row.is_some_and(|l| row <= l) {
                return Err(BundleError::BadChunk(format!(
                    "the links of site row {row} are not together and in input order (after row {:?})",
                    self.last_row
                )));
            }
            self.last_row = Some(row);
            if sites[row].site_id.is_some() {
                let mut best: HashMap<&str, usize> = HashMap::new();
                for i in at..end {
                    let Some(e) = c.enzyme_id(i) else { continue };
                    let cand = |i: usize| Cand {
                        percentile: if calibrated {
                            probs[i]
                        } else {
                            Some(c.percentile[i]).filter(|x| !x.is_nan())
                        },
                        log2: Some(c.log2_score[i]).filter(|x| !x.is_nan()),
                        matrix: c.matrix(i),
                    };
                    match best.get(e) {
                        Some(&w) if !beats(&cand(i), &cand(w)) => {}
                        _ => {
                            best.insert(e, i);
                        }
                    }
                }
                for w in best.into_values() {
                    is_edge[w] = true;
                }
            }
            at = end;
        }
        let mut site_id = StringBuilder::new();
        let mut enzyme_id = StringBuilder::new();
        let mut gene = StringBuilder::new();
        let mut matrix = StringBuilder::new();
        let mut kin_type = StringBuilder::new();
        let mut score = Float64Builder::new();
        let mut pct = Float64Builder::new();
        let mut rank_p = UInt32Builder::new();
        let mut rank_s = UInt32Builder::new();
        let mut input_row = UInt32Builder::new();
        let mut e_src = StringBuilder::new();
        let mut e_tgt = StringBuilder::new();
        let mut e_type = StringBuilder::new();
        let mut e_sign = Int8Builder::new();
        let mut e_score = Float64Builder::new();
        let mut e_class = StringBuilder::new();
        let mut e_db = StringBuilder::new();
        let mut e_ver = StringBuilder::new();
        let mut e_ref = StringBuilder::new();
        let mut e_lic = StringBuilder::new();
        let mut ctx_cols: Vec<Float64Builder> = (0..CONTEXT_COLUMNS.len())
            .map(|_| Float64Builder::new())
            .collect();
        let mut e_kind = StringBuilder::new();
        let mut gate_col = BooleanBuilder::new();
        let mut prob_col = Float64Builder::new();
        let mut csv_line: Vec<String> = Vec::new();
        let version = self.spec.library.version.as_deref();
        let mut edges_in_chunk = 0u64;
        for i in 0..n {
            let row = c.site[i];
            let sid = c.site_id(self.spec.sites, i);
            let eid = c.enzyme_id(i);
            let g = c.gene(i);
            let l2 = Some(c.log2_score[i]).filter(|x| !x.is_nan());
            let p = Some(c.percentile[i]).filter(|x| !x.is_nan());
            // A rank of 0 means "not taken" (a NaN value), which is missing, not zero.
            let rp = Some(c.rank_percentile[i]).filter(|&r| r > 0);
            let rs = Some(c.rank_score[i]).filter(|&r| r > 0);
            let input = u32::try_from(sites[row].input_row).map_err(|_| {
                BundleError::BadChunk(format!("input row {} exceeds u32", sites[row].input_row))
            })?;
            site_id.append_option(sid.as_deref());
            enzyme_id.append_option(eid);
            gene.append_option(g);
            matrix.append_value(c.matrix(i));
            kin_type.append_value(c.kin_type(i));
            score.append_option(l2);
            pct.append_option(p);
            rank_p.append_option(rp);
            rank_s.append_option(rs);
            input_row.append_value(input);
            let ctx = ctx_vals[i];
            if let Some(values) = &ctx {
                for (b, v) in ctx_cols.iter_mut().zip(values) {
                    b.append_option(*v);
                }
            }
            let gate = gate_vals[i];
            if let Some(g) = gate {
                gate_col.append_option(g);
            }
            if calibrated {
                prob_col.append_option(probs[i]);
            }
            if p.is_none() {
                self.counters.missing_percentile += 1;
            }
            self.per_site[row] += 1;
            if let (Some(_), Some(_)) = (&sid, eid) {
                self.counters.links_with_ids += 1;
                if !is_edge[i] {
                    self.counters.edges_collapsed += 1;
                }
            }
            match (&sid, eid) {
                (Some(s), Some(e)) if is_edge[i] => {
                    e_src.append_value(e);
                    e_tgt.append_value(s);
                    e_type.append_value("enzyme->site");
                    e_sign.append_value(1);
                    e_score.append_option(if calibrated { probs[i] } else { p });
                    e_class.append_value("predicted");
                    e_db.append_value(EDGE_SOURCE_DB);
                    e_ver.append_option(version);
                    e_ref.append_value(&self.reference);
                    e_lic.append_value(KL_LICENCE);
                    e_kind.append_value(if calibrated {
                        EDGE_SCORE_KIND_PROBABILITY
                    } else {
                        EDGE_SCORE_KIND
                    });
                    edges_in_chunk += 1;
                }
                (None, _) => self.counters.edges_no_site += 1,
                (Some(_), None) => self.counters.edges_no_enzyme += 1,
                (Some(_), Some(_)) => {}
            }
            if let Some(w) = self.csv.as_mut() {
                csv_line.clear();
                csv_line.extend([
                    sid.clone().unwrap_or_default(),
                    eid.unwrap_or("").to_string(),
                    g.unwrap_or("").to_string(),
                    c.matrix(i).to_string(),
                    c.kin_type(i).to_string(),
                    l2.map_or(String::new(), |x| x.to_string()),
                    p.map_or(String::new(), |x| x.to_string()),
                    rp.map_or(String::new(), |x| x.to_string()),
                    rs.map_or(String::new(), |x| x.to_string()),
                    input.to_string(),
                ]);
                if let Some(values) = &ctx {
                    csv_line.extend(
                        values
                            .iter()
                            .map(|v| v.map_or(String::new(), |x| x.to_string())),
                    );
                }
                if let Some(g) = gate {
                    csv_line.push(g.map_or(String::new(), |x| x.to_string()));
                }
                if calibrated {
                    csv_line.push(probs[i].map_or(String::new(), |x| x.to_string()));
                }
                let refs: Vec<&str> = csv_line.iter().map(String::as_str).collect();
                csvw::row(w, &refs).map_err(io_err(&self.dir.join("links.csv")))?;
            }
        }
        let cols: Vec<ArrayRef> = vec![
            Arc::new(site_id.finish()),
            Arc::new(enzyme_id.finish()),
            Arc::new(gene.finish()),
            Arc::new(matrix.finish()),
            Arc::new(kin_type.finish()),
            Arc::new(score.finish()),
            Arc::new(pct.finish()),
            Arc::new(rank_p.finish()),
            Arc::new(rank_s.finish()),
            Arc::new(input_row.finish()),
        ];
        let mut cols = cols;
        if self.context.is_some() {
            cols.extend(
                ctx_cols
                    .iter_mut()
                    .map(|b| Arc::new(b.finish()) as ArrayRef),
            );
        }
        if self.gate.is_some() {
            cols.push(Arc::new(gate_col.finish()));
        }
        if calibrated {
            cols.push(Arc::new(prob_col.finish()));
        }
        let lp = self.dir.join("links.parquet");
        let batch = RecordBatch::try_new(
            links_schema(self.context.is_some(), self.gate.is_some(), calibrated),
            cols,
        )
        .map_err(|e| BundleError::Parquet {
            path: lp.clone(),
            message: e.to_string(),
        })?;
        self.links.write(&lp, &batch)?;
        if edges_in_chunk > 0 {
            let cols: Vec<ArrayRef> = vec![
                Arc::new(e_src.finish()),
                Arc::new(e_tgt.finish()),
                Arc::new(e_type.finish()),
                Arc::new(e_sign.finish()),
                Arc::new(e_score.finish()),
                Arc::new(e_class.finish()),
                Arc::new(e_db.finish()),
                Arc::new(e_ver.finish()),
                Arc::new(e_ref.finish()),
                Arc::new(e_lic.finish()),
                Arc::new(e_kind.finish()),
            ];
            let ep = self.dir.join("edges.parquet");
            let batch =
                RecordBatch::try_new(edges_schema(), cols).map_err(|e| BundleError::Parquet {
                    path: ep.clone(),
                    message: e.to_string(),
                })?;
            self.edges.write(&ep, &batch)?;
        }
        self.counters.links += n as u64;
        self.counters.edges += edges_in_chunk;
        self.write_time += started.elapsed().as_secs_f64();
        Ok(())
    }

    /// Close the tables, write `sites.csv`, then `manifest.json` (last). `stats` are those of the run that produced the
    /// chunks; `timings` are the caller's stages in seconds (the stages of `stats` and the writer's own time are added
    /// unless the spec is deterministic). Fails with [`BundleError::Inconsistent`] when the counts of `stats` do not
    /// match what was written.
    pub fn finish(
        mut self,
        stats: &ScoreStats,
        timings: &[(String, f64)],
    ) -> Result<BundleSummary, BundleError> {
        let started = Instant::now();
        let dir = self.dir.clone();
        let bad = |m: String| Err(BundleError::Inconsistent(m));
        if self.counters.links != stats.links_kept {
            return bad(format!(
                "{} links written, stats say {} kept",
                self.counters.links, stats.links_kept
            ));
        }
        let dropped =
            stats.dropped_min_percentile + stats.dropped_no_percentile + stats.dropped_top_k;
        if stats.links_evaluated != stats.links_kept + dropped {
            return bad(format!(
                "links evaluated {} != kept {} + dropped {dropped}",
                stats.links_evaluated, stats.links_kept
            ));
        }
        let report = &self.spec.sites.report;
        if stats.sites_input != report.input_rows
            || report.used + report.unused_total() != report.input_rows
            || stats.sites_used != report.used
            || stats.sites_scored_serthr + stats.sites_scored_tyr + stats.sites_encode_failed
                != report.used
        {
            return bad("site counts of the run and of the site table disagree".into());
        }
        if !stats.links_per_site.is_empty() && stats.links_per_site != self.per_site {
            return bad("links per site written differ from the run's".into());
        }
        self.links.close(&dir.join("links.parquet"))?;
        self.edges.close(&dir.join("edges.parquet"))?;
        if let Some(mut w) = self.csv.take() {
            w.flush().map_err(io_err(&dir.join("links.csv")))?;
        }
        // sites.csv: every input row.
        let sp = dir.join("sites.csv");
        {
            let mut w = BufWriter::new(File::create(&sp).map_err(io_err(&sp))?);
            csvw::row(&mut w, &SITES_COLUMNS).map_err(io_err(&sp))?;
            for (rec, n) in self.spec.sites.records.iter().zip(&self.per_site) {
                let (status, reason, detail) = match &rec.status {
                    SiteStatus::Used => ("used", "", ""),
                    SiteStatus::Unused { reason, detail } => ("unused", *reason, detail.as_str()),
                };
                let fields = [
                    rec.input_row.to_string(),
                    rec.site_id
                        .as_ref()
                        .map(ToString::to_string)
                        .unwrap_or_default(),
                    rec.uniprot
                        .as_ref()
                        .map(ToString::to_string)
                        .unwrap_or_default(),
                    rec.residue.map(String::from).unwrap_or_default(),
                    rec.position.map(|p| p.to_string()).unwrap_or_default(),
                    rec.ptm
                        .as_ref()
                        .map(ToString::to_string)
                        .unwrap_or_default(),
                    status.to_string(),
                    reason.to_string(),
                    detail.to_string(),
                    n.to_string(),
                ];
                let refs: Vec<&str> = fields.iter().map(String::as_str).collect();
                csvw::row(&mut w, &refs).map_err(io_err(&sp))?;
            }
            w.flush().map_err(io_err(&sp))?;
        }
        let edges_not_written = self.counters.edges_no_enzyme + self.counters.edges_no_site;
        if self.counters.edges + self.counters.edges_collapsed != self.counters.links_with_ids
            || self.counters.links_with_ids + edges_not_written != self.counters.links
        {
            return bad(
                "edges written plus collapsed links plus links without an edge differ from the links"
                    .into(),
            );
        }
        let mut outputs: Vec<(String, u64, u64, String)> = Vec::new();
        let mut add = |name: &str, rows: u64| -> Result<(), BundleError> {
            let p = dir.join(name);
            let (bytes, sha) = digest_file(&p)?;
            outputs.push((name.to_string(), rows, bytes, sha));
            Ok(())
        };
        add("links.parquet", self.counters.links)?;
        if self.spec.csv {
            add("links.csv", self.counters.links)?;
        }
        add("edges.parquet", self.counters.edges)?;
        add("sites.csv", self.spec.sites.records.len() as u64)?;
        let mut all_timings: Vec<(String, f64)> = timings.to_vec();
        let secs = |d: std::time::Duration| d.as_secs_f64();
        all_timings.extend([
            ("encode".to_string(), secs(stats.t_encode)),
            ("score".to_string(), secs(stats.t_score)),
            ("percentile_rank".to_string(), secs(stats.t_percentile_rank)),
            ("select".to_string(), secs(stats.t_select)),
            (
                "write".to_string(),
                self.write_time + started.elapsed().as_secs_f64(),
            ),
        ]);
        if let Some((t, _)) = &self.context {
            all_timings.extend(t.timings());
        }
        if let Some((_, c)) = &self.gate {
            if c.links_true + c.links_false + c.links_null_total() != self.counters.links {
                return bad("gate counts differ from the links written".into());
            }
        }
        let ctx = self.context.as_ref().map(|(t, c)| (t, c));
        let gate = self.gate.as_ref().map(|(t, c)| (t, c));
        let cal = self.calibration.as_ref().map(|(c, k)| (c, k));
        if let Some((_, k)) = cal {
            if k.links != self.counters.links
                || k.with_probability + k.null_total() != self.counters.links
            {
                return bad("calibration counts differ from the links written".into());
            }
        }
        let m = manifest::build(
            &self.spec,
            stats,
            &self.counters,
            &all_timings,
            &outputs,
            ctx,
            gate,
            cal,
        );
        let mp = dir.join("manifest.json");
        // `to_string_pretty` cannot fail on a `Value`.
        let mut text = serde_json::to_string_pretty(&m).unwrap_or_default();
        text.push('\n');
        std::fs::write(&mp, text).map_err(io_err(&mp))?;
        Ok(BundleSummary {
            dir,
            links: self.counters.links,
            edges: self.counters.edges,
            sites: self.spec.sites.records.len(),
            edges_not_written,
            context: self.context.map(|(_, counts)| counts),
            gate: self.gate.map(|(_, counts)| counts),
            calibration: self.calibration.map(|(_, counts)| counts),
            edges_collapsed: self.counters.edges_collapsed,
        })
    }
}

pub(crate) fn digest_file(path: &Path) -> Result<(u64, String), BundleError> {
    let mut f = File::open(path).map_err(io_err(path))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut total = 0u64;
    loop {
        let n = f.read(&mut buf).map_err(io_err(path))?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
        total += n as u64;
    }
    Ok((total, hex(&h.finalize())))
}

/// Write a bundle for links that are already in memory (the same writer, one chunk). Use [`BundleWriter`] with
/// [`score_stream`](crate::links::score_stream) for runs too large to hold.
pub fn write_bundle(
    dir: &Path,
    spec: BundleSpec<'_>,
    links: &Links,
    stats: &ScoreStats,
    timings: &[(String, f64)],
) -> Result<BundleSummary, BundleError> {
    let mut w = BundleWriter::create(dir, spec)?;
    if !links.is_empty() {
        w.write_chunk(links)?;
    }
    w.finish(stats, timings)
}
