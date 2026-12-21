//! Selection and the high-level entry point: sites in, links out (spec sections 6 and 7).
//!
//! # Pipeline
//!
//! Used sites are taken in input order, in chunks of [`ScoreControl::chunk_sites`] (default 4096). In a chunk the
//! windows are encoded, grouped by kinase family (Ser/Thr for S and T, Tyr for Y), and each group goes through
//! score ([`crate::score::score_windows`]), rounding, percentile and the two ranks ([`crate::percentile`]), then
//! selection. Kept links are appended in input-site order; **within a site they are in rank order** (percentile
//! descending, then log2 score descending, then matrix order). Every step is deterministic per site, so the output is
//! identical for any thread count and any chunk size (tested).
//!
//! # Which links are kept
//!
//! * Candidates are the canonical kinases of the family ([`crate::data::cache::KinaseMeta::is_canonical`]), or every
//!   kinase with [`Options::include_noncanonical`]. Ranks are taken over the candidates (`docs/method.md`).
//! * [`Options::min_percentile`]: keep when `percentile >= min_percentile` (greater than or equal, so a link exactly
//!   at the threshold stays). The percentile compared is the reported one (rounded in parity mode).
//! * [`Options::top_k`]: after the threshold, keep the first `k` in rank order. Rank order is a total order:
//!   percentile descending, then log2 score descending, then **matrix order** (the kinase's position in the
//!   kinome table, ascending), NaN last. When `k` cuts inside a group that ties on percentile and score, the kinases
//!   earlier in matrix order are kept and the later ones are dropped (and counted in
//!   [`ScoreStats::dropped_top_k`]); the rank columns of the kept links still show the tie (for example 2, 2 with
//!   one of the two cut), because ranks are taken over all candidates before selection.
//! * A link with no percentile (a NaN score) is kept as NaN without a threshold; with `min_percentile` it cannot
//!   pass and is counted in [`ScoreStats::dropped_no_percentile`], not as "below threshold".
//! * A site with no kept link is counted ([`ScoreStats::sites_zero_links`]); a link removed is counted by reason.
//!   Sites that were not used (see [`crate::sites::SiteReport`]) are not scored and keep their reason in the table.
//!
//! # Streaming
//!
//! [`score_stream`] hands every non-empty chunk of links to a sink, so a writer can write as it goes and the peak
//! number of links held is bounded by `chunk_sites * candidates` (and by `chunk_sites * top_k` with a `top_k`).
//! [`score`] is the same run collecting the chunks, with a guard on the number of links held
//! ([`ScoreControl::max_collected_links`]).
//!
//! # Progress
//!
//! [`ScoreControl::progress`] receives a [`Stage::Score`] report before the first chunk (`done` 0) and after each chunk
//! (`done` counts used sites, `total` is the used sites of the run). Reports come from the thread that calls
//! [`score_stream`] or [`score`], never from a rayon worker.

use crate::data::Kind;
use crate::data::cache::{Cache, KindCache};
use crate::percentile::{rank_percentile, rank_score, rounded_and_percentiles};
use crate::progress::{NoProgress, Progress, ProgressUpdate, Stage};
use crate::score::{Options, ScoreError, score_windows};
use crate::sites::SiteTable;
use crate::window::{Acceptor, Window, encode};
use rayon::prelude::*;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// One enzyme (a kinase matrix), shared by all links of a run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KinaseRef {
    /// UniProt accession of the kinase (`UNIPROT_ID`); empty when the table has none.
    pub enzyme_id: String,
    /// Gene symbol (`GENE_NAME`); empty when the table has none.
    pub gene: String,
    /// The matrix name.
    pub matrix: String,
    /// Kinase family.
    pub kind: Kind,
}

/// Links in columns. Row `i` is one (site, enzyme) pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Links {
    /// All enzymes of the run; [`Links::kinase`] indexes it.
    pub kinases: Arc<Vec<KinaseRef>>,
    /// Index of the site in `SiteTable::records`.
    pub site: Vec<usize>,
    /// Index into `kinases`.
    pub kinase: Vec<u32>,
    /// log2 score (rounded in parity mode).
    pub log2_score: Vec<f64>,
    /// Percentile (rounded in parity mode).
    pub percentile: Vec<f64>,
    /// Rank by percentile among the candidate kinases of the family (1 is best).
    pub rank_percentile: Vec<u32>,
    /// Rank by score among the candidate kinases of the family (1 is best).
    pub rank_score: Vec<u32>,
}

/// A piece of the links of a run, as handed to the sink of [`score_stream`].
pub type LinksChunk = Links;

/// Settings of a run that are not about the method.
#[derive(Clone, Copy)]
#[non_exhaustive]
pub struct ScoreControl<'a> {
    /// Used sites per chunk (default 4096; at least 1).
    pub chunk_sites: usize,
    /// Receives [`Stage::Score`] reports: one before the first chunk and one after every chunk. Default: [`NoProgress`].
    pub progress: &'a dyn Progress,
    /// Most links [`score`] may collect (default 50 000 000, about 1.8 GB: a link takes 36 bytes). When a run would
    /// exceed it, [`score`] stops with [`ScoreError::TooManyLinks`]; `None` removes the limit. [`score_stream`]
    /// never holds more than a chunk and ignores it.
    pub max_collected_links: Option<usize>,
}

/// Default of [`ScoreControl::max_collected_links`].
pub const DEFAULT_MAX_COLLECTED_LINKS: usize = 50_000_000;

static NO_PROGRESS: NoProgress = NoProgress;

impl Default for ScoreControl<'_> {
    fn default() -> Self {
        ScoreControl {
            chunk_sites: 4096,
            progress: &NO_PROGRESS,
            max_collected_links: Some(DEFAULT_MAX_COLLECTED_LINKS),
        }
    }
}

/// Counts and timings of a run, for the manifest.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct ScoreStats {
    /// Rows of the site table.
    pub sites_input: usize,
    /// Rows marked used.
    pub sites_used: usize,
    /// Used rows scored against the Ser/Thr kinases.
    pub sites_scored_serthr: usize,
    /// Used rows scored against the Tyr kinases.
    pub sites_scored_tyr: usize,
    /// Used rows whose window could not be encoded (not expected: the table checks it); counted, not scored.
    pub sites_encode_failed: usize,
    /// (site, kinase) pairs scored.
    pub links_evaluated: u64,
    /// Pairs kept.
    pub links_kept: u64,
    /// Pairs removed because the percentile was below `min_percentile`.
    pub dropped_min_percentile: u64,
    /// Pairs removed under `min_percentile` because they have no percentile (a NaN score, which a valid cache never
    /// gives): a missing value cannot pass a threshold, and is not "below" it. Without a threshold such a link is
    /// kept with a NaN percentile (missing is not zero).
    pub dropped_no_percentile: u64,
    /// Pairs removed by `top_k`.
    pub dropped_top_k: u64,
    /// Scored sites with no kept link (sites that failed to encode are in `sites_encode_failed`, not here).
    pub sites_zero_links: usize,
    /// Kept links per row of the site table (0 for rows not scored).
    pub links_per_site: Vec<u32>,
    /// Chunks processed.
    pub chunks: usize,
    /// Time encoding windows.
    pub t_encode: Duration,
    /// Time scoring.
    pub t_score: Duration,
    /// Time rounding, taking percentiles and ranks.
    pub t_percentile_rank: Duration,
    /// Time selecting links.
    pub t_select: Duration,
}

/// Why a streamed run stopped.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum StreamError<E: std::error::Error + 'static> {
    /// Scoring failed.
    #[error(transparent)]
    Score(#[from] ScoreError),
    /// The sink refused a chunk.
    #[error("sink failed: {0}")]
    Sink(#[source] E),
}

impl Links {
    fn empty(kinases: Arc<Vec<KinaseRef>>) -> Self {
        Links {
            kinases,
            site: Vec::new(),
            kinase: Vec::new(),
            log2_score: Vec::new(),
            percentile: Vec::new(),
            rank_percentile: Vec::new(),
            rank_score: Vec::new(),
        }
    }
    /// Number of links.
    pub fn len(&self) -> usize {
        self.site.len()
    }
    /// True when there is no link.
    pub fn is_empty(&self) -> bool {
        self.site.is_empty()
    }
    /// The enzyme of link `i`. Panics past the end.
    pub fn kinase_ref(&self, i: usize) -> &KinaseRef {
        &self.kinases[self.kinase[i] as usize]
    }
    /// UniProt accession of the enzyme of link `i`; `None` when the kinome table has none (never an empty string).
    pub fn enzyme_id(&self, i: usize) -> Option<&str> {
        Some(self.kinase_ref(i).enzyme_id.as_str()).filter(|s| !s.is_empty())
    }
    /// Gene symbol of the enzyme of link `i`; `None` when unknown.
    pub fn gene(&self, i: usize) -> Option<&str> {
        Some(self.kinase_ref(i).gene.as_str()).filter(|s| !s.is_empty())
    }
    /// Matrix name of the enzyme of link `i`.
    pub fn matrix(&self, i: usize) -> &str {
        &self.kinase_ref(i).matrix
    }
    /// Kinase type of link `i`: `ser_thr` or `tyrosine`.
    pub fn kin_type(&self, i: usize) -> &'static str {
        self.kinase_ref(i).kind.dir_name()
    }
    /// The canonical site id of link `i`, where the input row has one.
    pub fn site_id(&self, sites: &SiteTable, i: usize) -> Option<String> {
        sites.records[self.site[i]]
            .site_id
            .as_ref()
            .map(ToString::to_string)
    }
    fn append(&mut self, other: &Links) {
        self.site.extend_from_slice(&other.site);
        self.kinase.extend_from_slice(&other.kinase);
        self.log2_score.extend_from_slice(&other.log2_score);
        self.percentile.extend_from_slice(&other.percentile);
        self.rank_percentile
            .extend_from_slice(&other.rank_percentile);
        self.rank_score.extend_from_slice(&other.rank_score);
    }
}

/// One link before it is placed in columns.
#[derive(Clone, Copy)]
struct Rec {
    kinase: u32,
    score: f64,
    pct: f64,
    rank_pct: u32,
    rank_score: u32,
}

/// Rank order: percentile descending, then score descending, then matrix order; NaN last.
fn rank_order(a: &Rec, b: &Rec) -> std::cmp::Ordering {
    let desc = |x: f64, y: f64| match (x.is_nan(), y.is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Greater,
        (false, true) => std::cmp::Ordering::Less,
        _ => y.partial_cmp(&x).unwrap_or(std::cmp::Ordering::Equal),
    };
    desc(a.pct, b.pct)
        .then(desc(a.score, b.score))
        .then(a.kinase.cmp(&b.kinase))
}

/// Links removed from one site, by reason.
#[derive(Default)]
struct Dropped {
    min_percentile: u64,
    no_percentile: u64,
    top_k: u64,
}

/// The kinases scored for one family.
struct Plan<'a> {
    cache: &'a KindCache,
    /// Columns of the cache that are candidates, ascending.
    cols: Vec<usize>,
    /// Index of column 0 of this family in the run's [`KinaseRef`] list.
    offset: u32,
}

fn validate(options: &Options, control: &ScoreControl<'_>) -> Result<(), ScoreError> {
    let bad = |m: &str| Err(ScoreError::BadOptions(m.into()));
    if control.chunk_sites == 0 {
        return bad("chunk_sites must be at least 1");
    }
    if options.top_k == Some(0) {
        return bad("top_k must be at least 1");
    }
    // No `if let ... &&` chain: let chains need Rust 1.88, the MSRV is 1.85.
    if options
        .min_percentile
        .is_some_and(|m| !(0.0..=100.0).contains(&m))
    {
        return bad("min_percentile must be a number from 0 to 100");
    }
    Ok(())
}

/// Score the used sites and hand the kept links to `sink`, chunk by chunk. See the module docs. Empty chunks are
/// not handed to the sink. Fails before any chunk when an option is unusable, when the cache lacks a family that
/// a used site needs, or when it has no reference scores.
pub fn score_stream<E: std::error::Error + 'static>(
    cache: &Cache,
    sites: &SiteTable,
    options: &Options,
    control: &ScoreControl<'_>,
    mut sink: impl FnMut(&LinksChunk) -> Result<(), E>,
) -> Result<ScoreStats, StreamError<E>> {
    validate(options, control)?;
    // All kinases of both families, in a fixed order, so link kinase indices are stable.
    let mut refs: Vec<KinaseRef> = Vec::new();
    let mut plans: [Option<Plan<'_>>; 2] = [None, None];
    for (slot, kind) in [Kind::SerThr, Kind::Tyrosine].into_iter().enumerate() {
        if let Some(kc) = cache.kind(kind) {
            let offset = refs.len() as u32;
            refs.extend(kc.kinases().iter().map(|k| KinaseRef {
                enzyme_id: k.uniprot_id.clone(),
                gene: k.gene_name.clone(),
                matrix: k.matrix_name.clone(),
                kind,
            }));
            let cols = (0..kc.kinases().len())
                .filter(|&c| options.include_noncanonical || kc.kinases()[c].is_canonical())
                .collect();
            plans[slot] = Some(Plan {
                cache: kc,
                cols,
                offset,
            });
        }
    }
    let refs = Arc::new(refs);
    let used: Vec<usize> = sites
        .records
        .iter()
        .enumerate()
        .filter(|(_, r)| r.status.is_used())
        .map(|(i, _)| i)
        .collect();
    let mut stats = ScoreStats {
        sites_input: sites.records.len(),
        sites_used: used.len(),
        links_per_site: vec![0; sites.records.len()],
        ..ScoreStats::default()
    };
    let total = used.len() as u64;
    let report = |done: usize| {
        control.progress.update(&ProgressUpdate {
            stage: Stage::Score,
            done: done as u64,
            total: Some(total),
        });
    };
    let mut done = 0usize;
    report(done);
    for chunk in used.chunks(control.chunk_sites) {
        let links = process_chunk(&plans, &refs, sites, chunk, options, &mut stats)?;
        stats.chunks += 1;
        done += chunk.len();
        if !links.is_empty() {
            sink(&links).map_err(StreamError::Sink)?;
        }
        report(done);
    }
    Ok(stats)
}

fn process_chunk(
    plans: &[Option<Plan<'_>>; 2],
    refs: &Arc<Vec<KinaseRef>>,
    sites: &SiteTable,
    chunk: &[usize],
    options: &Options,
    stats: &mut ScoreStats,
) -> Result<Links, ScoreError> {
    // Encode, in parallel, then group by family keeping the chunk position.
    let t = Instant::now();
    let encoded: Vec<Option<Window>> = chunk
        .par_iter()
        .map(|&i| {
            sites.records[i]
                .window
                .as_deref()
                .and_then(|w| encode(w).ok())
        })
        .collect();
    stats.t_encode += t.elapsed();
    let mut groups: [Vec<(usize, Window)>; 2] = [Vec::new(), Vec::new()];
    let mut failed = vec![false; chunk.len()];
    for (pos, w) in encoded.into_iter().enumerate() {
        match w {
            Some(w) => {
                let slot = usize::from(Acceptor::of(&w).kind() == Kind::Tyrosine);
                groups[slot].push((pos, w));
            }
            None => {
                failed[pos] = true;
                stats.sites_encode_failed += 1;
            }
        }
    }
    let mut slots: Vec<Vec<Rec>> = vec![Vec::new(); chunk.len()];
    for (slot, group) in groups.iter().enumerate() {
        if group.is_empty() {
            continue;
        }
        let kind = [Kind::SerThr, Kind::Tyrosine][slot];
        let plan = plans[slot].as_ref().ok_or(ScoreError::MissingKind(kind))?;
        let windows: Vec<Window> = group.iter().map(|(_, w)| *w).collect();
        let t = Instant::now();
        let raw = score_windows(plan.cache, &windows, options)?;
        stats.t_score += t.elapsed();
        let t = Instant::now();
        let (scores, pct) = rounded_and_percentiles(plan.cache, &raw, options, &plan.cols)?;
        let rank_p = rank_percentile(&pct);
        let rank_s = rank_score(&scores);
        stats.t_percentile_rank += t.elapsed();
        let t = Instant::now();
        let n = plan.cols.len();
        let selected: Vec<(Vec<Rec>, Dropped)> = (0..group.len())
            .into_par_iter()
            .map(|r| {
                let (s, p) = (scores.row(r).unwrap_or(&[]), pct.row(r).unwrap_or(&[]));
                let (rp, rs) = (rank_p.row(r).unwrap_or(&[]), rank_s.row(r).unwrap_or(&[]));
                let mut recs: Vec<Rec> = (0..n)
                    .map(|c| Rec {
                        kinase: plan.offset + plan.cols[c] as u32,
                        score: s[c],
                        pct: p[c],
                        rank_pct: rp[c],
                        rank_score: rs[c],
                    })
                    .collect();
                let mut dropped = Dropped::default();
                if let Some(m) = options.min_percentile {
                    let before = recs.len();
                    // NaN >= m is false: a link without a percentile cannot pass a threshold; it is counted apart.
                    dropped.no_percentile = recs.iter().filter(|x| x.pct.is_nan()).count() as u64;
                    recs.retain(|x| x.pct >= m);
                    dropped.min_percentile = (before - recs.len()) as u64 - dropped.no_percentile;
                }
                // `rank_order` is a total order (the matrix index is the last key), so selecting the k best and
                // sorting only those gives exactly the first k of a full sort.
                match options.top_k.filter(|&k| recs.len() > k) {
                    Some(k) => {
                        dropped.top_k = (recs.len() - k) as u64;
                        recs.select_nth_unstable_by(k, rank_order);
                        recs.truncate(k);
                        recs.sort_unstable_by(rank_order);
                    }
                    None => recs.sort_unstable_by(rank_order),
                }
                (recs, dropped)
            })
            .collect();
        stats.t_select += t.elapsed();
        if slot == 0 {
            stats.sites_scored_serthr += group.len();
        } else {
            stats.sites_scored_tyr += group.len();
        }
        stats.links_evaluated += (group.len() * n) as u64;
        for ((pos, _), (recs, d)) in group.iter().zip(selected) {
            stats.dropped_min_percentile += d.min_percentile;
            stats.dropped_no_percentile += d.no_percentile;
            stats.dropped_top_k += d.top_k;
            slots[*pos] = recs;
        }
    }
    let mut out = Links::empty(Arc::clone(refs));
    for (pos, recs) in slots.into_iter().enumerate() {
        let site = chunk[pos];
        // A site that was encoded but kept nothing is a zero-link site; an encode failure is counted apart.
        if recs.is_empty() && !failed[pos] {
            stats.sites_zero_links += 1;
        }
        stats.links_per_site[site] = recs.len() as u32;
        stats.links_kept += recs.len() as u64;
        for r in recs {
            out.site.push(site);
            out.kinase.push(r.kinase);
            out.log2_score.push(r.score);
            out.percentile.push(r.pct);
            out.rank_percentile.push(r.rank_pct);
            out.rank_score.push(r.rank_score);
        }
    }
    Ok(out)
}

/// The limit of [`ScoreControl::max_collected_links`] was reached (internal sink error of [`score`]).
#[derive(Debug, thiserror::Error)]
#[error("collected-links limit reached")]
struct LimitReached;

/// Score the used sites and collect every kept link (the same run as [`score_stream`]).
///
/// **Memory:** every kept link is held at once, 36 bytes each. Without `top_k` that is `sites x candidates` (about
/// 311 per Ser/Thr site, 78 per Tyr site): 10^6 sites is about 11 GB. Use [`score_stream`] (or set `top_k` or
/// `min_percentile`) above about 10^5 sites. A run that would hold more than
/// [`ScoreControl::max_collected_links`] (default 50 000 000) stops with [`ScoreError::TooManyLinks`], and `None`
/// there removes the guard.
pub fn score(
    cache: &Cache,
    sites: &SiteTable,
    options: &Options,
    control: &ScoreControl<'_>,
) -> Result<(Links, ScoreStats), ScoreError> {
    let mut all: Option<Links> = None;
    let limit = control.max_collected_links;
    let stats = score_stream(
        cache,
        sites,
        options,
        control,
        |ch| -> Result<(), LimitReached> {
            let held = all.as_ref().map_or(0, Links::len);
            if limit.is_some_and(|l| held + ch.len() > l) {
                return Err(LimitReached);
            }
            match &mut all {
                Some(a) => a.append(ch),
                None => all = Some(ch.clone()),
            }
            Ok(())
        },
    )
    .map_err(|e| match e {
        StreamError::Score(e) => e,
        StreamError::Sink(LimitReached) => ScoreError::TooManyLinks {
            limit: limit.unwrap_or(usize::MAX),
        },
    })?;
    // No link at all: still return the (empty) columns with the run's kinase list.
    let links = match all {
        Some(l) => l,
        None => Links::empty(Arc::new(kinase_list(cache))),
    };
    Ok((links, stats))
}

fn kinase_list(cache: &Cache) -> Vec<KinaseRef> {
    [Kind::SerThr, Kind::Tyrosine]
        .into_iter()
        .filter_map(|k| cache.kind(k).map(|c| (k, c)))
        .flat_map(|(kind, c)| {
            c.kinases().iter().map(move |k| KinaseRef {
                enzyme_id: k.uniprot_id.clone(),
                gene: k.gene_name.clone(),
                matrix: k.matrix_name.clone(),
                kind,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cache::{KinaseMeta, KindCache};
    use crate::sites::{Shape, SiteRecord, SiteReport, SiteStatus};

    const POSITIONS: [i32; 9] = [-5, -4, -3, -2, -1, 1, 2, 3, 4];
    /// Matrix index of position +1.
    const P1: usize = 5;
    /// Reference scores of every kinase of the fake library: -2..=7, ten values.
    fn reference() -> Vec<f64> {
        (-2..=7).map(f64::from).collect()
    }

    fn meta(name: &str, uni: &str, gene: &str) -> KinaseMeta {
        KinaseMeta {
            matrix_name: name.into(),
            kinase: name.into(),
            gene_name: gene.into(),
            uniprot_id: uni.into(),
            family: String::new(),
            subtype: String::new(),
            uniprot_entry_name: String::new(),
            pdb_id: None,
            kl_library: String::new(),
            dual_specificity: false,
            display_name: String::new(),
        }
    }

    /// Invented library: a kinase scores its `+1 / A` cell and nothing else; favorability 1 (log2 = 0).
    fn fake_kind(kind: Kind, names: &[(&str, f64)], with_ref: bool) -> KindCache {
        let n = names.len();
        let mut m = vec![0.0; POSITIONS.len() * 23 * n];
        for (k, (_, v)) in names.iter().enumerate() {
            m[(P1 * 23) * n + k] = *v;
        }
        let kinases = names
            .iter()
            .enumerate()
            .map(|(i, (nm, _))| meta(nm, &format!("P{i:05}"), &format!("G{i}")))
            .collect();
        let fav = if kind == Kind::SerThr {
            vec![(1.0, 1.0); n]
        } else {
            Vec::new()
        };
        let c = KindCache::from_parts_for_tests(kind, POSITIONS.to_vec(), kinases, m, fav);
        if with_ref {
            c.with_reference_for_tests(vec![reference(); n])
        } else {
            c
        }
    }

    fn fake(with_ref: bool) -> Cache {
        Cache::from_kinds_for_tests(vec![
            fake_kind(
                Kind::SerThr,
                &[
                    ("A0", 1.0),
                    ("A1", 2.0),
                    ("A2", 3.0),
                    ("A3", 2.0),
                    ("A4", -1.0),
                ],
                with_ref,
            ),
            fake_kind(
                Kind::Tyrosine,
                &[("T0", 1.0), ("T1_TYR", 5.0), ("T2", 3.0)],
                with_ref,
            ),
        ])
    }

    fn rec(row: usize, window: &str) -> SiteRecord {
        SiteRecord {
            input_row: row,
            site_id: None,
            uniprot: None,
            residue: None,
            position: None,
            ptm: None,
            window: Some(window.into()),
            status: SiteStatus::Used,
        }
    }

    fn unused(row: usize) -> SiteRecord {
        SiteRecord {
            window: None,
            status: SiteStatus::Unused {
                reason: "no_sequence",
                detail: "x".into(),
            },
            ..rec(row, "")
        }
    }

    fn table(records: Vec<SiteRecord>) -> SiteTable {
        let used = records.iter().filter(|r| r.status.is_used()).count();
        let n = records.len();
        SiteTable {
            report: SiteReport {
                input_rows: n,
                used,
                unused: if n > used {
                    vec![("no_sequence".into(), n - used)]
                } else {
                    Vec::new()
                },
                shape: Shape::Window,
                ptm_assumed: false,
            },
            records,
            source_sha256: String::new(),
        }
    }

    const S_A: &str = "_______SA______"; // Ser with A at +1
    const Y_A: &str = "_______YA______";

    fn run(sites: &SiteTable, o: &Options) -> (Links, ScoreStats) {
        score(&fake(true), sites, o, &ScoreControl::default()).unwrap()
    }

    #[test]
    fn hand_checked_ranking_on_the_fake_library() {
        // Scores [1,2,3,2,-1]; percentile = count(ref <= s)/10*100 = [40,50,60,50,20].
        let t = table(vec![rec(1, S_A)]);
        let (l, st) = run(&t, &Options::default());
        // rank order: A2 (60), A1 (50, matrix order before A3), A3, A0 (40), A4 (20)
        assert_eq!(l.kinase, vec![2, 1, 3, 0, 4]);
        assert_eq!(l.log2_score, vec![3.0, 2.0, 2.0, 1.0, -1.0]);
        assert_eq!(l.percentile, vec![60.0, 50.0, 50.0, 40.0, 20.0]);
        assert_eq!(l.rank_percentile, vec![1, 2, 2, 4, 5]);
        assert_eq!(l.rank_score, vec![1, 2, 2, 4, 5]);
        assert_eq!(l.site, vec![0; 5]);
        assert_eq!(l.kinases[2].enzyme_id, "P00002");
        assert_eq!(l.kinases[2].matrix, "A2");
        assert_eq!(l.kinases[2].kind, Kind::SerThr);
        assert_eq!((st.links_evaluated, st.links_kept), (5, 5));
    }

    #[test]
    fn min_percentile_keeps_equal_values() {
        let t = table(vec![rec(1, S_A)]);
        let o = Options {
            min_percentile: Some(50.0),
            ..Options::default()
        };
        let (l, st) = run(&t, &o);
        assert_eq!(l.kinase, vec![2, 1, 3], "50.0 is kept: >= semantics");
        assert_eq!(st.dropped_min_percentile, 2);
        let o = Options {
            min_percentile: Some(50.01),
            ..Options::default()
        };
        let (l, st) = run(&t, &o);
        assert_eq!(l.kinase, vec![2]);
        assert_eq!(st.dropped_min_percentile, 4);
    }

    #[test]
    fn top_k_breaks_ties_by_score_then_matrix_order() {
        let t = table(vec![rec(1, S_A)]);
        let o = Options {
            top_k: Some(2),
            ..Options::default()
        };
        let (l, st) = run(&t, &o);
        assert_eq!(
            l.kinase,
            vec![2, 1],
            "A1 and A3 tie on percentile and score: matrix order"
        );
        assert_eq!(st.dropped_top_k, 3);
        let o = Options {
            top_k: Some(10),
            min_percentile: Some(45.0),
            ..Options::default()
        };
        let (l, st) = run(&t, &o);
        assert_eq!(l.kinase, vec![2, 1, 3]);
        assert_eq!((st.dropped_min_percentile, st.dropped_top_k), (2, 0));
    }

    #[test]
    fn tyrosine_ranks_are_over_canonical_kinases_by_default() {
        let t = table(vec![rec(1, Y_A)]);
        let (l, _) = run(&t, &Options::default());
        // T0 (1.0), T2 (3.0) only; T1_TYR is non-canonical.
        assert_eq!(l.kinase, vec![7, 5]);
        assert_eq!(l.kinases[7].kind, Kind::Tyrosine);
        assert_eq!(l.rank_score, vec![1, 2]);
        let o = Options {
            include_noncanonical: true,
            ..Options::default()
        };
        let (l, _) = run(&t, &o);
        assert_eq!(l.kinase, vec![6, 7, 5]);
        assert_eq!(l.rank_score, vec![1, 2, 3]);
    }

    #[test]
    fn encode_failure_is_not_also_a_zero_link_site() {
        // A used row whose window cannot be encoded (the table pre-checks it, so this is defensive): counted once,
        // as an encode failure, not again as a site with zero links.
        let t = table(vec![rec(1, S_A), rec(2, "not a window"), rec(3, Y_A)]);
        let (l, st) = run(&t, &Options::default());
        assert_eq!(st.sites_encode_failed, 1);
        assert_eq!(
            st.sites_zero_links, 0,
            "the encode failure is not a zero-link site"
        );
        assert_eq!(
            st.sites_used,
            st.sites_scored_serthr + st.sites_scored_tyr + st.sites_encode_failed
        );
        assert_eq!(st.links_per_site, vec![5, 0, 2]);
        assert_eq!(l.len(), 7);
        // with a threshold nothing passes: the two scored sites are zero-link sites, the failure still is not
        let o = Options {
            min_percentile: Some(100.0),
            ..Options::default()
        };
        let (_, st) = run(&t, &o);
        assert_eq!((st.sites_encode_failed, st.sites_zero_links), (1, 2));
    }

    #[test]
    fn nan_percentile_under_min_percentile_has_its_own_count() {
        let c = Cache::from_kinds_for_tests(vec![fake_kind(
            Kind::SerThr,
            &[("A0", f64::NAN), ("A1", 2.0), ("A2", 3.0)],
            true,
        )]);
        let t = table(vec![rec(1, S_A)]);
        // no threshold: the NaN link is kept as NaN (missing is not zero), last in rank order
        let (l, st) = score(&c, &t, &Options::default(), &ScoreControl::default()).unwrap();
        assert_eq!(l.kinase, vec![2, 1, 0]);
        assert!(l.percentile[2].is_nan() && l.log2_score[2].is_nan());
        assert_eq!(st.dropped_no_percentile, 0);
        // threshold: it cannot pass, and is counted under its own reason, not as "below threshold"
        let o = Options {
            min_percentile: Some(0.0),
            ..Options::default()
        };
        let (l, st) = score(&c, &t, &o, &ScoreControl::default()).unwrap();
        assert_eq!(l.kinase, vec![2, 1]);
        assert_eq!(
            (st.dropped_min_percentile, st.dropped_no_percentile),
            (0, 1)
        );
        assert_eq!(
            st.links_evaluated,
            st.links_kept + st.dropped_min_percentile + st.dropped_no_percentile + st.dropped_top_k
        );
    }

    #[test]
    fn top_k_cut_inside_a_tie_group_keeps_the_earlier_matrix() {
        // Percentiles [40, 50, 60, 50, 20]: A1 and A3 tie on percentile and score. k = 2 cuts between them: the
        // one earlier in matrix order (A1) stays, and its rank column shows the tie (2) that the cut hides.
        let t = table(vec![rec(1, S_A)]);
        for k in [2usize, 1, 3] {
            let o = Options {
                top_k: Some(k),
                ..Options::default()
            };
            let (l, st) = run(&t, &o);
            assert_eq!(l.kinase, vec![2, 1, 3][..k].to_vec());
            assert_eq!(l.rank_percentile, vec![1, 2, 2][..k].to_vec());
            assert_eq!(st.dropped_top_k, (5 - k) as u64);
        }
    }

    #[test]
    fn collecting_every_link_is_guarded() {
        let t = table(vec![rec(1, S_A), rec(2, S_A)]); // 10 links
        let mut ctl = ScoreControl {
            max_collected_links: Some(9),
            ..ScoreControl::default()
        };
        let e = score(&fake(true), &t, &Options::default(), &ctl).unwrap_err();
        assert_eq!(e, ScoreError::TooManyLinks { limit: 9 });
        assert!(e.to_string().contains("score_stream"), "{e}");
        ctl.max_collected_links = Some(10);
        assert_eq!(
            score(&fake(true), &t, &Options::default(), &ctl)
                .unwrap()
                .0
                .len(),
            10
        );
        // the limit applies across chunks, and top_k keeps a run under it
        ctl.max_collected_links = Some(9);
        ctl.chunk_sites = 1;
        assert!(score(&fake(true), &t, &Options::default(), &ctl).is_err());
        let o = Options {
            top_k: Some(2),
            ..Options::default()
        };
        assert_eq!(score(&fake(true), &t, &o, &ctl).unwrap().0.len(), 4);
        // None: no limit
        ctl.max_collected_links = None;
        assert_eq!(
            score(&fake(true), &t, &Options::default(), &ctl)
                .unwrap()
                .0
                .len(),
            10
        );
        // score_stream has no limit at all
        let mut n = 0;
        ctl.max_collected_links = Some(1);
        score_stream(&fake(true), &t, &Options::default(), &ctl, |c| {
            n += c.len();
            Ok::<(), std::convert::Infallible>(())
        })
        .unwrap();
        assert_eq!(n, 10);
    }

    #[test]
    fn unused_and_empty_sites_are_counted() {
        let t = table(vec![rec(1, S_A), unused(2), rec(3, Y_A)]);
        let o = Options {
            min_percentile: Some(100.0),
            ..Options::default()
        };
        let (l, st) = run(&t, &o);
        assert!(l.is_empty());
        assert_eq!(st.sites_zero_links, 2);
        assert_eq!((st.sites_input, st.sites_used), (3, 2));
        assert_eq!(st.links_per_site, vec![0, 0, 0]);
        let (l, st) = run(&t, &Options::default());
        assert_eq!(st.links_per_site, vec![5, 0, 2]);
        assert_eq!(l.site[5..], [2, 2]);
        assert_eq!((st.sites_scored_serthr, st.sites_scored_tyr), (1, 1));
        assert_eq!(st.sites_zero_links, 0);
    }

    /// Seeded windows over the 20 residues and pad, centre S, T or Y.
    fn invented(n: usize, seed: u64) -> SiteTable {
        let alpha: Vec<char> = "ACDEFGHIKLMNPQRSTVWY_".chars().collect();
        let mut x = seed | 1;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let records = (0..n)
            .map(|i| {
                let mut w: Vec<char> = (0..15)
                    .map(|_| alpha[(next() % alpha.len() as u64) as usize])
                    .collect();
                w[7] = ['S', 'T', 'Y'][(next() % 3) as usize];
                if i % 97 == 13 {
                    return unused(i + 1);
                }
                rec(i + 1, &w.into_iter().collect::<String>())
            })
            .collect();
        table(records)
    }

    /// A library with varied matrices so that scores differ between sites.
    fn varied() -> Cache {
        let mk = |kind: Kind, n: usize| {
            let m: Vec<f64> = (0..POSITIONS.len() * 23 * n)
                .map(|i| ((i * 2654435761usize) % 1000) as f64 / 250.0 - 2.0)
                .collect();
            let names: Vec<KinaseMeta> =
                (0..n).map(|i| meta(&format!("V{i}"), "P0", "G")).collect();
            let fav = if kind == Kind::SerThr {
                (0..n).map(|i| (1.0 + i as f64, 0.5 + i as f64)).collect()
            } else {
                Vec::new()
            };
            let r: Vec<f64> = (0..400).map(|i| -8.0 + i as f64 * 0.04).collect();
            KindCache::from_parts_for_tests(kind, POSITIONS.to_vec(), names, m, fav)
                .with_reference_for_tests(vec![r; n])
        };
        Cache::from_kinds_for_tests(vec![mk(Kind::SerThr, 12), mk(Kind::Tyrosine, 6)])
    }

    fn pool(n: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    }

    #[test]
    fn independent_of_chunk_size_and_thread_count() {
        let t = invented(700, 42);
        let c = varied();
        let o = Options {
            min_percentile: Some(30.0),
            top_k: Some(4),
            ..Options::default()
        };
        let go = |chunk: usize, threads: usize| {
            pool(threads).install(|| {
                let ctl = ScoreControl {
                    chunk_sites: chunk,
                    ..ScoreControl::default()
                };
                score(&c, &t, &o, &ctl).unwrap()
            })
        };
        let (base, base_stats) = go(4096, 1);
        assert!(!base.is_empty());
        for (chunk, threads) in [(1, 8), (7, 8), (256, 3), (700, 8), (100_000, 1)] {
            let (l, st) = go(chunk, threads);
            assert_eq!(l, base, "chunk {chunk} threads {threads}");
            assert_eq!(st.links_per_site, base_stats.links_per_site);
            assert_eq!(st.links_kept, base_stats.links_kept);
            assert_eq!(st.dropped_top_k, base_stats.dropped_top_k);
        }
        // bit-identical floats
        let (l, _) = go(5, 8);
        assert!(
            l.log2_score
                .iter()
                .zip(&base.log2_score)
                .all(|(a, b)| a.to_bits() == b.to_bits())
        );
    }

    #[test]
    fn stats_identities_hold() {
        let t = invented(500, 7);
        let c = varied();
        for o in [
            Options::default(),
            Options {
                min_percentile: Some(60.0),
                ..Options::default()
            },
            Options {
                top_k: Some(3),
                min_percentile: Some(20.0),
                ..Options::default()
            },
        ] {
            let (l, st) = score(&c, &t, &o, &ScoreControl::default()).unwrap();
            assert_eq!(st.sites_input, t.records.len());
            assert_eq!(st.sites_used, t.report.used);
            assert_eq!(
                st.sites_used,
                st.sites_scored_serthr + st.sites_scored_tyr + st.sites_encode_failed
            );
            assert_eq!(
                st.links_evaluated,
                (st.sites_scored_serthr * 12 + st.sites_scored_tyr * 6) as u64
            );
            assert_eq!(
                st.links_evaluated,
                st.links_kept
                    + st.dropped_min_percentile
                    + st.dropped_no_percentile
                    + st.dropped_top_k
            );
            assert_eq!(st.links_kept, l.len() as u64);
            assert_eq!(
                st.links_per_site.iter().map(|&x| u64::from(x)).sum::<u64>(),
                st.links_kept
            );
            let zero = st.links_per_site.iter().filter(|&&x| x == 0).count()
                - (t.records.len() - st.sites_used);
            assert_eq!(st.sites_zero_links, zero);
        }
    }

    #[test]
    fn streaming_bounds_the_links_held() {
        // 10^5 invented sites against the fake library; only a chunk of links exists at a time.
        let t = invented(100_000, 99);
        let c = varied();
        let o = Options {
            top_k: Some(3),
            ..Options::default()
        };
        let ctl = ScoreControl {
            chunk_sites: 4096,
            ..ScoreControl::default()
        };
        let (mut max_chunk, mut total) = (0usize, 0usize);
        let start = std::time::Instant::now();
        let st = score_stream(&c, &t, &o, &ctl, |ch| {
            max_chunk = max_chunk.max(ch.len());
            total += ch.len();
            Ok::<(), std::convert::Infallible>(())
        })
        .unwrap();
        assert!(max_chunk <= 4096 * 3, "held {max_chunk} links at once");
        assert_eq!(total as u64, st.links_kept);
        assert!(
            st.links_evaluated >= 2 * st.links_kept,
            "6 or 12 candidates per site against at most 3 kept"
        );
        assert_eq!(st.chunks, st.sites_used.div_ceil(4096));
        assert!(
            start.elapsed() < std::time::Duration::from_secs(120),
            "took {:?}",
            start.elapsed()
        );
    }

    #[test]
    fn sink_error_stops_the_run() {
        let t = invented(50, 3);
        let c = varied();
        let r = score_stream(
            &c,
            &t,
            &Options::default(),
            &ScoreControl::default(),
            |_| Err(std::fmt::Error),
        );
        assert!(matches!(r, Err(StreamError::Sink(_))));
    }

    #[test]
    fn progress_reports_score_before_and_after_every_chunk() {
        use crate::progress::{ProgressUpdate, Stage};
        let t = table(vec![rec(1, S_A), rec(2, S_A), rec(3, Y_A), unused(4)]);
        let seen = std::sync::Mutex::new(Vec::new());
        let cb = |u: &ProgressUpdate| seen.lock().unwrap().push((u.stage, u.done, u.total));
        let ctl = ScoreControl {
            chunk_sites: 2,
            progress: &cb,
            ..ScoreControl::default()
        };
        score(&fake(true), &t, &Options::default(), &ctl).unwrap();
        assert_eq!(
            *seen.lock().unwrap(),
            vec![
                (Stage::Score, 0, Some(3)),
                (Stage::Score, 2, Some(3)),
                (Stage::Score, 3, Some(3)),
            ]
        );
    }

    #[test]
    fn bad_options_and_missing_data_are_errors() {
        let t = table(vec![rec(1, S_A)]);
        let ctl = ScoreControl::default();
        for o in [
            Options {
                top_k: Some(0),
                ..Options::default()
            },
            Options {
                min_percentile: Some(f64::NAN),
                ..Options::default()
            },
            Options {
                min_percentile: Some(101.0),
                ..Options::default()
            },
        ] {
            assert!(matches!(
                score(&fake(true), &t, &o, &ctl),
                Err(ScoreError::BadOptions(_))
            ));
        }
        let zero = ScoreControl {
            chunk_sites: 0,
            ..ctl
        };
        assert!(matches!(
            score(&fake(true), &t, &Options::default(), &zero),
            Err(ScoreError::BadOptions(_))
        ));
        assert!(matches!(
            score(&fake(false), &t, &Options::default(), &ctl),
            Err(ScoreError::Percentile(_))
        ));
        let only_st =
            Cache::from_kinds_for_tests(vec![fake_kind(Kind::SerThr, &[("A0", 1.0)], true)]);
        let ty = table(vec![rec(1, Y_A)]);
        assert!(matches!(
            score(&only_st, &ty, &Options::default(), &ctl),
            Err(ScoreError::MissingKind(Kind::Tyrosine))
        ));
    }

    #[test]
    fn without_parity_nothing_is_rounded() {
        let t = table(vec![rec(1, S_A)]);
        let o = Options {
            parity: false,
            ..Options::default()
        };
        let (l, _) = run(&t, &o);
        assert_eq!(l.percentile[0], 60.0);
        assert_eq!(l.len(), 5);
    }

    #[test]
    fn accessors_report_missing_as_none() {
        let t = table(vec![rec(1, S_A)]);
        let (l, _) = run(&t, &Options::default());
        assert_eq!(l.enzyme_id(0), Some("P00002"));
        assert_eq!(l.gene(0), Some("G2"));
        assert_eq!(l.kin_type(0), "ser_thr");
        assert_eq!(l.site_id(&t, 0), None);
    }
}
