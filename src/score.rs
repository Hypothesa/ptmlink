//! Motif scoring: the log2 score of every (site, kinase) pair, by gather-sum.
//!
//! # Definition
//!
//! For a window `w` (15 codes, positions -7..=7, see [`crate::window`]) and kinase `k` of a [`KindCache`],
//!
//! ```text
//! score[k] = log2(favorability[k][s or t])        (Ser/Thr only; none for Tyr)
//!          + sum over positions p of the cache, in ascending order of p, of  M[p][residue_p][k]
//! ```
//!
//! where the acceptor at the centre (`s`, `t` or `y`) selects the favorability and adds no matrix term (the
//! matrices have no position 0), and a position holding padding or [`OTHER`] contributes exactly 0. This is the
//! same value as the one-hot product of the flattened window and the flattened matrix, plus the favorability term.
//!
//! # Order of summation
//!
//! Floating-point addition is not associative, so the order is part of the definition: [`SUMMATION_ORDER`]. The
//! accumulator starts at the favorability term (or 0.0) and positions are added in ascending order of their
//! Kinase Library position number. Each site is summed by one thread in that fixed order, so the result is
//! bit-identical for any number of threads and any chunking.
//!
//! The order is fixed for determinism, **not for parity**. Measured on 2026-12-21: with the positions added in
//! reverse order the parity gate still reports 0 mismatches (7 495 925 comparisons of the scorer, 9 250 225 through
//! `links::score`), because the sums of terms of about three decimals, rounded to four, never fall within rounding
//! error of a rounding boundary in the cells compared. The gate therefore does not confirm that the order equals
//! the package's to the last bit, and this crate does not claim it. A unit test
//! (`summation_order_is_pinned_to_ascending_positions`) holds the documented order.

use crate::data::Kind;
use crate::data::cache::KindCache;
use crate::window::{FLANK, OTHER, PAD, Window, slot_of_position};
use rayon::prelude::*;

pub use crate::links::{
    KinaseRef, Links, LinksChunk, ScoreControl, ScoreStats, StreamError, score, score_stream,
};

/// The documented order in which terms are added for one site.
pub const SUMMATION_ORDER: &str =
    "favorability term first (Ser/Thr), then matrix positions in ascending position number";

/// Sites per parallel work unit.
const CHUNK_SITES: usize = 256;

/// Options of [`score_windows`] and of the percentile step ([`crate::percentile`]). New fields may be added;
/// construct with `Options::default()` and set fields.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Options {
    /// Reproduce the package's rounding (default on, spec 5.1): the log2 score is rounded to
    /// [`Options::score_decimals`] before it is looked up in the reference and before it is ranked, and the
    /// percentile is rounded to [`Options::percentile_decimals`] before it is ranked. The scorer itself returns
    /// unrounded `f64`; rounding is applied by [`crate::percentile`]. Off: nothing is rounded.
    pub parity: bool,
    /// Decimals of the log2 score in parity mode (4, the default of `Substrate.score`, see
    /// [`crate::percentile`]).
    pub score_decimals: u32,
    /// Decimals of the percentile in parity mode (2, the default of `Substrate.percentile`).
    pub percentile_decimals: u32,
    /// Keep a link only when its percentile is **greater than or equal to** this value (0 to 100; the percentile
    /// compared is the one reported, i.e. rounded in parity mode). `None`: no threshold. Links below it are
    /// counted in [`crate::links::ScoreStats::dropped_min_percentile`].
    pub min_percentile: Option<f64>,
    /// Keep at most this many links per site, the best by percentile (descending), then log2 score (descending),
    /// then matrix order (ascending); applied after `min_percentile`. `None`: no limit. Must be at least 1.
    pub top_k: Option<usize>,
    /// Also score the non-canonical tyrosine matrices (the package's `non_canonical=True`). Off by default as in
    /// the package; ranks are taken over the kinases scored (see `docs/method.md`).
    pub include_noncanonical: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            parity: true,
            score_decimals: 4,
            percentile_decimals: 2,
            min_percentile: None,
            top_k: None,
            include_noncanonical: false,
        }
    }
}

/// Why a batch cannot be scored.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum ScoreError {
    /// The centre of window `site` is not an acceptor of the cache's family.
    #[error("window {site}: centre is not an acceptor of {expected:?} kinases")]
    WrongKind {
        /// Index in the batch.
        site: usize,
        /// The family of the cache.
        expected: Kind,
    },
    /// A Ser/Thr cache without favorability, or a cache position outside -7..=7.
    #[error("cache cannot score windows: {0}")]
    BadCache(String),
    /// Percentiles could not be computed (the cache has no reference scores, or does not match).
    #[error(transparent)]
    Percentile(#[from] crate::percentile::PercentileError),
    /// The cache has no data for a family that the sites need.
    #[error("the cache has no {0:?} data but the sites need it")]
    MissingKind(Kind),
    /// An option has a value that cannot be used.
    #[error("bad option: {0}")]
    BadOptions(String),
    /// [`crate::links::score`] would hold more links than `ScoreControl::max_collected_links`.
    #[error(
        "more than {limit} links to collect; use score_stream (write chunk by chunk), or set top_k or min_percentile"
    )]
    TooManyLinks {
        /// The limit that was reached.
        limit: usize,
    },
}

/// Scores of a batch: site-major, kinase-contiguous, `f64` log2 scores.
#[derive(Debug, Clone, PartialEq)]
pub struct ScoreMatrix {
    n_kinases: usize,
    data: Vec<f64>,
}

impl ScoreMatrix {
    /// Wrap site-major data; `data.len()` must be a multiple of `n_kinases`.
    pub(crate) fn from_parts(n_kinases: usize, data: Vec<f64>) -> Self {
        assert!(
            n_kinases == 0 && data.is_empty() || data.len() % n_kinases.max(1) == 0,
            "score matrix of {} values is not a whole number of rows of {n_kinases}",
            data.len()
        );
        ScoreMatrix { n_kinases, data }
    }
    /// Number of sites (rows).
    pub fn n_sites(&self) -> usize {
        self.data.len().checked_div(self.n_kinases).unwrap_or(0)
    }
    /// Number of kinases (columns), in the cache's kinase order.
    pub fn n_kinases(&self) -> usize {
        self.n_kinases
    }
    /// All scores, `site * n_kinases + k`.
    pub fn data(&self) -> &[f64] {
        &self.data
    }
    /// The scores of site `i` for every kinase, or `None` past the end.
    pub fn row(&self, i: usize) -> Option<&[f64]> {
        self.data.get(i * self.n_kinases..(i + 1) * self.n_kinases)
    }
    /// A new matrix with only the kinase columns `columns`, in that order (for example the canonical kinases, so
    /// that ranks are taken over the same set as the package's default). Every index must be below
    /// [`ScoreMatrix::n_kinases`]; an index past the end panics.
    pub fn select_columns(&self, columns: &[usize]) -> ScoreMatrix {
        let n = self.n_sites();
        let mut data = Vec::with_capacity(n * columns.len());
        for i in 0..n {
            let row = &self.data[i * self.n_kinases..(i + 1) * self.n_kinases];
            data.extend(columns.iter().map(|&c| row[c]));
        }
        ScoreMatrix {
            n_kinases: columns.len(),
            data,
        }
    }
}

/// Score every window against every kinase of `cache`. Output order is the order of `windows`.
///
/// Every window's centre must be an acceptor of `cache.kind()` (S/T for Ser/Thr, Y for Tyr); otherwise the whole
/// call fails with [`ScoreError::WrongKind`] naming the first such window (nothing is dropped silently; the caller
/// groups sites by [`crate::window::Acceptor::kind`]).
pub fn score_windows(
    cache: &KindCache,
    windows: &[Window],
    options: &Options,
) -> Result<ScoreMatrix, ScoreError> {
    let _ = options;
    let n = cache.kinases().len();
    // Positions in ascending order, with their window slot; fixed once, so every site is summed in the same order.
    let mut order: Vec<(usize, usize)> = Vec::with_capacity(cache.positions().len());
    for (pi, &p) in cache.positions().iter().enumerate() {
        let slot = slot_of_position(p)
            .ok_or_else(|| ScoreError::BadCache(format!("position {p} is outside -7..=7")))?;
        order.push((pi, slot));
    }
    order.sort_by_key(|&(pi, _)| cache.positions()[pi]);
    // log2 favorability per kinase for s and t, computed once.
    let serthr = cache.kind() == Kind::SerThr;
    let (log_s, log_t): (Vec<f64>, Vec<f64>) = if serthr {
        if cache.favorability().len() != n {
            return Err(ScoreError::BadCache(format!(
                "Ser/Thr cache has {} favorability entries for {n} kinases",
                cache.favorability().len()
            )));
        }
        cache
            .favorability()
            .iter()
            .map(|&(s, t)| (s.log2(), t.log2()))
            .unzip()
    } else {
        (Vec::new(), Vec::new())
    };
    // Acceptor check first, so an error is deterministic (first offending site) whatever the thread count.
    let expected = cache.kind();
    for (site, w) in windows.iter().enumerate() {
        let ok = matches!((w[FLANK], serthr), (20 | 21, true) | (22, false));
        if !ok {
            return Err(ScoreError::WrongKind { site, expected });
        }
    }
    let mut data = vec![0.0f64; windows.len() * n];
    if n > 0 {
        data.par_chunks_mut(CHUNK_SITES * n)
            .zip(windows.par_chunks(CHUNK_SITES))
            .for_each(|(out, wins)| {
                for (acc, w) in out.chunks_exact_mut(n).zip(wins) {
                    if serthr {
                        acc.copy_from_slice(if w[FLANK] == 20 { &log_s } else { &log_t });
                    }
                    for &(pi, slot) in &order {
                        let code = w[slot];
                        if code == PAD || code == OTHER {
                            continue;
                        }
                        if let Some(row) = cache.row(pi, code as usize) {
                            for (a, v) in acc.iter_mut().zip(row) {
                                *a += v;
                            }
                        }
                    }
                }
            });
    }
    Ok(ScoreMatrix { n_kinases: n, data })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cache::KinaseMeta;
    use proptest::prelude::*;

    fn meta(i: usize) -> KinaseMeta {
        KinaseMeta {
            matrix_name: format!("K{i}"),
            kinase: format!("K{i}"),
            gene_name: String::new(),
            uniprot_id: String::new(),
            family: String::new(),
            subtype: String::new(),
            uniprot_entry_name: String::new(),
            pdb_id: None,
            kl_library: String::new(),
            dual_specificity: false,
            display_name: String::new(),
        }
    }

    const POSITIONS_ST: [i32; 9] = [-5, -4, -3, -2, -1, 1, 2, 3, 4];

    fn make(kind: Kind, n_kin: usize, matrix: Vec<f64>, fav: Vec<(f64, f64)>) -> KindCache {
        KindCache::from_parts_for_tests(
            kind,
            POSITIONS_ST.to_vec(),
            (0..n_kin).map(meta).collect(),
            matrix,
            fav,
        )
    }

    /// One-hot reference: flatten the window to a 0/1 vector over (position, residue) and take the dot product with
    /// the matrix column of each kinase; then the favorability term.
    fn naive(cache: &KindCache, w: &Window) -> Vec<f64> {
        let n = cache.kinases().len();
        let mut out = vec![0.0; n];
        let mut onehot = vec![0.0; cache.positions().len() * 23];
        for (pi, &p) in cache.positions().iter().enumerate() {
            let code = w[slot_of_position(p).unwrap()];
            if (code as usize) < 23 {
                onehot[pi * 23 + code as usize] = 1.0;
            }
        }
        for (k, o) in out.iter_mut().enumerate() {
            for (cell, &h) in onehot.iter().enumerate() {
                *o += h * cache.matrix()[cell * n + k];
            }
        }
        if cache.kind() == Kind::SerThr {
            for (k, o) in out.iter_mut().enumerate() {
                let (s, t) = cache.favorability()[k];
                *o += if w[FLANK] == 20 { s } else { t }.log2();
            }
        }
        out
    }

    #[test]
    fn select_columns_keeps_the_requested_columns_in_order() {
        let m = ScoreMatrix::from_parts(4, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
        let sub = m.select_columns(&[3, 1]);
        assert_eq!(sub.n_kinases(), 2);
        assert_eq!(sub.n_sites(), 2);
        assert_eq!(sub.data(), &[4.0, 2.0, 8.0, 6.0]);
        let none = m.select_columns(&[]);
        assert_eq!((none.n_kinases(), none.n_sites()), (0, 0));
    }

    #[test]
    fn hand_computed_two_kinases() {
        // Matrix: every cell 0 except position 1 / residue 'A'(0): [1.5, -2.0], and position -1 / 'C'(1): [0.25, 0.5].
        let n = 2;
        let mut m = vec![0.0; 9 * 23 * n];
        let cell = |pi: usize, r: usize| (pi * 23 + r) * n;
        m[cell(5, 0)] = 1.5;
        m[cell(5, 0) + 1] = -2.0;
        m[cell(4, 1)] = 0.25;
        m[cell(4, 1) + 1] = 0.5;
        let c = make(Kind::SerThr, n, m, vec![(2.0, 4.0), (8.0, 0.5)]);
        let mut w: Window = [PAD; 15];
        w[FLANK] = 20; // s
        w[FLANK + 1] = 0; // A at +1
        w[FLANK - 1] = 1; // C at -1
        let s = score_windows(&c, &[w], &Options::default()).unwrap();
        assert_eq!(s.row(0).unwrap(), &[1.0 + 1.5 + 0.25, 3.0 - 2.0 + 0.5]);
        w[FLANK] = 21; // t
        let s = score_windows(&c, &[w], &Options::default()).unwrap();
        assert_eq!(s.row(0).unwrap(), &[2.0 + 1.75, -1.0 - 1.5]);
        // OTHER contributes nothing, like PAD.
        w[FLANK + 1] = OTHER;
        let s = score_windows(&c, &[w], &Options::default()).unwrap();
        assert_eq!(s.row(0).unwrap(), &[2.0 + 0.25, -1.0 + 0.5]);
    }

    #[test]
    fn summation_order_is_pinned_to_ascending_positions() {
        // 2^53 + 1 is not representable: adding in the documented ascending order gives (2^53 + 1) - 2^53 = 0 after
        // rounding, the reverse order gives 1. A different order therefore changes the last bit and this test.
        // The parity gate cannot see such a change after 4-decimal rounding (docs/method.md), so this test holds it.
        let big = 9_007_199_254_740_992.0_f64; // 2^53
        let mut m = vec![0.0; 9 * 23];
        m[0] = big; // position -5, residue code 0
        m[23] = 1.0; // position -4
        m[2 * 23] = -big; // position -3
        let c = make(Kind::Tyrosine, 1, m, Vec::new());
        let mut w: Window = [PAD; 15];
        w[FLANK] = 22;
        for p in [-5, -4, -3] {
            w[slot_of_position(p).unwrap()] = 0;
        }
        let s = score_windows(&c, &[w], &Options::default()).unwrap();
        assert_eq!(s.data(), &[0.0], "{SUMMATION_ORDER}");
        let reversed = ((0.0 + -big) + 1.0) + big;
        assert_eq!(reversed, 1.0, "the test values do make the order matter");
    }

    #[test]
    fn tyrosine_has_no_favorability_term() {
        let n = 1;
        let mut m = vec![0.0; 9 * 23];
        m[(5 * 23 + 3) * n] = 0.75;
        let c = make(Kind::Tyrosine, n, m, Vec::new());
        let mut w: Window = [PAD; 15];
        w[FLANK] = 22;
        w[FLANK + 1] = 3;
        let s = score_windows(&c, &[w], &Options::default()).unwrap();
        assert_eq!(s.data(), &[0.75]);
    }

    #[test]
    fn wrong_kind_is_an_error_naming_the_site() {
        let c = make(Kind::Tyrosine, 1, vec![0.0; 9 * 23], Vec::new());
        let mut ok: Window = [PAD; 15];
        ok[FLANK] = 22;
        let mut bad = ok;
        bad[FLANK] = 20;
        let e = score_windows(&c, &[ok, bad], &Options::default()).unwrap_err();
        assert_eq!(
            e,
            ScoreError::WrongKind {
                site: 1,
                expected: Kind::Tyrosine
            }
        );
    }

    #[test]
    fn empty_batch_and_serthr_without_favorability() {
        let c = make(Kind::SerThr, 2, vec![0.0; 9 * 23 * 2], vec![(1.0, 1.0); 2]);
        let s = score_windows(&c, &[], &Options::default()).unwrap();
        assert_eq!((s.n_sites(), s.n_kinases(), s.data().len()), (0, 2, 0));
        let c = make(Kind::SerThr, 2, vec![0.0; 9 * 23 * 2], Vec::new());
        let mut w: Window = [PAD; 15];
        w[FLANK] = 20;
        assert!(matches!(
            score_windows(&c, &[w], &Options::default()),
            Err(ScoreError::BadCache(_))
        ));
    }

    fn pool(n: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    }

    #[test]
    fn bit_identical_for_any_thread_count() {
        let n = 7;
        let m: Vec<f64> = (0..9 * 23 * n)
            .map(|i| ((i * 2654435761usize) % 1000) as f64 / 137.0 - 3.0)
            .collect();
        let fav = (0..n).map(|i| (1.0 + i as f64, 0.3 + i as f64)).collect();
        let c = make(Kind::SerThr, n, m, fav);
        let windows: Vec<Window> = (0..2000usize)
            .map(|s| {
                let mut w = [0u8; 15];
                for (j, x) in w.iter_mut().enumerate() {
                    *x = ((s * 31 + j * 17 + s * j) % 25) as u8;
                }
                w[FLANK] = 20 + (s % 2) as u8;
                w
            })
            .collect();
        let a = pool(1)
            .install(|| score_windows(&c, &windows, &Options::default()))
            .unwrap();
        let b = pool(8)
            .install(|| score_windows(&c, &windows, &Options::default()))
            .unwrap();
        assert!(
            a.data()
                .iter()
                .zip(b.data())
                .all(|(x, y)| x.to_bits() == y.to_bits())
        );
        // and the scorer agrees with the naive product on a sample, in site order
        for i in [0usize, 1, 255, 256, 1999] {
            let r = naive(&c, &windows[i]);
            for (x, y) in a.row(i).unwrap().iter().zip(&r) {
                assert!((x - y).abs() < 1e-9);
            }
        }
    }

    proptest! {
        #[test]
        fn matches_one_hot_reference(
            n in 1usize..6,
            cells in prop::collection::vec(-4.0f64..4.0, 9 * 23 * 5),
            fav in prop::collection::vec((0.05f64..6.0, 0.05f64..6.0), 5),
            wins in prop::collection::vec((prop::collection::vec(0u8..25, 15), 20u8..22), 1..40),
            tyr in any::<bool>(),
        ) {
            let m = cells[..9 * 23 * n].to_vec();
            let kind = if tyr { Kind::Tyrosine } else { Kind::SerThr };
            let f = if tyr { Vec::new() } else { fav[..n].to_vec() };
            let c = make(kind, n, m, f);
            let windows: Vec<Window> = wins.iter().map(|(v, ctr)| {
                let mut w: Window = [0; 15];
                w.copy_from_slice(v);
                w[FLANK] = if tyr { 22 } else { *ctr };
                w
            }).collect();
            let got = score_windows(&c, &windows, &Options::default()).unwrap();
            prop_assert_eq!(got.n_sites(), windows.len());
            for (i, w) in windows.iter().enumerate() {
                let want = naive(&c, w);
                for (x, y) in got.row(i).unwrap().iter().zip(&want) {
                    prop_assert!((x - y).abs() < 1e-9, "site {} {} vs {}", i, x, y);
                }
            }
        }
    }
}
