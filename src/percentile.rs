//! Percentiles and ranks of motif scores, with the rounding of `kinase-library==1.8.0` ("parity mode").
//!
//! # What was read, and which rule came from where (2026-12-21)
//!
//! Target: the **batch route** of `kinase-library==1.8.0`, `PhosphoProteomics.score` / `.percentile` / `.rank`
//! (owner decision of 2026-12-21; ptmweave, the intended caller, uses it). Source: the installed package, read
//! only, rules restated here in our own words (hard rules 2 and 3), confirmed by the parity gate.
//!
//! * `objects/phosphoproteomics.py`, `score` (default `round_digits=3`; the docstring says 4): the matrix sum is
//!   rounded to 3 decimals, then (Ser/Thr) `log2(favorability)` is added, then the result is rounded to 3 decimals
//!   again. The pre-rounding is done by the scorer ([`crate::score`]); this module rounds the full score.
//! * same file, `percentile` (default `round_digits=2`): `np.searchsorted(sorted_reference, score, side="right")`,
//!   i.e. the count of `reference <= score`, divided by the reference length, times 100, rounded to 2 decimals.
//!   The reference is the stored scored phosphoproteome column of the kinase, which holds 3-decimal scores.
//! * same file, `rank`: `rank(method="min", ascending=False)` on the rounded score or on the rounded percentile,
//!   over the kinases of the family passed (the package default is every canonical kinase): **rank = 1 + number of
//!   kinases with a strictly greater rounded value; ties share the lowest rank**.
//! * Numeric rounding is numpy's `round`: `rint(x * 10^d) / 10^d` with halves to even on the scaled binary value.
//!   Checked on 2 300 000 values (1 500 of them near-half cases) at 3 and 2 decimals against `numpy.round`: all
//!   bit-identical to [`round_half_even`] below.
//!
//! The per-site route (`Substrate.score` / `.percentile`, one 4-decimal rounding of the full sum) is **not** the
//! target; it differs from the batch route and from the stored reference file (see `docs/method.md`).
//!
//! # Reference comparison
//!
//! The reference columns are stored sorted ascending; the count of `reference <= score` is
//! `partition_point(|r| r <= score)`. The package compares `f64` values and so do we. The reference values are
//! exactly `k / 1e3` and are held by the cache as scaled integers of `score x 1e4` when that is exact (a 3-decimal
//! value is a subset of the 4-decimal grid, so it is: the cache format is unchanged), and a rounded score is
//! `rint(x * 1e3) / 1e3`, so for equal `k` the two `f64` values are identical.
//!
//! # Without parity
//!
//! Nothing is rounded: the unrounded score is looked up in the reference (which holds 3-decimal values) and the
//! percentile is `count / n * 100` unrounded. [`ScoringMode::description`] is the text for the manifest.
//!
//! # Not implemented
//!
//! `Kinase.score` / `Kinase.percentile` (`objects/core.py`) re-score the reference with `round_digits` 2, a third
//! convention. Ranks of NaN values (package: error in `astype(int)`) are given rank 0 here; scores are never NaN
//! for a valid cache.

use crate::data::cache::KindCache;
use crate::score::{Options, ScoreMatrix};
use rayon::prelude::*;

/// How scores and percentiles were rounded, for the manifest.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoringMode {
    /// The package's rounding: score to `score_decimals`, percentile to `percentile_decimals`.
    Parity {
        /// Decimals of the log2 score.
        score_decimals: u32,
        /// Decimals of the percentile.
        percentile_decimals: u32,
    },
    /// Nothing rounded.
    Exact,
}

/// The version of `kinase-library` the parity gate is run against (spec section 9).
pub const PARITY_TARGET_VERSION: &str = "1.8.0";

/// Known limits of the scoring, recorded as `options.known_limits` in every manifest and checked by `ptmlink check`.
pub const KNOWN_LIMITS: [&str; 3] = [
    "the parity target is the package's batch route (PhosphoProteomics.score/.percentile), not its per-site route (Substrate.score), which rounds once to 4 decimals and gives different values; see docs/method.md",
    "cells half-way at the third decimal (about one in ten) can differ by 0.001 from the package, which is itself not stable there: ptmlink equals one evaluation of the package in about 98.8 percent of them; see docs/method.md, Half-way cells",
    "windows of odd length other than 15 are refused as window_length; cut windows from sequences instead",
];

/// True only when `options` ask for parity and the library version is known and is [`PARITY_TARGET_VERSION`]. A copy
/// whose version cannot be read (`None`) never claims parity.
pub fn parity_library_verified(options: &Options, library_version: Option<&str>) -> bool {
    options.parity && library_version == Some(PARITY_TARGET_VERSION)
}

impl ScoringMode {
    /// The mode selected by `options`.
    pub fn from_options(options: &Options) -> Self {
        if options.parity {
            ScoringMode::Parity {
                score_decimals: options.score_decimals,
                percentile_decimals: options.percentile_decimals,
            }
        } else {
            ScoringMode::Exact
        }
    }

    /// One line for the manifest.
    pub fn description(&self) -> String {
        match self {
            ScoringMode::Parity {
                score_decimals,
                percentile_decimals,
            } => format!(
                "parity target: kinase-library {PARITY_TARGET_VERSION}, batch route (PhosphoProteomics.score/.percentile): \
                 round(round(dot, {score_decimals}) + log2(favorability), {score_decimals}) with halves to even; \
                 percentile = round(100 * count(reference <= score) / n, {percentile_decimals}); ranks by method=min on \
                 the rounded values; parity with that version is claimed only when options.parity_library_verified is true"
            ),
            ScoringMode::Exact => {
                "exact: log2 score and percentile not rounded; percentile = 100 * \
                 count(reference <= score) / n; ranks by method=min on the unrounded values"
                    .to_string()
            }
        }
    }
}

/// Why percentiles cannot be computed.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum PercentileError {
    /// The cache has no reference scores (built without feature `parquet`).
    #[error("the cache has no reference scores, so percentiles cannot be computed")]
    NoReference,
    /// The score matrix has a different number of kinases than the cache.
    #[error("score matrix has {got} kinases, the cache has {expected}")]
    KinaseMismatch {
        /// Columns of the score matrix.
        got: usize,
        /// Kinases of the cache.
        expected: usize,
    },
}

/// numpy's `round(x, decimals)`: `rint(x * 10^decimals) / 10^decimals`, halves to even on the scaled value.
pub fn round_half_even(x: f64, decimals: u32) -> f64 {
    round_scaled(x, 10f64.powi(decimals as i32))
}

/// [`round_half_even`] with the scale `10^decimals` already computed (hoisted out of loops).
#[inline]
fn round_scaled(x: f64, scale: f64) -> f64 {
    (x * scale).round_ties_even() / scale
}

/// Round a batch of scores as `options` says (parity: to `score_decimals`; otherwise a copy).
pub fn round_scores(scores: &ScoreMatrix, options: &Options) -> ScoreMatrix {
    let data = if options.parity {
        let scale = 10f64.powi(options.score_decimals as i32);
        scores
            .data()
            .iter()
            .map(|&x| round_scaled(x, scale))
            .collect()
    } else {
        scores.data().to_vec()
    };
    ScoreMatrix::from_parts(scores.n_kinases(), data)
}

/// Percentile of `score` within one kinase's sorted ascending `reference`, or `None` when the reference is empty
/// or `score` is NaN. In parity mode `score` is first rounded to `score_decimals` and the result to
/// `percentile_decimals`.
pub fn percentile_of(reference: &[f64], score: f64, options: &Options) -> Option<f64> {
    if reference.is_empty() || score.is_nan() {
        return None;
    }
    let s = if options.parity {
        round_half_even(score, options.score_decimals)
    } else {
        score
    };
    Some(percentile_at(reference, s, &Scales::of(options)))
}

/// The two rounding scales of parity mode, computed once per batch.
#[derive(Clone, Copy)]
struct Scales {
    /// `10^score_decimals` in parity mode.
    score: Option<f64>,
    /// `10^percentile_decimals` in parity mode.
    percentile: Option<f64>,
}

impl Scales {
    fn of(options: &Options) -> Self {
        Scales {
            score: options
                .parity
                .then(|| 10f64.powi(options.score_decimals as i32)),
            percentile: options
                .parity
                .then(|| 10f64.powi(options.percentile_decimals as i32)),
        }
    }
}

/// Percentile of an **already rounded** score (non-empty reference): the count of `reference <= s`, as a
/// percentage, rounded in parity mode. The single place where the lookup is defined.
#[inline]
fn percentile_at(reference: &[f64], s: f64, scales: &Scales) -> f64 {
    let count = reference.partition_point(|&r| r <= s);
    let p = count as f64 / reference.len() as f64 * 100.0;
    match scales.percentile {
        Some(scale) => round_scaled(p, scale),
        None => p,
    }
}

/// Sites per task of the percentile stage. The stage runs kinase by kinase inside a task (see
/// [`rounded_and_percentiles`]), so one reference column (about 700 KB for the real library) and a small block of
/// scores stay in cache while all the task's sites are looked up.
const PCT_TASK_SITES: usize = 64;

/// Round the scores of the kinase columns `cols` and take their percentiles, in one pass over `raw`.
///
/// Returns `(rounded scores, percentiles)`, both with `cols.len()` columns in the order of `cols`; the same values
/// as `round_scores(raw).select_columns(cols)` and `percentiles(raw).select_columns(cols)` (the percentile is taken
/// from the score rounded once, which is what both of those compute). Iterates kinase-major within a task of
/// [`PCT_TASK_SITES`] sites, so the reference column of a kinase is looked up for many sites in a row, and computes
/// nothing for the columns not in `cols`.
pub(crate) fn rounded_and_percentiles(
    cache: &KindCache,
    raw: &ScoreMatrix,
    options: &Options,
    cols: &[usize],
) -> Result<(ScoreMatrix, ScoreMatrix), PercentileError> {
    let n = raw.n_kinases();
    if n != cache.kinases().len() {
        return Err(PercentileError::KinaseMismatch {
            got: n,
            expected: cache.kinases().len(),
        });
    }
    if cache.reference_len() == 0 && n > 0 {
        return Err(PercentileError::NoReference);
    }
    let nc = cols.len();
    let refs: Vec<&[f64]> = cols
        .iter()
        .map(|&c| cache.reference(c).unwrap_or(&[]))
        .collect();
    let scales = Scales::of(options);
    let n_sites = raw.n_sites();
    let mut scores = vec![f64::NAN; n_sites * nc];
    let mut pct = vec![f64::NAN; n_sites * nc];
    if n > 0 && nc > 0 {
        scores
            .par_chunks_mut(PCT_TASK_SITES * nc)
            .zip(pct.par_chunks_mut(PCT_TASK_SITES * nc))
            .zip(raw.data().par_chunks(PCT_TASK_SITES * n))
            .for_each(|((so, po), rw)| {
                let m = rw.len() / n;
                for (j, (&c, reference)) in cols.iter().zip(&refs).enumerate() {
                    for r in 0..m {
                        let x = rw[r * n + c];
                        let s = match scales.score {
                            Some(scale) => round_scaled(x, scale),
                            None => x,
                        };
                        so[r * nc + j] = s;
                        // A NaN score has no percentile; a kinase without reference has none either (never 0).
                        if !s.is_nan() && !reference.is_empty() {
                            po[r * nc + j] = percentile_at(reference, s, &scales);
                        }
                    }
                }
            });
    }
    Ok((
        ScoreMatrix::from_parts(nc, scores),
        ScoreMatrix::from_parts(nc, pct),
    ))
}

/// Percentile of every (site, kinase) score against the cache's references. The output has the shape of `scores`;
/// in parity mode it is computed from the rounded scores and rounded to `percentile_decimals`.
pub fn percentiles(
    cache: &KindCache,
    scores: &ScoreMatrix,
    options: &Options,
) -> Result<ScoreMatrix, PercentileError> {
    let all: Vec<usize> = (0..scores.n_kinases()).collect();
    rounded_and_percentiles(cache, scores, options, &all).map(|(_, p)| p)
}

/// Ranks of a batch, site-major like [`ScoreMatrix`]; 1 is the highest value, `0` marks a NaN value.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RankMatrix {
    n_kinases: usize,
    data: Vec<u32>,
}

impl RankMatrix {
    /// Number of kinases (columns).
    pub fn n_kinases(&self) -> usize {
        self.n_kinases
    }
    /// All ranks, `site * n_kinases + k`.
    pub fn data(&self) -> &[u32] {
        &self.data
    }
    /// Ranks of site `i`, or `None` past the end.
    pub fn row(&self, i: usize) -> Option<&[u32]> {
        self.data.get(i * self.n_kinases..(i + 1) * self.n_kinases)
    }
}

/// Rows per parallel task of the rank stage.
const RANK_TASK_ROWS: usize = 64;

/// Rank within each row, `method='min'`, highest value is rank 1, ties share the lowest rank (1, 2, 2, 4).
///
/// One sort per row of `(value, column)` pairs, then one scan: the rank of a value is 1 + the number of values
/// strictly greater, which is the position of the first element of its tie run in the descending order. Rows are
/// done in parallel in tasks of 64 rows, each reusing one buffer.
pub fn rank_min_descending(values: &ScoreMatrix) -> RankMatrix {
    let n = values.n_kinases();
    let mut data = vec![0u32; values.data().len()];
    if n > 0 {
        data.par_chunks_mut(RANK_TASK_ROWS * n)
            .zip(values.data().par_chunks(RANK_TASK_ROWS * n))
            .for_each_init(
                || Vec::<(f64, u32)>::with_capacity(n),
                |buf, (out, vals)| {
                    for (o, row) in out.chunks_exact_mut(n).zip(vals.chunks_exact(n)) {
                        buf.clear();
                        // -0.0 and 0.0 are equal numerically (as in the package) but ordered by total_cmp: normalise.
                        buf.extend(
                            row.iter()
                                .enumerate()
                                .filter(|(_, x)| !x.is_nan())
                                .map(|(c, &x)| (if x == 0.0 { 0.0 } else { x }, c as u32)),
                        );
                        buf.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
                        let mut rank = 0u32;
                        for (i, &(v, c)) in buf.iter().enumerate() {
                            if i == 0 || v != buf[i - 1].0 {
                                rank = i as u32 + 1;
                            }
                            o[c as usize] = rank;
                        }
                        // NaN columns stay 0: the output was zero-initialised and only non-NaN columns are written.
                    }
                },
            );
    }
    RankMatrix { n_kinases: n, data }
}

/// Rank by percentile: pass the output of [`percentiles`] (already rounded in parity mode).
pub fn rank_percentile(percentiles: &ScoreMatrix) -> RankMatrix {
    rank_min_descending(percentiles)
}

/// Rank by score: pass [`round_scores`] output in parity mode (the package ranks the rounded score).
pub fn rank_score(scores: &ScoreMatrix) -> RankMatrix {
    rank_min_descending(scores)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::Kind;
    use crate::data::cache::KinaseMeta;
    use crate::score::{Options, ScoreMatrix};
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

    /// Invented cache: reference columns given directly, no matrix content needed.
    fn cache_with(reference: Vec<Vec<f64>>) -> KindCache {
        let n = reference.len();
        KindCache::from_parts_for_tests(
            Kind::Tyrosine,
            vec![1],
            (0..n).map(meta).collect(),
            vec![0.0; 23 * n],
            Vec::new(),
        )
        .with_reference_for_tests(reference)
    }

    fn exact() -> Options {
        Options {
            parity: false,
            ..Options::default()
        }
    }

    // Invented reference of 8 scores (a tie at 1.0 and one at 3.0).
    const REF: [f64; 8] = [-2.0, -1.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0];

    #[test]
    fn partition_hand_cases_boundary_below_above() {
        let p = Options::default();
        // below min: 0 of 8
        assert_eq!(percentile_of(&REF, -5.0, &p), Some(0.0));
        // equal to the minimum counts itself: 1/8
        assert_eq!(percentile_of(&REF, -2.0, &p), Some(12.5));
        // between reference values: -0.5 is above -2,-1 only: 2/8
        assert_eq!(percentile_of(&REF, -0.5, &p), Some(25.0));
        // boundary equal to a tied reference value counts both: 5/8
        assert_eq!(percentile_of(&REF, 1.0, &p), Some(62.5));
        // equal to the maximum: all 8
        assert_eq!(percentile_of(&REF, 3.0, &p), Some(100.0));
        // above max
        assert_eq!(percentile_of(&REF, 99.0, &p), Some(100.0));
    }

    #[test]
    fn empty_reference_and_nan_are_none() {
        assert_eq!(percentile_of(&[], 1.0, &Options::default()), None);
        assert_eq!(percentile_of(&REF, f64::NAN, &Options::default()), None);
    }

    #[test]
    fn parity_rounds_the_score_before_lookup() {
        // 0.99996 rounds to 1.000 (parity) and then equals the reference value 1.0: 5/8; unrounded it is below: 3/8.
        assert_eq!(
            percentile_of(&REF, 0.99996, &Options::default()),
            Some(62.5)
        );
        assert_eq!(percentile_of(&REF, 0.99996, &exact()), Some(37.5));
        // 1.00004 rounds down to 1.0 as well.
        assert_eq!(
            percentile_of(&REF, 1.00004, &Options::default()),
            Some(62.5)
        );
        assert_eq!(percentile_of(&REF, 1.00004, &exact()), Some(62.5));
    }

    #[test]
    fn parity_rounds_the_percentile_to_two_decimals() {
        // 1/3 of 300 reference values... use 7 reference values: 1/7*100 = 14.2857.. -> 14.29
        let r = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        assert_eq!(percentile_of(&r, 0.0, &Options::default()), Some(14.29));
        assert_eq!(percentile_of(&r, 0.0, &exact()), Some(1.0 / 7.0 * 100.0));
    }

    #[test]
    fn half_to_even_on_the_scaled_value() {
        // Exact binary halves at 0 decimals show the rule without float noise: 0.5 -> 0, 1.5 -> 2, 2.5 -> 2.
        assert_eq!(round_half_even(0.5, 0), 0.0);
        assert_eq!(round_half_even(1.5, 0), 2.0);
        assert_eq!(round_half_even(2.5, 0), 2.0);
        assert_eq!(round_half_even(-0.5, 0), 0.0);
        // 4 decimals, binary-exact halves of the 1e-4 grid do not exist, but 0.125 at 2 decimals does: 12.5 -> 12.
        assert_eq!(round_half_even(0.125, 2), 0.12);
        assert_eq!(round_half_even(0.375, 2), 0.38);
        // plain values
        assert_eq!(round_half_even(1.23456, 4), 1.2346);
        assert_eq!(round_half_even(-1.23454, 4), -1.2345);
    }

    /// Invented values, outputs of `numpy.round(x, 3)` computed once in a scratch environment. The values `m/16`
    /// are exact binary halves of the 1e-3 grid (`x * 1000` is `k + 0.5` exactly), so they show ties-to-even
    /// without float noise; the decimal values show that the rule works on the binary value, not on the decimal
    /// text (1.2345 is stored a little below the half, 1.2355 a little above).
    #[test]
    fn half_way_values_round_as_numpy_does_at_three_decimals() {
        let cases: [(f64, f64); 14] = [
            (0.0625, 0.062),
            (0.1875, 0.188),
            (0.3125, 0.312),
            (0.4375, 0.438),
            (0.5625, 0.562),
            (1.0625, 1.062),
            (0.0005, 0.0),
            (0.0015, 0.002),
            (0.0025, 0.002),
            (-0.0015, -0.002),
            (1.2345, 1.234),
            (1.2355, 1.236),
            (2.0005, 2.001),
            (-2.0625, -2.062),
        ];
        for (x, want) in cases {
            assert_eq!(round_half_even(x, 3), want, "round({x}, 3)");
        }
        // the sign of a rounded zero does not matter to a lookup or a rank
        assert_eq!(round_half_even(-0.0005, 3), 0.0);
    }

    #[test]
    fn rank_min_ties_share_the_lowest_rank() {
        let m = ScoreMatrix::from_parts(4, vec![2.0, 5.0, 5.0, 1.0, 1.0, 1.0, 1.0, 1.0]);
        let r = rank_score(&m);
        assert_eq!(r.row(0).unwrap(), &[3, 1, 1, 4]);
        assert_eq!(r.row(1).unwrap(), &[1, 1, 1, 1]);
        assert_eq!(r.row(2), None);
        let r = rank_percentile(&ScoreMatrix::from_parts(3, vec![10.0, 30.0, 20.0]));
        assert_eq!(r.data(), &[3, 1, 2]);
        let nan = rank_score(&ScoreMatrix::from_parts(2, vec![f64::NAN, 1.0]));
        assert_eq!(nan.data(), &[0, 1]);
    }

    #[test]
    fn ranks_follow_the_rounded_values() {
        // 1.00001 and 1.00004 tie after rounding to 3 decimals (both 1.0), so they share rank 1; unrounded they do not.
        let raw = ScoreMatrix::from_parts(3, vec![1.00001, 1.00004, 0.5]);
        let rounded = round_scores(&raw, &Options::default());
        assert_eq!(rounded.data(), &[1.0, 1.0, 0.5]);
        assert_eq!(rank_score(&rounded).data(), &[1, 1, 3]);
        let unrounded = round_scores(&raw, &exact());
        assert_eq!(unrounded.data(), raw.data());
        assert_eq!(rank_score(&unrounded).data(), &[2, 1, 3]);
    }

    #[test]
    fn matrix_percentiles_on_a_cache() {
        let c = cache_with(vec![
            REF.to_vec(),
            vec![0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0],
        ]);
        // two sites x two kinases
        let s = ScoreMatrix::from_parts(2, vec![1.0, 45.0, -9.0, 100.0]);
        let p = percentiles(&c, &s, &Options::default()).unwrap();
        assert_eq!(p.data(), &[62.5, 62.5, 0.0, 100.0]);
        assert_eq!((p.n_sites(), p.n_kinases()), (2, 2));
        let bad = ScoreMatrix::from_parts(3, vec![0.0; 3]);
        assert_eq!(
            percentiles(&c, &bad, &Options::default()).unwrap_err(),
            PercentileError::KinaseMismatch {
                got: 3,
                expected: 2
            }
        );
        let nor = KindCache::from_parts_for_tests(
            Kind::Tyrosine,
            vec![1],
            vec![meta(0)],
            vec![0.0; 23],
            Vec::new(),
        );
        assert_eq!(
            percentiles(
                &nor,
                &ScoreMatrix::from_parts(1, vec![0.0]),
                &Options::default()
            )
            .unwrap_err(),
            PercentileError::NoReference
        );
    }

    #[test]
    fn mode_descriptions_differ_and_name_the_decimals() {
        let a = ScoringMode::from_options(&Options::default());
        assert_eq!(
            a,
            ScoringMode::Parity {
                score_decimals: 3,
                percentile_decimals: 2
            }
        );
        assert!(
            a.description()
                .contains("round(round(dot, 3) + log2(favorability), 3)")
        );
        assert!(a.description().contains("batch route"));
        let b = ScoringMode::from_options(&exact());
        assert_eq!(b, ScoringMode::Exact);
        assert!(b.description().starts_with("exact"));
    }

    /// The stage as it was before the speed-up, kept as the oracle: round, percentile of each cell by
    /// `percentile_of`, rank by one sort and `partition_point` per cell.
    fn slow_rank(row: &[f64]) -> Vec<u32> {
        row.iter()
            .map(|&x| {
                if x.is_nan() {
                    0
                } else {
                    1 + row.iter().filter(|&&y| !y.is_nan() && y > x).count() as u32
                }
            })
            .collect()
    }

    #[test]
    fn fast_stage_is_bit_identical_to_the_cell_by_cell_definition() {
        let n = 9;
        let sites = 150; // more than two tasks of 64
        // references with ties; scores with ties, negative zero, values near rounding boundaries and NaN
        let reference: Vec<Vec<f64>> = (0..n)
            .map(|k| {
                let mut r: Vec<f64> = (0..300)
                    .map(|i| (((i * 37 + k * 11) % 200) as f64 - 100.0) / 1e3 * (1 + k % 3) as f64)
                    .collect();
                r.sort_by(f64::total_cmp);
                r
            })
            .collect();
        let c = cache_with(reference.clone());
        let mut data = Vec::new();
        for i in 0..sites * n {
            data.push(match i % 23 {
                0 => f64::NAN,
                1 => -0.0,
                2 => 0.0,
                3 => 0.000_5, // half-way at 3 decimals
                _ => (((i * 7919) % 2001) as f64 - 1000.0) / 9_000.0,
            });
        }
        let raw = ScoreMatrix::from_parts(n, data);
        for parity in [true, false] {
            let o = Options {
                parity,
                ..Options::default()
            };
            let cols = [7usize, 0, 3, 4];
            let (sc, pc) = rounded_and_percentiles(&c, &raw, &o, &cols).unwrap();
            let full = percentiles(&c, &raw, &o).unwrap();
            let rounded = round_scores(&raw, &o);
            for i in 0..sites {
                for (j, &k) in cols.iter().enumerate() {
                    let x = raw.row(i).unwrap()[k];
                    let want = percentile_of(&reference[k], x, &o);
                    let got = pc.row(i).unwrap()[j];
                    assert_eq!(
                        got.to_bits(),
                        want.unwrap_or(f64::NAN).to_bits(),
                        "pct {i} {k}"
                    );
                    assert_eq!(full.row(i).unwrap()[k].to_bits(), got.to_bits());
                    assert_eq!(
                        sc.row(i).unwrap()[j].to_bits(),
                        rounded.row(i).unwrap()[k].to_bits()
                    );
                }
            }
            for m in [&raw, &rounded, &full] {
                let r = rank_min_descending(m);
                for i in 0..sites {
                    assert_eq!(r.row(i).unwrap(), slow_rank(m.row(i).unwrap()).as_slice());
                }
            }
        }
    }

    proptest! {
        #[test]
        fn percentile_is_non_decreasing_in_score(
            mut reference in prop::collection::vec(-20.0f64..15.0, 1..200),
            a in -25.0f64..20.0, b in -25.0f64..20.0, parity in any::<bool>(),
        ) {
            reference.sort_by(f64::total_cmp);
            let o = Options { parity, ..Options::default() };
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            let pl = percentile_of(&reference, lo, &o).unwrap();
            let ph = percentile_of(&reference, hi, &o).unwrap();
            prop_assert!(pl <= ph);
            prop_assert!((0.0..=100.0).contains(&pl) && (0.0..=100.0).contains(&ph));
        }

        #[test]
        fn partition_point_equals_naive_count(
            mut reference in prop::collection::vec(-5i32..5, 1..60),
            s in -6i32..6,
        ) {
            reference.sort();
            let r: Vec<f64> = reference.iter().map(|&k| f64::from(k)).collect();
            let want = reference.iter().filter(|&&k| k <= s).count() as f64 / r.len() as f64 * 100.0;
            prop_assert_eq!(percentile_of(&r, f64::from(s), &exact()), Some(want));
        }

        #[test]
        fn rank_is_one_plus_strictly_greater(vals in prop::collection::vec(-3i32..3, 1..30)) {
            let v: Vec<f64> = vals.iter().map(|&k| f64::from(k)).collect();
            let r = rank_score(&ScoreMatrix::from_parts(v.len(), v.clone()));
            for (i, &x) in v.iter().enumerate() {
                let want = 1 + v.iter().filter(|&&y| y > x).count() as u32;
                prop_assert_eq!(r.data()[i], want);
            }
        }
    }
}
