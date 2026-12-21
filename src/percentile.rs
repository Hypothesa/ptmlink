//! Percentiles and ranks of motif scores, with the rounding of `kinase-library==1.8.0` ("parity mode").
//!
//! # What was read, and which rule came from where (2026-12-21)
//!
//! Source: the installed package `kinase-library==1.8.0`, read only, rules restated here in our own words
//! (hard rules 2 and 3). Confirmed by probes on invented sequences and on random numbers.
//!
//! * `objects/core.py`, `Substrate.score` (the `round_digits=4` default and the final `.round(round_digits)` on the
//!   log2 score, applied once to the full sum, i.e. matrix terms plus `log2(favorability)`): **the log2 score is
//!   rounded to 4 decimals after the favorability term is added**.
//! * `objects/core.py`, `Substrate.percentile` (the `round_digits=2` default; it calls `self.score(...)` with the
//!   score default, so the score is rounded to 4 decimals whatever `round_digits` is): **percentile =
//!   `round(count(reference <= score) / n_reference * 100, 2)`**, with `score` the 4-decimal score and `reference`
//!   the stored scored phosphoproteome column of the kinase, compared as floats, `<=`, not `<`.
//! * `objects/core.py`, `Substrate.rank` (`score_values.rank(method='min', ascending=False)` over the kinases of
//!   the family, on the *rounded* score (4 decimals) or on the *rounded* percentile (2 decimals)): **rank = 1 +
//!   number of kinases with a strictly greater rounded value; ties share the lowest rank; the highest value is
//!   rank 1**. Ranked kinases are all kinases passed in (the package default is every canonical kinase of the
//!   family); which kinases the cache holds is the cache's business.
//! * Numeric rounding is numpy's `round` (pandas `Series.round`): `rint(x * 10^d) / 10^d` with halves to even on
//!   the scaled value, in `f64`. Checked on 2 000 000 random values incl. 1 000 exact `.5` cases at 4 decimals and on
//!   all `k/2000*100` at 2 decimals: identical to [`round_half_even`] below.
//! * `objects/phosphoproteomics.py`, `PhosphoProteome.percentile` is a *batch* path with a different default
//!   (searchsorted `side='right'` is the same `<=`), see "Ambiguities".
//!
//! # Reference comparison
//!
//! The reference columns are stored sorted ascending; the count of `reference <= score` is
//! `partition_point(|r| r <= score)`. The package compares `f64` values and so do we. The reference values
//! are exactly `k / 1e4` (the cache stores them as scaled integers when that is exact, task 1.3), and a rounded
//! score is `rint(x * 1e4) / 1e4`, so for equal `k` the two `f64` values are identical and a separate integer
//! comparison would give the same answer; we keep the `f64` comparison, which is the package's.
//!
//! # Without parity
//!
//! Nothing is rounded: the unrounded score is looked up in the reference and the percentile is
//! `count / n * 100` unrounded. [`ScoringMode::description`] is the text for the manifest.
//!
//! # Ambiguities not settled here (for parity task 3.4)
//!
//! 1. `PhosphoProteome.score` (batch path, default `round_digits=3`) rounds the matrix sum *before* adding
//!    `log2(favorability)` and then again after, and `PhosphoProteome.percentile` ranks on that. This differs from
//!    `Substrate`. The spec's single-site convention (4 decimals once) is implemented; the parity run compares
//!    against `Substrate` and records whether the batch path agrees.
//! 2. `Kinase.score` / `Kinase.percentile` (`objects/core.py`) re-scores the reference with the same
//!    `round_digits` (default 2), a third convention; not implemented.
//! 3. Ranks of NaN values (package: error in `astype(int)`) are given rank 0 here; scores are never NaN for a valid
//!    cache.

use crate::data::cache::KindCache;
use crate::score::{Options, ScoreMatrix};
use rayon::prelude::*;

/// Sites per parallel work unit.
const CHUNK_SITES: usize = 256;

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
                "parity with kinase-library 1.8.0: log2 score rounded to {score_decimals} decimals (half to even) \
                 before lookup and ranking; percentile = round(100 * count(reference <= score) / n, \
                 {percentile_decimals}); ranks by method=min on the rounded values"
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
    let scale = 10f64.powi(decimals as i32);
    (x * scale).round_ties_even() / scale
}

/// Round a batch of scores as `options` says (parity: to `score_decimals`; otherwise a copy).
pub fn round_scores(scores: &ScoreMatrix, options: &Options) -> ScoreMatrix {
    let data = if options.parity {
        scores
            .data()
            .iter()
            .map(|&x| round_half_even(x, options.score_decimals))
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
    let count = reference.partition_point(|&r| r <= s);
    let p = count as f64 / reference.len() as f64 * 100.0;
    Some(if options.parity {
        round_half_even(p, options.percentile_decimals)
    } else {
        p
    })
}

/// Percentile of every (site, kinase) score against the cache's references. The output has the shape of `scores`;
/// in parity mode it is computed from the rounded scores and rounded to `percentile_decimals`.
pub fn percentiles(
    cache: &KindCache,
    scores: &ScoreMatrix,
    options: &Options,
) -> Result<ScoreMatrix, PercentileError> {
    let n = scores.n_kinases();
    if n != cache.kinases().len() {
        return Err(PercentileError::KinaseMismatch {
            got: n,
            expected: cache.kinases().len(),
        });
    }
    if cache.reference_len() == 0 && n > 0 {
        return Err(PercentileError::NoReference);
    }
    let refs: Vec<&[f64]> = (0..n).filter_map(|k| cache.reference(k)).collect();
    // A NaN score has no percentile; the matrix carries NaN for it (never 0).
    let mut out = vec![f64::NAN; scores.data().len()];
    if n > 0 {
        out.par_chunks_mut(CHUNK_SITES * n)
            .zip(scores.data().par_chunks(CHUNK_SITES * n))
            .for_each(|(o, sc)| {
                for (ov, (&x, k)) in o.iter_mut().zip(sc.iter().zip((0..n).cycle())) {
                    if let Some(p) = percentile_of(refs[k], x, options) {
                        *ov = p;
                    }
                }
            });
    }
    Ok(ScoreMatrix::from_parts(n, out))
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

/// Rank within each row, `method='min'`, highest value is rank 1, ties share the lowest rank (1, 2, 2, 4).
pub fn rank_min_descending(values: &ScoreMatrix) -> RankMatrix {
    let n = values.n_kinases();
    let mut data = vec![0u32; values.data().len()];
    if n > 0 {
        for (o, row) in data.chunks_exact_mut(n).zip(values.data().chunks_exact(n)) {
            let mut desc: Vec<f64> = row.iter().copied().filter(|x| !x.is_nan()).collect();
            desc.sort_by(|a, b| b.total_cmp(a));
            // total_cmp orders -0.0 before 0.0; they are equal numerically (as in the package), so normalise.
            for d in &mut desc {
                if *d == 0.0 {
                    *d = 0.0;
                }
            }
            for (r, &x) in o.iter_mut().zip(row) {
                if !x.is_nan() {
                    let x = if x == 0.0 { 0.0 } else { x };
                    *r = desc.partition_point(|&v| v > x) as u32 + 1;
                }
            }
        }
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
        // 0.99996 rounds to 1.0000 (parity) and then equals the reference value 1.0: 5/8; unrounded it is below: 3/8.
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
        // 1.00001 and 1.00004 tie after rounding to 4 decimals (both 1.0), so they share rank 1; unrounded they do not.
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
                score_decimals: 4,
                percentile_decimals: 2
            }
        );
        assert!(a.description().contains("4 decimals"));
        let b = ScoringMode::from_options(&exact());
        assert_eq!(b, ScoringMode::Exact);
        assert!(b.description().starts_with("exact"));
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
