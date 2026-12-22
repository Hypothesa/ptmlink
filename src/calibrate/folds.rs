//! Deterministic grouped k-fold and the lambda grid.
//!
//! # Algorithm ([`GroupKFold::assign`])
//!
//! 1. Count the rows of each distinct group id.
//! 2. Put the groups in a seeded random order (Fisher-Yates with a SplitMix64 stream started from `seed`; the groups
//!    are first sorted ascending, so the order depends on `seed` and the set of ids only), then stable-sort them by row
//!    count, largest first.
//! 3. Take the groups in that order and give each to the fold with the fewest rows so far; among folds with the same
//!    row count the seeded stream picks one.
//!
//! This is the longest-processing-time greedy rule. Every group lands in exactly one fold, the result depends only on
//! the group ids, their row counts, `k` and `seed` (not on row order), and the largest fold exceeds the smallest by at
//! most the size of the largest group. The assignment is returned in full ([`FoldAssignment`]) so it can be stored.

use super::CalibrateError;

/// What the rows are grouped by. A whole group is held out together.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Grouping {
    /// By kinase: held-out kinases were never seen in training (the primary split, spec 5.4).
    Kinase,
    /// By substrate protein: held-out proteins were never seen in training (reported as well).
    Protein,
}

impl Grouping {
    /// Name for reports.
    pub fn name(self) -> &'static str {
        match self {
            Grouping::Kinase => "kinase",
            Grouping::Protein => "protein",
        }
    }
}

/// SplitMix64 (Steele, Lea, Flood 2014), used for the seeded shuffle and tie breaks. Not a statistical claim: it only
/// has to be deterministic and well mixed.
#[derive(Debug, Clone)]
pub(crate) struct SplitMix64(pub u64);

impl SplitMix64 {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `0..n` (modulo bias below 2^-40 for the sizes used here is irrelevant to correctness).
    pub(crate) fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// A fold assignment, recorded so it can be stored in `calibration.json`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoldAssignment {
    /// Number of folds.
    pub k: usize,
    /// Seed it was made with.
    pub seed: u64,
    /// `(group id, fold)` sorted by group id: every group appears once.
    pub groups: Vec<(u32, usize)>,
    /// Rows per fold.
    pub fold_rows: Vec<usize>,
    /// Fold of every input row, in input order.
    pub row_fold: Vec<usize>,
}

impl FoldAssignment {
    /// Text of the algorithm, for the manifest.
    pub const ALGORITHM: &'static str = "grouped k-fold: groups in seeded SplitMix64 Fisher-Yates order, stable-sorted by row count descending, each given to the fold with the fewest rows (ties by the seeded stream)";

    /// Row indices of fold `f` (the test rows).
    pub fn test_rows(&self, f: usize) -> Vec<usize> {
        (0..self.row_fold.len())
            .filter(|i| self.row_fold[*i] == f)
            .collect()
    }

    /// Row indices not in fold `f` (the training rows).
    pub fn train_rows(&self, f: usize) -> Vec<usize> {
        (0..self.row_fold.len())
            .filter(|i| self.row_fold[*i] != f)
            .collect()
    }
}

/// Grouped k-fold. See the module documentation for the algorithm.
pub struct GroupKFold;

impl GroupKFold {
    /// Assign every row to one of `k` folds so that no group is split.
    ///
    /// # Errors
    /// `k < 2`, or fewer than `k` distinct groups.
    pub fn assign(groups: &[u32], k: usize, seed: u64) -> Result<FoldAssignment, CalibrateError> {
        let mut counts: std::collections::BTreeMap<u32, usize> = std::collections::BTreeMap::new();
        for g in groups {
            *counts.entry(*g).or_default() += 1;
        }
        if k < 2 || counts.len() < k {
            return Err(CalibrateError::TooFewGroups {
                groups: counts.len(),
                k,
            });
        }
        let mut rng = SplitMix64(seed);
        let mut order: Vec<(u32, usize)> = counts.into_iter().collect(); // ascending by id
        for i in (1..order.len()).rev() {
            let j = rng.below(i + 1);
            order.swap(i, j);
        }
        order.sort_by_key(|a| std::cmp::Reverse(a.1)); // stable: seeded order among equal sizes
        let mut load = vec![0usize; k];
        let mut fold_of: std::collections::BTreeMap<u32, usize> = std::collections::BTreeMap::new();
        for (g, c) in order {
            let min = *load.iter().min().unwrap_or(&0);
            let ties: Vec<usize> = (0..k).filter(|f| load[*f] == min).collect();
            let f = ties[rng.below(ties.len())];
            load[f] += c;
            fold_of.insert(g, f);
        }
        let row_fold = groups.iter().map(|g| fold_of[g]).collect();
        Ok(FoldAssignment {
            k,
            seed,
            groups: fold_of.into_iter().collect(),
            fold_rows: load,
            row_fold,
        })
    }
}

/// A grid of penalties, supplied by the caller. There is no default grid: the range is a modelling decision that is
/// recorded with the calibration.
#[derive(Debug, Clone, PartialEq)]
pub struct LambdaGrid(Vec<f64>);

impl LambdaGrid {
    /// `n` values from `min` to `max` equally spaced in the logarithm (`n = 1` gives `min`).
    ///
    /// # Errors
    /// `min` or `max` not finite and `> 0`, `max < min`, or `n == 0`.
    pub fn log_spaced(min: f64, max: f64, n: usize) -> Result<LambdaGrid, CalibrateError> {
        if !(min.is_finite() && max.is_finite() && min > 0.0 && max >= min && n > 0) {
            return Err(CalibrateError::BadGrid(format!(
                "log_spaced(min={min}, max={max}, n={n})"
            )));
        }
        if n == 1 {
            return Ok(LambdaGrid(vec![min]));
        }
        let (a, b) = (min.ln(), max.ln());
        let mut v: Vec<f64> = (0..n)
            .map(|i| (a + (b - a) * i as f64 / (n - 1) as f64).exp())
            .collect();
        v[0] = min;
        v[n - 1] = max;
        Ok(LambdaGrid(v))
    }

    /// A grid of the given values (each finite and `>= 0`, at least one, no duplicates after sorting).
    ///
    /// # Errors
    /// An empty list, or a value that is negative or not finite.
    pub fn from_values(values: &[f64]) -> Result<LambdaGrid, CalibrateError> {
        if values.is_empty() || values.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(CalibrateError::BadGrid(format!("{values:?}")));
        }
        let mut v = values.to_vec();
        v.sort_by(f64::total_cmp);
        v.dedup();
        Ok(LambdaGrid(v))
    }

    /// The values, ascending.
    pub fn values(&self) -> &[f64] {
        &self.0
    }
}
