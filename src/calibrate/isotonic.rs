//! Isotonic (monotone non-decreasing) regression by pool-adjacent-violators, with monotone interpolation.
//!
//! [`Isotonic::fit`] minimises `sum_i (y_i - f(x_i))^2` over non-decreasing `f` (the L2 projection onto the monotone
//! cone). Equal `x` are pooled first (their mean), then PAV merges neighbouring blocks while the left block mean
//! exceeds the right. The fitted function is stored as one `(x_lo, x_hi, value)` triple per block.
//!
//! Prediction: inside a block the value is constant; between two neighbouring blocks it is interpolated linearly from
//! the left block's value at its `x_hi` to the right block's value at its `x_lo` (so it is continuous and
//! non-decreasing); **outside the training range it is clamped** to the first or last block value, never extrapolated.
//! [`Isotonic::fit_bounded`] (used by the calibration) bounds the block values by `1 / (n + 2)` and `1 - 1 / (n + 2)`
//! ([`Isotonic::bounds`]), so a probability is never exactly 0 or 1 because of this step.

use super::CalibrateError;

/// A fitted isotonic function.
#[derive(Debug, Clone, PartialEq)]
pub struct Isotonic {
    /// `(x_lo, x_hi, value)` per block, ascending in x and in value.
    blocks: Vec<(f64, f64, f64)>,
}

impl Isotonic {
    /// Fit by PAV. `x` are the scores (the out-of-fold predictions), `y` the 0/1 labels.
    ///
    /// # Errors
    /// Empty or mismatched input, or a non-finite value.
    pub fn fit(x: &[f64], y: &[bool]) -> Result<Isotonic, CalibrateError> {
        if x.is_empty() {
            return Err(CalibrateError::Empty);
        }
        if x.len() != y.len() {
            return Err(CalibrateError::Shape(format!(
                "x {} vs y {}",
                x.len(),
                y.len()
            )));
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err(CalibrateError::NonFinite("isotonic x".into()));
        }
        let mut idx: Vec<usize> = (0..x.len()).collect();
        idx.sort_by(|a, b| x[*a].total_cmp(&x[*b]));
        // blocks: (x_lo, x_hi, weight sum, mean)
        let mut st: Vec<(f64, f64, f64, f64)> = Vec::new();
        let mut i = 0;
        while i < idx.len() {
            let xv = x[idx[i]];
            let (mut s, mut c) = (0.0, 0.0);
            while i < idx.len() && x[idx[i]] == xv {
                s += if y[idx[i]] { 1.0 } else { 0.0 };
                c += 1.0;
                i += 1;
            }
            st.push((xv, xv, c, s / c));
            while st.len() >= 2 && st[st.len() - 2].3 > st[st.len() - 1].3 {
                let b = st.pop().unwrap_or((0.0, 0.0, 0.0, 0.0));
                let a = st.pop().unwrap_or((0.0, 0.0, 0.0, 0.0));
                let w = a.2 + b.2;
                st.push((a.0, b.1, w, (a.2 * a.3 + b.2 * b.3) / w));
            }
        }
        Ok(Isotonic {
            blocks: st.into_iter().map(|(lo, hi, _, m)| (lo, hi, m)).collect(),
        })
    }

    /// [`Isotonic::fit`] with the block values bounded by [`Isotonic::bounds`]`(n)`. A block mean of exactly 0 or 1
    /// would give a probability of 0 or 1, which contradicts the closed-world reading (a negative may be an uncurated
    /// true substrate). Clamping a non-decreasing sequence by two constants keeps it non-decreasing. This is what the
    /// calibration uses.
    ///
    /// # Errors
    /// As [`Isotonic::fit`].
    pub fn fit_bounded(x: &[f64], y: &[bool]) -> Result<Isotonic, CalibrateError> {
        let mut iso = Isotonic::fit(x, y)?;
        let (floor, ceil) = Isotonic::bounds(x.len());
        for b in &mut iso.blocks {
            b.2 = b.2.clamp(floor, ceil);
        }
        Ok(iso)
    }

    /// The bounds `(1 / (n + 2), 1 - 1 / (n + 2))` that [`Isotonic::fit`] puts on the block values for `n` training
    /// points, recorded in `calibration.json`.
    pub fn bounds(n: usize) -> (f64, f64) {
        let f = 1.0 / (n as f64 + 2.0);
        (f, 1.0 - f)
    }

    /// Rebuild a fitted function from its blocks (what `calibration.json` stores).
    ///
    /// # Errors
    /// No block, a non-finite number, a block with `x_lo > x_hi`, blocks that are not ascending in x, or values that
    /// are not non-decreasing or leave 0 to 1.
    pub fn from_blocks(blocks: Vec<(f64, f64, f64)>) -> Result<Isotonic, CalibrateError> {
        if blocks.is_empty() {
            return Err(CalibrateError::Empty);
        }
        let bad = |m: &str| Err(CalibrateError::Shape(format!("isotonic blocks: {m}")));
        let mut prev: Option<(f64, f64, f64)> = None;
        for b in &blocks {
            if ![b.0, b.1, b.2].iter().all(|v| v.is_finite()) {
                return Err(CalibrateError::NonFinite("isotonic block".into()));
            }
            if b.0 > b.1 {
                return bad("x_lo above x_hi");
            }
            if !(0.0..=1.0).contains(&b.2) {
                return bad("value outside 0 to 1");
            }
            if let Some(p) = prev {
                if b.0 <= p.1 {
                    return bad("blocks overlap or are not ascending");
                }
                if b.2 < p.2 {
                    return bad("values decrease");
                }
            }
            prev = Some(*b);
        }
        Ok(Isotonic { blocks })
    }

    /// The blocks `(x_lo, x_hi, value)`.
    pub fn blocks(&self) -> &[(f64, f64, f64)] {
        &self.blocks
    }

    /// Fitted values at the training points are `predict(x_i)`; see the module documentation for interpolation and
    /// clamping.
    pub fn predict(&self, x: f64) -> f64 {
        let b = &self.blocks;
        if x <= b[0].0 {
            return b[0].2;
        }
        let last = b[b.len() - 1];
        if x >= last.1 {
            return last.2;
        }
        // first block whose x_hi >= x
        let i = b.partition_point(|blk| blk.1 < x);
        let blk = b[i];
        if x >= blk.0 {
            return blk.2;
        }
        let prev = b[i - 1];
        let t = (x - prev.1) / (blk.0 - prev.1);
        prev.2 + t * (blk.2 - prev.2)
    }

    /// `predict` for many values.
    pub fn predict_many(&self, x: &[f64]) -> Vec<f64> {
        x.iter().map(|v| self.predict(*v)).collect()
    }
}
