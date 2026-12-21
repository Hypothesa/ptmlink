//! Rows, named feature columns and standardisation.
//!
//! A row is one (site, kinase) link with its label and the two group ids ([`LinkRow`]). [`build_dataset`] turns rows
//! into the named columns of spec 5.4, in this order:
//!
//! 1. `logit_percentile`: `logit(clip(percentile / 100, c, 1 - c))`, where `c` is the caller's
//!    [`FeatureSpec::percentile_clip`] (no default: the percentile can be exactly 0 or 100, and the value of `c` is a
//!    recorded modelling choice).
//! 2. `log2_score`: the motif log2 score as is.
//! 3. For each network `N` of [`FeatureSpec::networks`], in the given order: `context_N` and `missing_N`. A missing
//!    context (`None`) is **not zero**: the value is imputed 0 on the raw scale **and** `missing_N` is 1 (else 0), so
//!    the model can tell "no context" from "context zero". The imputed rows are counted in [`Dataset::imputed`].
//! 4. If [`FeatureSpec::include_gate`]: `gate` (1 for true, 0 for false, 0 for null) and `gate_missing` (1 when the
//!    gate is null, else 0).
//!
//! Which context variant (raw or degree-corrected) enters is the caller's choice per network, made on training folds.

use super::{CalibrateError, folds::Grouping};

/// One (site, kinase) link.
#[derive(Debug, Clone, PartialEq)]
pub struct LinkRow {
    /// Curated pair (true) or a scored kinase not curated for the site (false).
    pub label: bool,
    /// Kinase id (any stable numbering; for example the kinase index of `Links`).
    pub kinase: u32,
    /// Substrate protein id (any stable numbering).
    pub protein: u32,
    /// Motif percentile, 0 to 100.
    pub percentile: f64,
    /// Motif log2 score.
    pub log2_score: f64,
    /// Context per network of the [`FeatureSpec`], same order; `None` when missing.
    pub context: Vec<Option<f64>>,
    /// Expression gate: `Some(true)`, `Some(false)` or `None` (null).
    pub gate: Option<bool>,
}

/// Which columns to build.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureSpec {
    /// Network names (for example `omnipath`, `string`), one context value per row each.
    pub networks: Vec<String>,
    /// Include `gate` and `gate_missing`.
    pub include_gate: bool,
    /// Clip `c` in `(0, 0.5)` for the logit of the percentile.
    pub percentile_clip: f64,
}

/// The design matrix with its labels and groups.
#[derive(Debug, Clone, PartialEq)]
pub struct Dataset {
    /// Column names.
    pub names: Vec<String>,
    /// Row-major `n x names.len()`.
    pub x: Vec<f64>,
    /// Labels.
    pub y: Vec<bool>,
    /// Kinase group id per row.
    pub kinase: Vec<u32>,
    /// Substrate protein group id per row.
    pub protein: Vec<u32>,
    /// `(column, rows imputed)` for every column that had imputed values (context columns and `gate`); counted, never
    /// silent.
    pub imputed: Vec<(String, u64)>,
}

impl Dataset {
    /// Check shapes and finiteness.
    ///
    /// # Errors
    /// Shape mismatch, no rows, a non-finite value.
    pub fn new(
        names: Vec<String>,
        x: Vec<f64>,
        y: Vec<bool>,
        kinase: Vec<u32>,
        protein: Vec<u32>,
    ) -> Result<Dataset, CalibrateError> {
        let n = y.len();
        if n == 0 {
            return Err(CalibrateError::Empty);
        }
        if x.len() != n * names.len() || kinase.len() != n || protein.len() != n {
            return Err(CalibrateError::Shape(format!(
                "x {} values for {n} rows x {} columns; kinase {}; protein {}",
                x.len(),
                names.len(),
                kinase.len(),
                protein.len()
            )));
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err(CalibrateError::NonFinite("feature matrix".into()));
        }
        Ok(Dataset {
            names,
            x,
            y,
            kinase,
            protein,
            imputed: Vec::new(),
        })
    }

    /// Rows.
    pub fn n(&self) -> usize {
        self.y.len()
    }

    /// Columns.
    pub fn p(&self) -> usize {
        self.names.len()
    }

    /// Group ids for a grouping.
    pub fn groups(&self, grouping: Grouping) -> &[u32] {
        match grouping {
            Grouping::Kinase => &self.kinase,
            Grouping::Protein => &self.protein,
        }
    }

    /// The matrix rows `rows`, row-major.
    pub fn x_rows(&self, rows: &[usize]) -> Vec<f64> {
        let p = self.p();
        let mut out = Vec::with_capacity(rows.len() * p);
        for r in rows {
            out.extend_from_slice(&self.x[r * p..(r + 1) * p]);
        }
        out
    }

    /// The labels of `rows`.
    pub fn y_rows(&self, rows: &[usize]) -> Vec<bool> {
        rows.iter().map(|r| self.y[*r]).collect()
    }
}

/// Column means and standard deviations from training rows, stored for prediction.
///
/// The sd is the population sd (divide by `n`). A column that is constant on the training rows (sd at most
/// `1e-12 * max(1, |mean|)`) gets sd 1, so it becomes all zeros and cannot blow up rounding noise; it is listed in
/// [`Standardiser::constant`].
#[derive(Debug, Clone, PartialEq)]
pub struct Standardiser {
    /// Column means.
    pub mean: Vec<f64>,
    /// Column sds as used (1 for constant columns).
    pub sd: Vec<f64>,
    /// Columns that were constant in training.
    pub constant: Vec<bool>,
}

impl Standardiser {
    /// Fit on `n` rows of `p` columns (row-major).
    pub fn fit(x: &[f64], n: usize, p: usize) -> Standardiser {
        let mut mean = vec![0.0; p];
        for r in 0..n {
            for k in 0..p {
                mean[k] += x[r * p + k];
            }
        }
        mean.iter_mut().for_each(|m| *m /= n as f64);
        let mut var = vec![0.0; p];
        for r in 0..n {
            for k in 0..p {
                var[k] += (x[r * p + k] - mean[k]).powi(2);
            }
        }
        let mut sd = vec![1.0; p];
        let mut constant = vec![false; p];
        for k in 0..p {
            let s = (var[k] / n as f64).sqrt();
            if s.is_finite() && s > 1e-12 * mean[k].abs().max(1.0) {
                sd[k] = s;
            } else {
                constant[k] = true;
            }
        }
        Standardiser { mean, sd, constant }
    }

    /// `(x - mean) / sd`, row-major.
    pub fn apply(&self, x: &[f64]) -> Vec<f64> {
        let p = self.mean.len();
        x.iter()
            .enumerate()
            .map(|(i, v)| (v - self.mean[i % p]) / self.sd[i % p])
            .collect()
    }
}

fn logit_clipped(percentile: f64, c: f64) -> f64 {
    let q = (percentile / 100.0).clamp(c, 1.0 - c);
    (q / (1.0 - q)).ln()
}

/// Build the dataset from rows (see the module documentation for the columns).
///
/// # Errors
/// No rows, a bad clip, a row with the wrong number of contexts, a non-finite value.
pub fn build_dataset(rows: &[LinkRow], spec: &FeatureSpec) -> Result<Dataset, CalibrateError> {
    if rows.is_empty() {
        return Err(CalibrateError::Empty);
    }
    if !(spec.percentile_clip > 0.0 && spec.percentile_clip < 0.5) {
        return Err(CalibrateError::BadGrid(format!(
            "percentile_clip must be in (0, 0.5), got {}",
            spec.percentile_clip
        )));
    }
    let nn = spec.networks.len();
    let mut names = vec!["logit_percentile".to_string(), "log2_score".to_string()];
    for net in &spec.networks {
        names.push(format!("context_{net}"));
        names.push(format!("missing_{net}"));
    }
    if spec.include_gate {
        names.push("gate".into());
        names.push("gate_missing".into());
    }
    let p = names.len();
    let mut x = Vec::with_capacity(rows.len() * p);
    let mut miss = vec![0u64; nn];
    let mut gate_null = 0u64;
    for (i, r) in rows.iter().enumerate() {
        if r.context.len() != nn {
            return Err(CalibrateError::Shape(format!(
                "row {i} has {} contexts for {nn} networks",
                r.context.len()
            )));
        }
        if !r.percentile.is_finite() || !r.log2_score.is_finite() {
            return Err(CalibrateError::NonFinite(format!(
                "row {i} percentile or log2_score"
            )));
        }
        x.push(logit_clipped(r.percentile, spec.percentile_clip));
        x.push(r.log2_score);
        for (k, c) in r.context.iter().enumerate() {
            match c {
                Some(v) if v.is_finite() => {
                    x.push(*v);
                    x.push(0.0);
                }
                Some(_) => {
                    return Err(CalibrateError::NonFinite(format!(
                        "row {i} context {}",
                        spec.networks[k]
                    )));
                }
                None => {
                    x.push(0.0);
                    x.push(1.0);
                    miss[k] += 1;
                }
            }
        }
        if spec.include_gate {
            match r.gate {
                Some(g) => {
                    x.push(f64::from(u8::from(g)));
                    x.push(0.0);
                }
                None => {
                    x.push(0.0);
                    x.push(1.0);
                    gate_null += 1;
                }
            }
        }
    }
    let mut ds = Dataset::new(
        names,
        x,
        rows.iter().map(|r| r.label).collect(),
        rows.iter().map(|r| r.kinase).collect(),
        rows.iter().map(|r| r.protein).collect(),
    )?;
    for (k, net) in spec.networks.iter().enumerate() {
        if miss[k] > 0 {
            ds.imputed.push((format!("context_{net}"), miss[k]));
        }
    }
    if gate_null > 0 {
        ds.imputed.push(("gate".into(), gate_null));
    }
    Ok(ds)
}
