//! L2-regularised logistic regression by Newton's method (iteratively reweighted least squares).
//!
//! Minimises, over the intercept `b0` and coefficients `b`,
//!
//! ```text
//! J(b0, b) = sum_i w_i * [ softplus(eta_i) - y_i * eta_i ]  +  (lambda / 2) * |b|^2,   eta_i = b0 + x_i . b
//! ```
//!
//! which is the weighted negative log-likelihood plus an L2 penalty that does **not** touch the intercept.
//! Gradient: `g = X' W (p - y) + lambda * (0, b)`. Hessian: `H = X' diag(w p (1 - p)) X + lambda * diag(0, 1, .., 1)`.
//! Both are exact (no approximation); `X` here includes the leading column of ones. For `lambda > 0` and positive row
//! weights `H` is positive definite, so the Newton step is solved by Cholesky; `J` is strictly convex and its
//! minimiser is finite even when the classes are linearly separable.
//!
//! The step is halved until `J` decreases enough (Armijo with `c = 1e-4`; near the optimum, where `J` changes by less
//! than its own rounding error, a step is also accepted when `J` does not rise beyond rounding and the gradient norm
//! falls). Convergence means `|g|_2 <= grad_tol`; failing that is reported in [`FitReport::converged`], never hidden.

use super::CalibrateError;

/// Options of [`fit_logistic`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitOptions {
    /// Maximum Newton iterations.
    pub max_iter: usize,
    /// Converged when the Euclidean norm of the gradient of `J` (intercept included) is at most this. Absolute, not
    /// scaled by the number of rows; raise it for very large data.
    pub grad_tol: f64,
}

impl Default for FitOptions {
    /// 100 iterations (Newton needs 5 to 15), gradient norm 1e-10 (rounding noise of the gradient is about 1e-16 per
    /// row).
    fn default() -> Self {
        FitOptions {
            max_iter: 100,
            grad_tol: 1e-10,
        }
    }
}

/// What the fit did.
#[derive(Debug, Clone, PartialEq)]
pub struct FitReport {
    /// Newton iterations taken.
    pub iterations: usize,
    /// Euclidean norm of the gradient at the returned point.
    pub grad_norm: f64,
    /// `grad_norm <= grad_tol` at the returned point, and not (`lambda == 0` on separable data). False means the result
    /// is the best point found, not an optimum.
    pub converged: bool,
    /// The fitted linear predictor classifies every row with the right sign (`(2y - 1) * eta > 0`). That is a
    /// certificate that the data are linearly separable. With `lambda > 0` the optimum is finite anyway; with
    /// `lambda == 0` the maximum-likelihood estimate does not exist (the gradient only vanishes as the coefficients
    /// diverge), so `converged` is then false whatever the gradient says. Separation without a sign certificate
    /// (quasi-complete separation) is not detected here and shows up as slow or failed convergence.
    pub separated: bool,
    /// Value of `J` at the returned point.
    pub objective: f64,
    /// Total step halvings over all iterations.
    pub step_halvings: usize,
}

/// A fitted model on the scale of the columns it was given (standardise outside; see `Standardiser`).
#[derive(Debug, Clone, PartialEq)]
pub struct LogisticModel {
    /// Intercept.
    pub intercept: f64,
    /// One coefficient per column.
    pub coef: Vec<f64>,
    /// The penalty this was fitted with.
    pub lambda: f64,
    /// Convergence report.
    pub report: FitReport,
}

impl LogisticModel {
    /// `b0 + x . b` for one row of `coef.len()` values.
    pub fn linear_predictor(&self, row: &[f64]) -> f64 {
        self.intercept + row.iter().zip(&self.coef).map(|(a, b)| a * b).sum::<f64>()
    }

    /// Probabilities for `x`, row-major with `coef.len()` columns.
    pub fn predict_proba(&self, x: &[f64]) -> Vec<f64> {
        let p = self.coef.len();
        if p == 0 {
            return Vec::new(); // an intercept-only model has no rows to read: use `sigmoid(intercept)`
        }
        x.chunks_exact(p)
            .map(|r| sigmoid(self.linear_predictor(r)))
            .collect()
    }
}

/// Numerically stable logistic function.
pub fn sigmoid(eta: f64) -> f64 {
    if eta >= 0.0 {
        1.0 / (1.0 + (-eta).exp())
    } else {
        let e = eta.exp();
        e / (1.0 + e)
    }
}

fn softplus(eta: f64) -> f64 {
    eta.max(0.0) + (-eta.abs()).exp().ln_1p()
}

/// `J` and its gradient at `beta = (b0, b)` (length `p + 1`). `x` is row-major `n x p` without the ones column.
fn objective_gradient(
    x: &[f64],
    n: usize,
    p: usize,
    y: &[bool],
    w: Option<&[f64]>,
    lambda: f64,
    beta: &[f64],
) -> (f64, Vec<f64>) {
    let mut j = 0.0;
    let mut g = vec![0.0; p + 1];
    for i in 0..n {
        let row = &x[i * p..(i + 1) * p];
        let eta = beta[0] + row.iter().zip(&beta[1..]).map(|(a, b)| a * b).sum::<f64>();
        let wi = w.map_or(1.0, |w| w[i]);
        let yi = if y[i] { 1.0 } else { 0.0 };
        j += wi * (softplus(eta) - yi * eta);
        let r = wi * (sigmoid(eta) - yi);
        g[0] += r;
        for k in 0..p {
            g[k + 1] += r * row[k];
        }
    }
    for k in 0..p {
        j += 0.5 * lambda * beta[k + 1] * beta[k + 1];
        g[k + 1] += lambda * beta[k + 1];
    }
    (j, g)
}

/// Gradient of the penalised objective at `beta = (intercept, coefficients..)` (length `p + 1`). Public so that tests
/// and callers can verify stationarity of a returned optimum independently of the fitting code.
pub fn penalised_gradient(
    x: &[f64],
    n: usize,
    p: usize,
    y: &[bool],
    weights: Option<&[f64]>,
    lambda: f64,
    beta: &[f64],
) -> Vec<f64> {
    objective_gradient(x, n, p, y, weights, lambda, beta).1
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|a| a * a).sum::<f64>().sqrt()
}

/// Solve `H d = -g` by Cholesky; `h` is the dense symmetric `m x m` matrix (lower triangle used). None when not PD.
fn cholesky_solve(h: &mut [f64], g: &[f64], m: usize) -> Option<Vec<f64>> {
    for i in 0..m {
        for j in 0..=i {
            let mut s = h[i * m + j];
            for k in 0..j {
                s -= h[i * m + k] * h[j * m + k];
            }
            if i == j {
                if s.is_nan() || s <= 0.0 || !s.is_finite() {
                    return None;
                }
                h[i * m + i] = s.sqrt();
            } else {
                h[i * m + j] = s / h[j * m + j];
            }
        }
    }
    let mut z = vec![0.0; m];
    for i in 0..m {
        let mut s = -g[i];
        for k in 0..i {
            s -= h[i * m + k] * z[k];
        }
        z[i] = s / h[i * m + i];
    }
    let mut d = vec![0.0; m];
    for i in (0..m).rev() {
        let mut s = z[i];
        for k in i + 1..m {
            s -= h[k * m + i] * d[k];
        }
        d[i] = s / h[i * m + i];
    }
    Some(d)
}

/// Fit the model. `x` is row-major `n x p` (`p` may be 0: intercept only), `y` the labels, `weights` optional
/// non-negative row weights (default: all 1), `lambda >= 0` the L2 penalty on the coefficients.
///
/// The start is `b = 0` and `b0 = logit(weighted share of positives)`. An unpenalised fit (`lambda = 0`) on separable
/// data has no finite optimum: it ends with `converged = false` (or [`CalibrateError::Singular`]), which is reported;
/// with `lambda > 0` the result is finite.
///
/// # Errors
/// Shape mismatch, non-finite input, one class only, a bad `lambda` or weights, or a singular Hessian.
pub fn fit_logistic(
    x: &[f64],
    n: usize,
    p: usize,
    y: &[bool],
    weights: Option<&[f64]>,
    lambda: f64,
    opts: &FitOptions,
) -> Result<LogisticModel, CalibrateError> {
    if n == 0 {
        return Err(CalibrateError::Empty);
    }
    if x.len() != n * p || y.len() != n || weights.is_some_and(|w| w.len() != n) {
        return Err(CalibrateError::Shape(format!(
            "x has {} values for {n} x {p}, y {}, weights {:?}",
            x.len(),
            y.len(),
            weights.map(<[f64]>::len)
        )));
    }
    if !lambda.is_finite() || lambda < 0.0 {
        return Err(CalibrateError::BadLambda(lambda));
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(CalibrateError::NonFinite("x".into()));
    }
    if let Some(w) = weights {
        if w.iter().any(|v| !v.is_finite() || *v < 0.0) || w.iter().all(|v| *v == 0.0) {
            return Err(CalibrateError::BadWeights);
        }
    }
    let (mut wpos, mut wall) = (0.0, 0.0);
    let mut positives = 0usize;
    for i in 0..n {
        let wi = weights.map_or(1.0, |w| w[i]);
        wall += wi;
        if y[i] {
            wpos += wi;
            positives += 1;
        }
    }
    if positives == 0 || positives == n || wpos <= 0.0 || wpos >= wall {
        return Err(CalibrateError::OneClass { positives, n });
    }
    let m = p + 1;
    let mut beta = vec![0.0; m];
    let share = wpos / wall;
    beta[0] = (share / (1.0 - share)).ln();
    let (mut j, mut g) = objective_gradient(x, n, p, y, weights, lambda, &beta);
    let mut gnorm = norm(&g);
    let mut iterations = 0;
    let mut halvings = 0;
    while gnorm > opts.grad_tol && iterations < opts.max_iter {
        iterations += 1;
        // Hessian, lower triangle.
        let mut h = vec![0.0; m * m];
        for i in 0..n {
            let row = &x[i * p..(i + 1) * p];
            let eta = beta[0] + row.iter().zip(&beta[1..]).map(|(a, b)| a * b).sum::<f64>();
            let pr = sigmoid(eta);
            let s = weights.map_or(1.0, |w| w[i]) * pr * (1.0 - pr);
            h[0] += s;
            for a in 0..p {
                let sa = s * row[a];
                h[(a + 1) * m] += sa;
                for b in 0..=a {
                    h[(a + 1) * m + b + 1] += sa * row[b];
                }
            }
        }
        for k in 1..m {
            h[k * m + k] += lambda;
        }
        let d = cholesky_solve(&mut h, &g, m).ok_or(CalibrateError::Singular)?;
        let slope: f64 = g.iter().zip(&d).map(|(a, b)| a * b).sum();
        let mut t = 1.0;
        let mut accepted = None;
        for _ in 0..60 {
            let trial: Vec<f64> = beta.iter().zip(&d).map(|(b, di)| b + t * di).collect();
            let (jt, gt) = objective_gradient(x, n, p, y, weights, lambda, &trial);
            let armijo = jt <= j + 1e-4 * t * slope;
            let near_optimum = jt <= j + 1e-12 * j.abs().max(1.0) && norm(&gt) < gnorm;
            if jt.is_finite() && (armijo || near_optimum) {
                accepted = Some((trial, jt, gt));
                break;
            }
            t *= 0.5;
            halvings += 1;
        }
        match accepted {
            Some((b, jt, gt)) => {
                beta = b;
                j = jt;
                g = gt;
                gnorm = norm(&g);
            }
            None => break, // no step improves J any more: report what we have
        }
    }
    let separated = (0..n).all(|i| {
        let eta = beta[0]
            + x[i * p..(i + 1) * p]
                .iter()
                .zip(&beta[1..])
                .map(|(a, b)| a * b)
                .sum::<f64>();
        if y[i] { eta > 0.0 } else { eta < 0.0 }
    });
    let converged = gnorm <= opts.grad_tol && !(lambda == 0.0 && separated);
    Ok(LogisticModel {
        intercept: beta[0],
        coef: beta[1..].to_vec(),
        lambda,
        report: FitReport {
            iterations,
            grad_norm: gnorm,
            converged,
            separated,
            objective: j,
            step_halvings: halvings,
        },
    })
}

/// Row weights that give both classes the same total weight (`n / (2 * n_class)` per row). Optional input of
/// [`fit_logistic`]; it shifts the predicted probabilities away from the base rate, which an isotonic step can undo.
pub fn balanced_weights(y: &[bool]) -> Vec<f64> {
    let n = y.len() as f64;
    let pos = y.iter().filter(|v| **v).count() as f64;
    let neg = n - pos;
    y.iter()
        .map(|v| {
            if *v {
                n / (2.0 * pos.max(1.0))
            } else {
                n / (2.0 * neg.max(1.0))
            }
        })
        .collect()
}
