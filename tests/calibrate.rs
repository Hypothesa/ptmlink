//! Task 9.2: logistic regression, grouped folds, isotonic regression, metrics, cross-validation.
//! Every reference value is computed here from first principles, independently of the code under test.

use proptest::prelude::*;
use ptmlink::calibrate::{
    ClassWeighting, CvConfig, Dataset, FeatureSpec, FitOptions, GroupKFold, Grouping, Isotonic,
    IsotonicMode, LambdaGrid, LinkRow, Standardiser, build_dataset, cross_validate, fit_calibrator,
    fit_logistic,
    logistic::{balanced_weights, penalised_gradient, sigmoid},
    metrics,
};

/// Small deterministic generator for test data (xorshift64*), independent of the crate's.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        let (u, v) = (self.unif().max(1e-300), self.unif());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
}

fn opts() -> FitOptions {
    FitOptions::default()
}

fn random_problem(seed: u64, n: usize, p: usize) -> (Vec<f64>, Vec<bool>) {
    let mut r = Rng(seed);
    let beta: Vec<f64> = (0..p).map(|_| r.normal()).collect();
    let mut x = Vec::new();
    let mut y = Vec::new();
    for _ in 0..n {
        let row: Vec<f64> = (0..p).map(|_| r.normal()).collect();
        let eta = 0.3 + row.iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>();
        y.push(r.unif() < 1.0 / (1.0 + (-eta).exp()));
        x.extend(row);
    }
    (x, y)
}

// ---------------------------------------------------------------- (a) IRLS against independent solutions

#[test]
fn intercept_only_matches_the_closed_form() {
    let y: Vec<bool> = (0..50).map(|i| i % 5 < 2).collect(); // 20 positives, 30 negatives
    let m = fit_logistic(&[], 50, 0, &y, None, 0.0, &opts()).unwrap();
    assert!(
        (m.intercept - (20.0f64 / 30.0).ln()).abs() < 1e-12,
        "{}",
        m.intercept
    );
    assert!(m.report.converged);
    // weighted: closed form is ln(W1 / W0)
    let w: Vec<f64> = (0..50).map(|i| 1.0 + (i % 3) as f64).collect();
    let (w1, w0) =
        y.iter().zip(&w).fold(
            (0.0, 0.0),
            |a, (y, w)| if *y { (a.0 + w, a.1) } else { (a.0, a.1 + w) },
        );
    let m = fit_logistic(&[], 50, 0, &y, Some(&w), 0.0, &opts()).unwrap();
    assert!((m.intercept - (w1 / w0).ln()).abs() < 1e-12);
}

#[test]
fn two_group_indicator_matches_the_closed_form_logit() {
    // group 0: 7 of 20 positive; group 1: 15 of 25. Unpenalised, not separable:
    // b0 = logit(7/20), b0 + b1 = logit(15/25).
    let mut x = Vec::new();
    let mut y = Vec::new();
    for i in 0..20 {
        x.push(0.0);
        y.push(i < 7);
    }
    for i in 0..25 {
        x.push(1.0);
        y.push(i < 15);
    }
    let m = fit_logistic(&x, 45, 1, &y, None, 0.0, &opts()).unwrap();
    let l0 = (7.0f64 / 13.0).ln();
    let l1 = (15.0f64 / 10.0).ln();
    assert!((m.intercept - l0).abs() < 1e-9, "{} vs {l0}", m.intercept);
    assert!((m.intercept + m.coef[0] - l1).abs() < 1e-9);
    assert!(m.report.converged && m.report.grad_norm < 1e-9);
}

/// Gradient of J written independently of the crate.
fn grad_reference(
    x: &[f64],
    n: usize,
    p: usize,
    y: &[bool],
    lambda: f64,
    b0: f64,
    b: &[f64],
) -> Vec<f64> {
    let mut g = vec![0.0; p + 1];
    for i in 0..n {
        let eta = b0 + (0..p).map(|k| x[i * p + k] * b[k]).sum::<f64>();
        let r = 1.0 / (1.0 + (-eta).exp()) - if y[i] { 1.0 } else { 0.0 };
        g[0] += r;
        for k in 0..p {
            g[k + 1] += r * x[i * p + k];
        }
    }
    for k in 0..p {
        g[k + 1] += lambda * b[k];
    }
    g
}

#[test]
fn the_returned_optimum_is_stationary() {
    for (seed, lambda) in [(1u64, 0.01), (2, 0.5), (3, 1.0), (4, 25.0), (5, 1000.0)] {
        let (x, y) = random_problem(seed, 200, 4);
        let m = fit_logistic(&x, 200, 4, &y, None, lambda, &opts()).unwrap();
        assert!(
            m.report.converged,
            "seed {seed} lambda {lambda}: {:?}",
            m.report
        );
        let g = grad_reference(&x, 200, 4, &y, lambda, m.intercept, &m.coef);
        let norm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        assert!(norm < 1e-9, "seed {seed} lambda {lambda}: |grad| = {norm}");
        let g2 = penalised_gradient(
            &x,
            200,
            4,
            &y,
            None,
            lambda,
            &[&[m.intercept], &m.coef[..]].concat(),
        );
        for (a, b) in g.iter().zip(&g2) {
            assert!((a - b).abs() < 1e-12);
        }
    }
}

#[test]
fn weighted_optimum_is_stationary_too() {
    let (x, y) = random_problem(9, 120, 3);
    let w = balanced_weights(&y);
    let m = fit_logistic(&x, 120, 3, &y, Some(&w), 0.7, &opts()).unwrap();
    assert!(m.report.converged);
    let g = penalised_gradient(
        &x,
        120,
        3,
        &y,
        Some(&w),
        0.7,
        &[&[m.intercept], &m.coef[..]].concat(),
    );
    assert!(g.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-9);
    // independent weighted gradient
    let mut r = [0.0; 4];
    for i in 0..120 {
        let eta = m.intercept + (0..3).map(|k| x[i * 3 + k] * m.coef[k]).sum::<f64>();
        let e = w[i] * (sigmoid(eta) - f64::from(u8::from(y[i])));
        r[0] += e;
        for k in 0..3 {
            r[k + 1] += e * x[i * 3 + k];
        }
    }
    for k in 0..3 {
        r[k + 1] += 0.7 * m.coef[k];
    }
    assert!(r.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-9);
}

#[test]
fn gradient_descent_to_1e_10_agrees_with_irls() {
    let (n, p, lambda) = (60usize, 2usize, 1.0);
    let (x, y) = random_problem(11, n, p);
    let m = fit_logistic(&x, n, p, &y, None, lambda, &opts()).unwrap();
    // Plain gradient descent with step 1/L, L = |X1|_F^2 / 4 + lambda (an upper bound of the Hessian norm).
    let l = (x.iter().map(|v| v * v).sum::<f64>() + n as f64) / 4.0 + lambda;
    let (mut b0, mut b) = (0.0, vec![0.0; p]);
    let mut gnorm = f64::INFINITY;
    for _ in 0..5_000_000 {
        let g = grad_reference(&x, n, p, &y, lambda, b0, &b);
        gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-10 {
            break;
        }
        b0 -= g[0] / l;
        for k in 0..p {
            b[k] -= g[k + 1] / l;
        }
    }
    assert!(
        gnorm < 1e-10,
        "gradient descent did not reach 1e-10: {gnorm}"
    );
    assert!((m.intercept - b0).abs() < 1e-7, "{} vs {b0}", m.intercept);
    for k in 0..p {
        assert!((m.coef[k] - b[k]).abs() < 1e-7, "{:?} vs {b:?}", m.coef);
    }
}

#[test]
fn refusals_are_errors_not_garbage() {
    let x = [0.0, 1.0, 2.0];
    assert!(fit_logistic(&x, 3, 1, &[true, true, true], None, 1.0, &opts()).is_err()); // one class
    assert!(fit_logistic(&x, 3, 1, &[true, false, true], None, -1.0, &opts()).is_err());
    assert!(fit_logistic(&x, 3, 1, &[true, false, true], None, f64::NAN, &opts()).is_err());
    assert!(fit_logistic(&x, 3, 2, &[true, false, true], None, 1.0, &opts()).is_err()); // shape
    assert!(
        fit_logistic(
            &[0.0, f64::NAN, 1.0],
            3,
            1,
            &[true, false, true],
            None,
            1.0,
            &opts()
        )
        .is_err()
    );
    assert!(
        fit_logistic(
            &x,
            3,
            1,
            &[true, false, true],
            Some(&[1.0, -1.0, 1.0]),
            1.0,
            &opts()
        )
        .is_err()
    );
}

#[test]
fn non_convergence_is_reported() {
    let (x, y) = random_problem(5, 100, 3);
    let o = FitOptions {
        max_iter: 1,
        grad_tol: 1e-14,
    };
    let m = fit_logistic(&x, 100, 3, &y, None, 0.1, &o).unwrap();
    assert!(!m.report.converged);
    assert_eq!(m.report.iterations, 1);
    assert!(m.report.grad_norm > 1e-14);
}

// ---------------------------------------------------------------- (b) shrinkage, (c) separable

#[test]
fn l2_shrinkage_is_monotone_in_lambda() {
    let (x, y) = random_problem(21, 150, 4);
    let mut prev = f64::INFINITY;
    for lambda in [0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1e4] {
        let m = fit_logistic(&x, 150, 4, &y, None, lambda, &opts()).unwrap();
        let norm = m.coef.iter().map(|v| v * v).sum::<f64>().sqrt();
        assert!(norm <= prev + 1e-12, "lambda {lambda}: {norm} > {prev}");
        prev = norm;
    }
    assert!(
        prev < 0.05,
        "very large lambda must shrink to ~0, got {prev}"
    );
}

#[test]
fn the_intercept_is_not_penalised() {
    // A huge lambda shrinks coefficients to 0 but leaves the intercept at logit(base rate).
    let (x, y) = random_problem(22, 150, 3);
    let m = fit_logistic(&x, 150, 3, &y, None, 1e9, &opts()).unwrap();
    let pos = y.iter().filter(|v| **v).count() as f64;
    let expected = (pos / (150.0 - pos)).ln();
    assert!(
        (m.intercept - expected).abs() < 1e-4,
        "{} vs {expected}",
        m.intercept
    );
}

#[test]
fn separable_data_stays_finite_with_l2() {
    let x = [-2.0, -1.0, 1.0, 2.0];
    let y = [false, false, true, true];
    let m = fit_logistic(&x, 4, 1, &y, None, 0.1, &opts()).unwrap();
    assert!(m.intercept.is_finite() && m.coef[0].is_finite() && m.coef[0] > 0.0);
    assert!(m.report.converged && m.report.separated, "{:?}", m.report);
    // Without a penalty there is no finite optimum: the code must say so, not claim success.
    if let Ok(m) = fit_logistic(&x, 4, 1, &y, None, 0.0, &opts()) {
        assert!(
            !m.report.converged,
            "unpenalised separable fit claimed convergence: {:?}",
            m.report
        );
        assert!(m.report.separated);
    }
}

// ---------------------------------------------------------------- (d) group folds

fn random_groups(seed: u64, n_groups: u32, rows: usize) -> Vec<u32> {
    let mut r = Rng(seed + 1); // xorshift must not start at 0
    // skewed sizes: group g is drawn with weight 1 / (1 + g)
    (0..rows)
        .map(|_| {
            let u = r.unif();
            let mut acc = 0.0;
            let total: f64 = (0..n_groups).map(|g| 1.0 / (1.0 + f64::from(g))).sum();
            for g in 0..n_groups {
                acc += 1.0 / (1.0 + f64::from(g)) / total;
                if u < acc {
                    return g * 7 + 3; // non-contiguous ids
                }
            }
            (n_groups - 1) * 7 + 3
        })
        .collect()
}

#[test]
fn group_folds_cover_all_rows_and_never_split_a_group() {
    for seed in 0..20u64 {
        let groups = random_groups(seed, 30, 600);
        for k in [2usize, 3, 5, 10] {
            let a = GroupKFold::assign(&groups, k, seed).unwrap();
            assert_eq!(a.row_fold.len(), groups.len());
            assert!(a.row_fold.iter().all(|f| *f < k));
            // every group in exactly one fold
            let mut seen = std::collections::BTreeMap::new();
            for (g, f) in groups.iter().zip(&a.row_fold) {
                assert_eq!(*seen.entry(*g).or_insert(*f), *f, "group {g} split");
            }
            assert_eq!(a.groups.len(), seen.len());
            for (g, f) in &a.groups {
                assert_eq!(seen[g], *f);
            }
            // test sets partition the rows
            let total: usize = (0..k).map(|f| a.test_rows(f).len()).sum();
            assert_eq!(total, groups.len());
            assert_eq!(a.fold_rows.iter().sum::<usize>(), groups.len());
            for f in 0..k {
                assert_eq!(a.fold_rows[f], a.test_rows(f).len());
                assert_eq!(a.test_rows(f).len() + a.train_rows(f).len(), groups.len());
            }
            // balance: largest fold exceeds the smallest by at most the largest group (LPT guarantee)
            let mut sizes = std::collections::BTreeMap::new();
            for g in &groups {
                *sizes.entry(*g).or_insert(0usize) += 1;
            }
            let gmax = *sizes.values().max().unwrap();
            let spread = a.fold_rows.iter().max().unwrap() - a.fold_rows.iter().min().unwrap();
            assert!(
                spread <= gmax,
                "seed {seed} k {k}: spread {spread} > largest group {gmax}"
            );
        }
    }
}

#[test]
fn group_folds_are_deterministic_and_independent_of_row_order() {
    let groups = random_groups(5, 25, 400);
    let a = GroupKFold::assign(&groups, 5, 42).unwrap();
    let b = GroupKFold::assign(&groups, 5, 42).unwrap();
    assert_eq!(a, b);
    let mut rev = groups.clone();
    rev.reverse();
    let c = GroupKFold::assign(&rev, 5, 42).unwrap();
    assert_eq!(
        a.groups, c.groups,
        "assignment of groups must not depend on row order"
    );
    // another seed changes something (equal-sized groups give the seed room)
    let eq: Vec<u32> = (0..60).map(|i| i / 2).collect(); // 30 groups of 2
    assert_ne!(
        GroupKFold::assign(&eq, 5, 1).unwrap().groups,
        GroupKFold::assign(&eq, 5, 2).unwrap().groups
    );
}

#[test]
fn group_folds_refuse_too_few_groups() {
    assert!(GroupKFold::assign(&[1, 1, 2, 2], 3, 0).is_err());
    assert!(GroupKFold::assign(&[1, 2, 3], 1, 0).is_err());
    assert!(GroupKFold::assign(&[1, 2], 2, 0).is_ok());
}

#[test]
fn lambda_grid_helpers() {
    let g = LambdaGrid::log_spaced(0.01, 100.0, 5).unwrap();
    let v = g.values();
    assert_eq!(v.len(), 5);
    assert_eq!(v[0], 0.01);
    assert_eq!(v[4], 100.0);
    assert!((v[2] - 1.0).abs() < 1e-12);
    for w in v.windows(2) {
        assert!((w[1] / w[0] - (1e4f64).powf(0.25)).abs() < 1e-9);
    }
    assert_eq!(
        LambdaGrid::log_spaced(2.0, 2.0, 1).unwrap().values(),
        &[2.0]
    );
    assert!(LambdaGrid::log_spaced(0.0, 1.0, 3).is_err());
    assert!(LambdaGrid::log_spaced(2.0, 1.0, 3).is_err());
    assert!(LambdaGrid::log_spaced(1.0, 2.0, 0).is_err());
    assert!(LambdaGrid::from_values(&[]).is_err());
    assert_eq!(
        LambdaGrid::from_values(&[3.0, 1.0, 1.0]).unwrap().values(),
        &[1.0, 3.0]
    );
}

// ---------------------------------------------------------------- (e) PAV

/// The isotonic fit in closed form: f_i = max_{s <= i} min_{t >= i} mean(y[s..=t]) (min-max formula).
fn minmax_isotonic(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    (0..n)
        .map(|i| {
            (0..=i)
                .map(|s| {
                    (i..n)
                        .map(|t| y[s..=t].iter().sum::<f64>() / (t - s + 1) as f64)
                        .fold(f64::INFINITY, f64::min)
                })
                .fold(f64::NEG_INFINITY, f64::max)
        })
        .collect()
}

/// Brute force: best sum of squares over all splits into consecutive blocks with non-decreasing block means.
fn brute_force_sse(y: &[f64]) -> f64 {
    let n = y.len();
    let mut best = f64::INFINITY;
    for mask in 0u32..(1 << (n - 1)) {
        let mut blocks = vec![];
        let mut start = 0;
        for i in 0..n - 1 {
            if mask >> i & 1 == 1 {
                blocks.push(&y[start..=i]);
                start = i + 1;
            }
        }
        blocks.push(&y[start..]);
        let means: Vec<f64> = blocks
            .iter()
            .map(|b| b.iter().sum::<f64>() / b.len() as f64)
            .collect();
        if means.windows(2).all(|w| w[0] <= w[1]) {
            let sse: f64 = blocks
                .iter()
                .zip(&means)
                .map(|(b, m)| b.iter().map(|v| (v - m).powi(2)).sum::<f64>())
                .sum();
            best = best.min(sse);
        }
    }
    best
}

#[test]
fn pav_matches_the_minmax_formula_and_brute_force() {
    let mut r = Rng(77);
    for trial in 0..200 {
        let n = 2 + (trial % 7); // up to 8: brute force enumerates 2^(n-1) splits
        let x: Vec<f64> = (0..n).map(|i| i as f64).collect(); // distinct, ascending
        let y: Vec<bool> = (0..n).map(|_| r.unif() < 0.5).collect();
        let yf: Vec<f64> = y.iter().map(|v| f64::from(u8::from(*v))).collect();
        let iso = Isotonic::fit(&x, &y).unwrap();
        let fit: Vec<f64> = x.iter().map(|v| iso.predict(*v)).collect();
        let expect = minmax_isotonic(&yf);
        for (a, b) in fit.iter().zip(&expect) {
            assert!((a - b).abs() < 1e-12, "{y:?}: {fit:?} vs {expect:?}");
        }
        assert!(
            fit.windows(2).all(|w| w[0] <= w[1]),
            "not monotone: {fit:?}"
        );
        let sse: f64 = fit.iter().zip(&yf).map(|(a, b)| (a - b).powi(2)).sum();
        assert!(
            (sse - brute_force_sse(&yf)).abs() < 1e-12,
            "{y:?}: sse {sse} vs {}",
            brute_force_sse(&yf)
        );
    }
}

#[test]
fn pav_unsorted_input_and_ties_in_x_are_pooled() {
    // x = 3,1,2,2 ; y = T,F,T,F -> sorted: (1,F), (2,T),(2,F) pooled to 0.5, (3,T)
    let iso = Isotonic::fit(&[3.0, 1.0, 2.0, 2.0], &[true, false, true, false]).unwrap();
    assert_eq!(iso.predict(1.0), 0.0);
    assert_eq!(iso.predict(2.0), 0.5);
    assert_eq!(iso.predict(3.0), 1.0);
}

#[test]
fn isotonic_interpolates_linearly_and_clamps_outside_the_range() {
    let iso = Isotonic::fit(&[1.0, 2.0, 3.0, 4.0], &[false, false, true, true]).unwrap();
    // blocks: x in [1,2] -> 0 ; x in [3,4] -> 1 ; between 2 and 3: linear
    assert_eq!(iso.predict(1.5), 0.0);
    assert!((iso.predict(2.5) - 0.5).abs() < 1e-15);
    assert!((iso.predict(2.25) - 0.25).abs() < 1e-15);
    assert_eq!(iso.predict(-10.0), 0.0, "clamped below");
    assert_eq!(iso.predict(99.0), 1.0, "clamped above");
    assert_eq!(
        iso.blocks().iter().map(|b| b.2).collect::<Vec<_>>(),
        vec![0.0, 0.0, 1.0, 1.0]
    );
    assert!(Isotonic::fit(&[], &[]).is_err());
    assert!(Isotonic::fit(&[f64::NAN], &[true]).is_err());
}

proptest! {
    #[test]
    fn pav_output_is_monotone_and_preserves_the_mean(
        pts in proptest::collection::vec((0.0f64..1.0, any::<bool>()), 1..60)
    ) {
        let x: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let y: Vec<bool> = pts.iter().map(|p| p.1).collect();
        let iso = Isotonic::fit(&x, &y).unwrap();
        let mut sorted = x.clone();
        sorted.sort_by(f64::total_cmp);
        let fit: Vec<f64> = sorted.iter().map(|v| iso.predict(*v)).collect();
        prop_assert!(fit.windows(2).all(|w| w[0] <= w[1] + 1e-15));
        prop_assert!(fit.iter().all(|v| (0.0..=1.0).contains(v)));
        // PAV preserves the total (every block mean replaces its members)
        let mean_fit: f64 = x.iter().map(|v| iso.predict(*v)).sum::<f64>();
        let mean_y: f64 = y.iter().filter(|v| **v).count() as f64;
        prop_assert!((mean_fit - mean_y).abs() < 1e-9);
    }
}

// ---------------------------------------------------------------- (f) metrics

fn auroc_brute(s: &[f64], y: &[bool]) -> Option<f64> {
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..s.len() {
        for j in 0..s.len() {
            if y[i] && !y[j] {
                den += 1.0;
                num += if s[i] > s[j] {
                    1.0
                } else if s[i] == s[j] {
                    0.5
                } else {
                    0.0
                };
            }
        }
    }
    (den > 0.0).then_some(num / den)
}

#[test]
fn auroc_equals_the_mann_whitney_count_with_ties() {
    let mut r = Rng(5);
    for trial in 0..300 {
        let n = 2 + trial % 40;
        // few distinct values so ties are frequent
        let s: Vec<f64> = (0..n).map(|_| (r.next() % 5) as f64 / 4.0).collect();
        let y: Vec<bool> = (0..n).map(|_| r.unif() < 0.4).collect();
        match (metrics::auroc(&s, &y), auroc_brute(&s, &y)) {
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-12, "{s:?} {y:?}: {a} vs {b}"),
            (None, None) => {}
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(metrics::auroc(&[0.1, 0.2], &[true, true]), None);
    assert_eq!(metrics::auroc(&[0.1, 0.2], &[false, false]), None);
    assert_eq!(metrics::auroc(&[0.1, 0.9], &[false, true]), Some(1.0));
    assert_eq!(metrics::auroc(&[0.5, 0.5], &[false, true]), Some(0.5));
}

#[test]
fn auprc_hand_cases() {
    // ranked T F T F: AP = 1/2 * 1/1 + 1/2 * 2/3 = 5/6
    let ap = metrics::auprc(&[0.9, 0.8, 0.7, 0.6], &[true, false, true, false]).unwrap();
    assert!((ap - 5.0 / 6.0).abs() < 1e-15);
    // perfect ranking
    assert!((metrics::auprc(&[0.9, 0.8, 0.1], &[true, true, false]).unwrap() - 1.0).abs() < 1e-15);
    // a tie forms one threshold: scores 1,1,0 labels T,F,T -> 1/2 * 1/2 + 1/2 * 2/3 = 7/12
    let ap = metrics::auprc(&[1.0, 1.0, 0.0], &[true, false, true]).unwrap();
    assert!((ap - 7.0 / 12.0).abs() < 1e-15);
    // all tied: precision at the single threshold is the prevalence
    assert!(
        (metrics::auprc(&[0.3; 4], &[true, false, false, false]).unwrap() - 0.25).abs() < 1e-15
    );
    assert_eq!(metrics::auprc(&[0.3, 0.2], &[false, false]), None);
}

#[test]
fn brier_and_log_loss_hand_cases() {
    let (p, y) = ([0.9, 0.2], [true, false]);
    assert!((metrics::brier(&p, &y) - 0.025).abs() < 1e-15);
    let ll = -(0.9f64.ln() + 0.8f64.ln()) / 2.0;
    assert!((metrics::log_loss(&p, &y) - ll).abs() < 1e-15);
    // exact 0 / 1 predictions are clipped: finite
    assert!(metrics::log_loss(&[0.0, 1.0], &[true, false]).is_finite());
    let m = metrics::compute(&p, &y).unwrap();
    assert_eq!((m.n, m.n_pos), (2, 1));
    assert_eq!(m.auroc, Some(1.0));
    assert!(metrics::compute(&[], &[]).is_err());
    assert!(metrics::compute(&[f64::NAN], &[true]).is_err());
    assert!(metrics::compute(&[0.5], &[true, false]).is_err());
}

#[test]
fn reliability_curve_hand_case_and_refusals() {
    let p = [0.05, 0.15, 0.15, 0.95, 1.0, 0.0];
    let y = [false, false, true, true, true, false];
    let bins = metrics::reliability_curve(&p, &y, &[0.0, 0.1, 0.5, 1.0]).unwrap();
    assert_eq!(bins.len(), 3);
    assert_eq!(bins[0].n, 2); // 0.05 and 0.0
    assert_eq!(bins[0].observed, Some(0.0));
    assert!((bins[0].mean_predicted.unwrap() - 0.025).abs() < 1e-15);
    assert_eq!(bins[1].n, 2); // the two 0.15
    assert_eq!(bins[1].observed, Some(0.5));
    assert_eq!(bins[2].n, 2); // 0.95 and 1.0 (last bin includes 1)
    assert_eq!(bins[2].observed, Some(1.0));
    assert_eq!(
        bins.iter().map(|b| b.n).sum::<usize>(),
        p.len(),
        "nothing dropped"
    );
    // empty bin: None, not 0
    let b = metrics::reliability_curve(&[0.1], &[true], &[0.0, 0.5, 1.0]).unwrap();
    assert_eq!(
        (b[1].n, b[1].observed, b[1].mean_predicted),
        (0, None, None)
    );
    assert!(metrics::reliability_curve(&p, &y, &[0.1, 1.0]).is_err());
    assert!(metrics::reliability_curve(&p, &y, &[0.0, 0.5, 0.5, 1.0]).is_err());
    assert!(metrics::reliability_curve(&[1.5], &[true], &[0.0, 1.0]).is_err());
    assert_eq!(
        metrics::equal_width_edges(4),
        vec![0.0, 0.25, 0.5, 0.75, 1.0]
    );
}

#[test]
fn per_group_breakdown() {
    let p = [0.9, 0.1, 0.8, 0.7, 0.2];
    let y = [true, false, true, true, false];
    let g = ["CMGC", "CMGC", "AGC", "AGC", "AGC"];
    let out = metrics::per_group(&p, &y, &g).unwrap();
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].0, "AGC");
    assert_eq!(out[0].1.n, 3);
    assert_eq!(out[1].1.auroc, Some(1.0));
    assert!(metrics::per_group(&p, &y, &g[..3]).is_err());
    // a one-class group is kept with AUROC None
    let out = metrics::per_group(&[0.1, 0.2], &[true, true], &[1, 2]).unwrap();
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].1.auroc, None);
}

proptest! {
    #[test]
    fn auroc_flips_under_negated_scores(
        pts in proptest::collection::vec((0u8..6, any::<bool>()), 2..50)
    ) {
        let s: Vec<f64> = pts.iter().map(|p| f64::from(p.0)).collect();
        let y: Vec<bool> = pts.iter().map(|p| p.1).collect();
        let neg: Vec<f64> = s.iter().map(|v| -v).collect();
        match (metrics::auroc(&s, &y), metrics::auroc(&neg, &y)) {
            (Some(a), Some(b)) => {
                prop_assert!((a + b - 1.0).abs() < 1e-12);
                prop_assert!((a - auroc_brute(&s, &y).unwrap()).abs() < 1e-12);
                prop_assert!((0.0..=1.0).contains(&a));
            }
            (None, None) => {}
            _ => prop_assert!(false),
        }
        if let Some(ap) = metrics::auprc(&s, &y) {
            prop_assert!((0.0..=1.0 + 1e-12).contains(&ap));
        }
    }
}

// ---------------------------------------------------------------- features

#[test]
fn missing_context_is_imputed_with_an_indicator_never_silently() {
    let row = |label, ctx: Vec<Option<f64>>, gate| LinkRow {
        label,
        kinase: 1,
        protein: 2,
        percentile: 50.0,
        log2_score: 1.5,
        context: ctx,
        gate,
    };
    let rows = vec![
        row(true, vec![Some(0.2), None], Some(true)),
        row(false, vec![None, Some(0.4)], Some(false)),
        row(false, vec![Some(0.0), Some(0.1)], None),
    ];
    let spec = FeatureSpec {
        networks: vec!["omnipath".into(), "string".into()],
        include_gate: true,
        percentile_clip: 1e-3,
    };
    let ds = build_dataset(&rows, &spec).unwrap();
    assert_eq!(
        ds.names,
        [
            "logit_percentile",
            "log2_score",
            "context_omnipath",
            "missing_omnipath",
            "context_string",
            "missing_string",
            "gate",
            "gate_missing"
        ]
    );
    let r = |i: usize| &ds.x[i * 8..(i + 1) * 8];
    assert!((r(0)[0]).abs() < 1e-15, "logit(0.5) = 0");
    assert_eq!(&r(0)[2..], &[0.2, 0.0, 0.0, 1.0, 1.0, 0.0]);
    assert_eq!(&r(1)[2..], &[0.0, 1.0, 0.4, 0.0, 0.0, 0.0]);
    // a real zero context and a missing one are distinguishable
    assert_eq!(&r(2)[2..4], &[0.0, 0.0]);
    assert_eq!(&r(2)[6..], &[0.0, 1.0], "null gate: 0 plus indicator");
    assert_eq!(
        ds.imputed,
        vec![
            ("context_omnipath".to_string(), 1),
            ("context_string".to_string(), 1),
            ("gate".to_string(), 1)
        ]
    );
    // percentile clip: exact 0 and 100 stay finite
    let mut edge = rows[0].clone();
    edge.percentile = 0.0;
    let mut edge2 = rows[0].clone();
    edge2.percentile = 100.0;
    let ds = build_dataset(
        &[edge, edge2],
        &FeatureSpec {
            networks: vec!["omnipath".into(), "string".into()],
            include_gate: true,
            percentile_clip: 1e-3,
        },
    )
    .unwrap();
    assert!((ds.x[0] + (999.0f64).ln()).abs() < 1e-12);
    assert!((ds.x[8] - (999.0f64).ln()).abs() < 1e-12);
    // bad input is refused
    let bad = FeatureSpec {
        networks: vec![],
        include_gate: false,
        percentile_clip: 0.0,
    };
    assert!(build_dataset(&rows, &bad).is_err());
    let wrong_len = FeatureSpec {
        networks: vec!["a".into()],
        include_gate: false,
        percentile_clip: 0.01,
    };
    assert!(build_dataset(&rows, &wrong_len).is_err());
}

#[test]
fn standardiser_uses_the_given_rows_and_handles_constant_columns() {
    let x = [1.0, 5.0, 3.0, 5.0, 5.0, 5.0]; // 3 rows x 2 cols; col 1 constant
    let st = Standardiser::fit(&x, 3, 2);
    assert!((st.mean[0] - 3.0).abs() < 1e-15);
    assert!((st.sd[0] - (8.0f64 / 3.0).sqrt()).abs() < 1e-15);
    assert_eq!(st.constant, vec![false, true]);
    let z = st.apply(&x);
    assert!((z[0] + 2.0 / (8.0f64 / 3.0).sqrt()).abs() < 1e-15);
    assert!(z[1].abs() < 1e-15 && z[3].abs() < 1e-15);
    // applied to new data it uses the stored training numbers
    assert!((st.apply(&[3.0, 5.0])[0]).abs() < 1e-15);
}

// ---------------------------------------------------------------- cross-validation

/// Synthetic links: `n_kin` kinases x `n_prot` proteins; the label depends on the features (planted signal) and on a
/// kinase effect, so held-out kinases are a fair test.
fn synthetic(seed: u64, n_kin: u32, n_prot: u32, signal: f64) -> Dataset {
    let mut r = Rng(seed);
    let kin_effect: Vec<f64> = (0..n_kin).map(|_| 0.5 * r.normal()).collect();
    let mut rows = Vec::new();
    for k in 0..n_kin {
        for s in 0..n_prot {
            if r.unif() < 0.5 {
                continue; // not every pair exists
            }
            let pct = 100.0 * r.unif();
            let score = r.normal();
            let ctx_o = if r.unif() < 0.2 { None } else { Some(r.unif()) };
            let ctx_s = if r.unif() < 0.4 { None } else { Some(r.unif()) };
            let gate = match r.next() % 5 {
                0 => None,
                1 => Some(false),
                _ => Some(true),
            };
            let eta = -2.0
                + signal * ((pct / 100.0 - 0.5) * 4.0 + 0.8 * score + 1.5 * ctx_o.unwrap_or(0.0))
                + kin_effect[k as usize];
            rows.push(LinkRow {
                label: r.unif() < sigmoid(eta),
                kinase: k,
                protein: s,
                percentile: pct,
                log2_score: score,
                context: vec![ctx_o, ctx_s],
                gate,
            });
        }
    }
    build_dataset(
        &rows,
        &FeatureSpec {
            networks: vec!["omnipath".into(), "string".into()],
            include_gate: true,
            percentile_clip: 1e-3,
        },
    )
    .unwrap()
}

fn config(grouping: Grouping) -> CvConfig {
    CvConfig {
        grouping,
        outer_k: 4,
        inner_k: 3,
        seed: 7,
        lambda_grid: LambdaGrid::log_spaced(0.1, 1000.0, 6).unwrap(),
        fit: FitOptions::default(),
        weighting: ClassWeighting::None,
        isotonic: IsotonicMode::Auto,
        reliability_edges: metrics::equal_width_edges(5),
    }
}

#[test]
fn cross_validation_recovers_a_planted_signal_on_held_out_groups() {
    let ds = synthetic(1, 24, 60, 1.0);
    for grouping in [Grouping::Kinase, Grouping::Protein] {
        let rep = cross_validate(&ds, &config(grouping)).unwrap();
        assert_eq!(rep.folds.len(), 4);
        assert_eq!(rep.oof.len(), ds.n());
        assert!(rep.oof.iter().all(|p| (0.0..=1.0).contains(p)));
        assert!(
            rep.pooled.auroc.unwrap() > 0.75,
            "{grouping:?}: {:?}",
            rep.pooled
        );
        let base = rep.pooled.n_pos as f64 / rep.pooled.n as f64;
        assert!(
            rep.pooled.brier < base * (1.0 - base),
            "model must beat the base rate: {:?}",
            rep.pooled
        );
        assert_eq!(rep.reliability.iter().map(|b| b.n).sum::<usize>(), ds.n());
        for f in &rep.folds {
            assert!(ds.names.len() == f.calibrator.model.coef.len());
            assert!(cfg_grid_contains(&config(grouping), f.calibrator.lambda));
            assert_eq!(f.calibrator.lambda_scores.len(), 6);
            assert_eq!(f.calibrator.nonconverged_fits, 0);
            assert!(f.calibrator.inner_assignment.k <= 3);
            assert!(f.calibrator.isotonic_decision.evaluated);
            assert_eq!(
                f.calibrator.isotonic.is_some(),
                f.calibrator.isotonic_decision.used
            );
        }
        // the stored assignment is the one used
        let a = GroupKFold::assign(ds.groups(grouping), 4, 7).unwrap();
        assert_eq!(rep.assignment, a);
    }
    // without signal, held-out AUROC is near 0.5
    let noise = synthetic(2, 24, 60, 0.0);
    let rep = cross_validate(&noise, &config(Grouping::Kinase)).unwrap();
    assert!(
        (rep.pooled.auroc.unwrap() - 0.5).abs() < 0.1,
        "{:?}",
        rep.pooled
    );
}

fn cfg_grid_contains(c: &CvConfig, l: f64) -> bool {
    c.lambda_grid.values().contains(&l)
}

#[test]
fn chosen_lambda_has_the_lowest_inner_score_and_ties_go_to_the_larger() {
    let ds = synthetic(3, 20, 50, 1.0);
    let rep = cross_validate(&ds, &config(Grouping::Kinase)).unwrap();
    for f in &rep.folds {
        let min = f
            .calibrator
            .lambda_scores
            .iter()
            .map(|s| s.1)
            .fold(f64::INFINITY, f64::min);
        let chosen = f
            .calibrator
            .lambda_scores
            .iter()
            .find(|s| s.0 == f.calibrator.lambda)
            .unwrap();
        assert_eq!(chosen.1, min);
    }
    // a one-value grid is the choice
    let mut c = config(Grouping::Kinase);
    c.lambda_grid = LambdaGrid::from_values(&[3.0]).unwrap();
    let rep = cross_validate(&ds, &c).unwrap();
    assert!(rep.folds.iter().all(|f| f.calibrator.lambda == 3.0));
}

#[test]
fn leakage_changing_held_out_labels_changes_nothing_that_was_fitted() {
    let ds = synthetic(4, 20, 50, 1.0);
    let cfg = config(Grouping::Kinase);
    let base = cross_validate(&ds, &cfg).unwrap();
    // flip every label of the groups held out in fold 0
    let mut flipped = ds.clone();
    for i in base.assignment.test_rows(0) {
        flipped.y[i] = !flipped.y[i];
    }
    let again = cross_validate(&flipped, &cfg).unwrap();
    assert_eq!(
        base.assignment, again.assignment,
        "folds depend on groups, not labels"
    );
    // fold 0 never saw those labels: the whole fitted calibrator (standardiser, model, lambda scores, isotonic
    // decision, inner folds) is bit-identical; only its test metrics move
    assert_eq!(base.folds[0].calibrator, again.folds[0].calibrator);
    assert_ne!(base.folds[0].metrics, again.folds[0].metrics);
    // sanity: the other folds trained on the flipped labels, so they do differ
    assert_ne!(
        base.folds[1].calibrator.model,
        again.folds[1].calibrator.model
    );
    // predictions for fold 0's rows are identical (same model, same features)
    for i in base.assignment.test_rows(0) {
        assert_eq!(base.oof[i], again.oof[i]);
    }
}

#[test]
fn cross_validation_is_reproducible() {
    let ds = synthetic(5, 18, 40, 1.0);
    let cfg = config(Grouping::Protein);
    let a = cross_validate(&ds, &cfg).unwrap();
    let b = cross_validate(&ds, &cfg).unwrap();
    assert_eq!(a, b);
    let mut other = cfg.clone();
    other.seed = 8;
    assert_ne!(
        cross_validate(&ds, &other).unwrap().assignment,
        a.assignment
    );
}

#[test]
fn fit_calibrator_on_all_rows_matches_the_documented_steps() {
    let ds = synthetic(6, 16, 40, 1.0);
    let cfg = config(Grouping::Kinase);
    let cal = fit_calibrator(&ds, &cfg).unwrap();
    assert_eq!(cal, fit_calibrator(&ds, &cfg).unwrap());
    let p = cal.predict(&ds.x);
    assert_eq!(p.len(), ds.n());
    assert!(p.iter().all(|v| (0.0..=1.0).contains(v)));
    assert!(cal.model.report.converged);
    // standardiser comes from all rows
    assert_eq!(cal.standardiser, Standardiser::fit(&ds.x, ds.n(), ds.p()));
}

#[test]
fn isotonic_off_never_uses_it_and_auto_is_used_only_when_brier_improves() {
    let ds = synthetic(7, 20, 50, 1.0);
    let mut off = config(Grouping::Kinase);
    off.isotonic = IsotonicMode::Off;
    let rep = cross_validate(&ds, &off).unwrap();
    assert!(
        rep.folds
            .iter()
            .all(|f| f.calibrator.isotonic.is_none() && !f.calibrator.isotonic_decision.evaluated)
    );
    let rep = cross_validate(&ds, &config(Grouping::Kinase)).unwrap();
    for f in &rep.folds {
        let d = &f.calibrator.isotonic_decision;
        assert_eq!(d.used, d.brier_isotonic.unwrap() < d.brier_raw.unwrap());
    }
    // balanced class weights distort probabilities; the isotonic step should then be chosen in some fold
    let mut bal = config(Grouping::Kinase);
    bal.weighting = ClassWeighting::Balanced;
    let rep = cross_validate(&ds, &bal).unwrap();
    assert!(
        rep.folds.iter().any(|f| f.calibrator.isotonic.is_some()),
        "balanced weights should call for recalibration"
    );
    let base = rep.pooled.n_pos as f64 / rep.pooled.n as f64;
    assert!(rep.pooled.brier < base * (1.0 - base));
}

#[test]
fn cross_validation_refuses_what_it_cannot_do() {
    let ds = synthetic(8, 3, 40, 1.0);
    let mut c = config(Grouping::Kinase);
    c.outer_k = 5; // only 3 kinases
    assert!(cross_validate(&ds, &c).is_err());
    c.outer_k = 3; // 2 training kinases, inner_k capped at 2
    assert!(cross_validate(&ds, &c).is_ok());
    let mut c = config(Grouping::Kinase);
    c.reliability_edges = vec![0.2, 1.0];
    assert!(cross_validate(&synthetic(8, 12, 40, 1.0), &c).is_err());
}
