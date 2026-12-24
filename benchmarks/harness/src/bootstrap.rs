//! A group bootstrap of pooled held-out metrics (issue #17, item 3; pre-registered in
//! `benchmarks/results/GRIDS_FOLLOWUPS.toml`).
//!
//! **What is resampled.** The unit is a *group* of the split that was held out: a whole kinase for the primary split,
//! a whole substrate protein for the secondary one. A replicate draws as many groups as there are, with replacement,
//! and takes every row of each draw (a group drawn twice counts twice). The same draws are used for every arm, so the
//! change of an arm against the base arm is paired.
//!
//! **What it covers.** Only the held-out predictions are resampled: nothing is refitted. The interval therefore
//! covers the sampling of the test groups and not the variance of the fit or of the fold assignment (the seeds of the
//! repeated runs show that).
//!
//! The interval is the percentile interval of the replicates: the value at fraction `q` of the sorted replicates,
//! linearly interpolated between neighbours (`q * (n - 1)`). A replicate in which a metric is undefined (one class)
//! is not used for that metric and is counted.
//!
//! No Kinase Library value is read or written here: the inputs are held-out probabilities and labels, the output are
//! aggregates.

use ptmlink::calibrate::metrics;
use rayon::prelude::*;
use serde_json::{Value, json};
use std::collections::BTreeMap;

/// The settings of a bootstrap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootstrapSettings {
    /// Number of replicates.
    pub replicates: usize,
    /// Seed of the draws.
    pub seed: u64,
    /// Lower fraction of the interval (for example 0.025).
    pub lower: f64,
    /// Upper fraction (for example 0.975).
    pub upper: f64,
}

/// A point estimate with its percentile interval.
#[derive(Debug, Clone, PartialEq)]
pub struct Interval {
    /// The value on the full held-out set.
    pub point: Option<f64>,
    /// Lower end.
    pub lo: Option<f64>,
    /// Upper end.
    pub hi: Option<f64>,
    /// Replicates in which the value was defined.
    pub n_used: usize,
}

/// The bootstrap of one arm.
#[derive(Debug, Clone, PartialEq)]
pub struct ArmBootstrap {
    /// The arm's name.
    pub arm: String,
    /// Pooled AUPRC.
    pub auprc: Interval,
    /// Pooled AUROC.
    pub auroc: Interval,
    /// Pooled Brier score.
    pub brier: Interval,
    /// Change of AUPRC against the base arm (`None` for the base itself).
    pub delta_auprc: Option<Interval>,
    /// Change of AUROC against the base arm.
    pub delta_auroc: Option<Interval>,
}

/// splitmix64: a small, fixed generator so that the draws depend on nothing but the seed.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `0..n` (rejection sampling, no modulo bias).
    fn below(&mut self, n: usize) -> usize {
        let n = n as u64;
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let v = self.next();
            if v < zone {
                return (v % n) as usize;
            }
        }
    }
}

/// The value at fraction `q` of `sorted` (ascending), linearly interpolated at `q * (n - 1)`. `None` when empty.
pub fn quantile(sorted: &[f64], q: f64) -> Option<f64> {
    if sorted.is_empty() {
        return None;
    }
    let pos = q.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let (i, frac) = (pos.floor() as usize, pos - pos.floor());
    let j = (i + 1).min(sorted.len() - 1);
    Some(sorted[i] + (sorted[j] - sorted[i]) * frac)
}

fn interval(point: Option<f64>, mut vals: Vec<f64>, s: &BootstrapSettings) -> Interval {
    vals.sort_by(f64::total_cmp);
    Interval {
        point,
        lo: quantile(&vals, s.lower),
        hi: quantile(&vals, s.upper),
        n_used: vals.len(),
    }
}

type Triple = (Option<f64>, Option<f64>, f64);

fn triple(score: &[f64], label: &[bool]) -> Result<Triple, String> {
    let m = metrics::compute(score, label).map_err(|e| e.to_string())?;
    Ok((m.auprc, m.auroc, m.brier))
}

/// The group bootstrap of several arms on the same rows. `arms` are `(name, held-out score)`; `group` is the group of
/// each row; `base` is the index in `arms` of the arm the changes are taken against.
///
/// # Errors
/// Mismatched lengths, no rows, a non-finite score, or no replicates.
pub fn group_bootstrap(
    arms: &[(String, &[f64])],
    label: &[bool],
    group: &[u32],
    base: Option<usize>,
    s: &BootstrapSettings,
) -> Result<Vec<ArmBootstrap>, String> {
    let n = label.len();
    if n == 0 || group.len() != n || arms.iter().any(|(_, v)| v.len() != n) {
        return Err("bootstrap: rows, labels and groups must have the same non-zero length".into());
    }
    if s.replicates == 0 {
        return Err("bootstrap: at least one replicate".into());
    }
    if !(0.0 <= s.lower && s.lower < s.upper && s.upper <= 1.0) {
        return Err("bootstrap: need 0 <= lower < upper <= 1".into());
    }
    // rows of each group, in the order of the first appearance of the group's id (a BTreeMap: deterministic)
    let mut by: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, g) in group.iter().enumerate() {
        by.entry(*g).or_default().push(i);
    }
    let rows_of: Vec<Vec<usize>> = by.into_values().collect();
    let g = rows_of.len();

    let point: Vec<Triple> = arms
        .iter()
        .map(|(_, sc)| triple(sc, label))
        .collect::<Result<_, _>>()?;

    // one replicate: the triple of every arm
    let reps: Vec<Result<Vec<Triple>, String>> = (0..s.replicates)
        .into_par_iter()
        .map(|b| {
            let mut rng = SplitMix(s.seed ^ (b as u64).wrapping_mul(0xD6E8_FEB8_6659_FD93));
            let mut idx: Vec<usize> = Vec::with_capacity(n);
            for _ in 0..g {
                idx.extend_from_slice(&rows_of[rng.below(g)]);
            }
            let lab: Vec<bool> = idx.iter().map(|i| label[*i]).collect();
            arms.iter()
                .map(|(_, sc)| {
                    let v: Vec<f64> = idx.iter().map(|i| sc[*i]).collect();
                    triple(&v, &lab)
                })
                .collect()
        })
        .collect();
    let reps: Vec<Vec<Triple>> = reps.into_iter().collect::<Result<_, _>>()?;

    let col = |a: usize, f: &dyn Fn(&Triple) -> Option<f64>| -> Vec<f64> {
        reps.iter().filter_map(|r| f(&r[a])).collect()
    };
    let mut out = Vec::new();
    for (a, (name, _)) in arms.iter().enumerate() {
        let delta = |f: &dyn Fn(&Triple) -> Option<f64>| -> Option<Interval> {
            let b = base?;
            if b == a {
                return None;
            }
            let p = match (f(&point[a]), f(&point[b])) {
                (Some(x), Some(y)) => Some(x - y),
                _ => None,
            };
            let d: Vec<f64> = reps
                .iter()
                .filter_map(|r| match (f(&r[a]), f(&r[b])) {
                    (Some(x), Some(y)) => Some(x - y),
                    _ => None,
                })
                .collect();
            Some(interval(p, d, s))
        };
        out.push(ArmBootstrap {
            arm: name.clone(),
            auprc: interval(point[a].0, col(a, &|t| t.0), s),
            auroc: interval(point[a].1, col(a, &|t| t.1), s),
            brier: interval(Some(point[a].2), col(a, &|t| Some(t.2)), s),
            delta_auprc: delta(&|t| t.0),
            delta_auroc: delta(&|t| t.1),
        });
    }
    Ok(out)
}

fn interval_json(i: &Interval) -> Value {
    json!({"point": i.point, "lo": i.lo, "hi": i.hi, "replicates_used": i.n_used})
}

/// The JSON of one split's bootstrap.
pub fn arms_json(v: &[ArmBootstrap]) -> Value {
    let mut m = serde_json::Map::new();
    for a in v {
        m.insert(
            a.arm.clone(),
            json!({
                "auprc": interval_json(&a.auprc),
                "auroc": interval_json(&a.auroc),
                "brier": interval_json(&a.brier),
                "delta_auprc_vs_base": a.delta_auprc.as_ref().map(interval_json),
                "delta_auroc_vs_base": a.delta_auroc.as_ref().map(interval_json),
            }),
        );
    }
    Value::Object(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings(reps: usize, seed: u64) -> BootstrapSettings {
        BootstrapSettings {
            replicates: reps,
            seed,
            lower: 0.025,
            upper: 0.975,
        }
    }

    #[test]
    fn quantile_by_hand() {
        let v = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(quantile(&v, 0.0), Some(1.0));
        assert_eq!(quantile(&v, 1.0), Some(5.0));
        assert_eq!(quantile(&v, 0.5), Some(3.0));
        // 0.125 * 4 = 0.5: halfway between 1 and 2
        assert_eq!(quantile(&v, 0.125), Some(1.5));
        assert_eq!(quantile(&[], 0.5), None);
        assert_eq!(quantile(&[7.0], 0.9), Some(7.0));
    }

    #[test]
    fn the_generator_is_the_published_splitmix64() {
        // the first outputs of splitmix64 from state 0 (Vigna's reference implementation)
        let mut r = SplitMix(0);
        assert_eq!(r.next(), 0xE220_A839_7B1D_CDAF);
        assert_eq!(r.next(), 0x6E78_9E6A_A1B9_65F4);
    }

    /// 6 groups of 4 rows; the score ranks the positives first in every group.
    fn separable() -> (Vec<f64>, Vec<bool>, Vec<u32>) {
        let mut sc = Vec::new();
        let mut lab = Vec::new();
        let mut grp = Vec::new();
        for g in 0..6u32 {
            for k in 0..4 {
                lab.push(k == 0);
                sc.push(if k == 0 { 0.9 } else { 0.1 + 0.01 * k as f64 });
                grp.push(g);
            }
        }
        (sc, lab, grp)
    }

    #[test]
    fn a_perfect_ranker_has_a_degenerate_interval_at_one() {
        let (sc, lab, grp) = separable();
        let r = group_bootstrap(&[("A".into(), &sc)], &lab, &grp, None, &settings(50, 1)).unwrap();
        for i in [&r[0].auprc, &r[0].auroc] {
            assert_eq!(i.point, Some(1.0));
            assert_eq!(i.lo, Some(1.0));
            assert_eq!(i.hi, Some(1.0));
            assert_eq!(i.n_used, 50);
        }
        assert!(r[0].delta_auprc.is_none());
    }

    #[test]
    fn the_same_seed_gives_the_same_draws_and_another_seed_does_not() {
        // a noisy score, so the interval has width
        let (_, lab, grp) = separable();
        let sc: Vec<f64> = (0..lab.len())
            .map(|i| ((i * 7919) % 101) as f64 / 101.0)
            .collect();
        let arms = [("A".to_string(), sc.as_slice())];
        let a = group_bootstrap(&arms, &lab, &grp, None, &settings(200, 5)).unwrap();
        let b = group_bootstrap(&arms, &lab, &grp, None, &settings(200, 5)).unwrap();
        let c = group_bootstrap(&arms, &lab, &grp, None, &settings(200, 6)).unwrap();
        assert_eq!(a, b);
        assert_ne!(a[0].auroc.lo, c[0].auroc.lo);
        let i = &a[0].auroc;
        assert!(i.lo.unwrap() < i.hi.unwrap(), "{i:?}");
    }

    #[test]
    fn a_group_is_drawn_whole_and_the_unit_is_the_group() {
        // Group 0 holds the only positive, group 1 only negatives. A replicate that does not draw group 0 has one
        // class and its AUPRC is undefined: it is counted out, never taken as 0. With 2 groups, P(no group 0 in 2
        // draws) = 1/4, so about a quarter of the replicates are not used.
        let lab = vec![true, false, false, false];
        let grp = vec![0, 0, 1, 1];
        let sc = vec![0.9, 0.2, 0.3, 0.1];
        let r =
            group_bootstrap(&[("A".into(), &sc)], &lab, &grp, None, &settings(2000, 3)).unwrap();
        let used = r[0].auprc.n_used as f64 / 2000.0;
        assert!((used - 0.75).abs() < 0.05, "used {used}");
        // inside group 0 the positive is always ranked first, so every defined replicate has AUPRC 1
        assert_eq!(r[0].auprc.lo, Some(1.0));
        assert_eq!(r[0].auprc.hi, Some(1.0));
    }

    #[test]
    fn the_change_against_the_base_is_paired() {
        let (sc, lab, grp) = separable();
        // the second arm is the first one: every paired change is exactly 0, whatever the draws
        let r = group_bootstrap(
            &[("A1".into(), &sc), ("A2".into(), &sc)],
            &lab,
            &grp,
            Some(0),
            &settings(40, 2),
        )
        .unwrap();
        assert!(r[0].delta_auprc.is_none());
        let d = r[1].delta_auroc.as_ref().unwrap();
        assert_eq!((d.point, d.lo, d.hi), (Some(0.0), Some(0.0), Some(0.0)));
    }

    #[test]
    fn bad_input_is_refused() {
        let s = settings(10, 1);
        assert!(
            group_bootstrap(
                &[("A".into(), &[0.5][..])],
                &[true, false],
                &[0, 1],
                None,
                &s
            )
            .is_err()
        );
        assert!(group_bootstrap(&[], &[], &[], None, &s).is_err());
        let sc = [0.5, 0.4];
        assert!(
            group_bootstrap(
                &[("A".into(), &sc[..])],
                &[true, false],
                &[0, 1],
                None,
                &settings(0, 1)
            )
            .is_err()
        );
    }
}
