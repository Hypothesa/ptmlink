//! Metrics on held-out rows (spec 5.5). Pure functions over a [`View`], so they can be checked against numbers worked
//! out by hand.
//!
//! * **AUPRC / AUROC, Brier, log-loss, reliability**: `ptmlink::calibrate::metrics` (tie-aware; AUPRC is average
//!   precision).
//! * **Precision at k per site**: the rows of one *unit* are the links of one site inside one outer fold (the site's
//!   held-out links). They are sorted by score, highest first, ties by the row's position; `precision@k` is the number
//!   of positives among the first `min(k, links in the unit)` divided by that number. A unit is **used** only when it
//!   holds at least one positive (a unit with none has nothing to find, and its precision would be 0 whatever the
//!   score); units not used are counted. The mean is over used units.
//! * **Coverage**: the share of sites that have at least one link scored at or above a threshold the caller gives.
//!   A site is counted once, over all its held-out links of all folds.
//! * **Per family**: AUROC and AUPRC of the pooled held-out rows of each family; a family with one class has a null
//!   AUROC and is listed with its counts.
//! * **Intervals**: the values of the outer folds, summarised by [`Summary`] (mean, sample sd, min, max). With few
//!   folds this is a rough spread, not a confidence interval; the report says so.

use ptmlink::calibrate::metrics::{self, Metrics, ReliabilityBin};
use std::collections::BTreeMap;

/// Held-out rows with what the metrics need, all columns of the same length.
#[derive(Debug, Clone, PartialEq)]
pub struct View {
    /// The score (a probability for the fitted arms).
    pub score: Vec<f64>,
    /// Curated pair.
    pub label: Vec<bool>,
    /// Site of the row.
    pub site: Vec<u32>,
    /// Outer fold in which the row was held out.
    pub fold: Vec<usize>,
    /// Family of the row's kinase (an index into a name list).
    pub family: Vec<u32>,
}

impl View {
    /// Rows.
    pub fn n(&self) -> usize {
        self.score.len()
    }

    /// The rows `idx`, in the order given.
    pub fn select(&self, idx: &[usize]) -> View {
        View {
            score: idx.iter().map(|i| self.score[*i]).collect(),
            label: idx.iter().map(|i| self.label[*i]).collect(),
            site: idx.iter().map(|i| self.site[*i]).collect(),
            fold: idx.iter().map(|i| self.fold[*i]).collect(),
            family: idx.iter().map(|i| self.family[*i]).collect(),
        }
    }

    /// The rows held out in `fold`.
    pub fn of_fold(&self, fold: usize) -> View {
        let idx: Vec<usize> = (0..self.n()).filter(|i| self.fold[*i] == fold).collect();
        self.select(&idx)
    }
}

/// Mean, sample sd, min and max of values; `None` values are counted and left out (never taken as zero).
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Values used.
    pub n: usize,
    /// Values that were null.
    pub n_null: usize,
    /// Mean.
    pub mean: Option<f64>,
    /// Sample standard deviation (null with fewer than two values).
    pub sd: Option<f64>,
    /// Smallest.
    pub min: Option<f64>,
    /// Largest.
    pub max: Option<f64>,
}

/// Summarise per-fold values.
pub fn summary(values: &[Option<f64>]) -> Summary {
    let v: Vec<f64> = values.iter().flatten().copied().collect();
    let n = v.len();
    let mean = (n > 0).then(|| v.iter().sum::<f64>() / n as f64);
    let sd = match (mean, n) {
        (Some(m), n) if n >= 2 => {
            Some((v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt())
        }
        _ => None,
    };
    Summary {
        n,
        n_null: values.len() - n,
        mean,
        sd,
        min: v.iter().copied().reduce(f64::min),
        max: v.iter().copied().reduce(f64::max),
    }
}

/// Precision at `k`, averaged over the used units.
#[derive(Debug, Clone, PartialEq)]
pub struct PrecisionAtK {
    /// `k`.
    pub k: usize,
    /// Mean precision over the used units; null when there are none.
    pub mean: Option<f64>,
    /// Units with at least one positive.
    pub units_used: usize,
    /// All units (site and fold with at least one link).
    pub units: usize,
}

/// Precision at each `k` of `ks` (see the module documentation).
pub fn precision_at_k(view: &View, ks: &[usize]) -> Vec<PrecisionAtK> {
    let mut units: BTreeMap<(usize, u32), Vec<usize>> = BTreeMap::new();
    for i in 0..view.n() {
        units
            .entry((view.fold[i], view.site[i]))
            .or_default()
            .push(i);
    }
    let total = units.len();
    let mut sums = vec![0.0; ks.len()];
    let mut used = 0usize;
    for rows in units.values() {
        if !rows.iter().any(|i| view.label[*i]) {
            continue;
        }
        used += 1;
        let mut order = rows.clone();
        // highest score first; ties by position (the row order of the view)
        order.sort_by(|a, b| view.score[*b].total_cmp(&view.score[*a]).then(a.cmp(b)));
        for (j, k) in ks.iter().enumerate() {
            let m = (*k).min(order.len());
            let hits = order[..m].iter().filter(|i| view.label[**i]).count();
            sums[j] += hits as f64 / m as f64;
        }
    }
    ks.iter()
        .enumerate()
        .map(|(j, k)| PrecisionAtK {
            k: *k,
            mean: (used > 0).then(|| sums[j] / used as f64),
            units_used: used,
            units: total,
        })
        .collect()
}

/// Coverage at a threshold.
#[derive(Debug, Clone, PartialEq)]
pub struct Coverage {
    /// The threshold.
    pub threshold: f64,
    /// Sites with at least one held-out link.
    pub sites: usize,
    /// Of them, sites with at least one link scoring at or above the threshold.
    pub covered: usize,
    /// `covered / sites`; null with no site.
    pub fraction: Option<f64>,
}

/// Coverage of the sites of `view` (see the module documentation).
pub fn coverage(view: &View, threshold: f64) -> Coverage {
    let mut sites: BTreeMap<u32, bool> = BTreeMap::new();
    for i in 0..view.n() {
        let e = sites.entry(view.site[i]).or_insert(false);
        *e |= view.score[i] >= threshold;
    }
    let covered = sites.values().filter(|c| **c).count();
    Coverage {
        threshold,
        sites: sites.len(),
        covered,
        fraction: (!sites.is_empty()).then_some(covered as f64 / sites.len() as f64),
    }
}

/// Metrics of one family.
#[derive(Debug, Clone, PartialEq)]
pub struct FamilyMetrics {
    /// The family's name.
    pub family: String,
    /// Metrics (AUROC null with one class).
    pub metrics: Metrics,
}

/// AUROC and AUPRC per family; `names[f]` is the name of family index `f`. Families in name order.
///
/// # Errors
/// Empty input.
pub fn per_family(view: &View, names: &[String]) -> Result<Vec<FamilyMetrics>, String> {
    let named: Vec<&str> = view
        .family
        .iter()
        .map(|f| names[*f as usize].as_str())
        .collect();
    let groups: Vec<String> = named.iter().map(|s| (*s).to_owned()).collect();
    metrics::per_group(&view.score, &view.label, &groups)
        .map(|v| {
            v.into_iter()
                .map(|(family, metrics)| FamilyMetrics { family, metrics })
                .collect()
        })
        .map_err(|e| e.to_string())
}

/// Everything reported for one (arm, split, row set).
#[derive(Debug, Clone, PartialEq)]
pub struct Evaluation {
    /// Pooled held-out metrics.
    pub pooled: Metrics,
    /// Reliability curve of the pooled scores (only for probabilities).
    pub reliability: Option<Vec<ReliabilityBin>>,
    /// Metrics of each outer fold, in fold order; `None` for a fold with no rows in the view.
    pub folds: Vec<Option<Metrics>>,
    /// AUPRC over the folds.
    pub auprc_folds: Summary,
    /// AUROC over the folds.
    pub auroc_folds: Summary,
    /// Precision at k.
    pub precision: Vec<PrecisionAtK>,
    /// Coverage.
    pub coverage: Coverage,
    /// Per family.
    pub families: Vec<FamilyMetrics>,
}

/// Evaluate `view`. `probability`: the scores are probabilities (Brier and reliability are then meaningful).
///
/// # Errors
/// Empty view, a non-finite score, or probabilities outside [0, 1] when `probability`.
pub fn evaluate(
    view: &View,
    n_folds: usize,
    family_names: &[String],
    ks: &[usize],
    coverage_threshold: f64,
    probability: bool,
) -> Result<Evaluation, String> {
    let pooled = metrics::compute(&view.score, &view.label).map_err(|e| e.to_string())?;
    let reliability = if probability {
        Some(
            metrics::reliability_curve(&view.score, &view.label, &metrics::equal_width_edges(10))
                .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };
    let mut folds = Vec::new();
    for f in 0..n_folds {
        let v = view.of_fold(f);
        folds.push(if v.n() == 0 {
            None
        } else {
            Some(metrics::compute(&v.score, &v.label).map_err(|e| e.to_string())?)
        });
    }
    let auprc_folds = summary(
        &folds
            .iter()
            .map(|m| m.as_ref().and_then(|m| m.auprc))
            .collect::<Vec<_>>(),
    );
    let auroc_folds = summary(
        &folds
            .iter()
            .map(|m| m.as_ref().and_then(|m| m.auroc))
            .collect::<Vec<_>>(),
    );
    Ok(Evaluation {
        pooled,
        reliability,
        folds,
        auprc_folds,
        auroc_folds,
        precision: precision_at_k(view, ks),
        coverage: coverage(view, coverage_threshold),
        families: per_family(view, family_names)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn view(score: &[f64], label: &[bool], site: &[u32], fold: &[usize]) -> View {
        View {
            score: score.to_vec(),
            label: label.to_vec(),
            site: site.to_vec(),
            fold: fold.to_vec(),
            family: vec![0; score.len()],
        }
    }

    #[test]
    fn precision_at_k_by_hand() {
        // fold 0, site 0: scores .9 .8 .7 .6 with labels F T F T
        //   p@1 = 0/1 = 0, p@3 = 1/3, p@10 = 2/4 (only 4 links: min(10, 4))
        // fold 0, site 1: scores .5 .4 labels T F: p@1 = 1, p@3 = 1/2, p@10 = 1/2
        // fold 1, site 0: two links, no positive: not used, counted
        let v = view(
            &[0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2],
            &[false, true, false, true, true, false, false, false],
            &[0, 0, 0, 0, 1, 1, 0, 0],
            &[0, 0, 0, 0, 0, 0, 1, 1],
        );
        let p = precision_at_k(&v, &[1, 3, 10]);
        assert_eq!((p[0].units, p[0].units_used), (3, 2));
        assert!((p[0].mean.unwrap() - (0.0 + 1.0) / 2.0).abs() < 1e-15);
        assert!((p[1].mean.unwrap() - (1.0 / 3.0 + 0.5) / 2.0).abs() < 1e-15);
        assert!((p[2].mean.unwrap() - (0.5 + 0.5) / 2.0).abs() < 1e-15);
    }

    #[test]
    fn precision_ties_go_by_position_and_are_deterministic() {
        // all scores equal: the first link in the view is "first"
        let v = view(
            &[0.5, 0.5, 0.5],
            &[false, true, false],
            &[0, 0, 0],
            &[0, 0, 0],
        );
        assert_eq!(precision_at_k(&v, &[1])[0].mean, Some(0.0));
        let v = view(
            &[0.5, 0.5, 0.5],
            &[true, false, false],
            &[0, 0, 0],
            &[0, 0, 0],
        );
        assert_eq!(precision_at_k(&v, &[1])[0].mean, Some(1.0));
    }

    #[test]
    fn no_positive_unit_gives_null_not_zero() {
        let v = view(&[0.5, 0.4], &[false, false], &[0, 0], &[0, 0]);
        let p = precision_at_k(&v, &[1]);
        assert_eq!(p[0].mean, None);
        assert_eq!((p[0].units, p[0].units_used), (1, 0));
    }

    #[test]
    fn coverage_counts_a_site_once_over_folds() {
        // site 0 has a link >= 0.5 in fold 1 only; site 1 has none; site 2 two links above
        let v = view(
            &[0.1, 0.6, 0.2, 0.9, 0.8],
            &[false; 5],
            &[0, 0, 1, 2, 2],
            &[0, 1, 0, 0, 1],
        );
        let c = coverage(&v, 0.5);
        assert_eq!((c.sites, c.covered), (3, 2));
        assert!((c.fraction.unwrap() - 2.0 / 3.0).abs() < 1e-15);
        // the threshold is inclusive
        assert_eq!(coverage(&v, 0.6).covered, 2);
        assert_eq!(coverage(&v, 0.61).covered, 1);
    }

    #[test]
    fn summary_by_hand_and_nulls_are_not_zero() {
        let s = summary(&[Some(0.2), None, Some(0.4), Some(0.6)]);
        assert_eq!((s.n, s.n_null), (3, 1));
        assert!((s.mean.unwrap() - 0.4).abs() < 1e-15);
        assert!((s.sd.unwrap() - 0.2).abs() < 1e-15);
        assert_eq!((s.min, s.max), (Some(0.2), Some(0.6)));
        let one = summary(&[Some(1.0)]);
        assert_eq!(one.sd, None);
        let none = summary(&[None]);
        assert_eq!((none.mean, none.n), (None, 0));
    }

    #[test]
    fn auroc_auprc_by_hand() {
        // scores .9 .8 .7 .6, labels T F T F: AUROC = 3/4; AP = (1/2)*(1/1) + (1/2)*(2/3)
        let v = view(
            &[0.9, 0.8, 0.7, 0.6],
            &[true, false, true, false],
            &[0; 4],
            &[0; 4],
        );
        let e = evaluate(&v, 1, &["x".to_string()], &[1], 0.5, true).unwrap();
        assert!((e.pooled.auroc.unwrap() - 0.75).abs() < 1e-15);
        assert!((e.pooled.auprc.unwrap() - (0.5 + 0.5 * 2.0 / 3.0)).abs() < 1e-15);
        // Brier = ((.1)^2 + (.8)^2 + (.3)^2 + (.6)^2) / 4
        assert!((e.pooled.brier - (0.01 + 0.64 + 0.09 + 0.36) / 4.0).abs() < 1e-15);
        assert_eq!(e.pooled.n_pos, 2);
        assert_eq!(e.families.len(), 1);
    }

    #[test]
    fn per_family_has_a_null_auroc_for_one_class() {
        let mut v = view(
            &[0.9, 0.8, 0.7, 0.6],
            &[true, false, false, false],
            &[0; 4],
            &[0; 4],
        );
        v.family = vec![0, 0, 1, 1];
        let names = vec!["A".to_string(), "B".to_string()];
        let f = per_family(&v, &names).unwrap();
        assert_eq!(f[0].family, "A");
        assert!((f[0].metrics.auroc.unwrap() - 1.0).abs() < 1e-15);
        assert_eq!(f[1].metrics.auroc, None);
        assert_eq!(f[1].metrics.auprc, None);
    }
}
