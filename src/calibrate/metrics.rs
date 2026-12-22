//! Metrics, all pure functions of `(scores or probabilities, labels)`.
//!
//! * **AUROC**: the probability that a random positive scores above a random negative, ties counting 1/2 (the
//!   Mann-Whitney U statistic divided by `n_pos * n_neg`), computed exactly from mid-ranks in `O(n log n)`.
//! * **AUPRC**: average precision, `sum_k (R_k - R_{k-1}) * P_k` over the distinct score thresholds from high to low
//!   (a step integral, no interpolation; tied scores form one threshold). The same definition as scikit-learn's
//!   `average_precision_score`. The baseline of a random scorer is the share of positives, not 0.5.
//! * **Brier**: mean of `(p - y)^2`.
//! * **Log-loss**: mean of `-[y ln p + (1 - y) ln(1 - p)]`, with `p` clipped to `[1e-15, 1 - 1e-15]` so that a
//!   probability of exactly 0 or 1 gives a large finite loss, not infinity. The clip is numerical, not tuned.
//! * **Reliability curve**: caller-given bin edges from 0 to 1; per bin the count, the mean prediction and the observed
//!   share of positives (`None` when the bin is empty, never 0).
//!
//! AUROC and AUPRC are `None` when one class is absent (undefined, not 0.5).

use super::CalibrateError;
use std::collections::BTreeMap;

/// Clip for the log-loss.
pub const LOG_LOSS_CLIP: f64 = 1e-15;

/// Metrics of one set of predictions.
#[derive(Debug, Clone, PartialEq)]
pub struct Metrics {
    /// Rows.
    pub n: usize,
    /// Positive rows.
    pub n_pos: usize,
    /// Area under the ROC curve; `None` with one class.
    pub auroc: Option<f64>,
    /// Average precision; `None` with no positives.
    pub auprc: Option<f64>,
    /// Brier score.
    pub brier: f64,
    /// Log-loss (clipped).
    pub log_loss: f64,
}

/// One reliability bin `[lo, hi)` (the last bin includes 1).
#[derive(Debug, Clone, PartialEq)]
pub struct ReliabilityBin {
    /// Lower edge.
    pub lo: f64,
    /// Upper edge.
    pub hi: f64,
    /// Rows in the bin.
    pub n: usize,
    /// Mean predicted probability; `None` when empty.
    pub mean_predicted: Option<f64>,
    /// Observed share of positives; `None` when empty.
    pub observed: Option<f64>,
}

fn check(scores: &[f64], labels: &[bool]) -> Result<(), CalibrateError> {
    if scores.len() != labels.len() {
        return Err(CalibrateError::Shape(format!(
            "scores {} vs labels {}",
            scores.len(),
            labels.len()
        )));
    }
    if scores.is_empty() {
        return Err(CalibrateError::Empty);
    }
    if scores.iter().any(|s| !s.is_finite()) {
        return Err(CalibrateError::NonFinite("scores".into()));
    }
    Ok(())
}

/// AUROC, tie-aware and exact. `None` when a class is absent.
pub fn auroc(scores: &[f64], labels: &[bool]) -> Option<f64> {
    let n = scores.len();
    let n1 = labels.iter().filter(|v| **v).count();
    let n0 = n - n1;
    if n1 == 0 || n0 == 0 {
        return None;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|a, b| scores[*a].total_cmp(&scores[*b]));
    let mut rank_sum = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && scores[idx[j + 1]] == scores[idx[i]] {
            j += 1;
        }
        let mid = (i + j) as f64 / 2.0 + 1.0; // mean of ranks i+1..=j+1
        for k in i..=j {
            if labels[idx[k]] {
                rank_sum += mid;
            }
        }
        i = j + 1;
    }
    let u = rank_sum - (n1 * (n1 + 1)) as f64 / 2.0;
    Some(u / (n1 as f64 * n0 as f64))
}

/// Average precision (see the module documentation). `None` when there is no positive.
pub fn auprc(scores: &[f64], labels: &[bool]) -> Option<f64> {
    let n = scores.len();
    let n1 = labels.iter().filter(|v| **v).count();
    if n1 == 0 {
        return None;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|a, b| scores[*b].total_cmp(&scores[*a]));
    let (mut tp, mut seen) = (0usize, 0usize);
    let mut ap = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i;
        let mut tp_group = 0usize;
        while j < n && scores[idx[j]] == scores[idx[i]] {
            if labels[idx[j]] {
                tp_group += 1;
            }
            j += 1;
        }
        tp += tp_group;
        seen += j - i;
        ap += (tp_group as f64 / n1 as f64) * (tp as f64 / seen as f64);
        i = j;
    }
    Some(ap)
}

/// Brier score.
pub fn brier(p: &[f64], labels: &[bool]) -> f64 {
    p.iter()
        .zip(labels)
        .map(|(p, y)| (p - if *y { 1.0 } else { 0.0 }).powi(2))
        .sum::<f64>()
        / p.len() as f64
}

/// Log-loss with the clip [`LOG_LOSS_CLIP`].
pub fn log_loss(p: &[f64], labels: &[bool]) -> f64 {
    p.iter()
        .zip(labels)
        .map(|(p, y)| {
            let q = p.clamp(LOG_LOSS_CLIP, 1.0 - LOG_LOSS_CLIP);
            -(if *y { q.ln() } else { (1.0 - q).ln() })
        })
        .sum::<f64>()
        / p.len() as f64
}

/// All metrics at once.
///
/// # Errors
/// Empty or mismatched input, a non-finite score.
pub fn compute(p: &[f64], labels: &[bool]) -> Result<Metrics, CalibrateError> {
    check(p, labels)?;
    Ok(Metrics {
        n: p.len(),
        n_pos: labels.iter().filter(|v| **v).count(),
        auroc: auroc(p, labels),
        auprc: auprc(p, labels),
        brier: brier(p, labels),
        log_loss: log_loss(p, labels),
    })
}

/// `n` equal-width bin edges from 0 to 1 (`n + 1` values).
pub fn equal_width_edges(n: usize) -> Vec<f64> {
    (0..=n).map(|i| i as f64 / n as f64).collect()
}

/// Reliability curve for probabilities `p` in `[0, 1]`. `edges` must start at 0, end at 1 and increase strictly, so
/// that every prediction falls in exactly one bin.
///
/// # Errors
/// Bad edges, probabilities outside `[0, 1]`, empty or mismatched input.
pub fn reliability_curve(
    p: &[f64],
    labels: &[bool],
    edges: &[f64],
) -> Result<Vec<ReliabilityBin>, CalibrateError> {
    check(p, labels)?;
    let ok = edges.len() >= 2
        && edges[0] == 0.0
        && edges[edges.len() - 1] == 1.0
        && edges.windows(2).all(|w| w[0] < w[1]);
    if !ok {
        return Err(CalibrateError::BadGrid(format!(
            "reliability edges must start at 0, end at 1 and increase strictly: {edges:?}"
        )));
    }
    if p.iter().any(|v| !(0.0..=1.0).contains(v)) {
        return Err(CalibrateError::BadGrid(
            "probabilities outside [0, 1]".into(),
        ));
    }
    let nb = edges.len() - 1;
    let mut n = vec![0usize; nb];
    let mut sp = vec![0.0; nb];
    let mut sy = vec![0usize; nb];
    for (v, y) in p.iter().zip(labels) {
        let b = (edges.partition_point(|e| *e <= *v).saturating_sub(1)).min(nb - 1);
        n[b] += 1;
        sp[b] += v;
        sy[b] += usize::from(*y);
    }
    Ok((0..nb)
        .map(|b| ReliabilityBin {
            lo: edges[b],
            hi: edges[b + 1],
            n: n[b],
            mean_predicted: (n[b] > 0).then(|| sp[b] / n[b] as f64),
            observed: (n[b] > 0).then(|| sy[b] as f64 / n[b] as f64),
        })
        .collect())
}

/// Metrics per group (for example per kinase family), groups in ascending order. A group with one class has `None`
/// AUROC; nothing is dropped.
///
/// # Errors
/// As [`compute`], or `groups` of another length.
pub fn per_group<K: Ord + Clone>(
    p: &[f64],
    labels: &[bool],
    groups: &[K],
) -> Result<Vec<(K, Metrics)>, CalibrateError> {
    check(p, labels)?;
    if groups.len() != p.len() {
        return Err(CalibrateError::Shape(format!(
            "groups {} vs scores {}",
            groups.len(),
            p.len()
        )));
    }
    let mut by: BTreeMap<K, (Vec<f64>, Vec<bool>)> = BTreeMap::new();
    for i in 0..p.len() {
        let e = by.entry(groups[i].clone()).or_default();
        e.0.push(p[i]);
        e.1.push(labels[i]);
    }
    by.into_iter()
        .map(|(k, (s, l))| compute(&s, &l).map(|m| (k, m)))
        .collect()
}
