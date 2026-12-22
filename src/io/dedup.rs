//! The rule that turns the links of an (enzyme, site) pair into one edge. The writer and `ptmlink check` both use
//! [`beats`], so what is written and what is verified cannot drift apart.
//!
//! A kinase accession can have several matrices (a kinase with non-canonical matrices, or two matrices of one protein),
//! so a site has several links for one `enzyme_id`. `edges.parquet` has one row per (`enzyme_id`, `site_id`):
//!
//! 1. the link with the highest `score` of the edge (the percentile in v0.1) wins; a link without a percentile is lower
//!    than any link with one;
//! 2. a tie goes to the higher `log2_score` (a missing one is lowest);
//! 3. a tie goes to the smaller matrix name in byte order (`FAKA` before `FAKB`).
//!
//! The matrix name is unique per kinase, so the order is total.

use std::cmp::Ordering;

/// The text recorded as `edges.dedup_rule` in every manifest (`ptmlink check` compares it with this constant).
pub(crate) const DEDUP_RULE: &str = "one row per (enzyme_id, site_id); among the links of the pair (one per matrix) the link with the highest score (the percentile in v0.1) wins; a tie goes to the higher log2_score, then to the smaller matrix name in byte order; a missing value is lower than any value";

/// The rule of a run with a calibration (`edges.score_kind = probability`): the same order, with the probability of the
/// link where v0.1 has the percentile.
pub(crate) const DEDUP_RULE_PROBABILITY: &str = "one row per (enzyme_id, site_id); among the links of the pair (one per matrix) the link with the highest probability wins; a tie goes to the higher log2_score, then to the smaller matrix name in byte order; a missing value is lower than any value";

/// What the rule looks at in one link. `percentile` holds the edge score of the run: the percentile in v0.1, the
/// probability when a calibration was applied.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cand<'a> {
    pub percentile: Option<f64>,
    pub log2: Option<f64>,
    pub matrix: &'a str,
}

fn cmp_opt(a: Option<f64>, b: Option<f64>) -> Ordering {
    match (a, b) {
        (None, None) => Ordering::Equal,
        (None, Some(_)) => Ordering::Less,
        (Some(_), None) => Ordering::Greater,
        (Some(x), Some(y)) => x.total_cmp(&y),
    }
}

/// True when `a` wins over `b`.
pub(crate) fn beats(a: &Cand<'_>, b: &Cand<'_>) -> bool {
    cmp_opt(a.percentile, b.percentile)
        .then(cmp_opt(a.log2, b.log2))
        .then(b.matrix.cmp(a.matrix))
        == Ordering::Greater
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(p: Option<f64>, l: Option<f64>, m: &'static str) -> Cand<'static> {
        Cand {
            percentile: p,
            log2: l,
            matrix: m,
        }
    }

    #[test]
    fn higher_percentile_wins() {
        assert!(beats(
            &c(Some(90.0), Some(0.0), "B"),
            &c(Some(80.0), Some(9.0), "A")
        ));
    }

    #[test]
    fn a_missing_percentile_loses_to_any_value() {
        assert!(beats(&c(Some(0.0), None, "B"), &c(None, Some(9.0), "A")));
        assert!(!beats(&c(None, Some(9.0), "A"), &c(Some(0.0), None, "B")));
    }

    #[test]
    fn a_tie_goes_to_the_higher_log2_score() {
        assert!(beats(
            &c(Some(5.0), Some(2.0), "B"),
            &c(Some(5.0), Some(1.0), "A")
        ));
        assert!(beats(
            &c(Some(5.0), Some(-1.0), "B"),
            &c(Some(5.0), None, "A")
        ));
    }

    #[test]
    fn a_full_tie_goes_to_the_smaller_matrix_name() {
        assert!(beats(
            &c(Some(5.0), Some(1.0), "FAKA"),
            &c(Some(5.0), Some(1.0), "FAKB")
        ));
        assert!(!beats(
            &c(Some(5.0), Some(1.0), "FAKB"),
            &c(Some(5.0), Some(1.0), "FAKA")
        ));
        assert!(
            !beats(&c(None, None, "A"), &c(None, None, "A")),
            "equal is not a win"
        );
    }
}
