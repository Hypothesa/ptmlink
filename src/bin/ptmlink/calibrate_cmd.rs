//! `ptmlink calibrate`: fit a calibration from links bundles and curated pairs.

use crate::args::{CalibrateArgs, IsotonicArg, MaskArg, WeightingArg};
use crate::util::{Fail, Reporter};
use ptmlink::calibrate::run::{CalibrateOutcome, CalibrateRequest, run_calibrate};
use ptmlink::calibrate::{ClassWeighting, IsotonicMode};
use std::fmt::Write as _;
use std::time::Instant;

/// The summary printed at the end (stdout): aggregate numbers only.
pub fn summary(o: &CalibrateOutcome, seconds: f64) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "rows: {} ({} positive, {} negative) from {} sites; {} sites with links and no curated pair were not used; {} kinases, {} substrate proteins",
        o.rows,
        o.positives,
        o.negatives,
        o.sites_used,
        o.sites_without_positive,
        o.kinases,
        o.proteins
    );
    for (n, v) in &o.variants {
        let _ = writeln!(s, "context {n}: {v} (chosen on the training folds)");
    }
    let _ = writeln!(
        s,
        "model: lambda {}, isotonic step {}",
        o.lambda,
        if o.isotonic { "used" } else { "not used" }
    );
    for (name, sp) in [("kinase", &o.kinase_split), ("protein", &o.protein_split)] {
        let m = &sp.pooled;
        let f = |v: Option<f64>| v.map_or("n/a".to_string(), |x| format!("{x:.3}"));
        let _ = writeln!(
            s,
            "held out by {name} ({} folds): AUROC {}, AUPRC {} (a random scorer: {:.3}), Brier {:.4}, log-loss {:.4}",
            sp.folds,
            f(m.auroc),
            f(m.auprc),
            m.n_pos as f64 / m.n as f64,
            m.brier,
            m.log_loss
        );
    }
    let _ = writeln!(s, "calibration: {}", o.calibration.display());
    let _ = writeln!(s, "report: {}", o.report.display());
    let _ = writeln!(s, "time: {seconds:.2}s");
    let _ = writeln!(
        s,
        "licence: the calibration is derived from the Kinase Library (CC BY-NC-SA 3.0) and from the curated pairs' own licences; keep it out of the BSD crate, the wheels and the repository; negatives are a closed-world assumption (probabilities are lower bounds)"
    );
    s
}

pub fn run(a: &CalibrateArgs, reporter: &Reporter, quiet: bool) -> Result<(), Fail> {
    let started = Instant::now();
    if let Some(n) = a.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| Fail::new(format!("cannot set {n} threads: {e}")))?;
    }
    let mask = match a.mask_curated {
        Some(m) => Some(ptmlink::calibrate::mask::MaskRequest {
            mode: match m {
                MaskArg::HeldOut => ptmlink::calibrate::mask::MaskMode::HeldOut,
                MaskArg::All => ptmlink::calibrate::mask::MaskMode::All,
            },
            context: a.network.to_options().map_err(Fail::new)?,
        }),
        None => {
            if a.network != crate::args::NetworkArgs::default() {
                return Err(Fail::new(
                    "network options were given without --mask-curated; ptmlink calibrate reads the context from the bundles and uses the network files only to mask",
                ));
            }
            None
        }
    };
    let req = CalibrateRequest {
        links: a.links.clone(),
        curated: a.curated.clone(),
        out: a.out.clone(),
        folds: a.folds,
        inner_folds: a.inner_folds,
        seed: a.seed,
        lambda: (a.lambda_min, a.lambda_max, a.lambda_n),
        percentile_clip: a.percentile_clip,
        weighting: match a.class_weighting {
            WeightingArg::None => ClassWeighting::None,
            WeightingArg::Balanced => ClassWeighting::Balanced,
        },
        isotonic: match a.isotonic {
            IsotonicArg::Auto => IsotonicMode::Auto,
            IsotonicArg::Off => IsotonicMode::Off,
        },
        overwrite: a.overwrite,
        mask,
        allow_truncated: a.allow_truncated,
    };
    let done = run_calibrate(&req, reporter)?;
    for w in &done.warnings {
        tracing::warn!("{w}");
    }
    reporter.finish();
    if !quiet {
        crate::util::out(&summary(&done, started.elapsed().as_secs_f64())).map_err(|f| {
            f.hint("the calibration was written; only the summary could not be printed")
        })?;
    }
    Ok(())
}
