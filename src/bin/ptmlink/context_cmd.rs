//! `ptmlink context`: add network context columns to the links of an existing bundle (a new bundle is written).

use crate::args::ContextArgs;
use crate::score_cmd::context_summary;
use crate::util::{Fail, Reporter};
use ptmlink::pipeline::{ContextRequest, run_context};
use std::fmt::Write as _;
use std::time::Instant;

pub fn run(a: &ContextArgs, reporter: &Reporter, quiet: bool) -> Result<(), Fail> {
    let started = Instant::now();
    if let Some(n) = a.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| Fail::new(format!("cannot set {n} threads: {e}")))?;
    }
    let context = a.network.to_options().map_err(|m| {
        Fail::new(m).hint("give a network (--omnipath DIR, or --string-links with --string-aliases and --string-threshold) with --rwr-restart, --rwr-tol and --rwr-max-iter")
    })?;
    let req = ContextRequest {
        bundle: a.links.clone(),
        out: a.out.clone(),
        overwrite: a.overwrite,
        context,
    };
    let done = run_context(&req, reporter)?;
    for w in &done.warnings {
        tracing::warn!("{w}");
    }
    reporter.finish();
    if !quiet {
        let mut s = String::new();
        let _ = writeln!(s, "links: {} read from {}", done.links, a.links.display());
        s.push_str(&context_summary(&done.counts));
        let t: Vec<String> = done
            .timings
            .iter()
            .map(|(k, v)| format!("{k} {v:.2}s"))
            .collect();
        let _ = writeln!(
            s,
            "timings: {}, total {:.2}s",
            t.join(", "),
            started.elapsed().as_secs_f64()
        );
        let _ = writeln!(s, "bundle: {}", done.out.display());
        let _ = writeln!(
            s,
            "licence: the links derive from the Kinase Library (CC BY-NC-SA 3.0); STRING context is CC BY 4.0 (credit and changes are in manifest.json)"
        );
        crate::util::out(&s)
            .map_err(|f| f.hint("the bundle was written; only the summary could not be printed"))?;
    }
    Ok(())
}
