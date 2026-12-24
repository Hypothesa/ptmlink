//! The command line of `ptmlink-bench` and the glue from its arguments to a run.
//!
//! There is no default for any modelling choice: the restart grid, the walk tolerance and iteration limit, the STRING
//! threshold grid, the lambda grid, the percentile clip and the coverage threshold are all required (the walk and
//! threshold options only when a network is given). The folds, inner folds and seed have the defaults of
//! `ptmlink calibrate` (5, 3, 1); they are not tuned and are recorded.

use crate::arms::{ArmId, CvSettings, Grids};
use crate::bootstrap::BootstrapSettings;
use crate::context::{Networks, StringSource};
use crate::pynetworkin::{PynFile, read_pynetworkin};
use crate::results::{check_aggregates_only, render_report};
use crate::run::{FamilyInfo, PynInput, RunInput, execute, isotonic_name, weighting_name};
use crate::table::Table;
use clap::{Parser, ValueEnum};
use ptmlink::calibrate::curated::read_curated;
use ptmlink::calibrate::{ClassWeighting, IsotonicMode};
use ptmlink::context::read_ptmweave_network;
use ptmlink::data::KinaseLibrary;
use ptmlink::expression::ExpressionTable;
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};
use std::io::Read;
use std::path::{Path, PathBuf};

/// `--mask-curated`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MaskArg {
    /// The pairs being evaluated in each outer fold.
    #[value(name = "held-out")]
    HeldOut,
    /// Every curated pair.
    All,
}

/// `--class-weighting`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum WeightingArg {
    /// Every row weight 1.
    None,
    /// Both classes the same total weight.
    Balanced,
}

/// `--isotonic`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum IsotonicArg {
    /// Chosen by the inner folds.
    Auto,
    /// Never.
    Off,
}

/// The arguments.
#[derive(Debug, Parser)]
#[command(
    name = "ptmlink-bench",
    version,
    about = "The v0.2 benchmark of ptmlink (spec 5.5): arms A1..A6 on curated kinase-site pairs with held-out kinases.",
    long_about = "Runs the arms of spec 5.5 on a ptmlink links bundle and a table of curated kinase-site pairs:\n  A1 motif only, A2 + OmniPath, A3 + STRING, A4 + both, A5 + both + expression gate, A6 pynetworkin (when supplied).\n\nFor every arm that uses context, the restart probability, the STRING threshold, the raw or degree-corrected variant of each network and the penalty lambda are CHOSEN INSIDE EACH OUTER FOLD, by an inner grouped cross-validation on the training groups only, from the grids you give (there is no default grid). The chosen values are recorded per fold. Held-out groups are whole kinases (primary) or whole substrate proteins.\n\nOutputs: results.json and run.log (aggregates only: no per-link or per-site Kinase Library value) in --out, and a generated Markdown report at --report. With --pynetworkin, the list of pairs only pynetworkin finds is written to --local-dir, which must NOT be inside --out and should be git-ignored; it is never part of the results.\n\nThe harness reads files only: it never uses the network."
)]
pub struct Args {
    /// A ptmlink links bundle folder (`ptmlink score` output; one row per matrix). Repeat for several bundles.
    #[arg(long, value_name = "DIR", required = true)]
    pub links: Vec<PathBuf>,
    /// The curated pairs table (ptmweave format-v1 edges, evidence_class curated; the strict reader of `ptmlink calibrate`).
    #[arg(long, value_name = "FILE")]
    pub curated: PathBuf,
    /// A ptmweave network folder (the OmniPath network). Without it A2, A4 and A5 are not run (and the report says so).
    #[arg(long, value_name = "DIR")]
    pub omnipath: Option<PathBuf>,
    /// STRING v12 links file (`9606.protein.links.v12.0.txt[.gz]`). Needs --string-aliases.
    #[arg(long, value_name = "FILE", requires = "string_aliases")]
    pub string_links: Option<PathBuf>,
    /// STRING v12 aliases file. Needs --string-links.
    #[arg(long, value_name = "FILE", requires = "string_links")]
    pub string_aliases: Option<PathBuf>,
    /// A strict one-column (`uniprot`) list of UniProt accessions, for example the reviewed human proteome, that also
    /// chooses between the accessions of a STRING id with several (an id with one never needs it). Default: the
    /// kinases and substrate proteins of the rows only.
    #[arg(long, value_name = "FILE", requires = "string_links")]
    pub string_known: Option<PathBuf>,
    /// The expression list (one column `uniprot`). Without it A5 is not run.
    #[arg(long, value_name = "FILE")]
    pub expression: Option<PathBuf>,
    /// A pynetworkin result file (its own TSV, see the pynetworkin module). Adds arm A6. Needs --pynetworkin-threshold, --pairs-arm and --local-dir.
    #[arg(long, value_name = "FILE")]
    pub pynetworkin: Option<PathBuf>,
    /// pynetworkin "finds" a pair when its NetworKIN score is at least this (and its own floor is 0.02).
    #[arg(long, value_name = "S", requires = "pynetworkin")]
    pub pynetworkin_threshold: Option<f64>,
    /// The ptmlink arm (A1..A5) whose out-of-fold probability is compared with pynetworkin in the pair lists.
    #[arg(long, value_name = "ARM", requires = "pynetworkin")]
    pub pairs_arm: Option<String>,
    /// A LOCAL folder for the list of pairs only pynetworkin finds (git-ignored; not inside --out).
    #[arg(long, value_name = "DIR", requires = "pynetworkin")]
    pub local_dir: Option<PathBuf>,
    /// A Kinase Library `databases/` folder: its `kinome_information.tsv` gives the kinase families. Without it the family is the bundle's kin_type (ser_thr, tyrosine).
    #[arg(long, value_name = "DIR")]
    pub kinome_dir: Option<PathBuf>,

    /// Restart probabilities of the random walk to choose from, comma separated, each in (0, 1). No default.
    #[arg(
        long,
        value_name = "R,R,...",
        value_delimiter = ',',
        help_heading = "Required modelling choices"
    )]
    pub r_grid: Vec<f64>,
    /// Tolerance (L1) of the walk; not a modelling choice but recorded. Required with a network.
    #[arg(long, value_name = "TOL", help_heading = "Required modelling choices")]
    pub tol: Option<f64>,
    /// Iteration limit of the walk. Required with a network.
    #[arg(long, value_name = "N", help_heading = "Required modelling choices")]
    pub max_iter: Option<usize>,
    /// STRING `combined_score` thresholds to choose from (0 to 1000), comma separated. Required with STRING.
    #[arg(
        long,
        value_name = "T,T,...",
        value_delimiter = ',',
        help_heading = "Required modelling choices"
    )]
    pub string_threshold_grid: Vec<u32>,
    /// Smallest lambda (L2 penalty) of the log-spaced grid. No default.
    #[arg(long, value_name = "L", help_heading = "Required modelling choices")]
    pub lambda_min: f64,
    /// Largest lambda of the grid. No default.
    #[arg(long, value_name = "L", help_heading = "Required modelling choices")]
    pub lambda_max: f64,
    /// Number of lambdas in the grid. No default.
    #[arg(long, value_name = "N", help_heading = "Required modelling choices")]
    pub lambda_n: usize,
    /// Clip c of the percentile before its logit, in (0, 0.5). No default.
    #[arg(long, value_name = "C", help_heading = "Required modelling choices")]
    pub percentile_clip: f64,
    /// A site counts as covered when it has a link with probability at least this (the calibrated arms). No default.
    #[arg(long, value_name = "P", help_heading = "Required modelling choices")]
    pub coverage_threshold: f64,

    /// Outer folds of both splits.
    #[arg(long, default_value_t = 5, value_name = "N")]
    pub folds: usize,
    /// Inner folds that choose the settings on the training groups.
    #[arg(long, default_value_t = 3, value_name = "N")]
    pub inner_folds: usize,
    /// Seed of every shuffle.
    #[arg(long, default_value_t = 1, value_name = "S")]
    pub seed: u64,
    /// Row weights in the fits.
    #[arg(long, value_enum, default_value = "none")]
    pub class_weighting: WeightingArg,
    /// The isotonic step: chosen by the inner folds (auto) or never (off).
    #[arg(long, value_enum, default_value = "auto")]
    pub isotonic: IsotonicArg,
    /// Take the direct edge between a curated pair's kinase and its protein out of the context networks:
    /// `held-out` masks the pairs being evaluated in each outer fold, `all` masks every curated pair, in training
    /// too. Off by default: without it the arms with context are NOT clean estimates (docs/limitations.md).
    #[arg(long, value_enum, value_name = "MODE")]
    pub mask_curated: Option<MaskArg>,
    /// Evaluate a log-transformed context: every context column that enters the model (raw or degree-corrected, both
    /// networks) becomes ln(c + EPS) before it is standardised; a null stays null. No default: EPS is chosen by the
    /// caller before the run (benchmarks/results/GRIDS_FOLLOWUPS.toml). Off by default.
    #[arg(long, value_name = "EPS")]
    pub log_context_eps: Option<f64>,
    /// A group bootstrap of the pooled held-out metrics with this many replicates (kinases are the unit of the
    /// primary split, substrate proteins of the second). Off by default (0).
    #[arg(long, default_value_t = 0, value_name = "N")]
    pub bootstrap: usize,
    /// Seed of the bootstrap draws.
    #[arg(long, default_value_t = 1, value_name = "S")]
    pub bootstrap_seed: u64,
    /// Lower fraction of the bootstrap interval.
    #[arg(long, default_value_t = 0.025, value_name = "Q")]
    pub bootstrap_lower: f64,
    /// Upper fraction of the bootstrap interval.
    #[arg(long, default_value_t = 0.975, value_name = "Q")]
    pub bootstrap_upper: f64,
    /// Worker threads (default: one per core).
    #[arg(long, value_name = "N")]
    pub threads: Option<usize>,

    /// Output folder: results.json and run.log (aggregates only). Must be new or empty unless --overwrite.
    #[arg(long, value_name = "DIR")]
    pub out: PathBuf,
    /// The generated Markdown report (for example `benchmarks/reports/BENCH_RUN-ID.md`).
    #[arg(long, value_name = "FILE")]
    pub report: PathBuf,
    /// A name for the run (default: the name of --out).
    #[arg(long, value_name = "ID")]
    pub run_id: Option<String>,
    /// Replace results.json, run.log and the report if they exist.
    #[arg(long)]
    pub overwrite: bool,
}

/// What `run` returns.
#[derive(Debug)]
pub struct Done {
    /// `results.json`.
    pub results: PathBuf,
    /// The report.
    pub report: PathBuf,
    /// The local pair list, when written.
    pub local_pairs: Option<PathBuf>,
}

fn sha256_file(path: &Path) -> Result<String, String> {
    let mut f = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(ptmlink::data::cache::hex(&h.finalize()))
}

fn file_record(role: &str, path: &Path) -> Result<Value, String> {
    let bytes = std::fs::metadata(path)
        .map(|m| m.len())
        .map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(
        json!({"role": role, "file": path.display().to_string(), "bytes": bytes, "sha256": sha256_file(path)?}),
    )
}

fn dir_records(role: &str, dir: &Path, names: &[&str]) -> Result<Vec<Value>, String> {
    let mut out = Vec::new();
    for n in names {
        let p = dir.join(n);
        if p.is_file() {
            out.push(file_record(&format!("{role}/{n}"), &p)?);
        }
    }
    Ok(out)
}

/// Whether the tree the binary was built from had uncommitted changes, as far as it can be known at run time.
///
/// `git_commit` of `results.json` is the commit the binary was built from (`ptmlink::io::GIT_COMMIT`, set by the root
/// crate's build script), never that of the shell's working directory: on 2026-12-24 seven follow-up runs recorded the
/// commit of another checkout because `git rev-parse HEAD` ran in the working directory. The working directory's
/// `git status` only says something about the binary's tree when its `HEAD` is the build commit; otherwise (or without
/// a build commit) the answer is `None`, written as null, never a guess.
fn git_dirty(
    build: Option<&str>,
    cwd_head: Option<&str>,
    cwd_status: Option<&str>,
) -> Option<bool> {
    match (build, cwd_head) {
        (Some(b), Some(h)) if b == h => cwd_status.map(|s| !s.is_empty()),
        _ => None,
    }
}

fn git(args: &[&str]) -> Option<String> {
    let o = std::process::Command::new("git").args(args).output().ok()?;
    o.status
        .success()
        .then(|| String::from_utf8_lossy(&o.stdout).trim().to_string())
}

fn check_grids(a: &Args) -> Result<(), String> {
    let nets = a.omnipath.is_some() || a.string_links.is_some();
    if nets {
        if a.r_grid.is_empty() {
            return Err(
                "--r-grid is required with a network (there is no default restart probability)"
                    .into(),
            );
        }
        if a.r_grid.iter().any(|r| !(*r > 0.0 && *r < 1.0)) {
            return Err("every --r-grid value must be in (0, 1)".into());
        }
        if a.tol.is_none() || a.max_iter.is_none() {
            return Err("--tol and --max-iter are required with a network".into());
        }
    } else if !a.r_grid.is_empty() || a.tol.is_some() || a.max_iter.is_some() {
        return Err("--r-grid, --tol and --max-iter given, but no network (give --omnipath or --string-links)".into());
    }
    if a.string_links.is_some() {
        if a.string_threshold_grid.is_empty() {
            return Err(
                "--string-threshold-grid is required with STRING (there is no default threshold)"
                    .into(),
            );
        }
        if a.string_threshold_grid.iter().any(|t| *t > 1000) {
            return Err("every --string-threshold-grid value must be 0 to 1000".into());
        }
    } else if !a.string_threshold_grid.is_empty() {
        return Err("--string-threshold-grid given, but no STRING files".into());
    }
    if let Some(e) = a.log_context_eps {
        if !(e.is_finite() && e > 0.0) {
            return Err("--log-context-eps must be a positive number".into());
        }
        if !nets {
            return Err("--log-context-eps given, but no network".into());
        }
    }
    if a.bootstrap > 0
        && !(0.0 <= a.bootstrap_lower
            && a.bootstrap_lower < a.bootstrap_upper
            && a.bootstrap_upper <= 1.0)
    {
        return Err(
            "--bootstrap-lower and --bootstrap-upper must satisfy 0 <= lower < upper <= 1".into(),
        );
    }
    if a.folds < 2 || a.inner_folds < 2 {
        return Err("--folds and --inner-folds must be at least 2".into());
    }
    if !(a.coverage_threshold > 0.0 && a.coverage_threshold <= 1.0) {
        return Err("--coverage-threshold must be in (0, 1]".into());
    }
    if a.pynetworkin.is_some() {
        if a.pynetworkin_threshold.is_none() {
            return Err("--pynetworkin needs --pynetworkin-threshold".into());
        }
        if a.pairs_arm.as_deref().and_then(ArmId::parse).is_none() {
            return Err("--pynetworkin needs --pairs-arm, one of A1, A2, A3, A4, A5".into());
        }
        let Some(l) = &a.local_dir else {
            return Err("--pynetworkin needs --local-dir (the folder for the list of pairs only pynetworkin finds; git-ignored)".into());
        };
        let (lc, oc) = (absolute(l), absolute(&a.out));
        if lc.starts_with(&oc) {
            return Err("--local-dir must not be inside --out: the results are committed, the local list is not".into());
        }
    }
    Ok(())
}

fn absolute(p: &Path) -> PathBuf {
    std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf())
}

/// Run the whole benchmark from parsed arguments.
///
/// # Errors
/// A message for the first unusable input, or an arm that fails.
pub fn run(a: &Args) -> Result<Done, String> {
    check_grids(a)?;
    if let Some(n) = a.threads {
        if n == 0 {
            return Err("--threads must be at least 1".into());
        }
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(a.threads.unwrap_or(0))
        .build()
        .map_err(|e| e.to_string())?;
    pool.install(|| run_in_pool(a))
}

/// What `run` does on the pool's threads.
fn run_in_pool(a: &Args) -> Result<Done, String> {
    let run_id = a.run_id.clone().unwrap_or_else(|| {
        a.out
            .file_name()
            .map_or_else(|| "run".into(), |n| n.to_string_lossy().into_owned())
    });
    let results_path = a.out.join("results.json");
    let log_path = a.out.join("run.log");
    if !a.overwrite {
        for p in [&results_path, &log_path, &a.report] {
            if p.exists() {
                return Err(format!(
                    "{} exists; use --overwrite to replace it",
                    p.display()
                ));
            }
        }
    }
    std::fs::create_dir_all(&a.out).map_err(|e| format!("{}: {e}", a.out.display()))?;

    // Inputs
    let curated = read_curated(&a.curated).map_err(|e| e.to_string())?;
    let dirs: Vec<&Path> = a.links.iter().map(PathBuf::as_path).collect();
    let (mut table, infos) = Table::from_bundles(&dirs, &curated).map_err(|e| e.to_string())?;
    let mut input_files: Vec<Value> = Vec::new();
    for (d, info) in a.links.iter().zip(&infos) {
        input_files.push(json!({"role": "links bundle", "folder": info.path, "manifest_sha256": info.manifest_sha256}));
        input_files.push(file_record(
            "links bundle/links.parquet",
            &d.join("links.parquet"),
        )?);
    }
    input_files.push(file_record("curated pairs", &a.curated)?);
    let resources: Map<String, Value> = curated
        .resources
        .iter()
        .map(|(k, r)| {
            (
                k.clone(),
                json!({"rows": r.rows, "licences": r.licences.iter().collect::<Vec<_>>(), "rows_without_licence": r.rows_without_licence}),
            )
        })
        .collect();
    let mut networks = Networks::default();
    if let Some(dir) = &a.omnipath {
        networks.omnipath =
            Some(read_ptmweave_network(dir).map_err(|e| format!("OmniPath network: {e}"))?);
        input_files.extend(dir_records(
            "omnipath",
            dir,
            &[
                "manifest.json",
                "nodes.parquet",
                "edges.parquet",
                "nodes.csv",
                "edges.csv",
            ],
        )?);
    }
    if let (Some(l), Some(al)) = (&a.string_links, &a.string_aliases) {
        let known = match &a.string_known {
            Some(k) => ExpressionTable::read(k)
                .map_err(|e| format!("--string-known: {e}"))?
                .iter()
                .filter_map(|x| ptmlink::ids::Accession::parse(x).ok())
                .collect(),
            None => Default::default(),
        };
        networks.string = Some(StringSource::Files {
            links: l.clone(),
            aliases: al.clone(),
            known,
        });
        input_files.push(file_record("string links", l)?);
        input_files.push(file_record("string aliases", al)?);
        if let Some(k) = &a.string_known {
            input_files.push(file_record("string known accessions", k)?);
        }
    }
    if let Some(e) = &a.expression {
        let t = ExpressionTable::read(e).map_err(|e| e.to_string())?;
        table.set_gate(&t).map_err(|e| e.to_string())?;
        input_files.push(file_record("expression list", e)?);
    }
    let family = match &a.kinome_dir {
        Some(d) => {
            let kl = KinaseLibrary::open(d).map_err(|e| e.to_string())?;
            let k = kl.read_kinome().map_err(|e| e.to_string())?;
            input_files.push(file_record(
                "kinome table",
                &d.join("kinase_data").join("kinome_information.tsv"),
            )?);
            FamilyInfo::from_kinome(&table, &k, "kinome_information.tsv")
        }
        None => FamilyInfo::from_kin_type(&table),
    };
    let pyn: Option<PynInput> = match &a.pynetworkin {
        Some(p) => {
            let file: PynFile = read_pynetworkin(p).map_err(|e| e.to_string())?;
            input_files.push(file_record("pynetworkin", p)?);
            Some(PynInput {
                file,
                threshold: a.pynetworkin_threshold.unwrap_or(0.0),
                pairs_arm: a
                    .pairs_arm
                    .as_deref()
                    .and_then(ArmId::parse)
                    .unwrap_or(ArmId::A4),
            })
        }
        None => None,
    };

    let grids = Grids {
        r: {
            let mut r = a.r_grid.clone();
            r.sort_by(f64::total_cmp);
            r.dedup();
            r
        },
        tol: a.tol.unwrap_or(0.0),
        max_iter: a.max_iter.unwrap_or(0),
        string_threshold: {
            let mut t = a.string_threshold_grid.clone();
            t.sort_unstable();
            t.dedup();
            t
        },
        lambda: (a.lambda_min, a.lambda_max, a.lambda_n),
        percentile_clip: a.percentile_clip,
    };
    let cv = CvSettings {
        folds: a.folds,
        inner_folds: a.inner_folds,
        seed: a.seed,
        weighting: match a.class_weighting {
            WeightingArg::None => ClassWeighting::None,
            WeightingArg::Balanced => ClassWeighting::Balanced,
        },
        isotonic: match a.isotonic {
            IsotonicArg::Auto => IsotonicMode::Auto,
            IsotonicArg::Off => IsotonicMode::Off,
        },
        mask: a.mask_curated.map(|m| match m {
            MaskArg::HeldOut => ptmlink::calibrate::mask::MaskMode::HeldOut,
            MaskArg::All => ptmlink::calibrate::mask::MaskMode::All,
        }),
        log_eps: a.log_context_eps,
    };
    let created = ptmlink::io::utc_now();
    let inputs = json!({
        "files": input_files,
        "curated_resources": resources,
        "software": {
            "ptmlink-bench": env!("CARGO_PKG_VERSION"),
            "ptmlink": ptmlink::VERSION,
            "git_commit": ptmlink::io::GIT_COMMIT,
            "git_dirty": git_dirty(
                ptmlink::io::GIT_COMMIT,
                git(&["rev-parse", "HEAD"]).as_deref(),
                git(&["status", "--porcelain"]).as_deref(),
            ),
            "created": created,
        },
    });
    let settings = json!({
        "r_grid": grids.r,
        "tol": a.tol,
        "max_iter": a.max_iter,
        "string_threshold_grid": grids.string_threshold,
        "lambda": {"min": a.lambda_min, "max": a.lambda_max, "n": a.lambda_n},
        "percentile_clip": a.percentile_clip,
        "coverage_threshold": a.coverage_threshold,
        "folds": a.folds,
        "inner_folds": a.inner_folds,
        "seed": a.seed,
        "class_weighting": weighting_name(cv.weighting),
        "isotonic": isotonic_name(cv.isotonic),
        "mask_curated": cv.mask.map_or("off", |m| m.name()),
        "candidate_order": "STRING threshold ascending, then r ascending, then OmniPath variant (raw first), then STRING variant (raw first); a tie in the inner score goes to the earlier candidate",
        "threads_requested": a.threads,
        "context_transform": a.log_context_eps.map_or(json!("none (the context as the walk gives it)"), |e| json!({"transform": "ln(c + eps)", "eps": e, "applies_to": "every context column that enters the model, raw and degree-corrected, both networks; a null stays null"})),
        "bootstrap": (a.bootstrap > 0).then(|| json!({"replicates": a.bootstrap, "seed": a.bootstrap_seed, "lower": a.bootstrap_lower, "upper": a.bootstrap_upper})),
    });
    let input = RunInput {
        bootstrap: (a.bootstrap > 0).then_some(BootstrapSettings {
            replicates: a.bootstrap,
            seed: a.bootstrap_seed,
            lower: a.bootstrap_lower,
            upper: a.bootstrap_upper,
        }),
        table,
        networks,
        grids,
        cv,
        coverage_threshold: a.coverage_threshold,
        family,
        pynetworkin: pyn,
        inputs,
        run_id: run_id.clone(),
        settings,
        not_run: vec![
            "Nothing was run on data other than the files listed under inputs.".into(),
            if a.mask_curated.is_some() {
                "The curated pairs and the networks can share their sources: the direct edge of each curated pair was removed as --mask-curated says (see mask_curated); indirect paths through other edges of the same literature remain (docs/benchmarks.md, benchmarks/reports/CURATED_SOURCES.md).".to_string()
            } else {
                "The curated pairs and the OmniPath network can share their sources and --mask-curated was not given: the arms with context are NOT clean estimates (label_leakage; docs/benchmarks.md, benchmarks/reports/CURATED_SOURCES.md).".to_string()
            },
        ],
    };
    let out = execute(&input)?;
    check_aggregates_only(&out.results).map_err(|v| {
        format!(
            "refusing to write results.json: it is not aggregates only: {}",
            v.join("; ")
        )
    })?;
    let text = serde_json::to_string_pretty(&out.results).map_err(|e| e.to_string())? + "\n";
    std::fs::write(&results_path, text).map_err(|e| format!("{}: {e}", results_path.display()))?;
    let mut log = out.log.join("\n");
    log.push('\n');
    std::fs::write(&log_path, log).map_err(|e| format!("{}: {e}", log_path.display()))?;
    if let Some(parent) = a.report.parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
    }
    std::fs::write(&a.report, render_report(&out.results))
        .map_err(|e| format!("{}: {e}", a.report.display()))?;
    let mut local_pairs = None;
    if let (Some(pairs), Some(dir)) = (&out.only_pynetworkin_pairs, &a.local_dir) {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        let p = dir.join(format!("pynetworkin_only_pairs_{run_id}.tsv"));
        std::fs::write(&p, pairs).map_err(|e| format!("{}: {e}", p.display()))?;
        local_pairs = Some(p);
    }
    Ok(Done {
        results: results_path,
        report: a.report.clone(),
        local_pairs,
    })
}

#[cfg(test)]
mod git_provenance_tests {
    use super::git_dirty;

    const A: &str = "4bdf626aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
    const B: &str = "5fb588dbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";

    #[test]
    fn dirty_is_read_only_when_the_working_directory_is_the_build_commit() {
        assert_eq!(git_dirty(Some(A), Some(A), Some("")), Some(false));
        assert_eq!(
            git_dirty(Some(A), Some(A), Some(" M src/lib.rs\n")),
            Some(true)
        );
    }

    #[test]
    fn another_checkout_or_no_build_commit_is_unknown() {
        assert_eq!(git_dirty(Some(A), Some(B), Some("")), None);
        assert_eq!(git_dirty(None, Some(A), Some("")), None);
        assert_eq!(git_dirty(Some(A), None, None), None);
        assert_eq!(git_dirty(Some(A), Some(A), None), None);
    }
}
