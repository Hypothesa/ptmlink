//! The command line: arguments (clap derive) and the pure helpers that read them.

use clap::{Args, Parser, Subcommand, ValueEnum};
use ptmlink::fetch::DEFAULT_VERSION;
use std::path::PathBuf;

const ABOUT: &str =
    "Link PTM sites to the kinases likely to modify them: Kinase Library motif scores";

const LONG_ABOUT: &str = "\
Link PTM sites to the kinases likely to modify them. v0.1 scores each phospho-Ser/Thr/Tyr site against the \
Kinase Library matrices (log2 score, percentile, ranks) and writes a result bundle: links.parquet (and links.csv), \
edges.parquet in ptmweave format v1, sites.csv (every input row, used or not, with its reason) and manifest.json. \
With a network (OmniPath through ptmweave, and/or STRING v12) the links also get context columns, a random walk with \
restart from the kinase to the site's protein; `ptmlink context` adds them to an existing bundle. `ptmlink calibrate` \
fits a probability per link from curated kinase-site pairs, and `ptmlink score --calibration` applies it (the edges then \
carry the probability as their score).

The Kinase Library data is not part of ptmlink. `ptmlink fetch kinase-library` downloads it from PyPI into your \
cache (or use --from-installed for a package you already have). It is licensed CC BY-NC-SA 3.0: results computed \
from it carry that licence (non-commercial, share-alike, attribution), and the manifest says so.";

const AFTER_HELP: &str = "\
EXAMPLES:
  ptmlink fetch kinase-library
  ptmlink inspect sites.csv --sequences human.fasta
  ptmlink score --sites sites.csv --sequences human.fasta --out links/ --top-k 10
  ptmlink score --sites sites.csv --sequences human.fasta --out links/ --min-percentile 90 --csv
  ptmlink context --links links/ --omnipath net/ --rwr-restart R --rwr-tol T --rwr-max-iter N --out links-ctx/
  ptmlink calibrate --links links-ctx/ --curated pairs.csv --out cal/ --lambda-min L --lambda-max L --lambda-n N --percentile-clip C
  ptmlink score --sites sites.csv --sequences human.fasta --out links-p/ --omnipath net/ --rwr-restart R --rwr-tol T --rwr-max-iter N --calibration cal/calibration.json
  ptmlink check links/

EXIT CODES:
  0  success
  1  the input or the output has a problem: unreadable files, a bundle that fails `check`, a missing library
  2  the command line itself is wrong (unknown option, missing argument)

LICENCE:
  ptmlink is BSD-3-Clause. Kinase Library data and everything derived from it (scores, percentiles, the links
  bundle) is CC BY-NC-SA 3.0: cite Johnson et al. 2023 (Nature, doi:10.1038/s41586-022-05575-3) and Yaron-Barir
  et al. 2024 (Nature, doi:10.1038/s41586-024-07407-y), and share results under the same terms.";

/// The `ptmlink` command line.
#[derive(Parser, Debug)]
#[command(name = "ptmlink", version, about = ABOUT, long_about = LONG_ABOUT, after_long_help = AFTER_HELP)]
pub struct Cli {
    /// What to do.
    #[command(subcommand)]
    pub command: Command,
    /// Show nothing on stdout or as progress, except errors (a warning still prints).
    #[arg(short, long, global = true)]
    pub quiet: bool,
    /// More log lines on stderr: -v info, -vv debug (RUST_LOG overrides).
    #[arg(short, long, global = true, action = clap::ArgAction::Count)]
    pub verbose: u8,
    /// Progress on stderr: bars and spinners (only when stderr is a terminal), one JSON object per line, or nothing.
    #[arg(long, value_enum, default_value = "terminal", global = true)]
    pub progress: ProgressMode,
}

/// The values of `--progress`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ProgressMode {
    /// Bars and spinners, drawn only when stderr is a terminal.
    Terminal,
    /// One JSON object per line on stderr: `{"stage":"score","done":4096,"total":10000}`.
    Json,
    /// No progress output.
    None,
}

/// The subcommands (`calibrate` and `benchmark` arrive later in v0.2).
#[derive(Subcommand, Debug)]
pub enum Command {
    /// Get data ptmlink needs (the Kinase Library).
    Fetch {
        /// What to fetch.
        #[command(subcommand)]
        what: FetchWhat,
    },
    /// Show what a sites file contains and which rows would not be scored, and why (nothing is written).
    #[command(
        after_help = "EXAMPLE:\n  ptmlink inspect sites.csv --sequences human.fasta\n\nEvery row that would not be scored is counted with its reason; nothing is dropped silently. Exit code 0 unless the file cannot be read."
    )]
    Inspect(InspectArgs),
    /// Score sites against the Kinase Library and write a result bundle.
    #[command(
        after_help = "EXAMPLE:\n  ptmlink score --sites sites.csv --sequences human.fasta --out links/ --top-k 10\n\nThe Kinase Library comes from `ptmlink fetch kinase-library` unless --library is given. The output folder must be empty unless --overwrite is set. The manifest carries the CC BY-NC-SA 3.0 licence of the Kinase Library."
    )]
    Score(Box<ScoreArgs>),
    /// Add network context (OmniPath, STRING) to the links of an existing bundle; the result is a new bundle.
    #[command(
        after_help = "EXAMPLE:\n  ptmlink context --links links/ --omnipath omnipath-net/ --rwr-restart R --rwr-tol T --rwr-max-iter N --out links-ctx/\n\nThe bundle given is never changed (an expression `gate` column it has is kept, last). There is no default for the walk parameters or for the STRING threshold: they are chosen on training folds in the calibration phase, so you give them. ptmlink never downloads a network: bring a ptmweave network folder (OmniPath) and/or the STRING v12 human links and aliases files. STRING is CC BY 4.0: the manifest credits it and lists the changes made."
    )]
    Context(Box<ContextArgs>),
    /// Fit a calibration (a probability per link) from links bundles and a table of curated kinase-site pairs.
    #[command(
        after_help = "EXAMPLE:\n  ptmlink calibrate --links study1-ctx/ --links study2-ctx/ --curated curated-pairs.csv --out calibration/ --lambda-min 0.001 --lambda-max 100 --lambda-n 13 --percentile-clip 0.001\n\nWrites calibration.json and report.md (aggregate metrics only) to --out. The links bundles carry the context (and gate) columns: `ptmlink score` with a network, or `ptmlink context`. Positives are the links whose (enzyme, site) is a curated pair; negatives are the other links of the same site and kinase type (a closed-world assumption: some are true substrates nobody has curated, so probabilities are lower bounds). Folds hold out whole kinases (primary) and whole substrate proteins (second). There is no default for the lambda grid or the percentile clip. The calibration is derived from Kinase Library scores (CC BY-NC-SA 3.0) and from the curated pairs' own licences: it must not be put into the BSD crate, the wheels or the repository."
    )]
    Calibrate(Box<CalibrateArgs>),
    /// Validate a result bundle (manifest, schema, sizes, sha256, row counts); exit 1 on errors.
    #[command(after_help = "EXAMPLE:\n  ptmlink check links/")]
    Check {
        /// The bundle folder (the one `score --out` wrote).
        dir: PathBuf,
        /// The calibration.json the bundle was scored with: its sha256 and the facts the manifest copied from it are
        /// then compared with the file (without it the block's sha256 cannot be checked).
        #[arg(long, value_name = "FILE")]
        calibration: Option<PathBuf>,
    },
}

/// What `ptmlink fetch` can fetch.
#[derive(Subcommand, Debug)]
pub enum FetchWhat {
    /// Download the Kinase Library (CC BY-NC-SA 3.0) from PyPI into the cache, or use an installed copy.
    #[command(
        name = "kinase-library",
        after_help = "EXAMPLES:\n  ptmlink fetch kinase-library\n  ptmlink fetch kinase-library --from-installed .venv/lib/python3.12/site-packages/kinase_library\n\nThe data is CC BY-NC-SA 3.0 and is never bundled with ptmlink; it goes to your cache folder only (PTMLINK_CACHE or --cache)."
    )]
    KinaseLibrary(FetchArgs),
    /// Download the published calibration (CC BY-NC-SA 3.0) of a ptmlink release, checked against a pinned sha256.
    #[command(
        name = "calibration",
        after_help = "EXAMPLES:\n  ptmlink fetch calibration --version 0.2.0\n  ptmlink fetch calibration --version 0.2.0 --sha256 <hex>\n  ptmlink fetch calibration --from-file my-calibration.json\n\nThe file calibration-<version>.json is a GitHub release asset of bibymaths/ptmlink, never part of the crate, the wheels or the repository. It is derived from Kinase Library scores (CC BY-NC-SA 3.0: non-commercial, attribution required, share-alike) and carries the terms of the curated resources it was fitted on. The download is checked against the sha256 pinned in ptmlink (or --sha256) before it is cached; with neither, nothing is downloaded. Nothing is published yet: fit your own with `ptmlink calibrate`. It is stored as <cache>/calibration/<version>/calibration.json (cache: PTMLINK_CACHE or --cache); pass that path to `ptmlink score --calibration`."
    )]
    Calibration(CalibrationFetchArgs),
}

/// Arguments of `fetch kinase-library`.
#[derive(Args, Debug)]
pub struct FetchArgs {
    /// Version of the `kinase-library` package.
    #[arg(long, default_value = DEFAULT_VERSION)]
    pub version: String,
    /// Use this installed `kinase_library` package (or a `databases/` folder) instead of downloading. No network.
    #[arg(long, value_name = "PATH")]
    pub from_installed: Option<PathBuf>,
    /// Cache folder (default: PTMLINK_CACHE, else the platform cache folder).
    #[arg(long, value_name = "DIR")]
    pub cache: Option<PathBuf>,
    /// Download again even if a complete copy is in the cache.
    #[arg(long)]
    pub force: bool,
}

/// Arguments of `fetch calibration`.
#[derive(Args, Debug)]
pub struct CalibrationFetchArgs {
    /// Release version whose calibration to fetch (default: the version of this ptmlink; with --from-file, the
    /// file's `generator.version`).
    #[arg(long, value_name = "V")]
    pub version: Option<String>,
    /// The sha256 the file must have (64 hex digits). Takes the place of the pinned one; needed for a version that
    /// is not pinned in this ptmlink.
    #[arg(long, value_name = "HEX")]
    pub sha256: Option<String>,
    /// Install this local calibration file instead of downloading (no network; same checks).
    #[arg(long, value_name = "PATH")]
    pub from_file: Option<PathBuf>,
    /// Cache folder (default: PTMLINK_CACHE, else the platform cache folder).
    #[arg(long, value_name = "DIR")]
    pub cache: Option<PathBuf>,
    /// Download again, or replace a different calibration installed under the same version.
    #[arg(long)]
    pub force: bool,
}

/// Arguments of `inspect`.
#[derive(Args, Debug)]
pub struct InspectArgs {
    /// The sites table (.csv, .tsv or .parquet).
    pub sites: PathBuf,
    /// Canonical sequences: a UniProt FASTA, or a mapping table with a sequence column.
    #[arg(long, value_name = "FASTA|TABLE")]
    pub sequences: Option<PathBuf>,
}

/// The network and walk options shared by `score` and `context`. A network needs the three walk parameters, and STRING
/// needs its threshold: none has a default (hard rule 5).
#[derive(Args, Debug, Clone, Default, PartialEq)]
pub struct NetworkArgs {
    /// A ptmweave network folder (the OmniPath network): manifest.json with nodes and edges as parquet or csv.
    #[arg(long, value_name = "DIR", help_heading = "Network context")]
    pub omnipath: Option<PathBuf>,
    /// The STRING v12 human links file (9606.protein.links.v12.0.txt or .gz). Needs --string-aliases and --string-threshold.
    #[arg(long, value_name = "FILE", help_heading = "Network context")]
    pub string_links: Option<PathBuf>,
    /// The STRING v12 human aliases file (9606.protein.aliases.v12.0.txt or .gz).
    #[arg(long, value_name = "FILE", help_heading = "Network context")]
    pub string_aliases: Option<PathBuf>,
    /// Keep STRING links with combined_score at least N (0 to 1000). No default.
    #[arg(long, value_name = "N", value_parser = parse_string_threshold, help_heading = "Network context")]
    pub string_threshold: Option<u32>,
    /// A strict one-column (`uniprot`) list of UniProt accessions, for example the reviewed human proteome, that chooses
    /// between the accessions of a STRING id with several (an id with one never needs it). Default: the kinome plus the
    /// accessions of --sequences. Needs STRING (docs/method.md says how to get the list).
    #[arg(long, value_name = "FILE", help_heading = "Network context")]
    pub string_known: Option<PathBuf>,
    /// Restart probability of the random walk, in (0, 1]. No default.
    #[arg(long, value_name = "R", value_parser = parse_restart, help_heading = "Network context")]
    pub rwr_restart: Option<f64>,
    /// L1 tolerance of the walk (a positive number). No default.
    #[arg(long, value_name = "T", value_parser = parse_tol, help_heading = "Network context")]
    pub rwr_tol: Option<f64>,
    /// Most iterations of the walk (at least 1). No default.
    #[arg(long, value_name = "N", value_parser = parse_top_k, help_heading = "Network context")]
    pub rwr_max_iter: Option<usize>,
}

impl NetworkArgs {
    /// The library options. The three walk parameters are given together or not at all.
    pub fn to_options(&self) -> Result<ptmlink::context::ContextOptions, String> {
        let rwr = match (self.rwr_restart, self.rwr_tol, self.rwr_max_iter) {
            (None, None, None) => None,
            (Some(r), Some(t), Some(n)) => {
                Some(ptmlink::context::RwrParams::new(r, t, n).map_err(|e| e.to_string())?)
            }
            _ => {
                return Err("--rwr-restart, --rwr-tol and --rwr-max-iter go together; there is no default for any of them".to_string());
            }
        };
        let options = ptmlink::context::ContextOptions {
            omnipath: self.omnipath.clone(),
            string_links: self.string_links.clone(),
            string_aliases: self.string_aliases.clone(),
            string_threshold: self.string_threshold,
            string_known: self.string_known.clone(),
            rwr,
        };
        options.validate().map_err(|e| e.to_string())?;
        Ok(options)
    }
}

/// Arguments of `context`.
#[derive(Args, Debug)]
pub struct ContextArgs {
    /// The bundle folder to read (written by `ptmlink score`; it is not changed).
    #[arg(long, value_name = "DIR")]
    pub links: PathBuf,
    /// The networks and the walk parameters.
    #[command(flatten)]
    pub network: NetworkArgs,
    /// The new bundle folder.
    #[arg(long, value_name = "DIR")]
    pub out: PathBuf,
    /// Replace the files of an earlier bundle in a non-empty output folder.
    #[arg(long)]
    pub overwrite: bool,
    /// Worker threads (default: one per core).
    #[arg(long, value_name = "N", value_parser = parse_threads)]
    pub threads: Option<usize>,
}

/// Arguments of `calibrate`.
#[derive(Args, Debug)]
pub struct CalibrateArgs {
    /// A links bundle folder that carries the context (and gate) columns; repeat for several bundles.
    #[arg(long, value_name = "DIR", required = true, action = clap::ArgAction::Append)]
    pub links: Vec<PathBuf>,
    /// The curated pairs table (.csv, .tsv or .parquet) with exactly the columns source_id, target_id, evidence_class
    /// (curated), source_db, reference and optionally licence; any other column is an error.
    #[arg(long, value_name = "FILE")]
    pub curated: PathBuf,
    /// Output folder: calibration.json and report.md.
    #[arg(long, value_name = "DIR")]
    pub out: PathBuf,
    /// Outer folds of both splits (by kinase, by substrate protein).
    #[arg(long, default_value_t = 5, value_name = "N", value_parser = parse_folds)]
    pub folds: usize,
    /// Inner folds that choose lambda, the context variants and the isotonic step on the training rows.
    #[arg(long, default_value_t = 3, value_name = "N", value_parser = parse_folds)]
    pub inner_folds: usize,
    /// Seed of every shuffle (the same seed and inputs give the same calibration.json except `created`).
    #[arg(long, default_value_t = 1, value_name = "S")]
    pub seed: u64,
    /// Smallest lambda (L2 penalty) of the log-spaced grid. No default.
    #[arg(long, value_name = "L", value_parser = parse_positive, help_heading = "Required modelling choices")]
    pub lambda_min: f64,
    /// Largest lambda of the grid. No default.
    #[arg(long, value_name = "L", value_parser = parse_positive, help_heading = "Required modelling choices")]
    pub lambda_max: f64,
    /// Number of lambdas in the grid (at least 1). No default.
    #[arg(long, value_name = "N", value_parser = parse_top_k, help_heading = "Required modelling choices")]
    pub lambda_n: usize,
    /// Clip c of the percentile before its logit, logit(clip(p/100, c, 1-c)); in (0, 0.5). No default.
    #[arg(long, value_name = "C", value_parser = parse_clip, help_heading = "Required modelling choices")]
    pub percentile_clip: f64,
    /// Row weights in the fits.
    #[arg(long, value_enum, default_value = "none")]
    pub class_weighting: WeightingArg,
    /// The isotonic step: chosen by the inner folds (auto) or never (off).
    #[arg(long, value_enum, default_value = "auto")]
    pub isotonic: IsotonicArg,
    /// Replace calibration.json and report.md in a non-empty output folder.
    #[arg(long)]
    pub overwrite: bool,
    /// Accept links bundles that were scored with --min-percentile or --top-k (refused by default: their negatives are
    /// truncated, so the base rate, the intercept and the metrics are biased); calibration.json records it.
    #[arg(long)]
    pub allow_truncated: bool,
    /// Take the direct edge between a curated pair's kinase and its protein out of the context networks, so that the
    /// context cannot encode the label: `held-out` masks the pairs being evaluated in each outer fold (the model is
    /// still trained on unmasked rows, the stored model too), `all` masks every curated pair, in training too. Needs
    /// the same network files and walk parameters as the bundles (--omnipath, --string-links, --rwr-*, ...). Off by
    /// default: without it the metrics of a model with context are NOT clean estimates (docs/limitations.md).
    #[arg(long, value_enum, value_name = "MODE")]
    pub mask_curated: Option<MaskArg>,
    /// The networks and walk parameters, only with --mask-curated.
    #[command(flatten)]
    pub network: NetworkArgs,
    /// Worker threads (default: one per core).
    #[arg(long, value_name = "N", value_parser = parse_threads)]
    pub threads: Option<usize>,
}

/// `--mask-curated`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MaskArg {
    /// The pairs being evaluated in each outer fold.
    #[value(name = "held-out")]
    HeldOut,
    /// Every curated pair, in training too.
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

/// `--folds`: an integer of at least 2.
pub fn parse_folds(s: &str) -> Result<usize, String> {
    match s.trim().parse::<usize>() {
        Ok(k) if k >= 2 => Ok(k),
        _ => Err(format!("'{s}' is not an integer of at least 2")),
    }
}

/// A finite number above 0.
pub fn parse_positive(s: &str) -> Result<f64, String> {
    match s.trim().parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 => Ok(v),
        _ => Err(format!("'{s}' is not a positive number")),
    }
}

/// `--percentile-clip`: a number in (0, 0.5).
pub fn parse_clip(s: &str) -> Result<f64, String> {
    match s.trim().parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 && v < 0.5 => Ok(v),
        _ => Err(format!("'{s}' is not a number in (0, 0.5)")),
    }
}

/// Arguments of `score`.
#[derive(Args, Debug)]
pub struct ScoreArgs {
    /// The sites table (.csv, .tsv or .parquet).
    #[arg(long, value_name = "FILE")]
    pub sites: PathBuf,
    /// Canonical sequences: a UniProt FASTA, or a mapping table with a sequence column. Not needed when the sites
    /// table carries windows.
    #[arg(long, value_name = "FASTA|TABLE")]
    pub sequences: Option<PathBuf>,
    /// A Kinase Library `databases/` folder (default: the copy `ptmlink fetch kinase-library` made in the cache).
    #[arg(long, value_name = "DIR")]
    pub library: Option<PathBuf>,
    /// Version of the fetched library to use when --library is not given.
    #[arg(long, default_value = DEFAULT_VERSION, value_name = "VERSION")]
    pub library_version: String,
    /// Cache folder for the fetched library and the compact cache (default: PTMLINK_CACHE, else the platform one).
    #[arg(long, value_name = "DIR")]
    pub cache: Option<PathBuf>,
    /// Output folder for the bundle.
    #[arg(long, value_name = "DIR")]
    pub out: PathBuf,
    /// Keep a link only if its percentile is at least this (0 to 100). Default: keep all.
    #[arg(long, value_name = "P", value_parser = parse_percentile)]
    pub min_percentile: Option<f64>,
    /// Keep at most this many links per site, the best by percentile. Default: keep all.
    #[arg(long, value_name = "K", value_parser = parse_top_k)]
    pub top_k: Option<usize>,
    /// Also write links.csv.
    #[arg(long)]
    pub csv: bool,
    /// Also score the non-canonical tyrosine matrices.
    #[arg(long)]
    pub include_noncanonical: bool,
    /// Do not reproduce the batch route's rounding (default: reproduce it, the parity mode).
    #[arg(long)]
    pub no_parity: bool,
    /// Replace the five files of an earlier bundle (links.parquet, links.csv, edges.parquet, sites.csv, manifest.json) in a non-empty output folder; nothing else is deleted, and no input may lie inside it.
    #[arg(long)]
    pub overwrite: bool,
    /// Re-hash every Kinase Library file instead of trusting the cache stamp (slower).
    #[arg(long)]
    pub verify: bool,
    /// Worker threads (default: one per core).
    #[arg(long, value_name = "N", value_parser = parse_threads)]
    pub threads: Option<usize>,
    /// Network context columns (v0.2): give a network and the walk parameters.
    #[command(flatten)]
    pub network: NetworkArgs,
    /// Expression gate (v0.2): a file with one column `uniprot` (header exactly `uniprot`; .csv, .tsv, .txt or
    /// .parquet) of the proteins DETECTED IN THE STUDY, for example a total proteome. Adds a `gate` column: true when
    /// the kinase is in the list, false when not, null when the link has no kinase accession. A flag, not a filter:
    /// no link is dropped. Detected phosphosites are NOT evidence that the kinase is expressed: do not give the
    /// proteins of the sites table here. Any other column, or an accession that is not canonical, is an error.
    #[arg(long, value_name = "FILE", help_heading = "Expression gate")]
    pub expressed: Option<PathBuf>,
    /// Apply a calibration (v0.2): a calibration.json written by `ptmlink calibrate` (or the released one). The links
    /// get a `probability` column and edges.parquet carries the probability as `score` (`score_kind` probability).
    /// Refused, listing every difference, when the calibration's Kinase Library version or sha256, networks and their
    /// files, walk parameters or feature set (which of omnipath, string and the gate this run has) do not match.
    #[arg(long, value_name = "FILE", help_heading = "Calibration")]
    pub calibration: Option<PathBuf>,
}

/// `--string-threshold`: an integer from 0 to 1000 (STRING's combined_score scale).
pub fn parse_string_threshold(s: &str) -> Result<u32, String> {
    match s.trim().parse::<u32>() {
        Ok(v) if v <= 1000 => Ok(v),
        _ => Err(format!("'{s}' is not an integer from 0 to 1000")),
    }
}

/// `--rwr-restart`: a number in (0, 1].
pub fn parse_restart(s: &str) -> Result<f64, String> {
    match s.trim().parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 && v <= 1.0 => Ok(v),
        _ => Err(format!("'{s}' is not a number in (0, 1]")),
    }
}

/// `--rwr-tol`: a positive finite number.
pub fn parse_tol(s: &str) -> Result<f64, String> {
    match s.trim().parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 => Ok(v),
        _ => Err(format!("'{s}' is not a positive number")),
    }
}

/// `--min-percentile`: a finite number from 0 to 100.
pub fn parse_percentile(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .trim()
        .parse()
        .map_err(|_| format!("'{s}' is not a number; give a percentile from 0 to 100"))?;
    if v.is_finite() && (0.0..=100.0).contains(&v) {
        Ok(v)
    } else {
        Err(format!("{s} is outside 0 to 100"))
    }
}

/// `--top-k`: an integer of at least 1.
pub fn parse_top_k(s: &str) -> Result<usize, String> {
    match s.trim().parse::<usize>() {
        Ok(k) if k >= 1 => Ok(k),
        _ => Err(format!("'{s}' is not an integer of at least 1")),
    }
}

/// The most `--threads` accepts: more would make the thread pool the problem (review M1).
pub const MAX_THREADS: usize = 1024;

/// `--threads`: an integer from 1 to [`MAX_THREADS`].
pub fn parse_threads(s: &str) -> Result<usize, String> {
    match s.trim().parse::<usize>() {
        Ok(k) if (1..=MAX_THREADS).contains(&k) => Ok(k),
        _ => Err(format!("'{s}' is not an integer from 1 to {MAX_THREADS}")),
    }
}

/// The scoring options a `score` command asks for.
pub fn score_options(a: &ScoreArgs) -> ptmlink::score::Options {
    let mut o = ptmlink::score::Options::default();
    o.parity = !a.no_parity;
    o.min_percentile = a.min_percentile;
    o.top_k = a.top_k;
    o.include_noncanonical = a.include_noncanonical;
    o
}

/// The log filter from the flags: warnings by default and with `--quiet`, then info and debug.
pub fn log_level(quiet: bool, verbose: u8) -> &'static str {
    match (quiet, verbose) {
        // --quiet removes the summary and the progress, not the warnings (licence, no scorable row, cache): review M2.
        (true, _) => "warn",
        (false, 0) => "warn",
        (false, 1) => "info",
        (false, _) => "debug",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::{CommandFactory, error::ErrorKind};

    fn parse(args: &[&str]) -> Result<Cli, clap::Error> {
        Cli::try_parse_from(std::iter::once("ptmlink").chain(args.iter().copied()))
    }

    #[test]
    fn the_command_definition_is_consistent() {
        Cli::command().debug_assert();
    }

    #[test]
    fn fetch_defaults() {
        let cli = parse(&["fetch", "kinase-library"]).unwrap();
        let Command::Fetch {
            what: FetchWhat::KinaseLibrary(a),
        } = cli.command
        else {
            panic!("not fetch");
        };
        assert_eq!(a.version, "1.8.0");
        assert!(a.from_installed.is_none() && a.cache.is_none() && !a.force);
    }

    #[test]
    fn fetch_takes_its_options() {
        let cli = parse(&[
            "fetch",
            "kinase-library",
            "--version",
            "1.8.0",
            "--from-installed",
            "/p",
            "--cache",
            "/c",
            "--force",
        ])
        .unwrap();
        let Command::Fetch {
            what: FetchWhat::KinaseLibrary(a),
        } = cli.command
        else {
            panic!("not fetch");
        };
        assert_eq!(a.from_installed.unwrap().to_str(), Some("/p"));
        assert_eq!(a.cache.unwrap().to_str(), Some("/c"));
        assert!(a.force);
    }

    #[test]
    fn fetch_calibration_takes_its_options() {
        let cli = parse(&["fetch", "calibration"]).unwrap();
        let Command::Fetch {
            what: FetchWhat::Calibration(a),
        } = cli.command
        else {
            panic!("not fetch calibration");
        };
        assert!(a.version.is_none() && a.sha256.is_none() && a.from_file.is_none() && !a.force);
        let cli = parse(&[
            "fetch",
            "calibration",
            "--version",
            "0.2.0",
            "--sha256",
            "ab",
            "--from-file",
            "/f.json",
            "--cache",
            "/c",
            "--force",
        ])
        .unwrap();
        let Command::Fetch {
            what: FetchWhat::Calibration(a),
        } = cli.command
        else {
            panic!("not fetch calibration");
        };
        assert_eq!(a.version.as_deref(), Some("0.2.0"));
        assert_eq!(a.sha256.as_deref(), Some("ab"));
        assert_eq!(a.from_file.unwrap().to_str(), Some("/f.json"));
        assert!(a.force && a.cache.is_some());
    }

    #[test]
    fn score_needs_sites_and_out() {
        assert_eq!(
            parse(&["score", "--out", "o"]).unwrap_err().kind(),
            ErrorKind::MissingRequiredArgument
        );
        assert_eq!(
            parse(&["score", "--sites", "s"]).unwrap_err().kind(),
            ErrorKind::MissingRequiredArgument
        );
    }

    #[test]
    fn score_options_map_to_the_library_options() {
        let cli = parse(&[
            "score",
            "--sites",
            "s.csv",
            "--out",
            "o",
            "--min-percentile",
            "90",
            "--top-k",
            "5",
            "--include-noncanonical",
            "--no-parity",
            "--csv",
            "--overwrite",
            "--verify",
            "--threads",
            "2",
        ])
        .unwrap();
        let Command::Score(a) = cli.command else {
            panic!("not score")
        };
        let o = score_options(&a);
        assert_eq!(o.min_percentile, Some(90.0));
        assert_eq!(o.top_k, Some(5));
        assert!(o.include_noncanonical && !o.parity);
        assert!(a.csv && a.overwrite && a.verify);
        assert_eq!(a.threads, Some(2));
        let d = parse(&["score", "--sites", "s", "--out", "o"]).unwrap();
        let Command::Score(a) = d.command else {
            panic!()
        };
        let o = score_options(&a);
        assert!(o.parity && !o.include_noncanonical);
        assert_eq!((o.min_percentile, o.top_k), (None, None));
    }

    #[test]
    fn bad_values_are_usage_errors() {
        for bad in [
            ["--min-percentile", "101"],
            ["--min-percentile=-1", ""],
            ["--min-percentile", "nan"],
            ["--min-percentile", "abc"],
            ["--top-k", "0"],
            ["--top-k=-3", ""],
            ["--top-k", "1.5"],
            ["--threads", "0"],
            ["--threads", "100000"],
        ] {
            let mut args = vec!["score", "--sites", "s", "--out", "o"];
            args.extend(bad.into_iter().filter(|a| !a.is_empty()));
            assert_eq!(
                parse(&args).unwrap_err().kind(),
                ErrorKind::ValueValidation,
                "{bad:?}"
            );
        }
    }

    #[test]
    fn percentile_bounds_are_inclusive() {
        assert_eq!(parse_percentile("0"), Ok(0.0));
        assert_eq!(parse_percentile("100"), Ok(100.0));
        assert_eq!(parse_percentile(" 99.5 "), Ok(99.5));
        assert!(parse_percentile("inf").is_err());
    }

    #[test]
    fn global_flags_work_after_the_subcommand() {
        let cli = parse(&["check", "d", "--quiet", "--progress", "json", "-vv"]).unwrap();
        assert!(cli.quiet);
        assert_eq!(cli.progress, ProgressMode::Json);
        assert_eq!(cli.verbose, 2);
    }

    #[test]
    fn later_v02_commands_are_not_there_yet() {
        assert_eq!(
            parse(&["benchmark"]).unwrap_err().kind(),
            ErrorKind::InvalidSubcommand
        );
    }

    #[test]
    fn log_levels() {
        assert_eq!(log_level(true, 2), "warn");
        assert_eq!(log_level(false, 0), "warn");
        assert_eq!(log_level(false, 1), "info");
        assert_eq!(log_level(false, 3), "debug");
    }

    #[test]
    fn help_has_examples_exit_codes_and_the_licence() {
        let mut cmd = Cli::command();
        let help = cmd.render_long_help().to_string();
        for needle in [
            "EXAMPLES:",
            "EXIT CODES:",
            "CC BY-NC-SA 3.0",
            "ptmlink score --sites",
        ] {
            assert!(help.contains(needle), "missing {needle:?} in the help");
        }
        let score = Cli::command()
            .find_subcommand("score")
            .unwrap()
            .clone()
            .render_long_help()
            .to_string();
        assert!(score.contains("CC BY-NC-SA 3.0") && score.contains("EXAMPLE:"));
    }
}
