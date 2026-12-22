//! Command line of ptmlink (feature `cli`): `fetch`, `inspect`, `score`, `context`, `calibrate`, `check`.
//!
//! Exit codes: 0 success; 1 a problem with the input, the output or the library, or a bundle that fails `check`;
//! 2 a wrong command line (clap's own code). No command panics on user input: every failure is a [`util::Fail`] that
//! says what happened and what to do.

mod args;
mod calibrate_cmd;
mod check_cmd;
mod context_cmd;
mod fetch_cmd;
mod inspect;
mod score_cmd;
mod util;

use args::{Cli, Command, FetchWhat, log_level};
use clap::Parser;
use std::process::ExitCode;
use util::{Fail, Reporter};

fn init_logging(quiet: bool, verbose: u8) {
    let filter = tracing_subscriber::EnvFilter::try_from_default_env()
        .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new(log_level(quiet, verbose)));
    // A second init (tests, embedding) is not an error worth stopping for.
    let _ = tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_writer(std::io::stderr)
        .with_ansi(std::io::IsTerminal::is_terminal(&std::io::stderr()))
        .try_init();
}

fn run(cli: Cli) -> Result<ExitCode, Fail> {
    match &cli.command {
        Command::Fetch {
            what: FetchWhat::KinaseLibrary(a),
        } => fetch_cmd::run(a, cli.progress, cli.quiet).map(|()| ExitCode::SUCCESS),
        Command::Fetch {
            what: FetchWhat::Calibration(a),
        } => fetch_cmd::run_calibration(a, cli.progress, cli.quiet).map(|()| ExitCode::SUCCESS),
        Command::Inspect(a) => inspect::run(a).map(|()| ExitCode::SUCCESS),
        Command::Score(a) => {
            let reporter = Reporter::new(cli.progress, cli.quiet);
            let r = score_cmd::run(a, &reporter, cli.quiet);
            reporter.finish();
            r.map(|()| ExitCode::SUCCESS)
        }
        Command::Context(a) => {
            let reporter = Reporter::new(cli.progress, cli.quiet);
            let r = context_cmd::run(a, &reporter, cli.quiet);
            reporter.finish();
            r.map(|()| ExitCode::SUCCESS)
        }
        Command::Calibrate(a) => {
            let reporter = Reporter::new(cli.progress, cli.quiet);
            let r = calibrate_cmd::run(a, &reporter, cli.quiet);
            reporter.finish();
            r.map(|()| ExitCode::SUCCESS)
        }
        Command::Check { dir, calibration } => {
            check_cmd::run(dir, calibration.as_deref()).map(|ok| {
                if ok {
                    ExitCode::SUCCESS
                } else {
                    ExitCode::from(1)
                }
            })
        }
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    init_logging(cli.quiet, cli.verbose);
    match run(cli) {
        Ok(code) => code,
        Err(f) => {
            util::report(&f);
            ExitCode::from(1)
        }
    }
}
