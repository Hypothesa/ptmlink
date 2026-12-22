//! `ptmlink-bench`: see the library documentation and `--help`.

use clap::Parser;
use ptmlink_bench::cli::{Args, run};
use std::process::ExitCode;

fn main() -> ExitCode {
    let args = Args::parse();
    match run(&args) {
        Ok(d) => {
            println!("results: {}", d.results.display());
            println!("report: {}", d.report.display());
            if let Some(p) = d.local_pairs {
                println!("local pair list (not for git): {}", p.display());
            }
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}
