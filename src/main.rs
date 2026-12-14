// The large `json!` literal in the report manifest needs more macro
// expansion depth than the default limit.
#![recursion_limit = "512"]

mod cli;
mod cutter;
mod discover;
mod dna;
mod fastq;
mod logging;
mod matcher;
mod merge;
mod naming;
mod output;
mod pipeline;
mod primers;
mod progress;
mod qc;
mod report;
mod stats;

use std::process::ExitCode;

use clap::Parser;

fn main() -> ExitCode {
    let cli = cli::Cli::parse();
    let config = match cli.into_config() {
        Ok(config) => config,
        Err(err) => {
            eprintln!("amplicut: {err:#}");
            return ExitCode::from(2);
        }
    };

    if let Err(err) = logging::init(config.log_level, config.log_file.as_deref()) {
        eprintln!("amplicut: failed to initialize logging: {err:#}");
        return ExitCode::from(2);
    }

    match pipeline::run(&config) {
        Ok(summary) => {
            let seconds = summary.elapsed.as_secs_f64();
            tracing::info!(
                "DONE {} files, {} reads, {} QC-filtered, {} matched, {} unmatched, {} failed, \
                 {:.2}s ({:.0} reads/s)",
                summary.files,
                summary.reads,
                summary.qc_filtered,
                summary.matched,
                summary.unmatched,
                summary.failed_files,
                seconds,
                if seconds > 0.0 {
                    summary.reads as f64 / seconds
                } else {
                    0.0
                }
            );
            if summary.failed_files > 0 {
                ExitCode::FAILURE
            } else {
                ExitCode::SUCCESS
            }
        }
        Err(err) => {
            tracing::error!("{err:#}");
            ExitCode::FAILURE
        }
    }
}
