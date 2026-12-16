use std::path::PathBuf;

use anyhow::Result;
use clap::{Parser, ValueEnum};

use amplicut::config::{Config, ProgressMode, default_workers};

/// How progress bars are drawn (CLI spelling of [`ProgressMode`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ProgressArg {
    Auto,
    Always,
    Never,
}

impl From<ProgressArg> for ProgressMode {
    fn from(value: ProgressArg) -> Self {
        match value {
            ProgressArg::Auto => ProgressMode::Auto,
            ProgressArg::Always => ProgressMode::Always,
            ProgressArg::Never => ProgressMode::Never,
        }
    }
}

/// Log verbosity accepted on the command line.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum LogLevelArg {
    Error,
    Warn,
    Info,
    Debug,
    Trace,
}

impl LogLevelArg {
    /// Converts the CLI value into a `tracing` filter.
    pub fn to_filter(self) -> tracing_subscriber::filter::LevelFilter {
        match self {
            LogLevelArg::Error => tracing_subscriber::filter::LevelFilter::ERROR,
            LogLevelArg::Warn => tracing_subscriber::filter::LevelFilter::WARN,
            LogLevelArg::Info => tracing_subscriber::filter::LevelFilter::INFO,
            LogLevelArg::Debug => tracing_subscriber::filter::LevelFilter::DEBUG,
            LogLevelArg::Trace => tracing_subscriber::filter::LevelFilter::TRACE,
        }
    }
}

/// Cut primer sequences out of long-read FASTQ data.
#[derive(Debug, Parser)]
#[command(
    name = "amplicut",
    version,
    about = "Cut SSR primers out of long-read FASTQ data",
    long_about = "amplicut locates a primer pair in every read, removes the primers (or keeps \
                  them), and normalizes products to the forward-primer -> reverse-primer \
                  orientation.\n\nInputs may be FASTQ files, directories containing FASTQ files, \
                  or text files that list FASTQ paths (one per line). Primer tables may be \
                  three-column name/forward/reverse files or the wide F/R tables used by the \
                  SSR panels in this project."
)]
pub struct Cli {
    /// FASTQ files, directories, or text files listing FASTQ paths.
    #[arg(value_name = "INPUT", required = true, num_args = 1..)]
    pub inputs: Vec<PathBuf>,

    /// Primer table: name, forward 5'->3', reverse 5'->3'.
    #[arg(short = 'p', long, value_name = "FILE")]
    pub primers: PathBuf,

    /// Output directory. Must be empty unless --force is given.
    #[arg(short = 'o', long, value_name = "DIR")]
    pub out_dir: PathBuf,

    /// Trim both primers and keep only the insert (default: full F+insert+rc(R) product).
    #[arg(long)]
    pub trim_primer: bool,

    /// Keep reads in their original orientation instead of normalizing to F->R.
    #[arg(long = "no-orient", alias = "no-normalize-orientation")]
    pub no_orient: bool,

    /// Maximum edits per primer end for approximate rescue (0 disables rescue).
    #[arg(long, default_value_t = 2, value_parser = clap::value_parser!(u32).range(0..=5))]
    pub max_edits: u32,

    /// Minimum read-level Q (mean base error probability -> Phred); 0 disables filtering.
    #[arg(long, default_value_t = 20.0)]
    pub min_read_q: f64,

    /// Minimum insert length after cutting; shorter products go to unmatched.
    #[arg(long, default_value_t = 15)]
    pub min_inner_len: usize,

    /// Minimum product span (bp) between the outer primer starts.
    #[arg(long, default_value_t = 50)]
    pub min_span: usize,

    /// Maximum product span (bp) between the outer primer starts.
    #[arg(long, default_value_t = 800)]
    pub max_span: usize,

    /// Seed length for the exact-match index.
    #[arg(long, default_value_t = 12)]
    pub seed_len: usize,

    /// Number of files processed in parallel.
    #[arg(long, visible_alias = "threads", default_value_t = default_workers())]
    pub workers: usize,

    /// Reads per read/compute/write batch.
    #[arg(long, default_value_t = 20_000)]
    pub batch_size: usize,

    /// Recurse into subdirectories of directory inputs.
    #[arg(long)]
    pub recursive: bool,

    /// Also write a per-primer merged view under <out-dir>/by_primer/.
    #[arg(long, visible_alias = "merge")]
    pub merge_by_primer: bool,

    /// Extract every amplicon found in a read instead of only the best one.
    #[arg(long = "split-multi")]
    pub split_multi: bool,

    /// Write unmatched reads to <label>__unmatched.fastq (counts are always reported).
    #[arg(long)]
    pub keep_unmatched: bool,

    /// Process at most this many reads per input file (useful for tests).
    #[arg(long, value_name = "N")]
    pub max_reads: Option<u64>,

    /// Allow writing into a non-empty output directory.
    #[arg(long)]
    pub force: bool,

    /// Progress bar mode.
    #[arg(long, value_enum, default_value = "auto")]
    pub progress: ProgressArg,

    /// Log verbosity.
    #[arg(long, value_enum, default_value_t = LogLevelArg::Info)]
    pub log_level: LogLevelArg,

    /// Also write log lines to this file.
    #[arg(long, value_name = "FILE")]
    pub log_file: Option<PathBuf>,
}

impl Cli {
    /// Converts CLI values into a validated configuration.
    pub fn into_config(self) -> Result<Config> {
        let config = Config {
            inputs: self.inputs,
            primer_file: self.primers,
            out_dir: self.out_dir,
            normalize_orientation: !self.no_orient,
            trim_primer: self.trim_primer,
            max_edits: self.max_edits,
            min_read_q: self.min_read_q,
            min_inner_len: self.min_inner_len,
            min_span: self.min_span,
            max_span: self.max_span,
            seed_len: self.seed_len,
            workers: self.workers,
            batch_size: self.batch_size,
            recursive: self.recursive,
            merge_by_primer: self.merge_by_primer,
            split_multi: self.split_multi,
            keep_unmatched: self.keep_unmatched,
            max_reads: self.max_reads,
            force: self.force,
            progress: self.progress.into(),
        };
        config.validate()?;
        Ok(config)
    }
}
