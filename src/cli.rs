use std::path::PathBuf;

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};

/// How progress bars are drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ProgressMode {
    /// Draw progress only when stderr is a terminal.
    Auto,
    /// Always draw progress bars.
    Always,
    /// Never draw progress bars.
    Never,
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

fn default_workers() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4)
        .min(8)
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
    #[arg(long, value_enum, default_value_t = ProgressMode::Auto)]
    pub progress: ProgressMode,

    /// Log verbosity.
    #[arg(long, value_enum, default_value_t = LogLevelArg::Info)]
    pub log_level: LogLevelArg,

    /// Also write log lines to this file.
    #[arg(long, value_name = "FILE")]
    pub log_file: Option<PathBuf>,
}

/// Validated, owned configuration passed to the pipeline.
#[derive(Debug, Clone)]
pub struct Config {
    pub inputs: Vec<PathBuf>,
    pub primer_file: PathBuf,
    pub out_dir: PathBuf,
    pub normalize_orientation: bool,
    pub trim_primer: bool,
    pub max_edits: u32,
    pub min_read_q: f64,
    pub min_inner_len: usize,
    pub min_span: usize,
    pub max_span: usize,
    pub seed_len: usize,
    pub workers: usize,
    pub batch_size: usize,
    pub recursive: bool,
    pub merge_by_primer: bool,
    pub split_multi: bool,
    pub keep_unmatched: bool,
    pub max_reads: Option<u64>,
    pub force: bool,
    pub progress: ProgressMode,
    pub log_level: tracing_subscriber::filter::LevelFilter,
    pub log_file: Option<PathBuf>,
}

impl Cli {
    /// Validates CLI values and converts them into an owned configuration.
    pub fn into_config(self) -> Result<Config> {
        if self.inputs.is_empty() {
            bail!("at least one INPUT is required");
        }
        if !self.primers.is_file() {
            bail!("primer file does not exist: {}", self.primers.display());
        }
        if self.out_dir.exists() && !self.out_dir.is_dir() {
            bail!("output path is not a directory: {}", self.out_dir.display());
        }
        if !self.min_read_q.is_finite() || !(0.0..=93.0).contains(&self.min_read_q) {
            bail!(
                "--min-read-q must be between 0 and 93, got {}",
                self.min_read_q
            );
        }
        if self.min_span == 0 || self.min_span > self.max_span {
            bail!(
                "invalid span range: --min-span ({}) must be >= 1 and <= --max-span ({})",
                self.min_span,
                self.max_span
            );
        }
        if self.min_inner_len >= self.max_span {
            bail!(
                "--min-inner-len ({}) must be smaller than --max-span ({})",
                self.min_inner_len,
                self.max_span
            );
        }
        if !(4..=20).contains(&self.seed_len) {
            bail!("--seed-len must be between 4 and 20, got {}", self.seed_len);
        }
        if !(1..=256).contains(&self.workers) {
            bail!("--workers must be between 1 and 256, got {}", self.workers);
        }
        if self.batch_size == 0 {
            bail!("--batch-size must be at least 1");
        }
        if self.max_reads == Some(0) {
            bail!("--max-reads must be at least 1");
        }
        for path in &self.inputs {
            if !path.exists() {
                bail!("input does not exist: {}", path.display());
            }
        }

        Ok(Config {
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
            progress: self.progress,
            log_level: self.log_level.to_filter(),
            log_file: self.log_file,
        })
    }
}

/// Returns a human-readable summary of the run parameters.
pub fn describe(config: &Config) -> String {
    format!(
        "orientation={}, output={}, min_read_q={}, max_edits={}, span={}..={}, min_inner={}, 
         seed={}, workers={}, batch={}, recursive={}, merge={}, split_multi={}, 
         keep_unmatched={}, max_reads={}",
        if config.normalize_orientation {
            "normalize(F->R)"
        } else {
            "keep(original)"
        },
        if config.trim_primer {
            "inner"
        } else {
            "with-primer"
        },
        if config.min_read_q > 0.0 {
            format!("Q{}", config.min_read_q)
        } else {
            "off".to_string()
        },
        config.max_edits,
        config.min_span,
        config.max_span,
        config.min_inner_len,
        config.seed_len,
        config.workers,
        config.batch_size,
        config.recursive,
        config.merge_by_primer,
        config.split_multi,
        config.keep_unmatched,
        config
            .max_reads
            .map(|n| n.to_string())
            .unwrap_or_else(|| "all".to_string()),
    )
}

/// Ensures the output directory exists and is safe to write into.
pub fn prepare_out_dir(path: &std::path::Path, force: bool) -> Result<()> {
    if path.exists() {
        if !path.is_dir() {
            bail!("output path is not a directory: {}", path.display());
        }
        let mut entries = std::fs::read_dir(path)
            .with_context(|| format!("cannot read output directory {}", path.display()))?;
        if entries.next().is_some() {
            if !force {
                bail!(
                    "output directory is not empty: {} (use --force to write anyway)",
                    path.display()
                );
            }
            tracing::warn!(
                "writing into non-empty output directory: {}",
                path.display()
            );
        }
    } else {
        std::fs::create_dir_all(path)
            .with_context(|| format!("cannot create output directory {}", path.display()))?;
    }
    Ok(())
}
