use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

/// How progress bars are drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ProgressMode {
    /// Draw progress only when stderr is a terminal.
    #[default]
    Auto,
    /// Always draw progress bars.
    Always,
    /// Never draw progress bars.
    Never,
}

/// Validated configuration for a full pipeline run.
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
}

impl Default for Config {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            primer_file: PathBuf::new(),
            out_dir: PathBuf::new(),
            normalize_orientation: true,
            trim_primer: false,
            max_edits: 2,
            min_read_q: 20.0,
            min_inner_len: 15,
            min_span: 50,
            max_span: 800,
            seed_len: 12,
            workers: default_workers(),
            batch_size: 20_000,
            recursive: false,
            merge_by_primer: false,
            split_multi: false,
            keep_unmatched: false,
            max_reads: None,
            force: false,
            progress: ProgressMode::Auto,
        }
    }
}

impl Config {
    /// Validates the configuration values and checks that inputs and the
    /// primer table exist.
    pub fn validate(&self) -> Result<()> {
        if self.inputs.is_empty() {
            bail!("at least one INPUT is required");
        }
        if !self.primer_file.is_file() {
            bail!("primer file does not exist: {}", self.primer_file.display());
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
        Ok(())
    }
}

/// Default worker count: available parallelism capped at 8.
pub fn default_workers() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4)
        .min(8)
}

/// Returns a human-readable summary of the run parameters.
pub(crate) fn describe(config: &Config) -> String {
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
pub(crate) fn prepare_out_dir(path: &Path, force: bool) -> Result<()> {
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
