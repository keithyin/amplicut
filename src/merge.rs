use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use crate::naming;
use crate::output;
use crate::stats::FileStat;

/// Summary of the optional per-primer merged view.
#[derive(Debug, Clone, Copy, Default)]
pub struct MergeSummary {
    pub files: usize,
    pub bytes: u64,
}

/// Concatenates per-file outputs into `<out-dir>/by_primer/<primer>.fastq`.
pub fn merge_by_primer(
    out_dir: &Path,
    file_stats: &[FileStat],
    primer_names: &[String],
    merge_unmatched: bool,
) -> Result<MergeSummary> {
    let merge_dir = out_dir.join("by_primer");
    std::fs::create_dir_all(&merge_dir)
        .with_context(|| format!("cannot create merge directory {}", merge_dir.display()))?;
    let safe_names = naming::safe_primer_names(primer_names);
    let usable: Vec<&FileStat> = file_stats
        .iter()
        .filter(|stat| stat.error.is_none())
        .collect();
    let mut summary = MergeSummary::default();

    tracing::info!(
        "writing per-primer merged view for {} primers and {} files",
        safe_names.len(),
        usable.len()
    );
    for (idx, safe_name) in safe_names.iter().enumerate() {
        let dest = merge_dir.join(format!("{safe_name}.fastq"));
        let sources = usable
            .iter()
            .map(|stat| output::primer_output_path(out_dir, &stat.label, safe_name));
        let wrote = concatenate(&dest, sources)?;
        if wrote {
            summary.files += 1;
            summary.bytes += file_size(&dest)?;
        } else {
            let _ = std::fs::remove_file(&dest);
        }
        if (idx + 1) % 10 == 0 || idx + 1 == safe_names.len() {
            tracing::debug!("merged {}/{} primers", idx + 1, safe_names.len());
        }
    }

    if merge_unmatched {
        let dest = merge_dir.join("unmatched.fastq");
        let sources = usable
            .iter()
            .map(|stat| output::unmatched_output_path(out_dir, &stat.label));
        if concatenate(&dest, sources)? {
            summary.files += 1;
            summary.bytes += file_size(&dest)?;
        } else {
            let _ = std::fs::remove_file(&dest);
        }
    }

    tracing::info!(
        "merged view: {} files, {:.2} MB",
        summary.files,
        summary.bytes as f64 / 1_000_000.0
    );
    Ok(summary)
}

fn concatenate<I>(dest: &Path, sources: I) -> Result<bool>
where
    I: Iterator<Item = PathBuf>,
{
    let file = File::create(dest)
        .with_context(|| format!("cannot create merged output {}", dest.display()))?;
    let mut writer = BufWriter::with_capacity(512 * 1024, file);
    let mut wrote = false;
    for source in sources {
        if !source.exists() {
            continue;
        }
        let file = File::open(&source)
            .with_context(|| format!("cannot read merged source {}", source.display()))?;
        let mut reader = BufReader::with_capacity(512 * 1024, file);
        let copied = std::io::copy(&mut reader, &mut writer)
            .with_context(|| format!("cannot copy {} into {}", source.display(), dest.display()))?;
        wrote |= copied > 0;
    }
    writer
        .flush()
        .with_context(|| format!("cannot flush merged output {}", dest.display()))?;
    Ok(wrote)
}

fn file_size(path: &Path) -> Result<u64> {
    Ok(std::fs::metadata(path)
        .with_context(|| format!("cannot stat {}", path.display()))?
        .len())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(tag: &str) -> PathBuf {
        let mut path = std::env::temp_dir();
        path.push(format!("amplicut_merge_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn merges_files_in_input_order_and_skips_missing_ones() {
        let dir = temp_dir("order");
        std::fs::write(dir.join("a__P1.fastq"), b"a\n").unwrap();
        std::fs::write(dir.join("b__P1.fastq"), b"b\n").unwrap();
        let mut first = FileStat::new(dir.join("a.fastq"), "a".to_string(), 1, 800);
        let mut second = FileStat::new(dir.join("b.fastq"), "b".to_string(), 1, 800);
        first.output_files = 1;
        second.output_files = 1;

        let summary = merge_by_primer(&dir, &[first, second], &["P1".to_string()], false).unwrap();
        assert_eq!(summary.files, 1);
        assert_eq!(
            std::fs::read_to_string(dir.join("by_primer").join("P1.fastq")).unwrap(),
            "a\nb\n"
        );
        assert!(!dir.join("by_primer").join("unmatched.fastq").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn removes_empty_merged_files() {
        let dir = temp_dir("empty");
        let stat = FileStat::new(dir.join("a.fastq"), "a".to_string(), 1, 800);
        let summary = merge_by_primer(&dir, &[stat], &["P1".to_string()], true).unwrap();
        assert_eq!(summary.files, 0);
        assert!(!dir.join("by_primer").join("P1.fastq").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
