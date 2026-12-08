use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

use crate::naming;

const MAX_LIST_DEPTH: usize = 8;

/// One FASTQ input and the label used as its output prefix.
#[derive(Debug, Clone)]
pub struct InputFile {
    pub path: PathBuf,
    pub label: String,
}

/// Expands files, directories, and list files into a deduplicated FASTQ list.
pub fn discover_inputs(args: &[PathBuf], recursive: bool) -> Result<Vec<InputFile>> {
    let mut paths = Vec::new();
    let mut seen = HashSet::new();
    for arg in args {
        collect(arg, recursive, 0, &mut paths, &mut seen)?;
    }
    if paths.is_empty() {
        bail!("no FASTQ files found in the given inputs");
    }
    paths.sort();

    let raw_labels: Vec<String> = paths
        .iter()
        .map(|path| {
            path.file_stem()
                .map(|stem| stem.to_string_lossy().into_owned())
                .unwrap_or_else(|| "input".to_string())
        })
        .collect();
    warn_duplicate_labels(&raw_labels);
    let labels = naming::unique_names(&raw_labels);

    Ok(paths
        .into_iter()
        .zip(labels)
        .map(|(path, label)| InputFile { path, label })
        .collect())
}

fn warn_duplicate_labels(labels: &[String]) {
    let mut counts = HashMap::<&str, usize>::new();
    for label in labels {
        *counts.entry(label.as_str()).or_insert(0) += 1;
    }
    for (label, count) in counts {
        if count > 1 {
            tracing::warn!(
                "input label '{label}' occurs {count} times; later files get numeric suffixes"
            );
        }
    }
}

fn collect(
    path: &Path,
    recursive: bool,
    depth: usize,
    out: &mut Vec<PathBuf>,
    seen: &mut HashSet<PathBuf>,
) -> Result<()> {
    if depth > MAX_LIST_DEPTH {
        bail!("input list nesting is too deep at {}", path.display());
    }
    let metadata =
        std::fs::metadata(path).with_context(|| format!("cannot stat input {}", path.display()))?;

    if metadata.is_dir() {
        let mut entries = Vec::new();
        for entry in std::fs::read_dir(path)
            .with_context(|| format!("cannot read directory {}", path.display()))?
        {
            entries.push(entry?.path());
        }
        entries.sort();
        let mut fastq_found = false;
        for entry in entries {
            let file_type = std::fs::symlink_metadata(&entry)?.file_type();
            if file_type.is_dir() {
                if recursive {
                    collect(&entry, recursive, depth + 1, out, seen)?;
                }
            } else if file_type.is_file() {
                if is_fastq(&entry) {
                    add_fastq(&entry, out, seen)?;
                    fastq_found = true;
                } else if is_gzip(&entry) {
                    tracing::warn!(
                        "skipping compressed input {} (gzip is not supported)",
                        entry.display()
                    );
                }
            }
        }
        if !fastq_found {
            tracing::debug!("directory contains no FASTQ files: {}", path.display());
        }
        return Ok(());
    }

    if is_fastq(path) {
        add_fastq(path, out, seen)?;
        return Ok(());
    }
    if is_gzip(path) {
        bail!(
            "gzip-compressed FASTQ is not supported; decompress it first: {}",
            path.display()
        );
    }
    collect_list(path, recursive, depth, out, seen)
}

fn collect_list(
    path: &Path,
    recursive: bool,
    depth: usize,
    out: &mut Vec<PathBuf>,
    seen: &mut HashSet<PathBuf>,
) -> Result<()> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("cannot read input list {}", path.display()))?;
    let base = path.parent().unwrap_or_else(|| Path::new("."));
    let mut listed = 0_usize;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let trimmed = line.trim_matches('"');
        let candidate = PathBuf::from(trimmed);
        let resolved = if candidate.is_absolute() {
            candidate
        } else {
            base.join(candidate)
        };
        if !resolved.exists() {
            bail!(
                "{}:{} lists a missing path: {}",
                path.display(),
                line_idx + 1,
                resolved.display()
            );
        }
        collect(&resolved, recursive, depth + 1, out, seen)?;
        listed += 1;
    }

    if listed == 0 {
        bail!("input list {} contains no paths", path.display());
    }
    Ok(())
}

fn add_fastq(path: &Path, out: &mut Vec<PathBuf>, seen: &mut HashSet<PathBuf>) -> Result<()> {
    let canonical = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    if !seen.insert(canonical) {
        tracing::warn!("duplicate input ignored: {}", path.display());
        return Ok(());
    }
    out.push(path.to_path_buf());
    Ok(())
}

fn is_fastq(path: &Path) -> bool {
    path.extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("fastq") || ext.eq_ignore_ascii_case("fq"))
}

fn is_gzip(path: &Path) -> bool {
    path.file_name()
        .and_then(|name| name.to_str())
        .is_some_and(|name| {
            let lower = name.to_ascii_lowercase();
            lower.ends_with(".gz") || lower.ends_with(".bgz")
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(tag: &str) -> PathBuf {
        let mut path = std::env::temp_dir();
        path.push(format!("amplicut_discover_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn discovers_directories_and_deduplicates() {
        let dir = temp_dir("dir");
        std::fs::write(dir.join("b.fastq"), b"@r\nA\n+\nI\n").unwrap();
        std::fs::write(dir.join("a.fq"), b"@r\nA\n+\nI\n").unwrap();
        std::fs::write(dir.join("note.txt"), b"hello").unwrap();

        let inputs = discover_inputs(&[dir.clone(), dir.join("a.fq")], false).unwrap();
        assert_eq!(inputs.len(), 2);
        assert_eq!(
            inputs
                .iter()
                .map(|input| input.label.clone())
                .collect::<Vec<_>>(),
            vec!["a", "b"]
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn reads_relative_paths_from_a_list_file() {
        let dir = temp_dir("list");
        std::fs::write(dir.join("one.fastq"), b"@r\nA\n+\nI\n").unwrap();
        std::fs::write(dir.join("two.fastq"), b"@r\nA\n+\nI\n").unwrap();
        std::fs::write(dir.join("inputs.txt"), b"# comment\none.fastq\ntwo.fastq\n").unwrap();

        let inputs = discover_inputs(&[dir.join("inputs.txt")], false).unwrap();
        assert_eq!(inputs.len(), 2);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn recursive_scan_finds_nested_files() {
        let dir = temp_dir("recursive");
        std::fs::create_dir_all(dir.join("nested")).unwrap();
        std::fs::write(dir.join("nested").join("x.fastq"), b"@r\nA\n+\nI\n").unwrap();

        let flat = discover_inputs(std::slice::from_ref(&dir), false);
        assert!(flat.is_err());

        let deep = discover_inputs(std::slice::from_ref(&dir), true).unwrap();
        assert_eq!(deep.len(), 1);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn duplicate_labels_get_suffixes() {
        let dir = temp_dir("labels");
        std::fs::create_dir_all(dir.join("one")).unwrap();
        std::fs::create_dir_all(dir.join("two")).unwrap();
        std::fs::write(dir.join("one").join("same.fastq"), b"@r\nA\n+\nI\n").unwrap();
        std::fs::write(dir.join("two").join("same.fastq"), b"@r\nA\n+\nI\n").unwrap();

        let inputs = discover_inputs(std::slice::from_ref(&dir), true).unwrap();
        let labels: Vec<_> = inputs.iter().map(|input| input.label.clone()).collect();
        assert_eq!(labels, vec!["same", "same__2"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
