use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use serde_json::{Value, json};

use crate::config::Config;
use crate::cutter::UnmatchedReason;
use crate::merge::MergeSummary;
use crate::naming;
use crate::primers::Primer;
use crate::stats::{FRAG_COUNT_HIST_MAX, FileStat, GlobalStats, READ_Q_HIST_MAX, frag_count_label};

/// Paths of the report files produced for a run.
#[derive(Debug, Clone)]
pub struct ReportPaths {
    pub summary_tsv: PathBuf,
    pub primers_tsv: PathBuf,
    pub histogram_tsv: PathBuf,
    pub inner_length_hist_by_pair_tsv: PathBuf,
    pub read_q_histogram_tsv: PathBuf,
    pub frag_count_hist_tsv: PathBuf,
    pub report_txt: PathBuf,
    pub manifest_json: PathBuf,
}

/// Writes the summary tables, text report, and JSON manifest.
pub fn write_all(
    out_dir: &Path,
    config: &Config,
    primers: &[Primer],
    files: &[FileStat],
    global: &GlobalStats,
    merge: Option<&MergeSummary>,
) -> Result<ReportPaths> {
    let paths = ReportPaths {
        summary_tsv: out_dir.join("amplicut_summary.tsv"),
        primers_tsv: out_dir.join("amplicut_primers.tsv"),
        histogram_tsv: out_dir.join("amplicut_inner_length_hist.tsv"),
        inner_length_hist_by_pair_tsv: out_dir
            .join("amplicut_inner_length_hist_by_file_primer.tsv"),
        read_q_histogram_tsv: out_dir.join("amplicut_read_q_hist.tsv"),
        frag_count_hist_tsv: out_dir.join("amplicut_frag_count_hist.tsv"),
        report_txt: out_dir.join("amplicut_report.txt"),
        manifest_json: out_dir.join("amplicut_run.json"),
    };
    let timestamp = utc_timestamp();

    write_summary_tsv(&paths.summary_tsv, primers, files, global)?;
    write_primers_tsv(&paths.primers_tsv, primers, global)?;
    write_histogram_tsv(&paths.histogram_tsv, global)?;
    write_inner_length_hist_by_pair_tsv(&paths.inner_length_hist_by_pair_tsv, primers, files)?;
    write_read_q_histogram_tsv(&paths.read_q_histogram_tsv, global)?;
    write_frag_count_hist_tsv(&paths.frag_count_hist_tsv, files, global)?;
    write_report_txt(
        &paths.report_txt,
        config,
        primers,
        files,
        global,
        merge,
        &timestamp,
    )?;
    write_manifest_json(
        &paths.manifest_json,
        config,
        primers,
        files,
        global,
        merge,
        &timestamp,
    )?;

    tracing::debug!("summary table: {}", paths.summary_tsv.display());
    tracing::debug!("primer table: {}", paths.primers_tsv.display());
    tracing::debug!("length histogram: {}", paths.histogram_tsv.display());
    tracing::debug!(
        "per-file/per-primer length histogram: {}",
        paths.inner_length_hist_by_pair_tsv.display()
    );
    tracing::debug!("read Q histogram: {}", paths.read_q_histogram_tsv.display());
    tracing::debug!(
        "fragments-per-read histogram: {}",
        paths.frag_count_hist_tsv.display()
    );
    tracing::debug!("text report: {}", paths.report_txt.display());
    tracing::debug!("JSON manifest: {}", paths.manifest_json.display());
    Ok(paths)
}

fn write_summary_tsv(
    path: &Path,
    primers: &[Primer],
    files: &[FileStat],
    global: &GlobalStats,
) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("cannot create summary table {}", path.display()))?;
    let mut out = BufWriter::new(file);

    write!(
        out,
        "label	source_file	total_reads	qc_filtered	qc_passed	qc_pass_pct	matched	\
         matched_pct	unmatched"
    )?;
    write!(
        out,
        "	unmatched_closed	rescued	matched_rescued	multi_pair	fragments	multi_frag_reads	\
         frag_failures	fwd	rev	malformed	\
         mean_inner_len	mean_read_q"
    )?;
    for reason in UnmatchedReason::ALL {
        write!(out, "	unmatched_{}", reason.label())?;
    }
    for primer in primers {
        write!(out, "	{}", tsv_field(&primer.name))?;
    }
    writeln!(out, "	status	error")?;

    for stat in files {
        write!(
            out,
            concat!(
                "{}	{}	{}	{}	{}	{:.3}	{}	{:.3}	{}",
                "	{}	{}	{}	{}	{}	{}	{}	{}	{}	{}	{:.3}	{:.3}"
            ),
            tsv_field(&stat.label),
            tsv_field(&stat.path.display().to_string()),
            stat.reads,
            stat.qc_filtered,
            stat.qc_passed(),
            stat.qc_pass_rate() * 100.0,
            stat.matched,
            stat.matched_rate() * 100.0,
            stat.unmatched,
            stat.reasons[UnmatchedReason::BoundaryAnomaly.index()]
                + stat.reasons[UnmatchedReason::InnerTooShort.index()],
            stat.rescued,
            stat.matched_rescued,
            stat.multi_pair,
            stat.fragments,
            stat.multi_frag_reads,
            stat.frag_failures,
            stat.fwd,
            stat.rev,
            stat.malformed,
            stat.mean_inner_len(),
            stat.mean_read_q(),
        )?;
        for reason in UnmatchedReason::ALL {
            write!(out, "	{}", stat.reasons[reason.index()])?;
        }
        for &count in &stat.primer_reads {
            write!(out, "	{count}")?;
        }
        writeln!(
            out,
            "	{}	{}",
            if stat.error.is_some() { "error" } else { "ok" },
            stat.error.as_deref().map(tsv_field).unwrap_or_default()
        )?;
    }

    let closed = global.reasons[UnmatchedReason::BoundaryAnomaly.index()]
        + global.reasons[UnmatchedReason::InnerTooShort.index()];
    write!(
        out,
        concat!(
            "TOTAL	-	{}	{}	{}	{:.3}	{}	{:.3}	{}",
            "	{}	{}	{}	{}	{}	{}	{}	{}	{}	{}	{:.3}	{:.3}"
        ),
        global.reads,
        global.qc_filtered,
        global.qc_passed(),
        global.qc_pass_rate() * 100.0,
        global.matched,
        global.matched_rate() * 100.0,
        global.unmatched,
        closed,
        global.rescued,
        global.matched_rescued,
        global.multi_pair,
        global.fragments,
        global.multi_frag_reads,
        global.frag_failures,
        global.fwd,
        global.rev,
        global.malformed,
        global.mean_inner_len(),
        global.mean_read_q(),
    )?;
    for reason in UnmatchedReason::ALL {
        write!(out, "	{}", global.reasons[reason.index()])?;
    }
    for primer in &global.primers {
        write!(out, "	{}", primer.reads)?;
    }
    writeln!(out, "		")?;
    out.flush()?;
    Ok(())
}

fn write_primers_tsv(path: &Path, primers: &[Primer], global: &GlobalStats) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("cannot create primer table {}", path.display()))?;
    let mut out = BufWriter::new(file);
    writeln!(
        out,
        "primer\tforward\treverse\treads\tpct_of_matched\tfwd\trev\trescued\t\
         mean_inner_len\tmin_inner_len\tmax_inner_len\toutput_basename"
    )?;
    let primer_names: Vec<String> = primers.iter().map(|primer| primer.name.clone()).collect();
    let safe_names = naming::safe_primer_names(&primer_names);
    for (idx, primer) in primers.iter().enumerate() {
        let stat = &global.primers[idx];
        let pct = if global.matched == 0 {
            0.0
        } else {
            stat.reads as f64 / global.matched as f64 * 100.0
        };
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}",
            tsv_field(&primer.name),
            primer.forward,
            primer.reverse,
            stat.reads,
            pct,
            stat.fwd,
            stat.rev,
            stat.rescued,
            stat.mean_len(),
            stat.min_len(),
            stat.max_len(),
            tsv_field(&format!("{}.fastq", safe_names[idx])),
        )?;
    }
    writeln!(
        out,
        "TOTAL\t-\t-\t{}\t{:.3}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t-",
        global.matched,
        if global.matched > 0 { 100.0 } else { 0.0 },
        global.fwd,
        global.rev,
        global.rescued,
        global.mean_inner_len(),
        global.min_inner_len(),
        global.max_inner_len(),
    )?;
    out.flush()?;
    Ok(())
}

fn write_histogram_tsv(path: &Path, global: &GlobalStats) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("cannot create histogram table {}", path.display()))?;
    let mut out = BufWriter::new(file);
    writeln!(out, "inner_len\tcount")?;
    if global.inner_len_hist.is_empty() {
        return Ok(());
    }
    let overflow = global.inner_len_hist.len() - 1;
    for (bucket, &count) in global.inner_len_hist.iter().enumerate() {
        if bucket == overflow {
            writeln!(out, ">{}\t{}", overflow - 1, count)?;
        } else {
            writeln!(out, "{bucket}\t{count}")?;
        }
    }
    out.flush()?;
    Ok(())
}

fn write_inner_length_hist_by_pair_tsv(
    path: &Path,
    primers: &[Primer],
    files: &[FileStat],
) -> Result<()> {
    let file = File::create(path).with_context(|| {
        format!(
            "cannot create per-file/per-primer histogram table {}",
            path.display()
        )
    })?;
    let mut out = BufWriter::new(file);
    writeln!(out, "file\tprimer\tinner_len\tcount")?;
    let primer_names: Vec<String> = primers.iter().map(|primer| primer.name.clone()).collect();
    let safe_names = naming::safe_primer_names(&primer_names);
    for stat in files {
        if stat.error.is_some() {
            continue;
        }
        let overflow = stat
            .primer_inner_hist
            .first()
            .map_or(0, |hist| hist.len() - 1);
        for (idx, hist) in stat.primer_inner_hist.iter().enumerate() {
            for (bucket, &count) in hist.iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let len = if bucket == overflow {
                    format!(">{}", overflow - 1)
                } else {
                    bucket.to_string()
                };
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}",
                    tsv_field(&stat.label),
                    tsv_field(&safe_names[idx]),
                    len,
                    count
                )?;
            }
        }
    }
    out.flush()?;
    Ok(())
}

/// Writes the fragments-per-read distribution: one row per fragment count,
/// one column per input file plus a TOTAL column.
fn write_frag_count_hist_tsv(path: &Path, files: &[FileStat], global: &GlobalStats) -> Result<()> {
    let file = File::create(path).with_context(|| {
        format!(
            "cannot create fragments-per-read histogram {}",
            path.display()
        )
    })?;
    let mut out = BufWriter::new(file);
    write!(out, "fragments_per_read")?;
    for stat in files {
        write!(out, "	{}", tsv_field(&stat.label))?;
    }
    writeln!(out, "	TOTAL")?;
    for bucket in 1..=FRAG_COUNT_HIST_MAX {
        write!(out, "{}", frag_count_label(bucket))?;
        for stat in files {
            write!(out, "	{}", stat.frag_count_hist[bucket])?;
        }
        writeln!(out, "	{}", global.frag_count_hist[bucket])?;
    }
    out.flush()?;
    Ok(())
}

fn write_read_q_histogram_tsv(path: &Path, global: &GlobalStats) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("cannot create read-Q histogram {}", path.display()))?;
    let mut out = BufWriter::new(file);
    writeln!(out, "read_q	count")?;
    if global.read_q_hist.is_empty() {
        return Ok(());
    }
    let overflow = global.read_q_hist.len() - 1;
    for (bucket, &count) in global.read_q_hist.iter().enumerate() {
        if bucket == overflow {
            writeln!(out, ">{}	{}", overflow - 1, count)?;
        } else {
            writeln!(out, "{bucket}	{count}")?;
        }
    }
    out.flush()?;
    Ok(())
}

fn write_report_txt(
    path: &Path,
    config: &Config,
    primers: &[Primer],
    files: &[FileStat],
    global: &GlobalStats,
    merge: Option<&MergeSummary>,
    timestamp: &str,
) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("cannot create text report {}", path.display()))?;
    let mut out = BufWriter::new(file);
    let line = "=".repeat(88);

    writeln!(out, "{line}")?;
    writeln!(out, " Amplicut primer-cutting report")?;
    writeln!(out, "{line}")?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Tool version",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(out, "  {:<24}: {timestamp}", "Generated at")?;
    writeln!(
        out,
        "  {:<24}: {:.2} s (read {:.2} s / compute {:.2} s / write {:.2} s, per-file cumulative)",
        "Elapsed", global.wall_secs, global.read_secs, global.compute_secs, global.write_secs
    )?;
    writeln!(
        out,
        "  {:<24}: {} reads/s",
        "Throughput",
        commas(global.throughput().round() as u64)
    )?;
    writeln!(out)?;

    writeln!(out, "[Parameters]")?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Primer file",
        config.primer_file.display()
    )?;
    writeln!(out, "  {:<24}: {}", "Primer pairs", primers.len())?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Orientation",
        if config.normalize_orientation {
            "normalize to F->R"
        } else {
            "keep read orientation"
        }
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Output mode",
        if config.trim_primer {
            "insert only (primers trimmed)"
        } else {
            "with primers (F + insert + rc(R))"
        }
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Min read Q",
        if config.min_read_q > 0.0 {
            format!("Q{} (filter reads below)", config.min_read_q)
        } else {
            "disabled".to_string()
        }
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Approximate rescue",
        if config.max_edits == 0 {
            "disabled (exact only)".to_string()
        } else {
            format!("up to {} edits per primer end", config.max_edits)
        }
    )?;
    writeln!(
        out,
        "  {:<24}: {}..={} bp",
        "Product span", config.min_span, config.max_span
    )?;
    writeln!(
        out,
        "  {:<24}: {} bp",
        "Min insert length", config.min_inner_len
    )?;
    writeln!(out, "  {:<24}: {}", "Seed length", config.seed_len)?;
    writeln!(out, "  {:<24}: {}", "Workers", config.workers)?;
    writeln!(out, "  {:<24}: {}", "Batch size", config.batch_size)?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Max reads per file",
        config
            .max_reads
            .map(commas)
            .unwrap_or_else(|| "unlimited".to_string())
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Recursive",
        if config.recursive { "yes" } else { "no" }
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Merge view",
        if config.merge_by_primer { "yes" } else { "no" }
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Unmatched output",
        if config.keep_unmatched {
            "written unchanged"
        } else {
            "dropped"
        }
    )?;
    writeln!(out)?;

    writeln!(out, "[Input]")?;
    writeln!(
        out,
        "  {:<24}: {}",
        "FASTQ files",
        commas(global.files as u64)
    )?;
    writeln!(out, "  {:<24}: {}", "Total reads", commas(global.reads))?;
    writeln!(
        out,
        "  {:<24}: {}",
        "QC filtered",
        commas(global.qc_filtered)
    )?;
    writeln!(out, "  {:<24}: {}", "QC passed", commas(global.qc_passed()))?;
    writeln!(
        out,
        "  {:<24}: {:.2}%",
        "QC pass rate",
        global.qc_pass_rate() * 100.0
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Total bases",
        commas(global.input_bases)
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Malformed records",
        commas(global.malformed)
    )?;
    writeln!(out)?;

    writeln!(out, "[Read quality]")?;
    writeln!(
        out,
        "  {:<24}: mean(base error probability) -> Phred",
        "Metric"
    )?;
    writeln!(
        out,
        "  {:<24}: mean {:.2} / median {} / min {:.2} / max {:.2}",
        "Read Q",
        global.mean_read_q(),
        global
            .median_read_q()
            .map(|value| if value as usize > READ_Q_HIST_MAX {
                format!(">{READ_Q_HIST_MAX}")
            } else {
                value.to_string()
            })
            .unwrap_or_else(|| "-".to_string()),
        global.min_read_q(),
        global.max_read_q()
    )?;
    writeln!(out, "  {:<24}: amplicut_read_q_hist.tsv", "Distribution")?;
    writeln!(out)?;

    writeln!(out, "[Cutting results]")?;
    writeln!(
        out,
        "  {:<24}: {} ({:.2}%)",
        "Matched (QC-passed)",
        commas(global.matched),
        global.matched_rate() * 100.0
    )?;
    writeln!(
        out,
        "    {:<22}: {}",
        "Exact",
        commas(global.matched - global.matched_rescued)
    )?;
    writeln!(
        out,
        "    {:<22}: {} ({:.2}% of matched)",
        "Rescued",
        commas(global.matched_rescued),
        global.rescue_rate() * 100.0
    )?;
    writeln!(
        out,
        "  {:<24}: {} ({:.2}%)",
        "Unmatched (QC-passed)",
        commas(global.unmatched),
        if global.qc_passed() == 0 {
            0.0
        } else {
            global.unmatched as f64 / global.qc_passed() as f64 * 100.0
        }
    )?;
    for reason in UnmatchedReason::ALL {
        writeln!(
            out,
            "    {:<22}: {}",
            reason.label(),
            commas(global.reason(reason))
        )?;
    }
    writeln!(
        out,
        "    {:<22}: {}",
        "Rescued but failed",
        commas(global.rescued - global.matched_rescued)
    )?;
    writeln!(
        out,
        "  {:<24}: fwd {} / rev {}",
        "Orientation",
        commas(global.fwd),
        commas(global.rev)
    )?;
    writeln!(
        out,
        "  {:<24}: {}",
        "Multi-pair reads",
        commas(global.multi_pair)
    )?;
    writeln!(
        out,
        "  {:<24}: {} total / {} multi-fragment reads / {} failed extra cuts",
        "Fragments",
        commas(global.fragments),
        commas(global.multi_frag_reads),
        commas(global.frag_failures)
    )?;
    writeln!(
        out,
        "  {:<24}: exact {} / partial {} / approx {}",
        "Boundary anchors",
        commas(global.anchor_exact),
        commas(global.anchor_partial),
        commas(global.anchor_approx)
    )?;
    writeln!(
        out,
        "  {:<24}: mean {:.2} / median {} / mode {} / min {} / max {}",
        "Insert length",
        global.mean_inner_len(),
        global
            .median_inner_len()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "-".to_string()),
        global
            .mode_inner_len()
            .map(|(value, _)| value.to_string())
            .unwrap_or_else(|| "-".to_string()),
        global.min_inner_len(),
        global.max_inner_len()
    )?;
    writeln!(
        out,
        "  {:<24}: {} fastq files, {:.2} MB",
        "Output",
        commas(global.output_files as u64),
        global.output_bytes as f64 / 1_000_000.0
    )?;
    writeln!(out)?;

    writeln!(out, "[Per primer]")?;
    writeln!(
        out,
        "{:<24} {:>10} {:>8} {:>8} {:>8} {:>9} {:>10} {:>6} {:>6}",
        "primer", "reads", "pct", "fwd", "rev", "rescued", "mean_inner", "min", "max"
    )?;
    let primer_limit = if primers.len() <= 80 {
        primers.len()
    } else {
        40
    };
    let mut primer_order: Vec<usize> = (0..primers.len()).collect();
    primer_order.sort_by_key(|&idx| std::cmp::Reverse(global.primers[idx].reads));
    primer_order.truncate(primer_limit);
    for idx in primer_order {
        let primer = &primers[idx];
        let stat = &global.primers[idx];
        let pct = if global.matched == 0 {
            0.0
        } else {
            stat.reads as f64 / global.matched as f64 * 100.0
        };
        writeln!(
            out,
            "{:<24} {:>10} {:>7.2}% {:>8} {:>8} {:>9} {:>10.2} {:>6} {:>6}",
            truncate(&primer.name, 24),
            commas(stat.reads),
            pct,
            commas(stat.fwd),
            commas(stat.rev),
            commas(stat.rescued),
            stat.mean_len(),
            stat.min_len(),
            stat.max_len()
        )?;
    }
    if primers.len() > primer_limit {
        writeln!(
            out,
            "  ... remaining {} primers: see amplicut_primers.tsv",
            primers.len() - primer_limit
        )?;
    }
    writeln!(out)?;

    writeln!(out, "[Per file]")?;
    writeln!(
        out,
        "{:<24} {:>10} {:>8} {:>10} {:>9} {:>8} {:>8} {:>6} {:>6} {:>8} {:>10}",
        "label",
        "reads",
        "qc_filt",
        "matched",
        "unmatched",
        "rescued",
        "fwd",
        "rev",
        "mean_inner",
        "mean_q",
        "elapsed_s"
    )?;
    let file_limit = if files.len() <= 60 { files.len() } else { 30 };
    let mut file_order: Vec<&FileStat> = files.iter().collect();
    file_order.sort_by_key(|stat| std::cmp::Reverse(stat.reads));
    file_order.truncate(file_limit);
    for stat in file_order {
        writeln!(
            out,
            "{:<24} {:>10} {:>8} {:>10} {:>9} {:>8} {:>8} {:>6} {:>6} {:>8.2} {:>10.2}",
            truncate(&stat.label, 24),
            commas(stat.reads),
            commas(stat.qc_filtered),
            commas(stat.matched),
            commas(stat.unmatched),
            commas(stat.rescued),
            commas(stat.fwd),
            commas(stat.rev),
            stat.mean_inner_len(),
            stat.mean_read_q(),
            stat.elapsed_secs
        )?;
    }
    if files.len() > file_limit {
        writeln!(
            out,
            "  ... remaining {} files: see amplicut_summary.tsv",
            files.len() - file_limit
        )?;
    }
    writeln!(out)?;

    let failed: Vec<&FileStat> = files.iter().filter(|stat| stat.error.is_some()).collect();
    writeln!(out, "[Errors]")?;
    if failed.is_empty() {
        writeln!(out, "  None")?;
    } else {
        writeln!(out, "  Failed files: {}", failed.len())?;
        for stat in failed {
            writeln!(
                out,
                "  - {}: {}",
                stat.path.display(),
                stat.error.as_deref().unwrap_or("unknown error")
            )?;
        }
    }
    writeln!(out)?;

    if let Some(merge) = merge {
        writeln!(out, "[Merged view]")?;
        writeln!(
            out,
            "  by_primer/: {} fastq files, {:.2} MB",
            commas(merge.files as u64),
            merge.bytes as f64 / 1_000_000.0
        )?;
        writeln!(out)?;
    }

    writeln!(out, "[Output files]")?;
    writeln!(out, "  Summary table    : amplicut_summary.tsv")?;
    writeln!(out, "  Primer table     : amplicut_primers.tsv")?;
    writeln!(out, "  Length histogram : amplicut_inner_length_hist.tsv")?;
    writeln!(
        out,
        "  Length histogram (per file/primer): amplicut_inner_length_hist_by_file_primer.tsv"
    )?;
    writeln!(out, "  Read Q histogram : amplicut_read_q_hist.tsv")?;
    writeln!(out, "  Fragments histogram: amplicut_frag_count_hist.tsv")?;
    writeln!(out, "  Text report      : amplicut_report.txt")?;
    writeln!(out, "  Run manifest     : amplicut_run.json")?;
    writeln!(out, "{line}")?;
    out.flush()?;
    Ok(())
}

fn write_manifest_json(
    path: &Path,
    config: &Config,
    primers: &[Primer],
    files: &[FileStat],
    global: &GlobalStats,
    merge: Option<&MergeSummary>,
    timestamp: &str,
) -> Result<()> {
    let primer_values: Vec<Value> = primers
        .iter()
        .enumerate()
        .map(|(idx, primer)| {
            let stat = &global.primers[idx];
            json!({
                "name": primer.name,
                "forward": primer.forward,
                "reverse": primer.reverse,
                "reads": stat.reads,
                "fwd": stat.fwd,
                "rev": stat.rev,
                "rescued": stat.rescued,
                "mean_inner_len": stat.mean_len(),
                "min_inner_len": stat.min_len(),
                "max_inner_len": stat.max_len(),
            })
        })
        .collect();
    let file_values: Vec<Value> = files
        .iter()
        .map(|stat| {
            json!({
                "label": stat.label,
                "source": stat.path.display().to_string(),
                "reads": stat.reads,
                "input_bases": stat.input_bases,
                "qc_filtered": stat.qc_filtered,
                "qc_passed": stat.qc_passed(),
                "mean_read_q": stat.mean_read_q(),
                "matched": stat.matched,
                "unmatched": stat.unmatched,
                "rescued": stat.rescued,
                "multi_pair": stat.multi_pair,
                "fragments": stat.fragments,
                "multi_frag_reads": stat.multi_frag_reads,
                "frag_failures": stat.frag_failures,
                "fwd": stat.fwd,
                "rev": stat.rev,
                "malformed": stat.malformed,
                "mean_inner_len": stat.mean_inner_len(),
                "output_files": stat.output_files,
                "output_bytes": stat.output_bytes,
                "read_secs": stat.read_secs,
                "compute_secs": stat.compute_secs,
                "write_secs": stat.write_secs,
                "elapsed_secs": stat.elapsed_secs,
                "status": if stat.error.is_some() { "error" } else { "ok" },
                "error": stat.error,
            })
        })
        .collect();
    let value = json!({
        "tool": "amplicut",
        "version": env!("CARGO_PKG_VERSION"),
        "generated_at_utc": timestamp,
        "elapsed_secs": global.wall_secs,
        "parameters": {
            "primer_file": config.primer_file.display().to_string(),
            "out_dir": config.out_dir.display().to_string(),
            "normalize_orientation": config.normalize_orientation,
            "trim_primer": config.trim_primer,
            "min_read_q": config.min_read_q,
            "max_edits": config.max_edits,
            "min_inner_len": config.min_inner_len,
            "min_span": config.min_span,
            "max_span": config.max_span,
            "seed_len": config.seed_len,
            "workers": config.workers,
            "batch_size": config.batch_size,
            "recursive": config.recursive,
            "merge_by_primer": config.merge_by_primer,
            "split_multi": config.split_multi,
            "keep_unmatched": config.keep_unmatched,
            "max_reads": config.max_reads,
        },
        "totals": {
            "files": global.files,
            "failed_files": global.failed_files,
            "reads": global.reads,
            "input_bases": global.input_bases,
            "qc_filtered": global.qc_filtered,
            "qc_passed": global.qc_passed(),
            "qc_pass_rate": global.qc_pass_rate(),
            "read_q_mean": global.mean_read_q(),
            "read_q_median": global.median_read_q(),
            "read_q_min": global.min_read_q(),
            "read_q_max": global.max_read_q(),
            "matched": global.matched,
            "unmatched": global.unmatched,
            "matched_rate": global.matched_rate(),
            "rescued": global.rescued,
            "matched_rescued": global.matched_rescued,
            "multi_pair": global.multi_pair,
            "fragments": global.fragments,
            "multi_frag_reads": global.multi_frag_reads,
            "frag_failures": global.frag_failures,
            "fwd": global.fwd,
            "rev": global.rev,
            "malformed": global.malformed,
            "unmatched_reasons": {
                "no_primer_hits": global.reasons[UnmatchedReason::NoPrimerHits.index()],
                "no_valid_pair": global.reasons[UnmatchedReason::NoValidPair.index()],
                "boundary_anomaly": global.reasons[UnmatchedReason::BoundaryAnomaly.index()],
                "inner_too_short": global.reasons[UnmatchedReason::InnerTooShort.index()],
            },
            "anchor_exact": global.anchor_exact,
            "anchor_partial": global.anchor_partial,
            "anchor_approx": global.anchor_approx,
            "inner_len_mean": global.mean_inner_len(),
            "inner_len_median": global.median_inner_len(),
            "inner_len_min": global.min_inner_len(),
            "inner_len_max": global.max_inner_len(),
            "output_files": global.output_files,
            "output_bytes": global.output_bytes,
            "read_secs": global.read_secs,
            "compute_secs": global.compute_secs,
            "write_secs": global.write_secs,
            "throughput_reads_per_sec": global.throughput(),
        },
        "merge": match merge {
            Some(merge) => json!({"files": merge.files, "bytes": merge.bytes}),
            None => Value::Null,
        },
        "primers": primer_values,
        "files": file_values,
    });

    let file = File::create(path)
        .with_context(|| format!("cannot create JSON manifest {}", path.display()))?;
    serde_json::to_writer_pretty(&file, &value)
        .with_context(|| format!("cannot write JSON manifest {}", path.display()))?;
    let mut file = file;
    file.write_all(b"\n")?;
    file.flush()?;
    Ok(())
}

fn tsv_field(value: &str) -> String {
    value.replace(['\t', '\n', '\r'], " ")
}

fn truncate(value: &str, width: usize) -> String {
    if value.chars().count() <= width {
        return value.to_string();
    }
    let mut out: String = value.chars().take(width.saturating_sub(1)).collect();
    out.push('…');
    out
}

fn commas(value: u64) -> String {
    let digits = value.to_string();
    let len = digits.len();
    let mut out = String::with_capacity(len + len / 3);
    for (idx, ch) in digits.chars().enumerate() {
        if idx > 0 && (len - idx) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn utc_timestamp() -> String {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs() as i64)
        .unwrap_or(0);
    format_utc(seconds)
}

fn format_utc(seconds: i64) -> String {
    let days = seconds.div_euclid(86_400);
    let seconds_of_day = seconds.rem_euclid(86_400);
    let (year, month, day) = civil_from_days(days);
    let hour = seconds_of_day / 3_600;
    let minute = (seconds_of_day % 3_600) / 60;
    let second = seconds_of_day % 60;
    format!("{year:04}-{month:02}-{day:02} {hour:02}:{minute:02}:{second:02} UTC")
}

fn civil_from_days(days: i64) -> (i64, i64, i64) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let day_of_era = z - era * 146_097;
    let year_of_era =
        (day_of_era - day_of_era / 1_460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let year = year_of_era + era * 400;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let month_prime = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * month_prime + 2) / 5 + 1;
    let month = month_prime + if month_prime < 10 { 3 } else { -9 };
    let year = year + i64::from(month <= 2);
    (year, month, day)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn commas_group_digits() {
        assert_eq!(commas(0), "0");
        assert_eq!(commas(999), "999");
        assert_eq!(commas(1_000), "1,000");
        assert_eq!(commas(12_345_678), "12,345,678");
    }

    #[test]
    fn utc_format_matches_known_epochs() {
        assert_eq!(format_utc(0), "1970-01-01 00:00:00 UTC");
        assert_eq!(format_utc(1_700_000_000), "2023-11-14 22:13:20 UTC");
    }

    #[test]
    fn tsv_fields_do_not_contain_tabs_or_newlines() {
        assert_eq!(tsv_field("a\tb\nc"), "a b c");
    }
}
