use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc;
use std::time::{Duration, Instant};

use anyhow::{Result, bail};
use indicatif::ProgressBar;

use crate::config::{self, Config};
use crate::cutter::{CutParams, Cutter, Outcome, max_fragments};
use crate::discover::{self, InputFile};
use crate::fastq::{FastqReader, FastqRecord, ReadOutcome};
use crate::merge;
use crate::output::FileOutputs;
use crate::primers::{self, Primer};
use crate::progress::ProgressReporter;
use crate::qc;
use crate::report;
use crate::stats::{FileStat, GlobalStats};

/// High-level outcome of one run.
#[derive(Debug)]
pub struct RunSummary {
    pub files: usize,
    pub failed_files: usize,
    pub reads: u64,
    pub matched: u64,
    pub unmatched: u64,
    pub qc_filtered: u64,
    pub elapsed: Duration,
}

/// Runs the three stages: discover/read, compute, and write.
pub fn run(config: &Config) -> Result<RunSummary> {
    config.validate()?;
    let started = Instant::now();
    tracing::info!(
        "amplicut {} starting ({})",
        env!("CARGO_PKG_VERSION"),
        if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        }
    );
    tracing::info!("parameters: {}", config::describe(config));

    let primers = primers::load_primers(&config.primer_file)?;
    tracing::info!(
        "primers: {} pairs, mean lengths fwd={:.1} bp rev={:.1} bp",
        primers.len(),
        mean_len(&primers, |primer| primer.forward_len()),
        mean_len(&primers, |primer| primer.reverse_len()),
    );
    for primer in &primers {
        tracing::debug!(
            "primer {}: F={} ({} bp), R={} ({} bp)",
            primer.name,
            primer.forward,
            primer.forward_len(),
            primer.reverse,
            primer.reverse_len()
        );
    }

    let inputs = discover::discover_inputs(&config.inputs, config.recursive)?;
    tracing::info!("inputs: {} FASTQ file(s)", inputs.len());
    for input in &inputs {
        tracing::debug!("input: {} -> {}", input.path.display(), input.label);
    }
    config::prepare_out_dir(&config.out_dir, config.force)?;

    let progress = ProgressReporter::new(config.progress, inputs.len());
    let files = process_all(config, &primers, &inputs, &progress)?;
    let total_reads: u64 = files.iter().map(|stat| stat.reads).sum();
    progress.finish(total_reads);

    let merge_summary = if config.merge_by_primer {
        let names: Vec<String> = primers.iter().map(|primer| primer.name.clone()).collect();
        Some(merge::merge_by_primer(
            &config.out_dir,
            &files,
            &names,
            config.keep_unmatched,
        )?)
    } else {
        None
    };

    let wall_secs = started.elapsed().as_secs_f64();
    let global = GlobalStats::build(&files, primers.len(), config.max_span, wall_secs);
    warn_unused_primers(&primers, &global);
    let report = report::write_all(
        &config.out_dir,
        config,
        &primers,
        &files,
        &global,
        merge_summary.as_ref(),
    )?;

    tracing::info!("text report: {}", report.report_txt.display());
    tracing::info!("summary table: {}", report.summary_tsv.display());

    Ok(RunSummary {
        files: global.files,
        failed_files: global.failed_files,
        reads: global.reads,
        matched: global.matched,
        unmatched: global.unmatched,
        qc_filtered: global.qc_filtered,
        elapsed: started.elapsed(),
    })
}

fn mean_len(primers: &[Primer], len: impl Fn(&Primer) -> usize) -> f64 {
    if primers.is_empty() {
        return 0.0;
    }
    let total: usize = primers.iter().map(len).sum();
    total as f64 / primers.len() as f64
}

fn warn_unused_primers(primers: &[Primer], global: &GlobalStats) {
    let unused: Vec<&str> = primers
        .iter()
        .enumerate()
        .filter(|(idx, _)| global.primers[*idx].reads == 0)
        .map(|(_, primer)| primer.name.as_str())
        .collect();
    if unused.is_empty() {
        return;
    }
    let preview: Vec<&str> = unused.iter().take(20).copied().collect();
    tracing::warn!(
        "{} primer(s) had no reads: {}{}",
        unused.len(),
        preview.join(", "),
        if unused.len() > preview.len() {
            ", ..."
        } else {
            ""
        }
    );
}

fn process_all(
    config: &Config,
    primers: &[Primer],
    inputs: &[InputFile],
    progress: &ProgressReporter,
) -> Result<Vec<FileStat>> {
    let workers = config.workers.min(inputs.len()).max(1);
    tracing::info!("compute: {workers} worker(s) over {} file(s)", inputs.len());
    let next = AtomicUsize::new(0);
    let total_reads = AtomicU64::new(0);
    let (sender, receiver) = mpsc::channel::<(usize, FileStat)>();
    let mut results: Vec<Option<FileStat>> = (0..inputs.len()).map(|_| None).collect();

    std::thread::scope(|scope| {
        for worker in 0..workers {
            let sender = sender.clone();
            let next = &next;
            let total_reads = &total_reads;
            let name = format!("w{}", worker + 1);
            std::thread::Builder::new()
                .name(name)
                .spawn_scoped(scope, move || {
                    loop {
                        let idx = next.fetch_add(1, Ordering::Relaxed);
                        if idx >= inputs.len() {
                            break;
                        }
                        let stat =
                            process_file(&inputs[idx], config, primers, progress, total_reads);
                        if sender.send((idx, stat)).is_err() {
                            break;
                        }
                    }
                })
                .expect("failed to spawn worker thread");
        }
        drop(sender);
        for (idx, stat) in receiver {
            results[idx] = Some(stat);
        }
    });

    let mut files = Vec::with_capacity(inputs.len());
    for (idx, stat) in results.into_iter().enumerate() {
        match stat {
            Some(stat) => files.push(stat),
            None => bail!("worker did not return a result for input #{idx}"),
        }
    }
    Ok(files)
}

fn process_file(
    input: &InputFile,
    config: &Config,
    primers: &[Primer],
    progress: &ProgressReporter,
    total_reads: &AtomicU64,
) -> FileStat {
    let started = Instant::now();
    let mut stat = FileStat::new(
        input.path.clone(),
        input.label.clone(),
        primers.len(),
        config.max_span,
    );
    let bar = progress.worker_bar(&input.label);
    tracing::info!("read {} -> label '{}'", input.path.display(), input.label);

    if let Err(err) = process_file_inner(input, config, primers, &mut stat, bar.as_ref()) {
        stat.error = Some(format!("{err:#}"));
        tracing::error!(
            "{}: {}",
            input.path.display(),
            stat.error.as_deref().unwrap_or("unknown error")
        );
    }

    if let Some(bar) = bar {
        progress.finish_bar(&bar);
    }
    stat.elapsed_secs = started.elapsed().as_secs_f64();
    let completed_reads = total_reads.fetch_add(stat.reads, Ordering::Relaxed) + stat.reads;
    progress.inc_file(completed_reads);

    if stat.error.is_none() {
        tracing::info!(
            "done '{}': {} reads, {} matched ({:.2}%), {} unmatched, {} rescued, {:.0} reads/s, \
             {:.2}s",
            input.label,
            stat.reads,
            stat.matched,
            stat.matched_rate() * 100.0,
            stat.unmatched,
            stat.rescued,
            if stat.elapsed_secs > 0.0 {
                stat.reads as f64 / stat.elapsed_secs
            } else {
                0.0
            },
            stat.elapsed_secs
        );
    }
    stat
}

fn process_file_inner(
    input: &InputFile,
    config: &Config,
    primers: &[Primer],
    stat: &mut FileStat,
    bar: Option<&ProgressBar>,
) -> Result<()> {
    let mut reader = FastqReader::open(&input.path)?;
    let primer_names: Vec<String> = primers.iter().map(|primer| primer.name.clone()).collect();
    let mut outputs = FileOutputs::new(
        &config.out_dir,
        &input.label,
        &primer_names,
        config.keep_unmatched,
    )?;
    let params = CutParams {
        min_span: config.min_span,
        max_span: config.max_span,
        min_inner_len: config.min_inner_len,
        max_edits: config.max_edits,
        trim_primer: config.trim_primer,
        normalize_orientation: config.normalize_orientation,
        seed_len: config.seed_len,
        split_multi: config.split_multi,
    };
    let mut cutter = Cutter::new(primers, params)?;
    let mut batch: Vec<FastqRecord> = Vec::with_capacity(config.batch_size);
    let mut outcomes: Vec<Option<Outcome>> = Vec::with_capacity(config.batch_size);
    let mut malformed_logged = 0_usize;
    let mut malformed_streak = 0_u64;
    let mut frag_fail_logged = 0_usize;
    let mut truncated_logged = 0_usize;
    let mut truncated_reads = 0_usize;

    loop {
        let read_start = Instant::now();
        batch.clear();
        while batch.len() < config.batch_size {
            if config.max_reads.is_some_and(|max| stat.reads >= max) {
                stat.limited = true;
                break;
            }
            let mut record = FastqRecord::default();
            match reader.next_record(&mut record)? {
                ReadOutcome::Eof => break,
                ReadOutcome::Malformed { line, reason } => {
                    stat.malformed += 1;
                    malformed_streak += 1;
                    if malformed_logged < 5 {
                        tracing::warn!(
                            "{}:{} malformed FASTQ record: {}",
                            input.path.display(),
                            line,
                            reason
                        );
                        malformed_logged += 1;
                    }
                    if malformed_streak >= 100 && stat.reads == 0 {
                        bail!(
                            "{} does not look like a valid FASTQ file",
                            input.path.display()
                        );
                    }
                    continue;
                }
                ReadOutcome::Record => {
                    malformed_streak = 0;
                    stat.reads += 1;
                    stat.input_bases += record.seq_len() as u64;
                    batch.push(record);
                }
            }
        }
        stat.read_secs += read_start.elapsed().as_secs_f64();
        if batch.is_empty() {
            break;
        }

        let compute_start = Instant::now();
        outcomes.clear();
        for record in &batch {
            let read_q = qc::read_quality(&record.qual);
            stat.record_read_q(read_q);
            if !qc::passes(read_q, config.min_read_q) {
                stat.record_qc_filtered();
                outcomes.push(None);
                continue;
            }
            outcomes.push(Some(cutter.classify(&record.seq)));
        }
        stat.compute_secs += compute_start.elapsed().as_secs_f64();

        let write_start = Instant::now();
        for (record, outcome) in batch.iter().zip(outcomes.iter()) {
            match outcome {
                None => {}
                Some(Outcome::Matched(matched)) => {
                    outputs.write_matched(record, matched, None)?;
                    stat.record_matched(matched.rescued, matched.multi_pair);
                    stat.record_fragment(matched);
                    stat.record_fragmented(1);
                }
                Some(Outcome::Multi(multi)) => {
                    if multi.fragments.len() == 1 {
                        outputs.write_matched(record, &multi.fragments[0], None)?;
                    } else {
                        for (index, matched) in multi.fragments.iter().enumerate() {
                            outputs.write_matched(record, matched, Some(index + 1))?;
                        }
                        if tracing::enabled!(tracing::Level::DEBUG) {
                            let fragments = multi
                                .fragments
                                .iter()
                                .enumerate()
                                .map(|(index, matched)| {
                                    format!(
                                        "{}/{}:{}-{}",
                                        index + 1,
                                        primers[matched.primer_idx].name,
                                        matched.output_start,
                                        matched.output_end
                                    )
                                })
                                .collect::<Vec<_>>()
                                .join(", ");
                            tracing::debug!(
                                "{}: read '{}' split into {} fragments: {}",
                                input.label,
                                String::from_utf8_lossy(&record.name),
                                multi.fragments.len(),
                                fragments
                            );
                        }
                    }
                    let read_rescued = multi.fragments.iter().any(|f| f.rescued);
                    stat.record_matched(read_rescued, multi.fragments[0].multi_pair);
                    for matched in &multi.fragments {
                        stat.record_fragment(matched);
                    }
                    stat.record_fragmented(multi.fragments.len());
                    if multi.failures > 0 {
                        stat.frag_failures += u64::from(multi.failures);
                        if frag_fail_logged < 5 {
                            tracing::warn!(
                                "{}: read '{}' matched {} additional amplicon pair(s) that \
                                 could not be cut",
                                input.label,
                                String::from_utf8_lossy(&record.name),
                                multi.failures
                            );
                            frag_fail_logged += 1;
                        }
                    }
                    if multi.truncated {
                        truncated_reads += 1;
                        if truncated_logged < 3 {
                            tracing::warn!(
                                "{}: read '{}' hit the {}-attempt limit; remaining amplicons \
                                 were not extracted",
                                input.label,
                                String::from_utf8_lossy(&record.name),
                                max_fragments()
                            );
                            truncated_logged += 1;
                        }
                    }
                }
                Some(Outcome::Unmatched(unmatched)) => {
                    outputs.write_unmatched(record)?;
                    stat.record_unmatched(unmatched);
                }
            }
        }
        stat.write_secs += write_start.elapsed().as_secs_f64();
        if let Some(bar) = bar {
            bar.inc(batch.len() as u64);
        }
    }

    if stat.reads == 0 && stat.malformed > 0 {
        bail!(
            "{} contains no valid FASTQ records ({} malformed)",
            input.path.display(),
            stat.malformed
        );
    }

    let summary = outputs.finish()?;
    stat.output_files = summary.files_created;
    stat.output_bytes = summary.bytes_written;

    if stat.malformed > malformed_logged as u64 {
        tracing::warn!(
            "{}: {} malformed FASTQ record(s) skipped in total",
            input.path.display(),
            stat.malformed
        );
    }
    if stat.frag_failures > frag_fail_logged as u64 {
        tracing::warn!(
            "{}: {} additional amplicon pair(s) found but not cut in total",
            input.label,
            stat.frag_failures
        );
    }
    if stat.multi_frag_reads > 0 {
        tracing::info!(
            "'{}': {} read(s) contained multiple amplicons ({} fragments extracted in this file)",
            input.label,
            stat.multi_frag_reads,
            stat.fragments
        );
    }
    if truncated_reads > truncated_logged {
        tracing::warn!(
            "{}: {} read(s) hit the {}-attempt limit in total",
            input.label,
            truncated_reads,
            max_fragments()
        );
    }
    if stat.reads == 0 && stat.error.is_none() {
        tracing::warn!("{}: no reads found", input.path.display());
    }
    if stat.limited {
        tracing::warn!(
            "{}: stopped after {} reads (--max-reads)",
            input.path.display(),
            stat.reads
        );
    }
    Ok(())
}
