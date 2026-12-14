use std::path::PathBuf;

use crate::cutter::{AnchorKind, Matched, Unmatched, UnmatchedReason};
use crate::matcher::Orient;

/// Number of mutually exclusive unmatched reasons.
pub const REASON_COUNT: usize = 4;
/// Largest inner length tracked exactly in histograms; longer values share the last bucket.
pub const HISTOGRAM_CAP: usize = 4000;
/// Largest read Q tracked exactly in histograms; higher values share the overflow bucket.
pub const READ_Q_HIST_MAX: usize = 60;
/// Largest per-read fragment count tracked exactly; higher counts share the overflow bucket.
pub const FRAG_COUNT_HIST_MAX: usize = 10;

/// Label for a fragments-per-read histogram bucket (1-based count).
pub fn frag_count_label(bucket: usize) -> String {
    if bucket >= FRAG_COUNT_HIST_MAX {
        format!(">={FRAG_COUNT_HIST_MAX}")
    } else {
        bucket.to_string()
    }
}

/// Accumulated counters for one input FASTQ.
#[derive(Debug, Clone)]
pub struct FileStat {
    pub path: PathBuf,
    pub label: String,
    pub reads: u64,
    pub input_bases: u64,
    pub qc_filtered: u64,
    pub read_q_sum: f64,
    pub read_q_min: f64,
    pub read_q_max: f64,
    pub read_q_hist: Vec<u64>,
    pub matched: u64,
    pub unmatched: u64,
    pub rescued: u64,
    pub matched_rescued: u64,
    pub multi_pair: u64,
    /// Total amplicon fragments extracted (equals `matched` without --split-multi).
    pub fragments: u64,
    /// Reads that yielded more than one fragment.
    pub multi_frag_reads: u64,
    /// Primer pairs found during splitting whose cut failed.
    pub frag_failures: u64,
    /// Fragments-per-read histogram; bucket `i` holds reads with `i` fragments,
    /// the last bucket holds reads with >= `FRAG_COUNT_HIST_MAX` fragments.
    pub frag_count_hist: Vec<u64>,
    pub fwd: u64,
    pub rev: u64,
    pub malformed: u64,
    pub primer_reads: Vec<u64>,
    pub primer_fwd: Vec<u64>,
    pub primer_rev: Vec<u64>,
    pub primer_rescued: Vec<u64>,
    pub primer_len_sum: Vec<u64>,
    pub primer_len_min: Vec<u32>,
    pub primer_len_max: Vec<u32>,
    pub inner_len_sum: u64,
    pub inner_len_min: u32,
    pub inner_len_max: u32,
    pub inner_len_hist: Vec<u64>,
    /// Per-primer inner-length histograms: `[primer_idx][bucket]`, same bucketing as
    /// `inner_len_hist`.
    pub primer_inner_hist: Vec<Vec<u64>>,
    pub reasons: [u64; REASON_COUNT],
    pub anchor_exact: u64,
    pub anchor_partial: u64,
    pub anchor_approx: u64,
    pub output_files: usize,
    pub output_bytes: u64,
    pub read_secs: f64,
    pub compute_secs: f64,
    pub write_secs: f64,
    pub elapsed_secs: f64,
    pub limited: bool,
    pub error: Option<String>,
}

impl FileStat {
    pub fn new(path: PathBuf, label: String, primer_count: usize, max_span: usize) -> Self {
        let hist_size = max_span.min(HISTOGRAM_CAP) + 2;
        Self {
            path,
            label,
            reads: 0,
            input_bases: 0,
            qc_filtered: 0,
            read_q_sum: 0.0,
            read_q_min: f64::MAX,
            read_q_max: 0.0,
            read_q_hist: vec![0; READ_Q_HIST_MAX + 2],
            matched: 0,
            unmatched: 0,
            rescued: 0,
            matched_rescued: 0,
            multi_pair: 0,
            fragments: 0,
            multi_frag_reads: 0,
            frag_failures: 0,
            frag_count_hist: vec![0; FRAG_COUNT_HIST_MAX + 1],
            fwd: 0,
            rev: 0,
            malformed: 0,
            primer_reads: vec![0; primer_count],
            primer_fwd: vec![0; primer_count],
            primer_rev: vec![0; primer_count],
            primer_rescued: vec![0; primer_count],
            primer_len_sum: vec![0; primer_count],
            primer_len_min: vec![u32::MAX; primer_count],
            primer_len_max: vec![0; primer_count],
            inner_len_sum: 0,
            inner_len_min: u32::MAX,
            inner_len_max: 0,
            inner_len_hist: vec![0; hist_size],
            primer_inner_hist: vec![vec![0; hist_size]; primer_count],
            reasons: [0; REASON_COUNT],
            anchor_exact: 0,
            anchor_partial: 0,
            anchor_approx: 0,
            output_files: 0,
            output_bytes: 0,
            read_secs: 0.0,
            compute_secs: 0.0,
            write_secs: 0.0,
            elapsed_secs: 0.0,
            limited: false,
            error: None,
        }
    }

    /// Read-level counters for one matched read (one call per read, even when
    /// the read was split into several fragments). `rescued` should reflect
    /// the whole read, e.g. `fragments.iter().any(|f| f.rescued)`.
    pub fn record_matched(&mut self, rescued: bool, multi_pair: bool) {
        self.matched += 1;
        self.rescued += u64::from(rescued);
        self.matched_rescued += u64::from(rescued);
        self.multi_pair += u64::from(multi_pair);
    }

    /// Fragment-level counters; called once per extracted fragment.
    pub fn record_fragment(&mut self, matched: &Matched) {
        self.fragments += 1;
        match matched.orient {
            Orient::Forward => self.fwd += 1,
            Orient::Reverse => self.rev += 1,
        }

        let idx = matched.primer_idx;
        self.primer_reads[idx] += 1;
        match matched.orient {
            Orient::Forward => self.primer_fwd[idx] += 1,
            Orient::Reverse => self.primer_rev[idx] += 1,
        }
        self.primer_rescued[idx] += u64::from(matched.rescued);
        self.primer_len_sum[idx] += matched.inner_len as u64;
        self.inner_len_sum += matched.inner_len as u64;
        let inner_len = matched.inner_len as u32;
        self.inner_len_min = self.inner_len_min.min(inner_len);
        self.inner_len_max = self.inner_len_max.max(inner_len);
        if self.primer_reads[idx] == 1 {
            self.primer_len_min[idx] = inner_len;
            self.primer_len_max[idx] = inner_len;
        } else {
            self.primer_len_min[idx] = self.primer_len_min[idx].min(inner_len);
            self.primer_len_max[idx] = self.primer_len_max[idx].max(inner_len);
        }

        let bucket = matched.inner_len.min(self.inner_len_hist.len() - 1);
        self.inner_len_hist[bucket] += 1;
        self.primer_inner_hist[idx][bucket] += 1;
        self.count_anchor(matched.anchor_left);
        self.count_anchor(matched.anchor_right);
    }

    /// Registers a read that was classified into `count` fragments.
    pub fn record_fragmented(&mut self, count: usize) {
        if count > 1 {
            self.multi_frag_reads += 1;
        }
        let bucket = count.min(FRAG_COUNT_HIST_MAX);
        self.frag_count_hist[bucket] += 1;
    }

    pub fn record_read_q(&mut self, read_q: f64) {
        self.read_q_sum += read_q;
        self.read_q_min = self.read_q_min.min(read_q);
        self.read_q_max = self.read_q_max.max(read_q);
        let bucket = if read_q >= (READ_Q_HIST_MAX + 1) as f64 {
            READ_Q_HIST_MAX + 1
        } else if read_q <= 0.0 {
            0
        } else {
            read_q.floor() as usize
        };
        self.read_q_hist[bucket] += 1;
    }

    pub fn record_qc_filtered(&mut self) {
        self.qc_filtered += 1;
    }

    pub fn qc_passed(&self) -> u64 {
        self.reads.saturating_sub(self.qc_filtered)
    }

    pub fn qc_pass_rate(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.qc_passed() as f64 / self.reads as f64
        }
    }

    pub fn mean_read_q(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.read_q_sum / self.reads as f64
        }
    }

    pub fn record_unmatched(&mut self, unmatched: &Unmatched) {
        self.unmatched += 1;
        self.rescued += u64::from(unmatched.rescued);
        self.multi_pair += u64::from(unmatched.multi_pair);
        self.reasons[unmatched.reason.index()] += 1;
    }

    fn count_anchor(&mut self, kind: AnchorKind) {
        match kind {
            AnchorKind::Exact => self.anchor_exact += 1,
            AnchorKind::Partial => self.anchor_partial += 1,
            AnchorKind::Approx => self.anchor_approx += 1,
        }
    }

    pub fn mean_inner_len(&self) -> f64 {
        if self.fragments == 0 {
            0.0
        } else {
            self.inner_len_sum as f64 / self.fragments as f64
        }
    }

    pub fn matched_rate(&self) -> f64 {
        if self.qc_passed() == 0 {
            0.0
        } else {
            self.matched as f64 / self.qc_passed() as f64
        }
    }
}

/// Aggregated counters for one primer across all files.
#[derive(Debug, Clone)]
pub struct PrimerStat {
    pub reads: u64,
    pub fwd: u64,
    pub rev: u64,
    pub rescued: u64,
    pub len_sum: u64,
    pub len_min: u32,
    pub len_max: u32,
}

impl PrimerStat {
    pub fn mean_len(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.len_sum as f64 / self.reads as f64
        }
    }

    pub fn min_len(&self) -> u32 {
        if self.reads == 0 { 0 } else { self.len_min }
    }

    pub fn max_len(&self) -> u32 {
        if self.reads == 0 { 0 } else { self.len_max }
    }
}

/// Whole-run aggregate used by the report writer.
#[derive(Debug, Clone)]
pub struct GlobalStats {
    pub files: usize,
    pub failed_files: usize,
    pub reads: u64,
    pub input_bases: u64,
    pub qc_filtered: u64,
    pub read_q_sum: f64,
    pub read_q_min: f64,
    pub read_q_max: f64,
    pub read_q_hist: Vec<u64>,
    pub matched: u64,
    pub unmatched: u64,
    pub rescued: u64,
    pub matched_rescued: u64,
    pub multi_pair: u64,
    pub fragments: u64,
    pub multi_frag_reads: u64,
    pub frag_failures: u64,
    pub frag_count_hist: Vec<u64>,
    pub fwd: u64,
    pub rev: u64,
    pub malformed: u64,
    pub reasons: [u64; REASON_COUNT],
    pub anchor_exact: u64,
    pub anchor_partial: u64,
    pub anchor_approx: u64,
    pub primers: Vec<PrimerStat>,
    pub inner_len_hist: Vec<u64>,
    pub inner_len_sum: u64,
    pub inner_len_min: u32,
    pub inner_len_max: u32,
    pub output_files: usize,
    pub output_bytes: u64,
    pub read_secs: f64,
    pub compute_secs: f64,
    pub write_secs: f64,
    pub wall_secs: f64,
}

impl GlobalStats {
    pub fn build(files: &[FileStat], primer_count: usize, max_span: usize, wall_secs: f64) -> Self {
        let mut stats = Self {
            files: files.len(),
            failed_files: 0,
            reads: 0,
            input_bases: 0,
            qc_filtered: 0,
            read_q_sum: 0.0,
            read_q_min: f64::MAX,
            read_q_max: 0.0,
            read_q_hist: vec![0; READ_Q_HIST_MAX + 2],
            matched: 0,
            unmatched: 0,
            rescued: 0,
            matched_rescued: 0,
            multi_pair: 0,
            fragments: 0,
            multi_frag_reads: 0,
            frag_failures: 0,
            frag_count_hist: vec![0; FRAG_COUNT_HIST_MAX + 1],
            fwd: 0,
            rev: 0,
            malformed: 0,
            reasons: [0; REASON_COUNT],
            anchor_exact: 0,
            anchor_partial: 0,
            anchor_approx: 0,
            primers: vec![
                PrimerStat {
                    reads: 0,
                    fwd: 0,
                    rev: 0,
                    rescued: 0,
                    len_sum: 0,
                    len_min: u32::MAX,
                    len_max: 0,
                };
                primer_count
            ],
            inner_len_hist: vec![0; max_span.min(HISTOGRAM_CAP) + 2],
            inner_len_sum: 0,
            inner_len_min: u32::MAX,
            inner_len_max: 0,
            output_files: 0,
            output_bytes: 0,
            read_secs: 0.0,
            compute_secs: 0.0,
            write_secs: 0.0,
            wall_secs,
        };

        for file in files {
            stats.failed_files += usize::from(file.error.is_some());
            stats.reads += file.reads;
            stats.input_bases += file.input_bases;
            stats.qc_filtered += file.qc_filtered;
            stats.read_q_sum += file.read_q_sum;
            if file.reads > 0 {
                stats.read_q_min = stats.read_q_min.min(file.read_q_min);
                stats.read_q_max = stats.read_q_max.max(file.read_q_max);
            }
            for (bucket, count) in file.read_q_hist.iter().enumerate() {
                if bucket < stats.read_q_hist.len() {
                    stats.read_q_hist[bucket] += count;
                }
            }
            stats.matched += file.matched;
            stats.unmatched += file.unmatched;
            stats.rescued += file.rescued;
            stats.matched_rescued += file.matched_rescued;
            stats.multi_pair += file.multi_pair;
            stats.fragments += file.fragments;
            stats.multi_frag_reads += file.multi_frag_reads;
            stats.frag_failures += file.frag_failures;
            for (bucket, count) in file.frag_count_hist.iter().enumerate() {
                if bucket < stats.frag_count_hist.len() {
                    stats.frag_count_hist[bucket] += count;
                }
            }
            stats.fwd += file.fwd;
            stats.rev += file.rev;
            stats.malformed += file.malformed;
            stats.output_files += file.output_files;
            stats.output_bytes += file.output_bytes;
            stats.inner_len_sum += file.inner_len_sum;
            if file.matched > 0 {
                stats.inner_len_min = stats.inner_len_min.min(file.inner_len_min);
                stats.inner_len_max = stats.inner_len_max.max(file.inner_len_max);
            }
            stats.read_secs += file.read_secs;
            stats.compute_secs += file.compute_secs;
            stats.write_secs += file.write_secs;
            stats.anchor_exact += file.anchor_exact;
            stats.anchor_partial += file.anchor_partial;
            stats.anchor_approx += file.anchor_approx;
            for (reason, count) in file.reasons.iter().enumerate() {
                stats.reasons[reason] += count;
            }
            for (bucket, count) in file.inner_len_hist.iter().enumerate() {
                if bucket < stats.inner_len_hist.len() {
                    stats.inner_len_hist[bucket] += count;
                }
            }
            for idx in 0..primer_count {
                let primer = &mut stats.primers[idx];
                primer.reads += file.primer_reads[idx];
                primer.fwd += file.primer_fwd[idx];
                primer.rev += file.primer_rev[idx];
                primer.rescued += file.primer_rescued[idx];
                primer.len_sum += file.primer_len_sum[idx];
                if file.primer_reads[idx] > 0 {
                    primer.len_min = primer.len_min.min(file.primer_len_min[idx]);
                    primer.len_max = primer.len_max.max(file.primer_len_max[idx]);
                }
            }
        }

        stats
    }

    pub fn qc_passed(&self) -> u64 {
        self.reads.saturating_sub(self.qc_filtered)
    }

    pub fn qc_pass_rate(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.qc_passed() as f64 / self.reads as f64
        }
    }

    pub fn mean_read_q(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.read_q_sum / self.reads as f64
        }
    }

    pub fn min_read_q(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.read_q_min
        }
    }

    pub fn max_read_q(&self) -> f64 {
        if self.reads == 0 {
            0.0
        } else {
            self.read_q_max
        }
    }

    pub fn median_read_q(&self) -> Option<u32> {
        let total: u64 = self.read_q_hist.iter().sum();
        if total == 0 {
            return None;
        }
        let target = total / 2;
        let mut cumulative = 0_u64;
        for (bucket, count) in self.read_q_hist.iter().enumerate() {
            cumulative += count;
            if cumulative > target {
                return u32::try_from(bucket).ok();
            }
        }
        None
    }

    pub fn matched_rate(&self) -> f64 {
        if self.qc_passed() == 0 {
            0.0
        } else {
            self.matched as f64 / self.qc_passed() as f64
        }
    }

    pub fn rescue_rate(&self) -> f64 {
        if self.matched == 0 {
            0.0
        } else {
            self.rescued as f64 / self.matched as f64
        }
    }

    pub fn mean_inner_len(&self) -> f64 {
        if self.fragments == 0 {
            0.0
        } else {
            self.inner_len_sum as f64 / self.fragments as f64
        }
    }

    pub fn min_inner_len(&self) -> u32 {
        if self.fragments == 0 {
            0
        } else {
            self.inner_len_min
        }
    }

    pub fn max_inner_len(&self) -> u32 {
        if self.fragments == 0 {
            0
        } else {
            self.inner_len_max
        }
    }

    /// Returns the exact median when it lands in a non-overflow bucket.
    pub fn median_inner_len(&self) -> Option<u32> {
        let total: u64 = self.inner_len_hist.iter().sum();
        if total == 0 {
            return None;
        }
        let target = total / 2;
        let mut cumulative = 0_u64;
        for (bucket, count) in self.inner_len_hist.iter().enumerate() {
            cumulative += count;
            if cumulative > target {
                return u32::try_from(bucket).ok();
            }
        }
        None
    }

    /// Returns the most frequent inner length and its count.
    pub fn mode_inner_len(&self) -> Option<(u32, u64)> {
        self.inner_len_hist
            .iter()
            .enumerate()
            .max_by_key(|(_, count)| *count)
            .filter(|(_, count)| **count > 0)
            .and_then(|(bucket, count)| u32::try_from(bucket).ok().map(|len| (len, *count)))
    }

    pub fn throughput(&self) -> f64 {
        if self.wall_secs <= 0.0 {
            0.0
        } else {
            self.reads as f64 / self.wall_secs
        }
    }

    pub fn reason(&self, reason: UnmatchedReason) -> u64 {
        self.reasons[reason.index()]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cutter::{Matched, Unmatched};

    fn matched(primer_idx: usize, orient: Orient, inner_len: usize) -> Matched {
        Matched {
            primer_idx,
            orient,
            output_start: 0,
            output_end: inner_len,
            reverse_output: false,
            inner_len,
            rescued: false,
            multi_pair: false,
            anchor_left: AnchorKind::Exact,
            anchor_right: AnchorKind::Exact,
        }
    }

    #[test]
    fn per_file_counters_add_up() {
        let mut file = FileStat::new(PathBuf::from("x.fastq"), "x".to_string(), 2, 800);
        file.reads = 3;
        file.input_bases = 300;
        for matched in [
            matched(0, Orient::Forward, 100),
            matched(1, Orient::Reverse, 200),
        ] {
            file.record_matched(matched.rescued, matched.multi_pair);
            file.record_fragment(&matched);
        }
        file.record_fragmented(1);
        file.record_unmatched(&Unmatched {
            reason: UnmatchedReason::NoPrimerHits,
            rescued: false,
            multi_pair: false,
        });
        assert_eq!(file.matched, 2);
        assert_eq!(file.unmatched, 1);
        assert_eq!(file.fragments, 2);
        assert_eq!(file.multi_frag_reads, 0);
        assert_eq!(file.fwd, 1);
        assert_eq!(file.rev, 1);
        assert_eq!(file.primer_reads, vec![1, 1]);
        assert_eq!(file.mean_inner_len(), 150.0);
        assert_eq!(file.inner_len_min, 100);
        assert_eq!(file.inner_len_max, 200);
    }

    #[test]
    fn fragmented_reads_are_counted_per_fragment() {
        let mut file = FileStat::new(PathBuf::from("x.fastq"), "x".to_string(), 2, 800);
        file.reads = 1;
        let first = matched(0, Orient::Forward, 100);
        let second = matched(1, Orient::Reverse, 200);
        file.record_matched(first.rescued || second.rescued, first.multi_pair);
        file.record_fragment(&first);
        file.record_fragment(&second);
        file.record_fragmented(2);
        file.frag_failures += 1;
        assert_eq!(file.matched, 1);
        assert_eq!(file.fragments, 2);
        assert_eq!(file.multi_frag_reads, 1);
        assert_eq!(file.frag_count_hist[2], 1);
        assert_eq!(file.frag_failures, 1);
        assert_eq!(file.primer_reads, vec![1, 1]);
    }

    #[test]
    fn global_stats_aggregate_files() {
        let mut file = FileStat::new(PathBuf::from("x.fastq"), "x".to_string(), 1, 800);
        file.reads = 2;
        for matched in [
            matched(0, Orient::Forward, 100),
            matched(0, Orient::Reverse, 200),
        ] {
            file.record_matched(matched.rescued, matched.multi_pair);
            file.record_fragment(&matched);
        }
        file.output_files = 1;
        let global = GlobalStats::build(&[file], 1, 800, 2.0);
        assert_eq!(global.reads, 2);
        assert_eq!(global.matched, 2);
        assert_eq!(global.primers[0].reads, 2);
        assert_eq!(global.primers[0].mean_len(), 150.0);
        assert_eq!(global.mean_inner_len(), 150.0);
        assert_eq!(global.median_inner_len(), Some(200));
        assert!((global.throughput() - 1.0).abs() < f64::EPSILON);
    }
}
