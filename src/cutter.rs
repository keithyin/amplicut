use std::cmp::Reverse;

use anyhow::{Result, bail};

use crate::dna;
use crate::fastq::FastqRecord;
pub use crate::matcher::Orient;
use crate::matcher::{Hit, HitSet, Matcher, Side};
use crate::primers::Primer;

const ANCHOR_WINDOW: usize = 6;
const PARTIAL_WINDOW: usize = 12;
const PARTIAL_MIN_RUN: usize = 10;
/// Safety cap on cut attempts per read (`fragments + failures`), and hence
/// also the maximum number of fragments extracted from one read
/// (--split-multi).
const MAX_FRAGMENTS: usize = 64;

/// Upper bound on fragments extracted from one read.
pub fn max_fragments() -> usize {
    MAX_FRAGMENTS
}

/// Tuning parameters for matching and cutting.
#[derive(Debug, Clone, Copy)]
pub struct CutParams {
    pub min_span: usize,
    pub max_span: usize,
    pub min_inner_len: usize,
    pub max_edits: u32,
    pub trim_primer: bool,
    pub normalize_orientation: bool,
    pub seed_len: usize,
    /// Extract every amplicon found in a read instead of only the best one.
    pub split_multi: bool,
}

/// Why a read could not be cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnmatchedReason {
    NoPrimerHits,
    NoValidPair,
    BoundaryAnomaly,
    InnerTooShort,
}

impl UnmatchedReason {
    pub const ALL: [UnmatchedReason; 4] = [
        UnmatchedReason::NoPrimerHits,
        UnmatchedReason::NoValidPair,
        UnmatchedReason::BoundaryAnomaly,
        UnmatchedReason::InnerTooShort,
    ];

    pub fn label(self) -> &'static str {
        match self {
            UnmatchedReason::NoPrimerHits => "no_primer_hits",
            UnmatchedReason::NoValidPair => "no_valid_pair",
            UnmatchedReason::BoundaryAnomaly => "boundary_anomaly",
            UnmatchedReason::InnerTooShort => "inner_too_short",
        }
    }

    pub fn index(self) -> usize {
        match self {
            UnmatchedReason::NoPrimerHits => 0,
            UnmatchedReason::NoValidPair => 1,
            UnmatchedReason::BoundaryAnomaly => 2,
            UnmatchedReason::InnerTooShort => 3,
        }
    }
}

/// How a primer boundary was located.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnchorKind {
    Exact,
    Partial,
    Approx,
}

/// A successfully cut read.
#[derive(Debug, Clone, Copy)]
pub struct Matched {
    pub primer_idx: usize,
    pub orient: Orient,
    /// Output range in read coordinates; the writer reverse-complements it when needed.
    pub output_start: usize,
    pub output_end: usize,
    pub reverse_output: bool,
    pub inner_len: usize,
    pub rescued: bool,
    pub multi_pair: bool,
    pub anchor_left: AnchorKind,
    pub anchor_right: AnchorKind,
}

impl Matched {
    /// Returns the cut sequence and quality in output orientation, i.e.
    /// reverse-complemented (with reversed quality) when `reverse_output` is
    /// set.
    ///
    /// # Panics
    ///
    /// Panics when `output_start..output_end` is not a valid range of both the
    /// record's sequence and quality (as produced by [`Cutter::classify`] for
    /// that same record).
    pub fn extract(&self, record: &FastqRecord) -> (Vec<u8>, Vec<u8>) {
        let seq = &record.seq[self.output_start..self.output_end];
        let qual = &record.qual[self.output_start..self.output_end];
        if self.reverse_output {
            let mut oriented_qual = qual.to_vec();
            oriented_qual.reverse();
            (dna::reverse_complement(seq), oriented_qual)
        } else {
            (seq.to_vec(), qual.to_vec())
        }
    }
}

/// A read that was not cut.
#[derive(Debug, Clone, Copy)]
pub struct Unmatched {
    pub reason: UnmatchedReason,
    pub rescued: bool,
    pub multi_pair: bool,
}

/// Result of classifying one read.
#[derive(Debug, Clone)]
pub enum Outcome {
    Matched(Matched),
    Multi(MultiMatched),
    Unmatched(Unmatched),
}

/// Several amplicon fragments extracted from one read (`--split-multi`).
#[derive(Debug, Clone)]
pub struct MultiMatched {
    pub fragments: Vec<Matched>,
    /// Pairs that were found but could not be cut (boundary/length failures).
    pub failures: u32,
    /// Extraction stopped early because the `MAX_FRAGMENTS` attempt budget
    /// (`fragments + failures`) was reached while a pair was still available.
    pub truncated: bool,
}

#[derive(Debug, Clone, Copy)]
struct Pair {
    primer_idx: usize,
    orient: Orient,
    left: Hit,
    right: Hit,
    span: usize,
    edits: u32,
    matched_bases: usize,
}

/// Classifies reads against a primer panel and computes cut boundaries.
pub struct Cutter {
    matcher: Matcher,
    params: CutParams,
    hits: HitSet,
}

impl Cutter {
    pub fn new(primers: &[Primer], params: CutParams) -> Result<Self> {
        if params.min_span == 0 || params.max_span < params.min_span {
            bail!(
                "invalid span range {}..={}",
                params.min_span,
                params.max_span
            );
        }
        if params.min_inner_len >= params.max_span {
            bail!(
                "min inner length {} must be smaller than max span {}",
                params.min_inner_len,
                params.max_span
            );
        }
        let matcher = Matcher::new(primers, params.seed_len)?;
        let hits = HitSet::new(matcher.pattern_count());
        Ok(Self {
            matcher,
            params,
            hits,
        })
    }

    pub fn primer_count(&self) -> usize {
        self.matcher.pattern_count() / 4
    }

    /// Finds the best primer pair for a read and cuts it. With
    /// `split_multi`, keeps cutting further amplicons outside the already
    /// consumed regions until none remain.
    pub fn classify(&mut self, read: &[u8]) -> Outcome {
        self.classify_with_trace(read, None)
    }

    /// `classify` with optional recording of the consumed region of every
    /// attempted cut, in attempt order (empty when the read was rejected
    /// before any cut). The trace is an observation hook for the formal
    /// verification suite; production calls pass `None`.
    fn classify_with_trace(
        &mut self,
        read: &[u8],
        mut trace: Option<&mut Vec<(usize, usize)>>,
    ) -> Outcome {
        self.matcher.exact_hits(read, &mut self.hits);
        let mut approx_run = false;
        let exact = self.select_pair(&[]);
        let (found, rescued) = match exact {
            Some(found) => (Some(found), false),
            None if self.params.max_edits > 0 => {
                self.matcher
                    .approximate_hits(read, self.params.max_edits, &mut self.hits);
                approx_run = true;
                let mut found = self.select_pair(&[]);
                if found.is_none() && self.params.split_multi {
                    // Preserve single-mode first-fragment selection when the
                    // best-only pass succeeds, but fall back to threshold
                    // hits when it finds no valid pair.
                    self.matcher.approximate_hits_below(
                        read,
                        self.params.max_edits,
                        &mut self.hits,
                    );
                    found = self.select_pair(&[]);
                }
                let rescued = found.is_some();
                (found, rescued)
            }
            None => (None, false),
        };

        let Some((pair, pairable)) = found else {
            let reason = if self.hits.is_empty() {
                UnmatchedReason::NoPrimerHits
            } else {
                UnmatchedReason::NoValidPair
            };
            return Outcome::Unmatched(Unmatched {
                reason,
                rescued: false,
                multi_pair: false,
            });
        };
        let multi_pair = !self.params.split_multi && pairable > 1;

        if !self.params.split_multi {
            return match self.cut(read, &pair) {
                Ok((mut matched, consumed)) => {
                    // Hot path: no splitting, so no allocations are needed.
                    if let Some(trace) = trace.as_deref_mut() {
                        trace.push(consumed);
                    }
                    matched.rescued = rescued;
                    matched.multi_pair = multi_pair;
                    Outcome::Matched(matched)
                }
                Err(reason) => Outcome::Unmatched(Unmatched {
                    reason,
                    rescued,
                    multi_pair,
                }),
            };
        }

        let mut fragments = Vec::new();
        let mut consumed_regions = Vec::new();
        let mut failures = 0_u32;
        let mut truncated = false;
        let mut first_failure = None;
        match self.cut(read, &pair) {
            Ok((mut matched, consumed)) => {
                matched.rescued = rescued;
                fragments.push(matched);
                consumed_regions.push(consumed);
            }
            Err(reason) => {
                // --split-multi: a failing first pair blocks only its own span
                // so other amplicons on the read can still be extracted.
                first_failure = Some(reason);
                record_failure(&pair, &mut failures, &mut consumed_regions);
            }
        }
        self.split_rest(
            read,
            &mut fragments,
            &mut consumed_regions,
            &mut failures,
            &mut approx_run,
            &mut truncated,
        );
        if let Some(trace) = trace {
            *trace = consumed_regions;
        }
        if fragments.is_empty() {
            return Outcome::Unmatched(Unmatched {
                reason: first_failure.expect("split path made at least one cut attempt"),
                rescued,
                multi_pair,
            });
        }
        if fragments.len() == 1 && failures == 0 {
            let mut matched = fragments[0];
            matched.multi_pair = multi_pair;
            Outcome::Matched(matched)
        } else {
            Outcome::Multi(MultiMatched {
                fragments,
                failures,
                truncated,
            })
        }
    }

    /// Greedily extracts further amplicons outside `consumed_regions`.
    ///
    /// Any pair whose cut fails (including the initial pair, which is handled
    /// by the caller before entering this loop) blocks its span instead of
    /// aborting the read, so other fragments can still be extracted. Once
    /// exact hits are exhausted, split-multi switches to threshold
    /// approximate hits (`<= max_edits` per end) computed on the read with
    /// consumed regions masked out, so exact or closer copies of the same
    /// pattern do not suppress mutated copies. Approximate rescue can shift
    /// an anchor by up to `PARTIAL_WINDOW` bases, pushing an output outside
    /// the pair span checked by `select_pair`; such an output is clamped to
    /// the nearest boundary of the overlapping fragment so that both
    /// fragments are kept without duplicated bases, and is only treated as a
    /// failure when it cannot be clamped. `truncated` is set when the
    /// `MAX_FRAGMENTS` attempt budget (`fragments + failures`) stopped further
    /// extraction while another pair was still available.
    fn split_rest(
        &mut self,
        read: &[u8],
        fragments: &mut Vec<Matched>,
        consumed_regions: &mut Vec<(usize, usize)>,
        failures: &mut u32,
        approx_run: &mut bool,
        truncated: &mut bool,
    ) {
        let mut threshold_ready = false;
        loop {
            // If the initial rescue ran before any cut it used the
            // single-mode best-only approx hits; switch to threshold hits on
            // the remaining sequence so later copies are not suppressed.
            if *approx_run && !threshold_ready && self.params.max_edits > 0 {
                let masked = mask_consumed(read, consumed_regions);
                self.matcher
                    .approximate_hits_below(&masked, self.params.max_edits, &mut self.hits);
                threshold_ready = true;
            }
            let mut found = self.select_pair(consumed_regions);
            let mut rescued = false;
            if found.is_none() && self.params.max_edits > 0 && !*approx_run {
                let masked = mask_consumed(read, consumed_regions);
                self.matcher
                    .approximate_hits_below(&masked, self.params.max_edits, &mut self.hits);
                *approx_run = true;
                threshold_ready = true;
                found = self.select_pair(consumed_regions);
                rescued = found.is_some();
            }
            let Some((pair, _)) = found else {
                break;
            };
            if fragments.len() + *failures as usize >= MAX_FRAGMENTS {
                // Only reached when another pair was actually available.
                *truncated = true;
                break;
            }
            let cut = self.cut(read, &pair);
            match cut {
                Ok((mut matched, consumed)) => {
                    let mut start = matched.output_start;
                    let mut end = matched.output_end;
                    let mut keep = true;
                    for f in fragments.iter() {
                        if start < f.output_end && f.output_start < end {
                            if start >= f.output_start {
                                // 重叠在本片段左侧：丢弃越界部分，保留右侧
                                start = f.output_end;
                            } else if end <= f.output_end {
                                // 重叠在右侧：保留左侧
                                end = f.output_start;
                            } else {
                                // 完整包含既有片段，无法单侧夹取
                                keep = false;
                                break;
                            }
                        }
                    }
                    if keep && start < end {
                        matched.output_start = start;
                        matched.output_end = end;
                        matched.rescued = rescued || pair.edits > 0;
                        fragments.push(matched);
                        consumed_regions.push(consumed);
                    } else {
                        record_failure(&pair, failures, consumed_regions);
                    }
                }
                Err(_) => {
                    record_failure(&pair, failures, consumed_regions);
                }
            }
        }
    }

    fn select_pair(&self, blocked: &[(usize, usize)]) -> Option<(Pair, usize)> {
        let mut best: Option<Pair> = None;
        let mut pairable = 0_usize;

        for primer_idx in 0..self.primer_count() {
            let mut has_pair = false;
            for orient in Orient::all() {
                let left_idx = Matcher::pattern_index(primer_idx, orient, Side::Left);
                let right_idx = Matcher::pattern_index(primer_idx, orient, Side::Right);
                let left_hits = self.hits.get(left_idx);
                let right_hits = self.hits.get(right_idx);
                if left_hits.is_empty() || right_hits.is_empty() {
                    continue;
                }
                let left_len = self.matcher.pattern(left_idx).seq.len();
                let right_len = self.matcher.pattern(right_idx).seq.len();

                for &left in left_hits {
                    for &right in right_hits {
                        let ordered = match orient {
                            Orient::Forward => right.start >= left.start,
                            Orient::Reverse => left.start >= right.start,
                        };
                        if !ordered {
                            continue;
                        }
                        let span = match orient {
                            Orient::Forward => right.end - left.start + 1,
                            Orient::Reverse => left.end - right.start + 1,
                        };
                        if span < self.params.min_span || span > self.params.max_span {
                            continue;
                        }
                        let candidate = Pair {
                            primer_idx,
                            orient,
                            left,
                            right,
                            span,
                            edits: left.edits + right.edits,
                            matched_bases: left_len + right_len,
                        };
                        if !blocked.is_empty() {
                            let (lo, hi) = pair_span(&candidate);
                            if blocked.iter().any(|&(b0, b1)| lo < b1 && hi >= b0) {
                                continue;
                            }
                        }
                        has_pair = true;
                        if is_better(&candidate, best.as_ref()) {
                            best = Some(candidate);
                        }
                    }
                }
            }
            if has_pair {
                pairable += 1;
            }
        }

        best.map(|pair| (pair, pairable))
    }

    fn cut(&self, read: &[u8], pair: &Pair) -> Result<(Matched, (usize, usize)), UnmatchedReason> {
        let left_idx = Matcher::pattern_index(pair.primer_idx, pair.orient, Side::Left);
        let right_idx = Matcher::pattern_index(pair.primer_idx, pair.orient, Side::Right);
        let left_pattern = &self.matcher.pattern(left_idx).seq;
        let right_pattern = &self.matcher.pattern(right_idx).seq;

        let (p, anchor_left) = anchor(read, left_pattern, pair.left.start);
        let (q, anchor_right) = anchor(read, right_pattern, pair.right.start);

        // Inner boundaries follow the aligned primer ends, so deletions or
        // insertions inside a rescued primer do not shift the insert by a base.
        let left_end = pair.left.end + 1;
        let right_end = pair.right.end + 1;
        let (inner_start, inner_end, product_start, product_end) = match pair.orient {
            Orient::Forward => (left_end, q, p, right_end),
            Orient::Reverse => (right_end, p, q, left_end),
        };

        // A primer truncated by the read boundary can push the nominal product end
        // past the read. That is fine for inner output; for with-primer output we
        // keep the bases that exist.
        let product_end = product_end.min(read.len());
        if inner_end > read.len() || inner_end <= inner_start {
            return Err(UnmatchedReason::BoundaryAnomaly);
        }
        let inner_len = inner_end - inner_start;
        if inner_len < self.params.min_inner_len {
            return Err(UnmatchedReason::InnerTooShort);
        }
        let (output_start, output_end) = if self.params.trim_primer {
            (inner_start, inner_end)
        } else {
            (product_start, product_end)
        };
        if output_start >= output_end || output_end > read.len() {
            return Err(UnmatchedReason::BoundaryAnomaly);
        }

        Ok((
            Matched {
                primer_idx: pair.primer_idx,
                orient: pair.orient,
                output_start,
                output_end,
                reverse_output: pair.orient == Orient::Reverse && self.params.normalize_orientation,
                inner_len,
                rescued: false,
                multi_pair: false,
                anchor_left,
                anchor_right,
            },
            (product_start, product_end),
        ))
    }
}

/// Inclusive span of a pair in read coordinates.
fn pair_span(pair: &Pair) -> (usize, usize) {
    (
        pair.left.start.min(pair.right.start),
        pair.left.end.max(pair.right.end),
    )
}

/// Copies `read` with already-consumed regions replaced by a non-DNA byte so
/// approximate search only sees the remaining sequence.
fn mask_consumed(read: &[u8], consumed: &[(usize, usize)]) -> Vec<u8> {
    let mut masked = read.to_vec();
    let n = masked.len();
    for &(start, end) in consumed {
        let start = start.min(n);
        let end = end.min(n);
        if start < end {
            masked[start..end].fill(0);
        }
    }
    masked
}

/// Records a failed cut: counts it and blocks the pair span.
fn record_failure(pair: &Pair, failures: &mut u32, consumed_regions: &mut Vec<(usize, usize)>) {
    *failures += 1;
    let (lo, hi) = pair_span(pair);
    consumed_regions.push((lo, hi + 1));
}

fn is_better(candidate: &Pair, best: Option<&Pair>) -> bool {
    let Some(best) = best else {
        return true;
    };
    let candidate_key = (
        candidate.edits,
        Reverse(candidate.matched_bases),
        candidate.span,
    );
    let best_key = (best.edits, Reverse(best.matched_bases), best.span);
    candidate_key < best_key
}

/// Anchors a primer start near the hit start, tolerating truncated primers.
fn anchor(read: &[u8], pattern: &[u8], approx_start: usize) -> (usize, AnchorKind) {
    if pattern.is_empty() {
        return (approx_start, AnchorKind::Approx);
    }
    // A hit anchored exactly at its own start must not drift leftwards to an
    // overlapping repeat of the pattern inside the search window.
    if approx_start + pattern.len() <= read.len()
        && &read[approx_start..approx_start + pattern.len()] == pattern
    {
        return (approx_start, AnchorKind::Exact);
    }
    let window_start = approx_start.saturating_sub(ANCHOR_WINDOW);
    let window_end = (approx_start + pattern.len() + ANCHOR_WINDOW).min(read.len());
    if window_end >= window_start + pattern.len() {
        let window = &read[window_start..window_end];
        if let Some(offset) = window
            .windows(pattern.len())
            .position(|slice| slice == pattern)
        {
            return (window_start + offset, AnchorKind::Exact);
        }
    }

    let diagonal_start = approx_start.saturating_sub(PARTIAL_WINDOW);
    let diagonal_end = approx_start + PARTIAL_WINDOW;
    let mut best_run = 0_usize;
    let mut best_start = approx_start;
    let mut best_distance = usize::MAX;
    for diagonal in diagonal_start..=diagonal_end {
        let distance = diagonal.abs_diff(approx_start);
        let mut run = 0_usize;
        for (offset, &expected) in pattern.iter().enumerate() {
            let pos = diagonal + offset;
            if pos < read.len() && read[pos] == expected {
                run += 1;
                let better_run = run > best_run;
                let better_tie = run == best_run && distance < best_distance;
                if better_run || better_tie {
                    best_run = run;
                    best_start = diagonal;
                    best_distance = distance;
                }
            } else {
                run = 0;
            }
        }
    }

    if best_run >= PARTIAL_MIN_RUN {
        (best_start, AnchorKind::Partial)
    } else {
        (approx_start, AnchorKind::Approx)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna;

    fn primers() -> Vec<Primer> {
        vec![
            Primer {
                name: "P1".to_string(),
                forward: "ACGTACGTACGTACGTACGT".to_string(),
                reverse: "TTGCAAGCTTGCAAGCTTGC".to_string(),
            },
            Primer {
                name: "P2".to_string(),
                forward: "GGCCTTAAGGCCTTAAGGCC".to_string(),
                reverse: "AATTCCGGAATTCCGGAATT".to_string(),
            },
        ]
    }

    fn params() -> CutParams {
        CutParams {
            min_span: 50,
            max_span: 800,
            min_inner_len: 15,
            max_edits: 2,
            trim_primer: true,
            normalize_orientation: true,
            seed_len: 12,
            split_multi: false,
        }
    }

    fn forward_read(insert: &[u8]) -> Vec<u8> {
        let mut read = b"TTTT".to_vec();
        read.extend_from_slice(b"ACGTACGTACGTACGTACGT");
        read.extend_from_slice(insert);
        read.extend_from_slice(&dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC"));
        read.extend_from_slice(b"AAAA");
        read
    }

    fn reverse_read(insert: &[u8]) -> Vec<u8> {
        let mut read = b"GG".to_vec();
        read.extend_from_slice(b"TTGCAAGCTTGCAAGCTTGC");
        read.extend_from_slice(&dna::reverse_complement(insert));
        read.extend_from_slice(&dna::reverse_complement(b"ACGTACGTACGTACGTACGT"));
        read.extend_from_slice(b"CC");
        read
    }

    #[test]
    fn cuts_a_forward_read_to_the_insert() {
        let insert = b"GATTACAGATTACAGATTACA";
        let read = forward_read(insert);
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a match");
        };
        assert_eq!(matched.primer_idx, 0);
        assert_eq!(matched.orient, Orient::Forward);
        assert_eq!(&read[matched.output_start..matched.output_end], insert);
        assert!(!matched.reverse_output);
        assert_eq!(matched.inner_len, insert.len());
    }

    #[test]
    fn cuts_a_reverse_read_and_normalizes_orientation() {
        let insert = b"GATTACAGATTACAGATTACA";
        let read = reverse_read(insert);
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a match");
        };
        assert_eq!(matched.orient, Orient::Reverse);
        assert!(matched.reverse_output);
        assert_eq!(
            &read[matched.output_start..matched.output_end],
            dna::reverse_complement(insert)
        );
    }

    #[test]
    fn no_orient_keeps_read_order_for_reverse_reads() {
        let insert = b"GATTACAGATTACAGATTACA";
        let read = reverse_read(insert);
        let mut cutter_params = params();
        cutter_params.normalize_orientation = false;
        let mut cutter = Cutter::new(&primers(), cutter_params).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a match");
        };
        assert!(!matched.reverse_output);
        assert_eq!(
            &read[matched.output_start..matched.output_end],
            dna::reverse_complement(insert)
        );
    }

    #[test]
    fn default_output_is_the_full_product() {
        let insert = b"GATTACAGATTACAGATTACA";
        let read = forward_read(insert);
        let mut cutter_params = params();
        cutter_params.trim_primer = false;
        let mut cutter = Cutter::new(&primers(), cutter_params).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a match");
        };
        let mut expected = b"ACGTACGTACGTACGTACGT".to_vec();
        expected.extend_from_slice(insert);
        expected.extend_from_slice(&dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC"));
        assert_eq!(&read[matched.output_start..matched.output_end], expected);
    }

    #[test]
    fn short_inserts_are_reported_as_inner_too_short() {
        let insert = b"TTTT";
        let read = forward_read(insert);
        let mut cutter_params = params();
        cutter_params.min_span = 10;
        cutter_params.min_inner_len = 15;
        let mut cutter = Cutter::new(&primers(), cutter_params).unwrap();
        match cutter.classify(&read) {
            Outcome::Unmatched(unmatched) => {
                assert_eq!(unmatched.reason, UnmatchedReason::InnerTooShort);
            }
            Outcome::Matched(_) | Outcome::Multi(_) => panic!("expected a short-insert failure"),
        }
    }

    #[test]
    fn overlapping_primers_are_reported_as_boundary_anomaly() {
        let mut read = b"TTTT".to_vec();
        read.extend_from_slice(b"ACGTACGTACGTACGTACGT");
        read.extend_from_slice(&dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC"));
        let mut cutter_params = params();
        cutter_params.min_span = 10;
        let mut cutter = Cutter::new(&primers(), cutter_params).unwrap();
        match cutter.classify(&read) {
            Outcome::Unmatched(unmatched) => {
                assert_eq!(unmatched.reason, UnmatchedReason::BoundaryAnomaly);
            }
            Outcome::Matched(_) | Outcome::Multi(_) => panic!("expected a boundary failure"),
        }
    }

    #[test]
    fn approximate_rescue_finds_a_mutated_primer() {
        let insert = b"GATTACAGATTACAGATTACA";
        let mut read = forward_read(insert);
        let primer_start = 4;
        read[primer_start + 5] = b'A';
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected an approximate match");
        };
        assert!(matched.rescued);
        assert_eq!(&read[matched.output_start..matched.output_end], insert);
    }

    #[test]
    fn reads_without_primers_have_no_hits() {
        let read = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        match cutter.classify(read) {
            Outcome::Unmatched(unmatched) => {
                assert_eq!(unmatched.reason, UnmatchedReason::NoPrimerHits);
            }
            Outcome::Matched(_) | Outcome::Multi(_) => panic!("expected no match"),
        }
    }

    #[test]
    fn reads_with_one_primer_have_no_valid_pair() {
        let mut read = b"TTTT".to_vec();
        read.extend_from_slice(b"ACGTACGTACGTACGTACGT");
        read.extend_from_slice(b"GATTACAGATTACAGATTACAGATTACAGATTACAGATTACA");
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        match cutter.classify(&read) {
            Outcome::Unmatched(unmatched) => {
                assert_eq!(unmatched.reason, UnmatchedReason::NoValidPair);
            }
            Outcome::Matched(_) | Outcome::Multi(_) => panic!("expected no valid pair"),
        }
    }

    #[test]
    fn chimeric_reads_are_flagged_as_multi_pair() {
        let insert = b"GATTACAGATTACAGATTACA";
        let mut read = forward_read(insert);
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(b"GGCCTTAAGGCCTTAAGGCC");
        read.extend_from_slice(insert);
        read.extend_from_slice(&dna::reverse_complement(b"AATTCCGGAATTCCGGAATT"));
        read.extend_from_slice(b"AAAA");
        let mut cutter = Cutter::new(&primers(), params()).unwrap();
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a match");
        };
        assert!(matched.multi_pair);
    }

    fn split_params() -> CutParams {
        let mut p = params();
        p.split_multi = true;
        p
    }

    fn two_amplicon_read(insert1: &[u8], insert2: &[u8]) -> Vec<u8> {
        let mut read = forward_read(insert1);
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(b"GGCCTTAAGGCCTTAAGGCC");
        read.extend_from_slice(insert2);
        read.extend_from_slice(&dna::reverse_complement(b"AATTCCGGAATTCCGGAATT"));
        read.extend_from_slice(b"AAAA");
        read
    }

    #[test]
    fn split_multi_extracts_both_amplicons() {
        let insert1 = b"GATTACAGATTACAGATTACA";
        let insert2 = b"CTGACTGACTGACTGACTGA";
        let read = two_amplicon_read(insert1, insert2);
        let mut cutter = Cutter::new(&primers(), split_params()).unwrap();
        let Outcome::Multi(multi) = cutter.classify(&read) else {
            panic!("expected a multi-fragment match");
        };
        assert_eq!(multi.failures, 0);
        assert_eq!(multi.fragments.len(), 2);
        // Greedy order is by best-pair rank (shortest span wins ties), so do
        // not assume which amplicon comes first.
        for fragment in &multi.fragments {
            let expected: &[u8] = match fragment.primer_idx {
                0 => insert1,
                1 => insert2,
                other => panic!("unexpected primer idx {other}"),
            };
            assert_eq!(&read[fragment.output_start..fragment.output_end], expected);
        }
    }

    #[test]
    fn split_multi_handles_tandem_copies_of_one_amplicon() {
        let insert = b"GATTACAGATTACAGATTACA";
        let mut read = forward_read(insert);
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(b"ACGTACGTACGTACGTACGT");
        read.extend_from_slice(insert);
        read.extend_from_slice(&dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC"));
        read.extend_from_slice(b"AAAA");
        let mut cutter = Cutter::new(&primers(), split_params()).unwrap();
        let Outcome::Multi(multi) = cutter.classify(&read) else {
            panic!("expected a multi-fragment match");
        };
        assert_eq!(multi.failures, 0);
        assert_eq!(multi.fragments.len(), 2);
        for fragment in &multi.fragments {
            assert_eq!(fragment.primer_idx, 0);
            assert_eq!(&read[fragment.output_start..fragment.output_end], insert);
        }
    }

    #[test]
    fn split_multi_keeps_fragments_when_a_later_cut_fails() {
        let insert1 = b"GATTACAGATTACAGATTACA";
        let mut read = forward_read(insert1);
        read.extend_from_slice(b"TTTT");
        // Mutated P2 forward primer: exact pass finds no P2 pair.
        read.extend_from_slice(b"GGCCTTAAGGACTTAAGGCC");
        // Inner length 12 < min_inner_len 15, but span 52 >= min_span 50.
        read.extend_from_slice(b"CTGACTGACTG");
        read.extend_from_slice(&dna::reverse_complement(b"AATTCCGGAATTCCGGAATT"));
        read.extend_from_slice(b"AAAA");
        let mut cutter = Cutter::new(&primers(), split_params()).unwrap();
        let Outcome::Multi(multi) = cutter.classify(&read) else {
            panic!("expected a multi-fragment match");
        };
        assert_eq!(multi.failures, 1);
        assert_eq!(multi.fragments.len(), 1);
        assert!(!multi.truncated);
        assert_eq!(multi.fragments[0].primer_idx, 0);
        assert_eq!(
            &read[multi.fragments[0].output_start..multi.fragments[0].output_end],
            insert1
        );
    }

    #[test]
    fn split_multi_stops_at_the_fragment_cap_and_reports_truncation() {
        let insert = b"GATTACAGATTACAGATTACA";
        let rc_reverse = dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC");
        let mut read = Vec::new();
        for _ in 0..MAX_FRAGMENTS + 1 {
            read.extend_from_slice(b"TTTT");
            read.extend_from_slice(b"ACGTACGTACGTACGTACGT");
            read.extend_from_slice(insert);
            read.extend_from_slice(&rc_reverse);
        }
        read.extend_from_slice(b"AAAA");
        let mut cutter = Cutter::new(&primers(), split_params()).unwrap();
        let Outcome::Multi(multi) = cutter.classify(&read) else {
            panic!("expected a multi-fragment match");
        };
        assert_eq!(multi.failures, 0);
        assert_eq!(multi.fragments.len(), MAX_FRAGMENTS);
        assert!(multi.truncated);
        for fragment in &multi.fragments {
            assert_eq!(fragment.primer_idx, 0);
            assert_eq!(&read[fragment.output_start..fragment.output_end], insert);
        }
    }

    /// A P2 pair whose left and right hits sit on either side of the
    /// already-cut P1 fragment must be rejected: its span crosses a consumed
    /// region, so cutting it would duplicate the P1 fragment's sequence.
    #[test]
    fn split_multi_rejects_pairs_spanning_a_consumed_region() {
        let insert = b"GATTACAGATTACAGATTACA";
        let mut read = Vec::new();
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(b"GGCCTTAAGGCCTTAAGGCC"); // F2, before P1
        read.extend_from_slice(b"AAA");
        read.extend_from_slice(b"ACGTACGTACGTACGTACGT"); // F1
        read.extend_from_slice(insert);
        read.extend_from_slice(&dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC"));
        read.extend_from_slice(b"AAA");
        read.extend_from_slice(&dna::reverse_complement(b"AATTCCGGAATTCCGGAATT")); // rcR2
        read.extend_from_slice(b"AAAA");
        let mut cutter = Cutter::new(&primers(), split_params()).unwrap();
        // The P1 pair (span 61) beats the spanning P2 pair (span 107) and is
        // cut first; the P2 pair then crosses the consumed region and must
        // not produce a second fragment.
        let Outcome::Matched(matched) = cutter.classify(&read) else {
            panic!("expected a single-fragment match");
        };
        assert_eq!(matched.primer_idx, 0);
        assert!(!matched.multi_pair);
        assert_eq!(&read[matched.output_start..matched.output_end], insert);
    }
}

#[cfg(test)]
mod regression_tests {
    use super::*;

    /// A rescued read whose reverse primer is truncated by the read boundary.
    /// The inner segment is intact, so it must still be cut.
    #[test]
    fn right_primer_truncated_by_read_end_is_still_cut() {
        let primers = vec![Primer {
            name: "PC19".to_string(),
            forward: "CCAGCCACTCGGAGATCCTTG".to_string(),
            reverse: "GCGTGGAGAAACCAGAGGGTAG".to_string(),
        }];
        let read = concat!(
            "GGAAGGCCGGAAAACCATCCAGCCACTCGGAGATCCTTG",
            "AATTGCGGTCCCGGAAGAAGCTTCGAATCTTTCTGAGCAAAACGACTCTTTGTCTTGTCTTGTCTTGT",
            "CTTGTCTTGTCTTGTCTTGGTCTTTAAGTAACCTAATCTAGCCACCTACAAAAATAAAATTCCTCAAC",
            "CAAGTCCGTTTAATATCTCAGAAATGAGGTTGCTTTTTTTCTGTTTCTTGATTCTCCTACCCTCTG",
            "GTTTCTCCACG",
        )
        .as_bytes();
        let mut cutter = Cutter::new(
            &primers,
            CutParams {
                min_span: 50,
                max_span: 800,
                min_inner_len: 15,
                max_edits: 2,
                trim_primer: true,
                normalize_orientation: true,
                seed_len: 12,
                split_multi: false,
            },
        )
        .unwrap();
        match cutter.classify(read) {
            Outcome::Matched(matched) => {
                assert_eq!(matched.primer_idx, 0);
                assert!(matched.rescued);
                assert_eq!(matched.inner_len, 192);
                assert_eq!(
                    &read[matched.output_start..matched.output_start + 8],
                    b"AATTGCGG"
                );
            }
            Outcome::Unmatched(unmatched) => panic!("expected a match, got {unmatched:?}"),
            Outcome::Multi(_) => panic!("expected a match, got a multi-fragment outcome"),
        }
    }
}

/// Formal verification suite for `--split-multi`: spec model, differential
/// testing and trace invariants. See task-desc/split-multi形式化验证.md.
#[cfg(test)]
#[path = "cutter_formal_tests.rs"]
mod formal_verification;
