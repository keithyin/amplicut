use std::cmp::Reverse;

use anyhow::{Result, bail};

use crate::matcher::{Hit, HitSet, Matcher, Orient, Side};
use crate::primers::Primer;

const ANCHOR_WINDOW: usize = 6;
const PARTIAL_WINDOW: usize = 12;
const PARTIAL_MIN_RUN: usize = 10;

/// Tuning parameters for matching and cutting.
#[derive(Debug, Clone, Copy)]
pub struct CutParams {
    pub min_span: usize,
    pub max_span: usize,
    pub min_inner_len: usize,
    pub max_edits: u32,
    pub keep_primer: bool,
    pub normalize_orientation: bool,
    pub seed_len: usize,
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

/// A read that was not cut.
#[derive(Debug, Clone, Copy)]
pub struct Unmatched {
    pub reason: UnmatchedReason,
    pub rescued: bool,
    pub multi_pair: bool,
}

/// Result of classifying one read.
#[derive(Debug, Clone, Copy)]
pub enum Outcome {
    Matched(Matched),
    Unmatched(Unmatched),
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

    /// Finds the best primer pair for a read and cuts it.
    pub fn classify(&mut self, read: &[u8]) -> Outcome {
        self.matcher.exact_hits(read, &mut self.hits);
        let exact = self.select_pair();
        let (found, rescued) = match exact {
            Some(found) => (Some(found), false),
            None if self.params.max_edits > 0 => {
                self.matcher
                    .approximate_hits(read, self.params.max_edits, &mut self.hits);
                let found = self.select_pair();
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
        let multi_pair = pairable > 1;

        match self.cut(read, &pair) {
            Ok(mut matched) => {
                matched.rescued = rescued;
                matched.multi_pair = multi_pair;
                Outcome::Matched(matched)
            }
            Err(reason) => Outcome::Unmatched(Unmatched {
                reason,
                rescued,
                multi_pair,
            }),
        }
    }

    fn select_pair(&self) -> Option<(Pair, usize)> {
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
                        has_pair = true;
                        let candidate = Pair {
                            primer_idx,
                            orient,
                            left,
                            right,
                            span,
                            edits: left.edits + right.edits,
                            matched_bases: left_len + right_len,
                        };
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

    fn cut(&self, read: &[u8], pair: &Pair) -> Result<Matched, UnmatchedReason> {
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
        let (output_start, output_end) = if self.params.keep_primer {
            (product_start, product_end)
        } else {
            (inner_start, inner_end)
        };
        if output_start >= output_end || output_end > read.len() {
            return Err(UnmatchedReason::BoundaryAnomaly);
        }

        Ok(Matched {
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
        })
    }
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
            keep_primer: false,
            normalize_orientation: true,
            seed_len: 12,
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
    fn keep_primer_outputs_the_full_product() {
        let insert = b"GATTACAGATTACAGATTACA";
        let read = forward_read(insert);
        let mut cutter_params = params();
        cutter_params.keep_primer = true;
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
            Outcome::Matched(_) => panic!("expected a short-insert failure"),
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
            Outcome::Matched(_) => panic!("expected a boundary failure"),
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
            Outcome::Matched(_) => panic!("expected no match"),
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
            Outcome::Matched(_) => panic!("expected no valid pair"),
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
                keep_primer: false,
                normalize_orientation: true,
                seed_len: 12,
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
        }
    }
}
