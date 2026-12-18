use std::collections::HashMap;

use anyhow::{Result, bail};

use crate::dna;
use crate::primers::Primer;

const PATTERNS_PER_PRIMER: usize = 4;
/// Per-pattern hit buffers must keep enough candidates beyond the split-multi
/// attempt budget (64 fragments/failures) so that a remaining amplicon is
/// still visible and reports `truncated` instead of being silently dropped.
const MAX_HITS_PER_PATTERN: usize = 256;
const MAX_APPROX_ENDS_PER_PATTERN: usize = 256;
const MAX_PRIMER_LEN: usize = 63;
const EDIT_DP_MAX_LEN: usize = 128;

/// Which strand of the product a pattern belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Orient {
    /// The read already runs forward primer -> reverse primer.
    Forward,
    /// The read runs reverse primer -> forward primer.
    Reverse,
}

/// Which end of the product a pattern belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// The forward-primer end of the product.
    Left,
    /// The reverse-primer end of the product.
    Right,
}

impl Orient {
    /// Returns both orientations in a stable order.
    pub fn all() -> [Orient; 2] {
        [Orient::Forward, Orient::Reverse]
    }
}

/// One primer sequence in one orientation and on one side of the product.
#[derive(Debug, Clone)]
pub struct Pattern {
    pub seq: Vec<u8>,
}

/// One occurrence of a pattern in a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub start: usize,
    /// Inclusive end coordinate.
    pub end: usize,
    pub edits: u32,
}

/// Hit buffers indexed by pattern index, reused across reads.
#[derive(Debug, Clone, Default)]
pub struct HitSet {
    hits: Vec<Vec<Hit>>,
    touched: Vec<usize>,
}

impl HitSet {
    pub fn new(pattern_count: usize) -> Self {
        Self {
            hits: vec![Vec::new(); pattern_count],
            touched: Vec::new(),
        }
    }

    pub fn clear(&mut self) {
        for &idx in &self.touched {
            self.hits[idx].clear();
        }
        self.touched.clear();
    }

    pub fn get(&self, pattern_idx: usize) -> &[Hit] {
        &self.hits[pattern_idx]
    }

    pub fn is_empty(&self) -> bool {
        self.hits.iter().all(Vec::is_empty)
    }

    fn push(&mut self, pattern_idx: usize, hit: Hit) {
        if self.hits[pattern_idx].is_empty() {
            self.touched.push(pattern_idx);
        }
        if self.hits[pattern_idx].len() < MAX_HITS_PER_PATTERN {
            self.hits[pattern_idx].push(hit);
        }
    }

    fn finalize(&mut self) {
        for &idx in &self.touched {
            self.hits[idx].sort_unstable_by_key(|hit| (hit.start, hit.end, hit.edits));
        }
    }
}

/// Builds primer patterns and finds them in reads.
pub struct Matcher {
    patterns: Vec<Pattern>,
    index: HashMap<u64, Vec<usize>>,
    naive: Vec<usize>,
    seed_len: usize,
}

impl Matcher {
    pub fn new(primers: &[Primer], seed_len: usize) -> Result<Self> {
        if !(4..=20).contains(&seed_len) {
            bail!("seed length must be between 4 and 20, got {seed_len}");
        }
        let mut patterns = Vec::with_capacity(primers.len() * PATTERNS_PER_PRIMER);
        for primer in primers {
            let forward = primer.forward.as_bytes().to_vec();
            let reverse = primer.reverse.as_bytes().to_vec();
            let rc_forward = dna::reverse_complement(&forward);
            let rc_reverse = dna::reverse_complement(&reverse);
            // Layout: F-left, F-right, R-left (rcF), R-right (R).
            patterns.push(Pattern { seq: forward });
            patterns.push(Pattern { seq: rc_reverse });
            patterns.push(Pattern { seq: rc_forward });
            patterns.push(Pattern { seq: reverse });
        }

        let mut index = HashMap::<u64, Vec<usize>>::new();
        let mut naive = Vec::new();
        for (pattern_idx, pattern) in patterns.iter().enumerate() {
            if pattern.seq.len() >= seed_len {
                match dna::encode_seed(&pattern.seq[..seed_len]) {
                    Some(code) => index.entry(code).or_default().push(pattern_idx),
                    None => naive.push(pattern_idx),
                }
            } else {
                naive.push(pattern_idx);
            }
        }

        Ok(Self {
            patterns,
            index,
            naive,
            seed_len,
        })
    }

    pub fn pattern_count(&self) -> usize {
        self.patterns.len()
    }

    pub fn pattern(&self, pattern_idx: usize) -> &Pattern {
        &self.patterns[pattern_idx]
    }

    /// Returns the layout index for one primer/orientation/side combination.
    pub fn pattern_index(primer_idx: usize, orient: Orient, side: Side) -> usize {
        let offset = match (orient, side) {
            (Orient::Forward, Side::Left) => 0,
            (Orient::Forward, Side::Right) => 1,
            (Orient::Reverse, Side::Left) => 2,
            (Orient::Reverse, Side::Right) => 3,
        };
        primer_idx * PATTERNS_PER_PRIMER + offset
    }

    /// Collects all exact pattern occurrences in `read`.
    pub fn exact_hits(&self, read: &[u8], hits: &mut HitSet) {
        debug_assert_eq!(hits.hits.len(), self.patterns.len());
        hits.clear();

        if read.len() >= self.seed_len {
            let last_seed_start = read.len() - self.seed_len;
            for pos in 0..=last_seed_start {
                let Some(code) = dna::encode_seed(&read[pos..pos + self.seed_len]) else {
                    continue;
                };
                let Some(candidates) = self.index.get(&code) else {
                    continue;
                };
                for &pattern_idx in candidates {
                    let pattern = &self.patterns[pattern_idx];
                    let end = pos + pattern.seq.len();
                    if end <= read.len() && read[pos..end] == pattern.seq[..] {
                        hits.push(
                            pattern_idx,
                            Hit {
                                start: pos,
                                end: end - 1,
                                edits: 0,
                            },
                        );
                    }
                }
            }
        }

        for &pattern_idx in &self.naive {
            let pattern = &self.patterns[pattern_idx];
            if pattern.seq.len() > read.len() {
                continue;
            }
            let last_start = read.len() - pattern.seq.len();
            for pos in 0..=last_start {
                let end = pos + pattern.seq.len();
                if read[pos..end] == pattern.seq[..] {
                    hits.push(
                        pattern_idx,
                        Hit {
                            start: pos,
                            end: end - 1,
                            edits: 0,
                        },
                    );
                }
            }
        }

        hits.finalize();
    }

    /// Collects approximate occurrences with at most `max_edits` edits per pattern.
    ///
    /// Keeps only positions reaching the globally best edit distance per
    /// pattern (edlib `task=locations` style).
    pub fn approximate_hits(&self, read: &[u8], max_edits: u32, hits: &mut HitSet) {
        debug_assert_eq!(hits.hits.len(), self.patterns.len());
        hits.clear();

        for (pattern_idx, pattern) in self.patterns.iter().enumerate() {
            let max_edits = max_edits.min(pattern.seq.len() as u32);
            if pattern.seq.len() > MAX_PRIMER_LEN {
                continue;
            }
            for (start, end, edits) in find_infix_matches(&pattern.seq, read, max_edits) {
                hits.push(pattern_idx, Hit { start, end, edits });
            }
        }

        hits.finalize();
    }

    /// Collects every approximate occurrence with edit distance `<= max_edits`
    /// (one minimal-distance alignment per end position) instead of keeping
    /// only the globally best distance per pattern. Used by split-multi so a
    /// nearby exact copy (or a closer mutated copy) does not suppress other
    /// occurrences of the same primer pattern.
    pub fn approximate_hits_below(&self, read: &[u8], max_edits: u32, hits: &mut HitSet) {
        debug_assert_eq!(hits.hits.len(), self.patterns.len());
        hits.clear();

        for (pattern_idx, pattern) in self.patterns.iter().enumerate() {
            let max_edits = max_edits.min(pattern.seq.len() as u32);
            if pattern.seq.len() > MAX_PRIMER_LEN {
                continue;
            }
            for (start, end, edits) in find_infix_matches_below(&pattern.seq, read, max_edits) {
                hits.push(pattern_idx, Hit { start, end, edits });
            }
        }

        hits.finalize();
    }
}

/// Finds every approximate occurrence of `pattern` inside `text`.
///
/// Uses Myers' bit-vector algorithm in HW (infix) mode: the horizontal delta
/// entering each column is zero, which makes a gap before the query free.
fn find_infix_matches(pattern: &[u8], text: &[u8], max_edits: u32) -> Vec<(usize, usize, u32)> {
    if pattern.is_empty() || pattern.len() > MAX_PRIMER_LEN {
        return Vec::new();
    }
    if max_edits == 0 {
        return exact_locations(pattern, text);
    }
    if pattern.len() > text.len() + max_edits as usize {
        return Vec::new();
    }

    let m = pattern.len();
    let last_bit = 1_u64 << (m - 1);
    let mask = (1_u64 << m) - 1;
    let mut peq = [0_u64; 256];
    for (idx, &base) in pattern.iter().enumerate() {
        peq[base as usize] |= 1_u64 << idx;
    }

    let mut pv = mask;
    let mut mv = 0_u64;
    let mut score = m as i32;
    let mut best_score = max_edits as i32 + 1;
    let mut best_ends = Vec::new();

    for (end, &base) in text.iter().enumerate() {
        let eq = peq[base as usize];
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;

        // HW mode: the horizontal delta entering the first block is zero.
        if ph & last_bit != 0 {
            score += 1;
        } else if mh & last_bit != 0 {
            score -= 1;
        }
        ph = (ph << 1) & mask;
        mh = (mh << 1) & mask;
        pv = (mh | !(xv | ph)) & mask;
        mv = (ph & xv) & mask;

        if score < best_score {
            best_score = score;
            best_ends.clear();
            best_ends.push(end);
        } else if score == best_score && best_ends.len() < MAX_APPROX_ENDS_PER_PATTERN {
            best_ends.push(end);
        }
    }

    if best_score > max_edits as i32 {
        return Vec::new();
    }

    let mut matches = Vec::new();
    for end in best_ends {
        for (start, distance) in recover_starts(pattern, text, end, best_score as u32, max_edits) {
            matches.push((start, end, distance));
            if matches.len() >= MAX_HITS_PER_PATTERN {
                break;
            }
        }
        if matches.len() >= MAX_HITS_PER_PATTERN {
            break;
        }
    }

    matches.sort_unstable();
    matches
}

/// Like [`find_infix_matches`], but collects every end position whose minimal
/// edit distance is `<= max_edits` rather than only the single global best
/// distance.
fn find_infix_matches_below(
    pattern: &[u8],
    text: &[u8],
    max_edits: u32,
) -> Vec<(usize, usize, u32)> {
    if pattern.is_empty() || pattern.len() > MAX_PRIMER_LEN {
        return Vec::new();
    }
    if max_edits == 0 {
        return exact_locations(pattern, text);
    }
    if pattern.len() > text.len() + max_edits as usize {
        return Vec::new();
    }

    let m = pattern.len();
    let last_bit = 1_u64 << (m - 1);
    let mask = (1_u64 << m) - 1;
    let mut peq = [0_u64; 256];
    for (idx, &base) in pattern.iter().enumerate() {
        peq[base as usize] |= 1_u64 << idx;
    }

    let mut pv = mask;
    let mut mv = 0_u64;
    let mut score = m as i32;
    let mut matches = Vec::new();

    for (end, &base) in text.iter().enumerate() {
        let eq = peq[base as usize];
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;

        // HW mode: the horizontal delta entering the first block is zero.
        if ph & last_bit != 0 {
            score += 1;
        } else if mh & last_bit != 0 {
            score -= 1;
        }
        ph = (ph << 1) & mask;
        mh = (mh << 1) & mask;
        pv = (mh | !(xv | ph)) & mask;
        mv = (ph & xv) & mask;

        if score <= max_edits as i32 {
            for (start, distance) in recover_starts(pattern, text, end, score as u32, max_edits) {
                matches.push((start, end, distance));
                if matches.len() >= MAX_HITS_PER_PATTERN {
                    break;
                }
            }
            if matches.len() >= MAX_HITS_PER_PATTERN {
                break;
            }
        }
    }

    matches.sort_unstable();
    matches
}

fn exact_locations(pattern: &[u8], text: &[u8]) -> Vec<(usize, usize, u32)> {
    let mut matches = Vec::new();
    if pattern.len() > text.len() {
        return matches;
    }
    let last_start = text.len() - pattern.len();
    for start in 0..=last_start {
        let end = start + pattern.len();
        if text[start..end] == pattern[..] {
            matches.push((start, end - 1, 0));
            if matches.len() >= MAX_HITS_PER_PATTERN {
                break;
            }
        }
    }
    matches
}

/// Recovers start coordinates for a match ending at `end` with distance `score`.
fn recover_starts(
    pattern: &[u8],
    text: &[u8],
    end: usize,
    score: u32,
    max_edits: u32,
) -> Vec<(usize, u32)> {
    let m = pattern.len();
    let k = max_edits as usize;
    let min_len = m.saturating_sub(k).max(1);
    let max_len = m + k;
    let Some(start_hi) = end.checked_sub(min_len - 1) else {
        return Vec::new();
    };
    let start_lo = end.saturating_sub(max_len - 1);

    let mut best = u32::MAX;
    let mut starts = Vec::new();
    for start in start_lo..=start_hi {
        let len = end - start + 1;
        if len < min_len || len > max_len {
            continue;
        }
        if let Some(distance) = bounded_edit_distance(pattern, &text[start..=end], max_edits) {
            if distance < best {
                best = distance;
                starts.clear();
                starts.push(start);
            } else if distance == best {
                starts.push(start);
            }
        }
    }

    if best != score {
        return Vec::new();
    }
    starts.into_iter().map(|start| (start, best)).collect()
}

/// Computes edit distance with an upper bound, using a small stack DP.
fn bounded_edit_distance(a: &[u8], b: &[u8], max: u32) -> Option<u32> {
    let m = a.len();
    let n = b.len();
    if m.abs_diff(n) > max as usize || n >= EDIT_DP_MAX_LEN || m >= EDIT_DP_MAX_LEN {
        return None;
    }

    let mut previous = [0_u32; EDIT_DP_MAX_LEN];
    let mut current = [0_u32; EDIT_DP_MAX_LEN];
    for (j, value) in previous.iter_mut().enumerate().take(n + 1) {
        *value = j as u32;
    }

    for i in 1..=m {
        current[0] = i as u32;
        let mut row_min = current[0];
        for j in 1..=n {
            let substitution = previous[j - 1] + u32::from(a[i - 1] != b[j - 1]);
            let deletion = previous[j] + 1;
            let insertion = current[j - 1] + 1;
            current[j] = substitution.min(deletion).min(insertion);
            row_min = row_min.min(current[j]);
        }
        // Each remaining row can lower the distance by at most one.
        if row_min > max + (m - i) as u32 {
            return None;
        }
        std::mem::swap(&mut previous, &mut current);
    }

    let distance = previous[n];
    if distance <= max {
        Some(distance)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_primers() -> Vec<Primer> {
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

    #[test]
    fn exact_hits_find_forward_patterns() {
        let matcher = Matcher::new(&test_primers(), 12).unwrap();
        let forward = b"ACGTACGTACGTACGTACGT";
        let rc_reverse = dna::reverse_complement(b"TTGCAAGCTTGCAAGCTTGC");
        let mut read = b"TTTT".to_vec();
        read.extend_from_slice(forward);
        read.extend_from_slice(b"GGGGGGGGGG");
        read.extend_from_slice(&rc_reverse);

        let mut hits = HitSet::new(matcher.pattern_count());
        matcher.exact_hits(&read, &mut hits);

        let left = Matcher::pattern_index(0, Orient::Forward, Side::Left);
        let right = Matcher::pattern_index(0, Orient::Forward, Side::Right);
        assert_eq!(hits.get(left).len(), 1);
        assert_eq!(hits.get(left)[0].start, 4);
        assert_eq!(hits.get(right).len(), 1);
        assert_eq!(hits.get(right)[0].start, 4 + 20 + 10);
    }

    #[test]
    fn exact_hits_find_reverse_patterns() {
        let matcher = Matcher::new(&test_primers(), 12).unwrap();
        let reverse = b"TTGCAAGCTTGCAAGCTTGC";
        let rc_forward = dna::reverse_complement(b"ACGTACGTACGTACGTACGT");
        let mut read = b"GG".to_vec();
        read.extend_from_slice(reverse);
        read.extend_from_slice(b"CCCCCCCCCC");
        read.extend_from_slice(&rc_forward);

        let mut hits = HitSet::new(matcher.pattern_count());
        matcher.exact_hits(&read, &mut hits);

        let left = Matcher::pattern_index(0, Orient::Reverse, Side::Left);
        let right = Matcher::pattern_index(0, Orient::Reverse, Side::Right);
        assert_eq!(hits.get(right).len(), 1);
        assert_eq!(hits.get(right)[0].start, 2);
        assert_eq!(hits.get(left).len(), 1);
        assert_eq!(hits.get(left)[0].start, 2 + 20 + 10);
    }

    #[test]
    fn approximate_matches_one_substitution() {
        let pattern = b"ACGTACGTAC";
        let text = b"TTACGTAAGTACGG";
        let matches = find_infix_matches(pattern, text, 1);
        assert!(
            matches
                .iter()
                .any(|&(start, end, edits)| { start == 2 && end == 11 && edits == 1 })
        );
    }

    #[test]
    fn approximate_matches_one_deletion() {
        let pattern = b"ACGTACGTAC";
        let text = b"TTACGTCGTACGG";
        let matches = find_infix_matches(pattern, text, 1);
        assert!(!matches.is_empty());
        assert!(matches.iter().all(|&(_, _, edits)| edits <= 1));
    }

    #[test]
    fn approximate_matches_one_insertion() {
        let pattern = b"ACGTACGTAC";
        let text = b"TTACGTATCGTACGG";
        let matches = find_infix_matches(pattern, text, 1);
        assert!(!matches.is_empty());
        assert!(matches.iter().all(|&(_, _, edits)| edits <= 1));
    }

    #[test]
    fn bounded_distance_matches_simple_cases() {
        assert_eq!(bounded_edit_distance(b"ACGT", b"ACGT", 2), Some(0));
        assert_eq!(bounded_edit_distance(b"ACGT", b"ACGA", 2), Some(1));
        assert_eq!(bounded_edit_distance(b"ACGT", b"AGT", 2), Some(1));
        assert_eq!(bounded_edit_distance(b"ACGT", b"TTTT", 2), None);
    }

    #[test]
    fn infix_scores_agree_with_brute_force() {
        // Small deterministic fuzz test against a naive infix DP.
        let mut state = 0x9e37_79b9_u32;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state
        };
        for _ in 0..400 {
            let m = 2 + (next() % 7) as usize;
            let n = m + (next() % 8) as usize;
            let pattern: Vec<u8> = (0..m).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let text: Vec<u8> = (0..n).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let k = next() % 3;

            let matches = find_infix_matches(&pattern, &text, k);
            let brute = brute_min_distance(&pattern, &text);
            assert_eq!(
                !matches.is_empty(),
                brute <= k,
                "{pattern:?} {text:?} k={k}"
            );
            if let Some(best) = matches.iter().map(|&(_, _, edits)| edits).min() {
                assert_eq!(best, brute);
            }
        }
    }

    #[test]
    fn infix_below_matches_brute_force_per_end() {
        let mut state = 0x51A7_3E29_u32;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state
        };
        for _ in 0..300 {
            let m = 2 + (next() % 7) as usize;
            let n = m + (next() % 8) as usize;
            let pattern: Vec<u8> = (0..m).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let text: Vec<u8> = (0..n).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let k = next() % 3;
            let got = find_infix_matches_below(&pattern, &text, k);
            let brute = brute_below(&pattern, &text, k as usize);
            assert_eq!(got, brute, "{pattern:?} {text:?} k={k}");
        }
    }

    fn brute_below(pattern: &[u8], text: &[u8], k: usize) -> Vec<(usize, usize, u32)> {
        let m = pattern.len();
        let mut d_end = vec![usize::MAX; text.len()];
        for end in 0..text.len() {
            let min_len = m.saturating_sub(k).max(1);
            let max_len = m + k;
            for len in min_len..=max_len {
                if end + 1 < len {
                    continue;
                }
                let start = end + 1 - len;
                if let Some(dist) = bounded_edit_distance(pattern, &text[start..=end], k as u32) {
                    d_end[end] = d_end[end].min(dist as usize);
                }
            }
        }
        let mut out = Vec::new();
        for end in 0..text.len() {
            if d_end[end] > k {
                continue;
            }
            let min_len = m.saturating_sub(k).max(1);
            let max_len = m + k;
            for len in min_len..=max_len {
                if end + 1 < len {
                    continue;
                }
                let start = end + 1 - len;
                if bounded_edit_distance(pattern, &text[start..=end], k as u32)
                    == Some(d_end[end] as u32)
                {
                    out.push((start, end, d_end[end] as u32));
                }
            }
        }
        out.sort_unstable();
        out
    }

    fn brute_min_distance(pattern: &[u8], text: &[u8]) -> u32 {
        let mut best = pattern.len() as u32;
        for start in 0..text.len() {
            for end in start..text.len() {
                let mut previous: Vec<u32> = (0..=end - start + 1).map(|v| v as u32).collect();
                let mut current = vec![0_u32; end - start + 2];
                for i in 1..=pattern.len() {
                    current[0] = i as u32;
                    for j in 1..=end - start + 1 {
                        let cost = u32::from(pattern[i - 1] != text[start + j - 1]);
                        current[j] = (previous[j - 1] + cost)
                            .min(previous[j] + 1)
                            .min(current[j - 1] + 1);
                    }
                    std::mem::swap(&mut previous, &mut current);
                }
                best = best.min(previous[end - start + 1]);
            }
        }
        best
    }

    #[test]
    fn pattern_index_layout_is_stable() {
        assert_eq!(Matcher::pattern_index(0, Orient::Forward, Side::Left), 0);
        assert_eq!(Matcher::pattern_index(0, Orient::Forward, Side::Right), 1);
        assert_eq!(Matcher::pattern_index(0, Orient::Reverse, Side::Left), 2);
        assert_eq!(Matcher::pattern_index(0, Orient::Reverse, Side::Right), 3);
        assert_eq!(Matcher::pattern_index(3, Orient::Reverse, Side::Right), 15);
    }
}
