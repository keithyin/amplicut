//! `--split-multi` 形式化验证套件。
//!
//! 规约（数学定义 S-MODEL 与性质 S1–S10）见 `task-desc/split-multi形式化验证.md`。
//!
//! 验证方法：
//! 1. 参考模型 [`Spec`]：按规约的数学定义独立实现 split-multi 语义。精确命中不经
//!    `Matcher` 的种子索引，而暴力全位置扫描重建；近似命中按"每终点最小编辑距离 +
//!    全局最优门限"的朴素定义惰性重算。
//! 2. 差分验证（S10）：实现输出与参考模型输出逐字段相等，包括每次尝试的消费区间轨迹。
//! 3. 轨迹不变量（S1–S9）：通过 `classify_traced` 钩子直接检查各性质。
//! 4. 穷举测试：单扩增子边界、双扩增子拓扑、模式实例全位置摆放、串联拷贝与容量上限。
//! 5. 随机性质测试：确定性 xorshift 种子，覆盖参数与读段结构的组合空间。

use super::*;
use crate::dna;
use std::cmp::Reverse;

/// `classify` 的返回值：结果、全部尝试的消费区间轨迹、逐片段消费区间。
type ClassifyResult = (Outcome, Vec<(usize, usize)>, Vec<(usize, usize)>);
type ClassifyTraced = (Outcome, Vec<(usize, usize)>);

/// 运行分类并记录每次尝试的消费区间（测试专用观测钩子）。
fn classify_traced(cutter: &mut Cutter, read: &[u8]) -> ClassifyTraced {
    let mut trace = Vec::new();
    let outcome = cutter.classify_with_trace(read, Some(&mut trace));
    (outcome, trace)
}

// ---------------------------------------------------------------------------
// 确定性随机数（xorshift64），保证验证可复现。
// ---------------------------------------------------------------------------

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }

    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn coin(&mut self) -> bool {
        self.below(2) == 0
    }
}

// ---------------------------------------------------------------------------
// 测试面板与读段构造。
// ---------------------------------------------------------------------------

const F1: &[u8] = b"ACGTACGTACGTACGTACGT";
const R1: &[u8] = b"TTGCAAGCTTGCAAGCTTGC";
const F2: &[u8] = b"GGCCTTAAGGCCTTAAGGCC";
const R2: &[u8] = b"AATTCCGGAATTCCGGAATT";

fn panel() -> Vec<Primer> {
    vec![
        Primer {
            name: "P1".to_string(),
            forward: String::from_utf8(F1.to_vec()).unwrap(),
            reverse: String::from_utf8(R1.to_vec()).unwrap(),
        },
        Primer {
            name: "P2".to_string(),
            forward: String::from_utf8(F2.to_vec()).unwrap(),
            reverse: String::from_utf8(R2.to_vec()).unwrap(),
        },
    ]
}

fn fwd_amplicon(f: &[u8], r: &[u8], insert: &[u8]) -> Vec<u8> {
    let mut v = f.to_vec();
    v.extend_from_slice(insert);
    v.extend_from_slice(&dna::reverse_complement(r));
    v
}

fn rev_amplicon(f: &[u8], r: &[u8], insert: &[u8]) -> Vec<u8> {
    let mut v = r.to_vec();
    v.extend_from_slice(&dna::reverse_complement(insert));
    v.extend_from_slice(&dna::reverse_complement(f));
    v
}

fn cycle_seq(len: usize) -> Vec<u8> {
    (0..len).map(|i| b"GATTACAG"[i % 8]).collect()
}

fn random_acgt(rng: &mut Rng, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4)]).collect()
}

/// 在 `seq` 的 `pos` 处做一个替换突变（保证碱基确实改变）。
fn mutate_base(seq: &mut [u8], pos: usize, rng: &mut Rng) {
    let old = seq[pos];
    let mut base = b"ACGT"[rng.below(4)];
    while base == old {
        base = b"ACGT"[rng.below(4)];
    }
    seq[pos] = base;
}

/// 随机装配一条读段：随机填充 + 若干扩增子（正/反向、不同引物、不同插入长度）。
/// `clean_idx` 位置的扩增子保证不突变且插入 ≥ 21，因此当 `max_edits > 0` 时
/// 精确阶段必然找到有效配对，参考模型的朴素近似匹配只在定向用例中触发。
fn random_read(rng: &mut Rng, max_edits: u32) -> Vec<u8> {
    let lead = rng.below(16);
    let mut read = random_acgt(rng, lead);
    let n_amp = 1 + rng.below(3);
    let clean_idx = rng.below(n_amp);
    for i in 0..n_amp {
        if i > 0 {
            let gap = 1 + rng.below(10);
            read.extend(random_acgt(rng, gap));
        }
        let (f, r) = if rng.coin() { (F1, R1) } else { (F2, R2) };
        let ins_len = if i == clean_idx {
            [40, 80][rng.below(2)]
        } else {
            [40, 80, 21, 12, 5][rng.below(5)]
        };
        let insert = random_acgt(rng, ins_len);
        let mut amp = if rng.coin() {
            fwd_amplicon(f, r, &insert)
        } else {
            rev_amplicon(f, r, &insert)
        };
        if i != clean_idx && max_edits > 0 && rng.coin() {
            let subs = 1 + rng.below(max_edits as usize);
            let mut last = usize::MAX;
            for _ in 0..subs {
                let mut pos = rng.below(20);
                while pos == last {
                    pos = rng.below(20);
                }
                last = pos;
                mutate_base(&mut amp, pos, rng);
            }
        }
        read.extend_from_slice(&amp);
    }
    let trail = rng.below(16);
    read.extend(random_acgt(rng, trail));
    read
}

fn random_params(rng: &mut Rng, split_multi: bool) -> CutParams {
    CutParams {
        min_span: [40, 50, 60][rng.below(3)],
        max_span: [300, 800, 2000][rng.below(3)],
        min_inner_len: [5, 15, 30][rng.below(3)],
        max_edits: [0, 1, 2][rng.below(3)],
        trim_primer: rng.coin(),
        normalize_orientation: true,
        seed_len: 12,
        split_multi,
    }
}

// ---------------------------------------------------------------------------
// 参考模型（规约 S-MODEL）。
// ---------------------------------------------------------------------------

/// 规约中的候选配对。
#[derive(Debug, Clone, Copy)]
struct SpecPair {
    primer_idx: usize,
    orient: Orient,
    left: Hit,
    right: Hit,
    span: usize,
    edits: u32,
    matched_bases: usize,
}

/// 独立参考模型：直接按规约 §2 的数学定义实现。
struct Spec {
    patterns: Vec<Vec<u8>>,
    params: CutParams,
}

impl Spec {
    fn new(primers: &[Primer], params: CutParams) -> Self {
        let mut patterns = Vec::with_capacity(primers.len() * 4);
        for primer in primers {
            let f = primer.forward.as_bytes().to_vec();
            let r = primer.reverse.as_bytes().to_vec();
            // 布局：F-left, F-right, R-left, R-right（与 Matcher 布局定义一致）。
            patterns.push(f.clone());
            patterns.push(dna::reverse_complement(&r));
            patterns.push(dna::reverse_complement(&f));
            patterns.push(r);
        }
        Self { patterns, params }
    }

    /// (S-HIT) 精确命中：对每个模式做暴力全位置扫描，按 (start, end, edits) 排序。
    fn exact_hits(&self, read: &[u8]) -> Vec<Vec<Hit>> {
        let mut hits = vec![Vec::new(); self.patterns.len()];
        for (idx, pattern) in self.patterns.iter().enumerate() {
            if pattern.len() > read.len() {
                continue;
            }
            for start in 0..=read.len() - pattern.len() {
                if &read[start..start + pattern.len()] == pattern.as_slice() {
                    hits[idx].push(Hit {
                        start,
                        end: start + pattern.len() - 1,
                        edits: 0,
                    });
                }
            }
            hits[idx].sort_unstable_by_key(|hit| (hit.start, hit.end, hit.edits));
        }
        hits
    }

    /// (S-HIT~) 近似命中：每个终点取最小编辑距离。
    /// `best_only = true`：全局只保留达到全局最优距离且 ≤ max_edits 的终点；
    /// `best_only = false`（split-multi 阈值语义）：保留所有 d_end ≤ max_edits 的终点。
    /// 再收回各终点上达到该终点最小距离的全部起点。
    fn approx_hits(&self, read: &[u8]) -> Vec<Vec<Hit>> {
        self.approx_hits_impl(read, true)
    }

    fn approx_hits_below(&self, read: &[u8]) -> Vec<Vec<Hit>> {
        self.approx_hits_impl(read, false)
    }

    fn approx_hits_impl(&self, read: &[u8], best_only: bool) -> Vec<Vec<Hit>> {
        let k = self.params.max_edits.min(63) as usize;
        let mut hits = vec![Vec::new(); self.patterns.len()];
        for (idx, pattern) in self.patterns.iter().enumerate() {
            if pattern.is_empty() || pattern.len() > 63 {
                continue;
            }
            let m = pattern.len();
            let mut d_end = vec![usize::MAX; read.len()];
            for start in 0..read.len() {
                // 对固定起点逐列扩展 b = read[start..=end]，列向量即 D[·][L]。
                let mut column: Vec<usize> = (0..=m).collect();
                for len in 1..=m + k {
                    let end = start + len - 1;
                    if end >= read.len() {
                        break;
                    }
                    let base = read[end];
                    let mut next = vec![0usize; m + 1];
                    next[0] = len;
                    for i in 1..=m {
                        next[i] = (next[i - 1] + 1)
                            .min(column[i] + 1)
                            .min(column[i - 1] + usize::from(pattern[i - 1] != base));
                    }
                    column = next;
                    if len.abs_diff(m) > k {
                        continue;
                    }
                    d_end[end] = d_end[end].min(column[m]);
                }
            }
            let best = d_end.iter().copied().min().unwrap_or(usize::MAX);
            if best_only && (best == usize::MAX || best > self.params.max_edits as usize) {
                continue;
            }
            for end in 0..read.len() {
                let distance = d_end[end];
                if distance == usize::MAX || distance > self.params.max_edits as usize {
                    continue;
                }
                if best_only && distance != best {
                    continue;
                }
                let lo = end.saturating_sub(m + k);
                for start in lo..=end {
                    let len = end - start + 1;
                    if len.abs_diff(m) > k {
                        continue;
                    }
                    if edit_distance(pattern, &read[start..=end]) == Some(distance) {
                        hits[idx].push(Hit {
                            start,
                            end,
                            edits: distance as u32,
                        });
                    }
                }
            }
            hits[idx].sort_unstable_by_key(|hit| (hit.start, hit.end, hit.edits));
        }
        hits
    }

    /// (S-ANCHOR) 锚定：命中起点本身精确匹配 → 窗口内最左精确出现 → 对角线最长游程 → 近似起点。
    fn anchor(&self, read: &[u8], pattern: &[u8], approx_start: usize) -> (usize, AnchorKind) {
        if pattern.is_empty() {
            return (approx_start, AnchorKind::Approx);
        }
        if approx_start + pattern.len() <= read.len()
            && &read[approx_start..approx_start + pattern.len()] == pattern
        {
            return (approx_start, AnchorKind::Exact);
        }
        let window_start = approx_start.saturating_sub(ANCHOR_WINDOW);
        let window_end = (approx_start + pattern.len() + ANCHOR_WINDOW).min(read.len());
        if window_end >= window_start + pattern.len() {
            for offset in 0..=(window_end - window_start - pattern.len()) {
                if &read[window_start + offset..window_start + offset + pattern.len()] == pattern {
                    return (window_start + offset, AnchorKind::Exact);
                }
            }
        }
        let diagonal_start = approx_start.saturating_sub(PARTIAL_WINDOW);
        let diagonal_end = approx_start + PARTIAL_WINDOW;
        let (mut best_run, mut best_start, mut best_distance) = (0_usize, approx_start, usize::MAX);
        for diagonal in diagonal_start..=diagonal_end {
            let distance = diagonal.abs_diff(approx_start);
            let mut run = 0_usize;
            for (offset, &expected) in pattern.iter().enumerate() {
                let pos = diagonal + offset;
                if pos < read.len() && read[pos] == expected {
                    run += 1;
                    if run > best_run || (run == best_run && distance < best_distance) {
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

    /// (S-SELECT) 配对选择：按 (edits, !matched_bases, span) 取最优，枚举序先者胜。
    fn select(&self, hits: &[Vec<Hit>], blocked: &[(usize, usize)]) -> Option<(SpecPair, usize)> {
        let mut best: Option<SpecPair> = None;
        let mut pairable = 0_usize;
        for primer_idx in 0..self.patterns.len() / 4 {
            let mut has_pair = false;
            for orient in Orient::all() {
                let li = Matcher::pattern_index(primer_idx, orient, Side::Left);
                let ri = Matcher::pattern_index(primer_idx, orient, Side::Right);
                for &l in &hits[li] {
                    for &r in &hits[ri] {
                        let ordered = match orient {
                            Orient::Forward => r.start >= l.start,
                            Orient::Reverse => l.start >= r.start,
                        };
                        if !ordered {
                            continue;
                        }
                        let span = match orient {
                            Orient::Forward => r.end - l.start + 1,
                            Orient::Reverse => l.end - r.start + 1,
                        };
                        if span < self.params.min_span || span > self.params.max_span {
                            continue;
                        }
                        let candidate = SpecPair {
                            primer_idx,
                            orient,
                            left: l,
                            right: r,
                            span,
                            edits: l.edits + r.edits,
                            matched_bases: self.patterns[li].len() + self.patterns[ri].len(),
                        };
                        if !blocked.is_empty() {
                            let (lo, hi) = spec_pair_span(&candidate);
                            if blocked.iter().any(|&(b0, b1)| lo < b1 && hi >= b0) {
                                continue;
                            }
                        }
                        has_pair = true;
                        let better = match &best {
                            None => true,
                            Some(b) => {
                                (
                                    candidate.edits,
                                    Reverse(candidate.matched_bases),
                                    candidate.span,
                                ) < (b.edits, Reverse(b.matched_bases), b.span)
                            }
                        };
                        if better {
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

    /// (S-CUT) 切割：按规约表计算 inner/product，依次应用边界与长度检查。
    fn cut(
        &self,
        read: &[u8],
        pair: &SpecPair,
    ) -> Result<(Matched, (usize, usize)), UnmatchedReason> {
        let li = Matcher::pattern_index(pair.primer_idx, pair.orient, Side::Left);
        let ri = Matcher::pattern_index(pair.primer_idx, pair.orient, Side::Right);
        let (p, anchor_left) = self.anchor(read, &self.patterns[li], pair.left.start);
        let (q, anchor_right) = self.anchor(read, &self.patterns[ri], pair.right.start);
        let left_end = pair.left.end + 1;
        let right_end = pair.right.end + 1;
        let (inner_start, inner_end, product_start, product_end) = match pair.orient {
            Orient::Forward => (left_end, q, p, right_end),
            Orient::Reverse => (right_end, p, q, left_end),
        };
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

    /// (S-MAIN) 主语义。返回（结果，全部尝试的消费区间轨迹，逐片段消费区间）。
    fn classify(&self, read: &[u8]) -> ClassifyResult {
        let mut hits = self.exact_hits(read);
        let mut approx_run = false;
        let mut found = self.select(&hits, &[]);
        let mut rescued = false;
        if found.is_none() && self.params.max_edits > 0 {
            hits = self.approx_hits(read);
            approx_run = true;
            found = self.select(&hits, &[]);
            if found.is_none() && self.params.split_multi {
                hits = self.approx_hits_below(read);
                found = self.select(&hits, &[]);
            }
            rescued = found.is_some();
        }
        let Some((pair, pairable)) = found else {
            let reason = if hits.iter().all(Vec::is_empty) {
                UnmatchedReason::NoPrimerHits
            } else {
                UnmatchedReason::NoValidPair
            };
            return (
                Outcome::Unmatched(Unmatched {
                    reason,
                    rescued: false,
                    multi_pair: false,
                }),
                Vec::new(),
                Vec::new(),
            );
        };
        let multi_pair = !self.params.split_multi && pairable > 1;

        let mut attempts = Vec::new();
        let mut fragment_consumed = Vec::new();

        if !self.params.split_multi {
            let (mut matched, consumed) = match self.cut(read, &pair) {
                Ok(result) => result,
                Err(reason) => {
                    return (
                        Outcome::Unmatched(Unmatched {
                            reason,
                            rescued,
                            multi_pair,
                        }),
                        Vec::new(),
                        Vec::new(),
                    );
                }
            };
            attempts.push(consumed);
            fragment_consumed.push(consumed);
            matched.rescued = rescued;
            matched.multi_pair = multi_pair;
            return (Outcome::Matched(matched), attempts, fragment_consumed);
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
                attempts.push(consumed);
                fragment_consumed.push(consumed);
            }
            Err(reason) => {
                first_failure = Some(reason);
                failures += 1;
                let (lo, hi) = spec_pair_span(&pair);
                let region = (lo, hi + 1);
                consumed_regions.push(region);
                attempts.push(region);
            }
        }
        let mut threshold_ready = false;
        loop {
            if approx_run && !threshold_ready && self.params.max_edits > 0 {
                let masked = spec_mask_consumed(read, &consumed_regions);
                hits = self.approx_hits_below(&masked);
                threshold_ready = true;
            }
            let mut found = self.select(&hits, &consumed_regions);
            let mut loop_rescued = false;
            if found.is_none() && self.params.max_edits > 0 && !approx_run {
                let masked = spec_mask_consumed(read, &consumed_regions);
                hits = self.approx_hits_below(&masked);
                approx_run = true;
                threshold_ready = true;
                found = self.select(&hits, &consumed_regions);
                loop_rescued = found.is_some();
            }
            let Some((pair, _)) = found else {
                break;
            };
            if fragments.len() + failures as usize >= MAX_FRAGMENTS {
                truncated = true;
                break;
            }
            let cut = self.cut(read, &pair);
            match cut {
                Ok((mut fragment, consumed)) => {
                    // (S3 守卫) 锚定移位可能使输出越出配对跨度；夹取到与既有
                    // 片段输出互不相交的范围，两个片段都保留。
                    let mut start = fragment.output_start;
                    let mut end = fragment.output_end;
                    let mut keep = true;
                    for f in fragments.iter() {
                        if start < f.output_end && f.output_start < end {
                            if start >= f.output_start {
                                start = f.output_end;
                            } else if end <= f.output_end {
                                end = f.output_start;
                            } else {
                                keep = false;
                                break;
                            }
                        }
                    }
                    if keep && start < end {
                        fragment.output_start = start;
                        fragment.output_end = end;
                        fragment.rescued = loop_rescued || pair.edits > 0;
                        fragments.push(fragment);
                        consumed_regions.push(consumed);
                        attempts.push(consumed);
                        fragment_consumed.push(consumed);
                    } else {
                        failures += 1;
                        let (lo, hi) = spec_pair_span(&pair);
                        let region = (lo, hi + 1);
                        consumed_regions.push(region);
                        attempts.push(region);
                    }
                }
                Err(_) => {
                    failures += 1;
                    let (lo, hi) = spec_pair_span(&pair);
                    let region = (lo, hi + 1);
                    consumed_regions.push(region);
                    attempts.push(region);
                }
            }
        }
        if fragments.is_empty() {
            return (
                Outcome::Unmatched(Unmatched {
                    reason: first_failure.expect("split path made at least one cut attempt"),
                    rescued,
                    multi_pair,
                }),
                attempts,
                fragment_consumed,
            );
        }
        if fragments.len() == 1 && failures == 0 {
            let mut matched = fragments[0];
            matched.multi_pair = multi_pair;
            (Outcome::Matched(matched), attempts, fragment_consumed)
        } else {
            (
                Outcome::Multi(MultiMatched {
                    fragments,
                    failures,
                    truncated,
                }),
                attempts,
                fragment_consumed,
            )
        }
    }
}

/// (S-PAIR) 配对闭跨度。
fn spec_pair_span(pair: &SpecPair) -> (usize, usize) {
    (
        pair.left.start.min(pair.right.start),
        pair.left.end.max(pair.right.end),
    )
}

/// 把已消费区间替换为非 DNA 字节（0），用于 split-multi 阈值近似重算。
fn spec_mask_consumed(read: &[u8], consumed: &[(usize, usize)]) -> Vec<u8> {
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

/// 全编辑距离（小规模专用）。
fn edit_distance(a: &[u8], b: &[u8]) -> Option<usize> {
    let (m, n) = (a.len(), b.len());
    if m == 0 || n == 0 {
        return None;
    }
    let mut previous: Vec<usize> = (0..=n).collect();
    let mut current = vec![0_usize; n + 1];
    for i in 1..=m {
        current[0] = i;
        for j in 1..=n {
            current[j] = (previous[j - 1] + usize::from(a[i - 1] != b[j - 1]))
                .min(previous[j] + 1)
                .min(current[j - 1] + 1);
        }
        std::mem::swap(&mut previous, &mut current);
    }
    Some(previous[n])
}

// ---------------------------------------------------------------------------
// 性质检查与差分比较。
// ---------------------------------------------------------------------------

fn same_matched(a: &Matched, b: &Matched) -> bool {
    a.primer_idx == b.primer_idx
        && a.orient == b.orient
        && a.output_start == b.output_start
        && a.output_end == b.output_end
        && a.reverse_output == b.reverse_output
        && a.inner_len == b.inner_len
        && a.rescued == b.rescued
        && a.multi_pair == b.multi_pair
        && a.anchor_left == b.anchor_left
        && a.anchor_right == b.anchor_right
}

fn same_matched_ignoring_multi_pair(a: &Matched, b: &Matched) -> bool {
    let mut a = *a;
    let mut b = *b;
    a.multi_pair = false;
    b.multi_pair = false;
    same_matched(&a, &b)
}

fn fragments_of(outcome: &Outcome) -> Vec<Matched> {
    match outcome {
        Outcome::Matched(m) => vec![*m],
        Outcome::Multi(m) => m.fragments.clone(),
        Outcome::Unmatched(_) => Vec::new(),
    }
}

/// (S10) 实现输出与规约输出逐字段一致。
fn assert_outcomes_equal(got: &Outcome, want: &Outcome, ctx: &str) {
    match (got, want) {
        (Outcome::Unmatched(a), Outcome::Unmatched(b)) => {
            assert!(
                a.reason == b.reason && a.rescued == b.rescued && a.multi_pair == b.multi_pair,
                "S10 Unmatched mismatch ({ctx})\n  got  {a:?}\n  want {b:?}"
            );
        }
        (Outcome::Matched(a), Outcome::Matched(b)) => {
            assert!(
                same_matched(a, b),
                "S10 Matched mismatch ({ctx})\n  got  {a:?}\n  want {b:?}"
            );
        }
        (Outcome::Multi(a), Outcome::Multi(b)) => {
            assert!(
                a.failures == b.failures
                    && a.truncated == b.truncated
                    && a.fragments.len() == b.fragments.len()
                    && a.fragments
                        .iter()
                        .zip(&b.fragments)
                        .all(|(x, y)| same_matched(x, y)),
                "S10 Multi mismatch ({ctx})\n  got  {a:?}\n  want {b:?}"
            );
        }
        _ => panic!("S10 outcome kind mismatch ({ctx})\n  got  {got:?}\n  want {want:?}"),
    }
}

/// (S1, S2, S3, S6) 轨迹不变量。
fn check_invariants(
    read: &[u8],
    params: &CutParams,
    outcome: &Outcome,
    trace: &[(usize, usize)],
    fragment_consumed: &[(usize, usize)],
    ctx: &str,
) {
    let n = read.len();
    let fragments = fragments_of(outcome);

    // S1 良构性。
    for f in &fragments {
        assert!(
            f.output_start < f.output_end && f.output_end <= n,
            "S1 ill-formed fragment ({ctx}): {f:?}"
        );
        assert!(
            f.inner_len >= params.min_inner_len,
            "S1 inner_len below minimum ({ctx}): {f:?}"
        );
    }
    for &(start, end) in trace {
        assert!(
            start < end && end <= n,
            "S6 ill-formed trace region ({ctx}): {start}..{end}"
        );
    }

    // S6 尝试次数与容量。
    let expected_attempts = match outcome {
        Outcome::Matched(_) => Some(1),
        Outcome::Multi(m) => Some(m.fragments.len() + m.failures as usize),
        // Unmatched 不携带失败计数；split-multi 首次失败隔离后轨迹可含
        // 若干失败封堵区间，仅检查其不超过尝试预算。
        Outcome::Unmatched(_) => None,
    };
    match expected_attempts {
        Some(expected) => assert_eq!(
            trace.len(),
            expected,
            "S6 attempt count mismatch ({ctx}): trace={:?} outcome={outcome:?}",
            trace
        ),
        None => assert!(
            trace.len() <= max_fragments(),
            "S6 Unmatched trace exceeds attempt budget ({ctx}): {}",
            trace.len()
        ),
    }
    assert!(
        fragments.len() <= max_fragments(),
        "S6 fragment cap exceeded ({ctx}): {}",
        fragments.len()
    );
    if let Outcome::Multi(m) = outcome {
        let attempts_used = m.fragments.len() + m.failures as usize;
        assert!(
            attempts_used <= max_fragments(),
            "S6 attempt budget exceeded ({ctx}): {} fragments + {} failures",
            m.fragments.len(),
            m.failures
        );
        if m.truncated {
            assert_eq!(
                attempts_used,
                max_fragments(),
                "S6 truncated without reaching the attempt budget ({ctx}): \
                 {} fragments + {} failures",
                m.fragments.len(),
                m.failures
            );
        }
    }

    // S3 无重复提取：输出区间两两不相交。
    for i in 0..fragments.len() {
        for j in i + 1..fragments.len() {
            let a = &fragments[i];
            let b = &fragments[j];
            assert!(
                a.output_end <= b.output_start || b.output_end <= a.output_start,
                "S3 overlapping fragment outputs ({ctx}): {a:?} vs {b:?}"
            );
        }
    }

    // S2 包含性：输出区间 ⊆ 该片段自身消费区间。精确模式恒成立；近似模式在
    // 引物长度满足 L - max_edits ≥ PARTIAL_WINDOW 时亦成立（本套件引物长 20，
    // max_edits ≤ 2）。夹取只会缩小输出，不会破坏包含性。
    assert_eq!(
        fragments.len(),
        fragment_consumed.len(),
        "S2 fragment/consumed alignment mismatch ({ctx})"
    );
    for (f, &(start, end)) in fragments.iter().zip(fragment_consumed) {
        assert!(
            start <= f.output_start && f.output_end <= end,
            "S2 output escapes consumed region ({ctx}): {f:?} vs {start}..{end}"
        );
    }
}

/// 端到端验证一条读段：差分（S10）+ 轨迹不变量（S1–S3, S6）+ 耗尽性（S4）+ 确定性（S7）。
fn verify_read(read: &[u8], primers: &[Primer], params: CutParams, ctx: &str) -> Outcome {
    let mut cutter = Cutter::new(primers, params).unwrap();
    let (outcome, trace) = classify_traced(&mut cutter, read);

    let spec = Spec::new(primers, params);
    let (spec_outcome, spec_trace, spec_fragment_consumed) = spec.classify(read);
    assert_outcomes_equal(&outcome, &spec_outcome, ctx);
    assert_eq!(trace, spec_trace, "S10 attempt trace mismatch ({ctx})");

    check_invariants(
        read,
        &params,
        &outcome,
        &trace,
        &spec_fragment_consumed,
        ctx,
    );

    // S4 耗尽性：抽取已开始（Matched/Multi）且未截断时，封堵集之外不存在可提取配对。
    // 首次切割即失败（Unmatched）时读段被整体放弃，不承诺耗尽性。
    if params.split_multi && !matches!(outcome, Outcome::Unmatched(_)) {
        let still_available = cutter.select_pair(&trace).is_some();
        let truncated = matches!(&outcome, Outcome::Multi(m) if m.truncated);
        assert!(
            !still_available || truncated,
            "S4 exhaustion violated ({ctx}): a pair remains outside the consumed regions"
        );
    }

    // S7 确定性。
    let mut cutter2 = Cutter::new(primers, params).unwrap();
    let outcome2 = cutter2.classify(read);
    assert_outcomes_equal(&outcome, &outcome2, &format!("{ctx} [determinism]"));

    outcome
}

fn ctx_of(label: &str, read: &[u8]) -> String {
    format!("case={label}; read={}", String::from_utf8_lossy(read))
}

/// 在失败信息中附带参数，便于精确复现。
fn ctx_with_params(label: &str, read: &[u8], params: &CutParams) -> String {
    format!("{}; params={params:?}", ctx_of(label, read))
}

// ---------------------------------------------------------------------------
// 验证测试。
// ---------------------------------------------------------------------------

/// 随机读段差分验证（S1, S3, S4, S6, S7, S8, S10）。
#[test]
fn randomized_reads_conform_to_the_spec_model() {
    let primers = panel();
    let mut rng = Rng::new(0x5EED_2026);
    let mut saw_failure_isolation = false;
    for iter in 0..1500 {
        let max_edits = [0_u32, 1, 2][rng.below(3)];
        let mut params = random_params(&mut rng, true);
        params.max_edits = max_edits;
        let read = random_read(&mut rng, max_edits);
        let ctx = ctx_with_params(&format!("iter={iter}"), &read, &params);
        let outcome = verify_read(&read, &primers, params, &ctx);
        if let Outcome::Multi(m) = &outcome {
            if m.failures > 0 && !m.fragments.is_empty() {
                saw_failure_isolation = true;
            }
        }
    }
    // S8 失败隔离场景确实被覆盖。
    assert!(
        saw_failure_isolation,
        "S8 scenario (failures alongside fragments) never exercised"
    );
}

/// (S9) 模式兼容：单片段模式与规约一致，且多模式首片段与单模式片段一致。
#[test]
fn split_mode_is_compatible_with_single_mode() {
    let primers = panel();
    let mut rng = Rng::new(0x9E37_79B9);
    for iter in 0..800 {
        let max_edits = [0_u32, 0, 2][rng.below(3)];
        let mut single = random_params(&mut rng, false);
        single.max_edits = max_edits;
        let mut multi = single;
        multi.split_multi = true;
        let read = random_read(&mut rng, max_edits);
        let ctx = ctx_of(&format!("iter={iter}"), &read);

        let mut single_cutter = Cutter::new(&primers, single).unwrap();
        let single_outcome = single_cutter.classify(&read);
        let (spec_single, _, _) = Spec::new(&primers, single).classify(&read);
        assert_outcomes_equal(&single_outcome, &spec_single, &ctx);

        let mut multi_cutter = Cutter::new(&primers, multi).unwrap();
        let (multi_outcome, _trace) = classify_traced(&mut multi_cutter, &read);
        let (spec_multi, _, _) = Spec::new(&primers, multi).classify(&read);
        assert_outcomes_equal(&multi_outcome, &spec_multi, &ctx);

        // 跨模式：split-multi 若首片段存在，必须与单模式片段一致；单模式
        // 因首次切割失败返回 Unmatched 时，split-multi 可跳过该失败并提取
        // 读段上其它扩增子（首次失败隔离），这是唯一允许的 (None, Some) 情形。
        let single_fragments = fragments_of(&single_outcome);
        let multi_fragments = fragments_of(&multi_outcome);
        match (single_fragments.first(), multi_fragments.first()) {
            (Some(a), Some(b)) => {
                assert!(
                    same_matched_ignoring_multi_pair(a, b),
                    "S9 first fragment differs between modes ({ctx})"
                );
            }
            (None, None) => {}
            (None, Some(_)) => {
                let failed_cut = matches!(
                    single_outcome,
                    Outcome::Unmatched(Unmatched {
                        reason: UnmatchedReason::BoundaryAnomaly
                            | UnmatchedReason::InnerTooShort
                            | UnmatchedReason::NoValidPair,
                        ..
                    })
                );
                assert!(
                    failed_cut,
                    "S9 single mode had no fragment without a cut failure or approx miss ({ctx}): \
                     {single_outcome:?}"
                );
            }
            (Some(_), None) => {
                panic!("S9 split mode lost the single-mode first fragment ({ctx})")
            }
        }
    }
}

/// 穷举：单扩增子的边界组合（前导/尾部填充 × 插入长度 × 方向 × 参数）。
#[test]
fn exhaustive_single_amplicon_boundaries() {
    let primers = panel();
    let mut case = 0;
    for lead in 0..=6 {
        for ins_len in [10_usize, 15, 21] {
            for trail in 0..=6 {
                for rev in [false, true] {
                    for min_inner in [5_usize, 15] {
                        for trim in [true, false] {
                            let insert = cycle_seq(ins_len);
                            let amp = if rev {
                                rev_amplicon(F1, R1, &insert)
                            } else {
                                fwd_amplicon(F1, R1, &insert)
                            };
                            let mut read = vec![b'T'; lead];
                            read.extend_from_slice(&amp);
                            read.extend(vec![b'A'; trail]);
                            let params = CutParams {
                                min_span: 50,
                                max_span: 800,
                                min_inner_len: min_inner,
                                max_edits: 0,
                                trim_primer: trim,
                                normalize_orientation: true,
                                seed_len: 12,
                                split_multi: true,
                            };
                            let ctx = ctx_of(&format!("single-boundary case={case}"), &read);
                            verify_read(&read, &primers, params, &ctx);
                            case += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(case >= 500, "exhaustive grid unexpectedly small: {case}");
}

/// 穷举：双扩增子拓扑全组合（引物 × 插入 × 间隔 × 方向 × 参数）。
#[test]
fn exhaustive_two_amplicon_topologies() {
    let primers = panel();
    let amplicons = |t: usize, rev: bool, insert: &[u8]| {
        let (f, r) = if t == 0 { (F1, R1) } else { (F2, R2) };
        if rev {
            rev_amplicon(f, r, insert)
        } else {
            fwd_amplicon(f, r, insert)
        }
    };
    let mut case = 0;
    // 注：精确模式下 InnerTooShort 的失败配对跨度必小于任何成功配对（inner = span-40），
    // 因此总是先被选中并导致整个读段被放弃；失败与片段共存的场景（S8）只能经近似
    // 救援产生，由 approximate_rescue 与随机测试覆盖。
    for t1 in 0..2 {
        for t2 in 0..2 {
            for i1 in [21_usize, 12, 4] {
                for i2 in [21_usize, 12, 4] {
                    for gap in [1_usize, 3, 7] {
                        for rev1 in [false, true] {
                            for rev2 in [false, true] {
                                for min_inner in [5_usize, 15] {
                                    let mut read = b"TT".to_vec();
                                    read.extend(amplicons(t1, rev1, &cycle_seq(i1)));
                                    read.extend(vec![b'G'; gap]);
                                    read.extend(amplicons(t2, rev2, &cycle_seq(i2)));
                                    read.extend_from_slice(b"AA");
                                    let params = CutParams {
                                        min_span: 50,
                                        max_span: 800,
                                        min_inner_len: min_inner,
                                        max_edits: 0,
                                        trim_primer: true,
                                        normalize_orientation: true,
                                        seed_len: 12,
                                        split_multi: true,
                                    };
                                    let ctx = ctx_of(&format!("two-amp case={case}"), &read);
                                    verify_read(&read, &primers, params, &ctx);
                                    case += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(case >= 800, "exhaustive grid unexpectedly small: {case}");
}

/// 穷举：两条模式实例在 40bp 读段内的所有位置摆放 × 全模式组合 × 两种填充。
/// 覆盖重叠实例、微小/无效跨度、边界异常、封堵与锚定窗口的极端情形。
#[test]
fn exhaustive_instance_placements() {
    let primers = panel();
    let patterns: Vec<Vec<u8>> = vec![
        F1.to_vec(),
        dna::reverse_complement(R1),
        dna::reverse_complement(F1),
        R1.to_vec(),
        F2.to_vec(),
        dna::reverse_complement(R2),
        dna::reverse_complement(F2),
        R2.to_vec(),
    ];
    let params = CutParams {
        min_span: 30,
        max_span: 200,
        min_inner_len: 5,
        max_edits: 0,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let n = 40;
    let mut case = 0;
    for filler_variant in 0..2 {
        for p1 in 0..=n - 20 {
            for p2 in p1 + 1..=n - 20 {
                for ia in 0..patterns.len() {
                    for ib in 0..patterns.len() {
                        let mut read = match filler_variant {
                            0 => vec![b'A'; n],
                            _ => (0..n).map(|i| b"ACGT"[i % 4]).collect(),
                        };
                        read[p1..p1 + 20].copy_from_slice(&patterns[ia]);
                        read[p2..p2 + 20].copy_from_slice(&patterns[ib]);
                        let ctx = ctx_of(&format!("placement case={case}"), &read);
                        verify_read(&read, &primers, params, &ctx);
                        case += 1;
                    }
                }
            }
        }
    }
    assert!(case >= 20_000, "exhaustive grid unexpectedly small: {case}");
}

/// 穷举：串联拷贝与容量上限（含 63/64/65 份的截断边界）。
#[test]
fn exhaustive_tandem_copies_and_cap() {
    let primers = panel();
    let amp = fwd_amplicon(F1, R1, &cycle_seq(21));
    for gap in [1_usize, 3, 7, 20, 25] {
        for copies in [1_usize, 2, 3, 5] {
            let mut read = b"TT".to_vec();
            for i in 0..copies {
                if i > 0 {
                    read.extend(vec![b'T'; gap]);
                }
                read.extend_from_slice(&amp);
            }
            read.extend_from_slice(b"AA");
            let params = CutParams {
                min_span: 50,
                max_span: 800,
                min_inner_len: 15,
                max_edits: 0,
                trim_primer: true,
                normalize_orientation: true,
                seed_len: 12,
                split_multi: true,
            };
            let ctx = ctx_of(&format!("tandem gap={gap} copies={copies}"), &read);
            let outcome = verify_read(&read, &primers, params, &ctx);
            let fragments = fragments_of(&outcome).len();
            assert_eq!(fragments, copies, "tandem copy count mismatch ({ctx})");
        }
    }
    // 容量边界：63（不截断）、64（恰好装满）、65（截断）。
    for copies in [63_usize, 64, 65] {
        let mut read = b"TT".to_vec();
        for i in 0..copies {
            if i > 0 {
                read.extend_from_slice(b"TTTT");
            }
            read.extend_from_slice(&amp);
        }
        read.extend_from_slice(b"AA");
        let params = CutParams {
            min_span: 50,
            max_span: 800,
            min_inner_len: 15,
            max_edits: 0,
            trim_primer: true,
            normalize_orientation: true,
            seed_len: 12,
            split_multi: true,
        };
        let ctx = ctx_of(&format!("cap copies={copies}"), &read);
        let outcome = verify_read(&read, &primers, params, &ctx);
        let expected = copies.min(max_fragments());
        let fragments = fragments_of(&outcome).len();
        assert_eq!(fragments, expected, "cap fragment count mismatch ({ctx})");
        if let Outcome::Multi(m) = &outcome {
            assert_eq!(
                m.truncated,
                copies > max_fragments(),
                "cap truncated flag ({ctx})"
            );
        }
    }
}

/// 定向近似救援用例 + 随机突变短读段差分验证（近似阶段语义）。
#[test]
fn approximate_rescue_conforms_to_the_spec_model() {
    let primers = panel();
    let base = |max_edits: u32| CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };

    // 1) 单扩增子，F 引物 1 个替换，max_edits=1 → rescued 单片段。
    let mut read = b"TTTT".to_vec();
    let mut amp = fwd_amplicon(F1, R1, &cycle_seq(21));
    amp[7] = b'G';
    read.extend_from_slice(&amp);
    read.extend_from_slice(b"AA");
    let ctx = ctx_of("approx-1sub", &read);
    let outcome = verify_read(&read, &primers, base(1), &ctx);
    let fragments = fragments_of(&outcome);
    assert_eq!(fragments.len(), 1);
    assert!(fragments[0].rescued, "expected a rescued fragment ({ctx})");

    // 2) 双扩增子：P1 精确 + P2 两个替换，max_edits=2 → 2 片段，第二个 rescued。
    let mut read = b"TTTT".to_vec();
    read.extend_from_slice(&fwd_amplicon(F1, R1, &cycle_seq(21)));
    read.extend_from_slice(b"GG");
    let mut amp = fwd_amplicon(F2, R2, &cycle_seq(21));
    amp[3] = b'T';
    amp[11] = b'A';
    read.extend_from_slice(&amp);
    read.extend_from_slice(b"AA");
    let ctx = ctx_of("approx-2amp-2sub", &read);
    let outcome = verify_read(&read, &primers, base(2), &ctx);
    let fragments = fragments_of(&outcome);
    assert_eq!(fragments.len(), 2);
    assert!(!fragments[0].rescued);
    assert!(fragments[1].rescued);

    // 3) 双扩增子：P1 精确 + P2 突变（真实替换）后 inner 过短 → failures=1，仅 1 片段。
    let mut read = b"TTTT".to_vec();
    read.extend_from_slice(&fwd_amplicon(F1, R1, &cycle_seq(21)));
    read.extend_from_slice(b"GG");
    let mut amp = fwd_amplicon(F2, R2, &cycle_seq(12));
    // F2 第 5 位原为 T、第 15 位原为 A，替换成不同碱基形成 2 个真实突变。
    assert_ne!(amp[5], b'C');
    amp[5] = b'C';
    assert_ne!(amp[15], b'G');
    amp[15] = b'G';
    read.extend_from_slice(&amp);
    read.extend_from_slice(b"AA");
    let ctx = ctx_of("approx-failed-cut", &read);
    let outcome = verify_read(&read, &primers, base(2), &ctx);
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.failures, 1);
            assert_eq!(m.fragments.len(), 1);
            assert!(!m.truncated);
        }
        other => panic!("expected a multi outcome with one failure ({ctx}): {other:?}"),
    }

    // 4) 无任何配对（精确与近似皆无）→ NoValidPair。
    let mut read = b"TTTT".to_vec();
    read.extend_from_slice(F1);
    read.extend(random_acgt(&mut Rng::new(7), 60));
    let ctx = ctx_of("approx-no-pair", &read);
    let outcome = verify_read(&read, &primers, base(2), &ctx);
    assert!(
        matches!(&outcome, Outcome::Unmatched(u) if u.reason == UnmatchedReason::NoValidPair),
        "expected NoValidPair ({ctx}): {outcome:?}"
    );

    // 5) 随机突变短读段（全部扩增子被突变 → 精确阶段必然失败 → 近似阶段被触发）。
    let mut rng = Rng::new(0xABCD_1234);
    for iter in 0..60 {
        let lead = rng.below(10);
        let mut read = random_acgt(&mut rng, lead);
        let n_amp = 1 + rng.below(2);
        for i in 0..n_amp {
            if i > 0 {
                let gap = 1 + rng.below(6);
                read.extend(random_acgt(&mut rng, gap));
            }
            let (f, r) = if rng.coin() { (F1, R1) } else { (F2, R2) };
            let insert = random_acgt(&mut rng, 40);
            let mut amp = if rng.coin() {
                fwd_amplicon(f, r, &insert)
            } else {
                rev_amplicon(f, r, &insert)
            };
            let subs = 1 + rng.below(2);
            for _ in 0..subs {
                let pos = rng.below(20);
                mutate_base(&mut amp, pos, &mut rng);
            }
            read.extend_from_slice(&amp);
        }
        let trail = rng.below(10);
        read.extend(random_acgt(&mut rng, trail));
        let max_edits = [1_u32, 2][rng.below(2)];
        let ctx = ctx_of(&format!("approx-random iter={iter}"), &read);
        verify_read(&read, &primers, base(max_edits), &ctx);
    }
}

/// 回归测试：形式化验证发现的 S3 缺陷（近似救援锚定移位导致片段输出重叠）。
/// 该读段上 P2 反向片段消费 [1,81)，P1 近似救援片段的 Partial 锚定曾把输出
/// 移到 [74,162)，与前者重叠 7 个碱基。修复后输出被夹取到 [81,162)，
/// 两个片段都保留、无重复碱基。
#[test]
fn overlapping_anchor_output_is_clamped_and_both_fragments_kept() {
    let primers = panel();
    let params = CutParams {
        min_span: 40,
        max_span: 800,
        min_inner_len: 5,
        max_edits: 1,
        trim_primer: false,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let read: Vec<u8> = b"AAATTCCGGAATTCCGGAATTGTCGTTACAGTATATAGGAACAAAGAATAGTGCCTTCATCGGCCTTAAGGCCTTAAGGCCCTTGCAAGCTTCCAAGCTTGCTGGATGGTCATAGACCCCAGGTGGGTATGTCGTCCTCGTGACGTACGTACGTACGTACGTCG".to_vec();
    let outcome = verify_read(&read, &primers, params, "regression: anchor-shift overlap");
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(
                m.failures, 0,
                "the overlapping cut must be clamped, not rejected"
            );
            assert_eq!(m.fragments.len(), 2, "both amplicons must be kept");
            assert_eq!(m.fragments[0].output_start, 1);
            assert_eq!(m.fragments[0].output_end, 81);
            assert_eq!(
                m.fragments[1].output_start, 81,
                "clamped to fragment A's end"
            );
            assert_eq!(m.fragments[1].output_end, 162);
        }
        other => panic!("unexpected outcome: {other:?}"),
    }
}

/// 形式化验证补强：容量上限是"切割尝试预算"（片段数 + 失败次数），
/// 且 truncated 仅在预算耗尽且仍存在可配对候选时为真。
#[test]
fn attempt_budget_with_failures_is_consistent() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 1,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let valid_p1 = fwd_amplicon(F1, R1, &cycle_seq(21));
    // P2 forward primer with one substitution; insert 12 bp => span 52 >= 50,
    // but inner 12 < 15, so the pair is found and the cut fails InnerTooShort.
    let mut short_p2 = fwd_amplicon(F2, R2, &cycle_seq(12));
    short_p2[10] = b'A';
    assert!(edit_distance(F2, &short_p2[..20]) == Some(1));

    // 1 valid fragment + 63 failing pairs = budget 64, exhausted exactly at
    // the last failing attempt, so no pair remains: not truncated.
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&valid_p1);
    for _ in 0..63 {
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(&short_p2);
    }
    read.extend_from_slice(b"AA");
    let mut cutter = Cutter::new(&primers, params).unwrap();
    let (outcome, trace) = classify_traced(&mut cutter, &read);
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.fragments.len(), 1);
            assert_eq!(m.failures, 63);
            assert!(
                !m.truncated,
                "budget exhausted with no pair left is not truncation"
            );
            assert_eq!(trace.len(), 64);
        }
        other => panic!("expected Multi, got {other:?}"),
    }

    // 1 valid fragment + 64 failing pairs: the 64th pair is still available
    // when the budget is reached, so truncated is set with only 1 fragment.
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&valid_p1);
    for _ in 0..64 {
        read.extend_from_slice(b"TTTT");
        read.extend_from_slice(&short_p2);
    }
    read.extend_from_slice(b"AA");
    let mut cutter = Cutter::new(&primers, params).unwrap();
    let (outcome, trace) = classify_traced(&mut cutter, &read);
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.fragments.len(), 1);
            assert_eq!(m.failures, 63);
            assert!(
                m.truncated,
                "an available pair was blocked by the attempt budget"
            );
            assert_eq!(trace.len(), 64);
        }
        other => panic!("expected Multi, got {other:?}"),
    }

    // 63 valid fragments + 1 failing pair: budget exhausted exactly at the
    // failing attempt, no pair remains => truncated is false.
    let mut read = b"TT".to_vec();
    for i in 0..63 {
        if i > 0 {
            read.extend_from_slice(b"TTTT");
        }
        read.extend_from_slice(&valid_p1);
    }
    read.extend_from_slice(b"TTTT");
    read.extend_from_slice(&short_p2);
    read.extend_from_slice(b"AA");
    let mut cutter = Cutter::new(&primers, params).unwrap();
    let (outcome, trace) = classify_traced(&mut cutter, &read);
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.fragments.len(), 63);
            assert_eq!(m.failures, 1);
            assert!(!m.truncated);
            assert_eq!(trace.len(), 64);
        }
        other => panic!("expected Multi, got {other:?}"),
    }
}

/// 回归测试：精确命中的引物模式在窗口内存在重叠重复出现时，anchor 必须优先
/// 命中自身的起点，不能左漂到窗口内更早的周期重复，否则输出会吞入前一扩增子
/// 之后的间隔序列、并让相邻片段的消费区间重叠。F1 = ACGT*5 周期为 4；在
/// 第一扩增子后放 "CGT" 间隔时，第二扩增子的 F1 起点前 4 bp 处出现完整 F1。
#[test]
fn exact_periodic_primer_anchor_stays_at_the_selected_hit() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 0,
        trim_primer: false,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let amp = fwd_amplicon(F1, R1, &cycle_seq(21));
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&amp);
    read.extend_from_slice(b"CGT");
    read.extend_from_slice(&amp);
    read.extend_from_slice(b"AA");
    let f1_at = |pos: usize| pos + 2;
    // Sanity: the periodic F1 occurs 4 bp before its own selected hit.
    assert_eq!(&read[f1_at(0)..f1_at(0) + 20], F1);
    let second_start = f1_at(0) + 61 + 3;
    assert_eq!(&read[second_start..second_start + 20], F1);
    assert_eq!(&read[second_start - 4..second_start + 16], F1);

    let outcome = verify_read(&read, &primers, params, "exact periodic anchor");
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.failures, 0);
            assert_eq!(m.fragments.len(), 2);
            assert_eq!(m.fragments[0].output_start, f1_at(0));
            assert_eq!(m.fragments[0].output_end, f1_at(0) + 61);
            assert_eq!(m.fragments[1].output_start, second_start);
            assert_eq!(m.fragments[1].output_end, second_start + 61);
            assert_eq!(m.fragments[1].anchor_left, AnchorKind::Exact);
        }
        other => panic!("expected two fragments, got {other:?}"),
    }
}

/// 回归：split-multi 的首次切割失败只封堵该配对跨度，读段上其它完整扩增子
/// 仍会被提取（首次切割失败与后续失败隔离语义统一）。
#[test]
fn split_multi_first_cut_failure_is_isolated_and_continues() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 0,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    // Short P1 amplicon (span 52, inner 12 => InnerTooShort) is selected first
    // because it has the shortest span; the valid P2 amplicon must still be cut.
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&fwd_amplicon(F1, R1, &cycle_seq(12)));
    read.extend_from_slice(b"TTTT");
    read.extend_from_slice(&fwd_amplicon(F2, R2, &cycle_seq(21)));
    read.extend_from_slice(b"AA");
    let outcome = verify_read(&read, &primers, params, "first-cut failure isolation");
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.fragments.len(), 1);
            assert_eq!(m.failures, 1);
            assert!(!m.truncated);
            assert_eq!(m.fragments[0].primer_idx, 1);
            assert_eq!(
                &read[m.fragments[0].output_start..m.fragments[0].output_end],
                cycle_seq(21).as_slice()
            );
        }
        other => panic!("expected Multi with P2 fragment, got {other:?}"),
    }
}

/// 回归：split-multi 近似救援使用阈值语义，精确拷贝不再压制同引物串联的
/// 1 编辑突变拷贝，第二片段可被救回并标记 rescued。
#[test]
fn approximate_rescue_recovers_mutated_tandem_copy() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 1,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&fwd_amplicon(F1, R1, &cycle_seq(21)));
    read.extend_from_slice(b"TTTT");
    let mut mutated = fwd_amplicon(F1, R1, &cycle_seq(21));
    mutated[7] = b'G';
    assert_eq!(edit_distance(F1, &mutated[..20]), Some(1));
    read.extend_from_slice(&mutated);
    read.extend_from_slice(b"AA");

    let outcome = verify_read(&read, &primers, params, "approx mutated tandem copy");
    let fragments = fragments_of(&outcome);
    assert_eq!(fragments.len(), 2);
    assert!(!fragments[0].rescued);
    assert!(fragments[1].rescued);
}

/// 回归：初始近似阶段 best-only 因一个无法配对的精确引物命中而漏掉突变
/// 扩增子时，split-multi 回退到阈值命中并救回该扩增子。
#[test]
fn approximate_rescue_recovers_amplicon_suppressed_by_unpaired_exact_hit() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 100,
        min_inner_len: 15,
        max_edits: 1,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let mut mutated = fwd_amplicon(F1, R1, &cycle_seq(21));
    mutated[7] = b'G';
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&mutated);
    read.extend_from_slice(&[b'T'; 100]);
    // Unpaired exact F1 after the amplicon: ordered left/right pair impossible
    // (and any reverse-orientation span exceeds max_span), but under
    // global-best semantics it would suppress the mutated F1 copy.
    read.extend_from_slice(F1);
    read.extend_from_slice(b"AA");
    let outcome = verify_read(&read, &primers, params, "unpaired exact suppression");
    let fragments = fragments_of(&outcome);
    assert_eq!(fragments.len(), 1);
    assert!(fragments[0].rescued);
    assert_eq!(
        &read[fragments[0].output_start..fragments[0].output_end],
        cycle_seq(21).as_slice()
    );
}

/// 回归：同一引物不同编辑数的多个拷贝在 split-multi 下都能被提取
/// （阈值近似 + 已消费区间掩码）。
#[test]
fn approximate_rescue_recovers_copies_with_different_edit_counts() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 2,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let mut once = fwd_amplicon(F1, R1, &cycle_seq(21));
    once[7] = b'G';
    let mut twice = fwd_amplicon(F1, R1, &cycle_seq(21));
    twice[7] = b'G';
    twice[12] = b'C';
    assert_eq!(edit_distance(F1, &once[..20]), Some(1));
    assert_eq!(edit_distance(F1, &twice[..20]), Some(2));
    let mut read = b"TT".to_vec();
    read.extend_from_slice(&once);
    read.extend_from_slice(b"TTTT");
    read.extend_from_slice(&twice);
    read.extend_from_slice(b"AA");
    let outcome = verify_read(&read, &primers, params, "approx different edit counts");
    let fragments = fragments_of(&outcome);
    assert_eq!(fragments.len(), 2);
    assert!(fragments.iter().all(|f| f.rescued));
}

/// 形式化验证补强：近似救援的命中缓冲上限必须至少覆盖容量上限之外的一个
/// 额外候选，否则超过上限的串联拷贝会被静默丢弃，导致本应 truncated=true
/// 的读段报告 truncated=false。65 个带 1 个替换的 F1 拷贝全部经近似匹配
/// 命中；前 64 个被提取后，第 65 个必须仍可见以触发截断标记。
#[test]
fn approximate_rescue_sees_pair_beyond_fragment_cap() {
    let primers = panel();
    let params = CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 1,
        trim_primer: true,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: true,
    };
    let mut mutated = fwd_amplicon(F1, R1, &cycle_seq(21));
    mutated[7] = b'G';
    assert_eq!(edit_distance(F1, &mutated[..20]), Some(1));
    let mut read = b"TT".to_vec();
    for i in 0..65 {
        if i > 0 {
            read.extend_from_slice(b"TTTT");
        }
        read.extend_from_slice(&mutated);
    }
    read.extend_from_slice(b"AA");
    let mut cutter = Cutter::new(&primers, params).unwrap();
    let (outcome, trace) = classify_traced(&mut cutter, &read);
    match &outcome {
        Outcome::Multi(m) => {
            assert_eq!(m.fragments.len(), max_fragments());
            assert_eq!(m.failures, 0);
            assert!(
                m.truncated,
                "a 65th approximate amplicon remains but matcher hit caps hid it"
            );
            assert_eq!(trace.len(), max_fragments());
        }
        other => panic!("expected Multi, got {other:?}"),
    }
}

/// 补充随机差分：低跨度/短内段/高编辑参数下覆盖重叠引物命中、夹取失败路径
/// 与近似锚定移位。原有随机套件的 min_span ≥ 40，几乎不触发夹取失败分支。
#[test]
fn randomized_low_span_reads_conform_to_the_spec_model() {
    let primers = panel();
    let mut rng = Rng::new(0xC0FF_EE42);
    for iter in 0..400 {
        let params = CutParams {
            min_span: [10, 20, 30][rng.below(3)],
            max_span: [200, 400][rng.below(2)],
            min_inner_len: [1, 5, 10][rng.below(3)],
            max_edits: [0, 1, 2][rng.below(3)],
            trim_primer: rng.coin(),
            normalize_orientation: true,
            seed_len: 12,
            split_multi: true,
        };
        let lead = rng.below(8);
        let mut read = random_acgt(&mut rng, lead);
        let n_amp = 1 + rng.below(3);
        for i in 0..n_amp {
            if i > 0 {
                let gap = rng.below(6);
                read.extend(random_acgt(&mut rng, gap));
            }
            let (f, r) = if rng.coin() { (F1, R1) } else { (F2, R2) };
            let ins_len = [1, 3, 8, 21, 41][rng.below(5)];
            let insert = random_acgt(&mut rng, ins_len);
            let mut amp = if rng.coin() {
                fwd_amplicon(f, r, &insert)
            } else {
                rev_amplicon(f, r, &insert)
            };
            if params.max_edits > 0 && rng.coin() {
                let subs = 1 + rng.below(params.max_edits.min(2) as usize);
                for _ in 0..subs {
                    let pos = rng.below(amp.len());
                    mutate_base(&mut amp, pos, &mut rng);
                }
            }
            read.extend_from_slice(&amp);
        }
        let trail = rng.below(8);
        read.extend(random_acgt(&mut rng, trail));
        let ctx = ctx_with_params(&format!("low-span iter={iter}"), &read, &params);
        verify_read(&read, &primers, params, &ctx);
    }
}
