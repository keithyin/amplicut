# `--split-multi` 形式化验证

> 对应实现：`src/cutter.rs`（`Cutter::classify` / `split_rest` / `select_pair` / `cut`）
> 验证套件：`src/cutter_formal_tests.rs`（由 `src/cutter.rs` 以 `#[cfg(test)]` 引入）

## 1. 验证对象与范围

`--split-multi` 改变一条读段的分类语义：默认模式下只提取"最优"引物对切割出的一个片段；
开启后按贪心策略把读段中所有位于已消费区域之外的扩增子片段逐一提取，产出
`Outcome::Multi(MultiMatched { fragments, failures, truncated })`。

验证范围限定为 **split-multi 的抽取循环语义**（给定命中集后的配对选择、切割、封堵、
上限与终止行为）。引物匹配器 `Matcher`（种子索引精确匹配、Myers 近似匹配）本身不在本
规约范围内，由 `src/matcher.rs` 的独立测试（含对暴力 DP 的差分模糊测试）覆盖。

## 2. 基本对象

- 读段 `R ∈ Σ*`，`Σ = {A,C,G,T,N,…}`，`|R| = n`。
- 引物面板 `P = {p_0 … p_{m-1}}`，每条引物展开为 4 个模式串
  （布局固定：`F-left = F`，`F-right = rc(R)`，`R-left = rc(F)`，`R-right = R`）。
- 命中集 `H ⊆ {0..4m} × ℕ × ℕ × ℕ`：四元组 `(pat, start, end, edits)`，`end = start + |pat| - 1`。
  分两阶段产生：`H_exact`（精确命中，`edits = 0`）；若精确阶段无有效配对且 `max_edits > 0`，
  再产生 `H_approx`（每模式编辑距离 ≤ `max_edits` 的命中）并 **整体替换** 当前命中集。
- 参数：`min_span, max_span, min_inner_len, max_edits, trim_primer, normalize_orientation`。

### 2.1 锚定函数 anchor（S-ANCHOR）

对模式串 `q` 与近似起点 `s`：

1. 在窗口 `W = [max(0, s-6), min(n, s+|q|+6))` 内找 `q` 的 **最左** 精确出现，
   找到则返回 `(该起点, Exact)`；
2. 否则在对角线 `d ∈ [s-12, s+12]` 上扫描最长连续匹配游程，取
   `(游程长度降序, |d-s| 升序)` 最优者；游程 ≥ 10 返回 `(d_best, Partial)`；
3. 否则返回 `(s, Approx)`。

（对精确命中可证：anchor 恒在步骤 1 命中，窗口内该出现必然存在且 `anchor_pos ≤ s`。）

### 2.2 候选配对与有效性（S-PAIR）

对引物 `i`、方向 `o ∈ {Fwd, Rev}`、左命中 `l`、右命中 `r`：

- 有序性：`o = Fwd ⇒ r.start ≥ l.start`；`o = Rev ⇒ l.start ≥ r.start`。
- 跨度 `span(o, l, r) = (o = Fwd ? r.end - l.start : l.end - r.start) + 1`，
  要求 `min_span ≤ span ≤ max_span`。
- 封堵约束：配对的闭跨度 `ps(l, r) = [min(l.start, r.start), max(l.end, r.end)]`
  （闭区间）不得与任何已封堵半开区间 `[b0, b1)` 相交，即
  `¬∃(b0,b1) ∈ B : lo < b1 ∧ hi ≥ b0`。
- 满足上述三条的配对称为**有效候选**；引物 `i` 存在有效候选则计入 `pairable`。

### 2.3 选择函数 select（S-SELECT）

在有效候选上按字典序 `(edits 升序, matched_bases 降序, span 升序)` 取最优，其中
`edits = l.edits + r.edits`，`matched_bases = |pat_l| + |pat_r|`；关键字相等时
**枚举序先者胜**（枚举顺序固定为：引物号升序 → 方向 `[Fwd, Rev]` → 左命中按
`(start, end, edits)` 升序 → 右命中同序）。

### 2.4 切割函数 cut（S-CUT）

对配对 `(i, o, l, r)`：令 `(p, _) = anchor(pat_l, l.start)`，`(q, _) = anchor(pat_r, r.start)`，
`le = l.end + 1`，`re = r.end + 1`：

| 方向 | inner = `[is, ie)` | product = `[ps, pe)` |
|------|--------------------|----------------------|
| Fwd  | `[le, q)`          | `[p, re)`            |
| Rev  | `[re, p)`          | `[q, le)`            |

- `pe ← min(pe, n)`；若 `ie > n ∨ ie ≤ is` → 失败 `BoundaryAnomaly`；
- 若 `ie - is < min_inner_len` → 失败 `InnerTooShort`；
- 输出区间 `out = trim_primer ? inner : product`；
  若 `out.start ≥ out.end ∨ out.end > n` → 失败 `BoundaryAnomaly`；
- 成功时同时产出**消费区间** `consumed = product`（半开区间）。
- `reverse_output = (o = Rev ∧ normalize_orientation)`。

### 2.5 主语义 split-multi（S-MAIN）

```
H ← H_exact; rescued₁ ← false
found ← select(H, B=∅)
若 found = ⊥ ∧ max_edits > 0: H ← H_approx; found ← select(H, ∅); rescued₁ ← (found ≠ ⊥)
若 found = ⊥: 返回 Unmatched(reason = H=∅ ? NoPrimerHits : NoValidPair, rescued=false, multi_pair=false)

multi_pair ← ¬split_multi ∧ pairable > 1

第一次切割:
  cut 成功 (f₁, c₁):
    若 ¬split_multi: 返回 Matched(f₁[rescued←rescued₁, multi_pair])
    否则进入抽取循环
  cut 失败 r: 返回 Unmatched(reason=r, rescued=rescued₁, multi_pair)

抽取循环 (split_multi = true):
  F ← [f₁]; C ← [c₁]; failures ← 0; truncated ← false; approx_run ← (rescued₁)
  循环:
    found ← select(H, C)
    若 found = ⊥ ∧ max_edits > 0 ∧ ¬approx_run:
      H ← H_approx; approx_run ← true; found ← select(H, C); rescued ← (found ≠ ⊥)
    若 found = ⊥: 终止（正常耗尽）
    若 |F| ≥ 64: truncated ← true; 终止（容量截断）
    cut(found):
      成功 (f, c):
        将 f 的输出与 F 中既有片段的输出做夹取（overlap 与 f.output_start 同侧
        则起点取该片段终点，与 f.output_end 同侧则终点取该片段起点），
        使输出与所有既有片段互不相交:
        可夹取（夹取后非空）:
          F ← F ∪ f'[rescued ← rescued ∨ edits>0]; C ← C ∪ c
        无法夹取（完整包含某既有片段，或夹取后为空）:
          failures ← failures+1; C ← C ∪ ps(found)+1（半开化）
          若 |F| + failures ≥ 64: truncated ← true; 终止
      失败: failures ← failures+1; C ← C ∪ ps(found)+1（半开化）
           若 |F| + failures ≥ 64: truncated ← true; 终止
  若 |F| = 1 ∧ failures = 0: 返回 Matched(F₁[multi_pair←false])
  否则返回 Multi(F, failures, truncated)
```

> **输出重叠守卫**（验证过程中发现并补充，见 §5.1）：近似救援时锚定（S-ANCHOR 步骤
> 2/3）可把输出边界移出配对跨度（每侧至多 `PARTIAL_WINDOW = 12`），使新片段输出与
> 已有片段输出重叠。`select` 的封堵只检查 hit 跨度，无法拦截该情形。守卫将新片段
> 输出<b>夹取</b>到与既有片段互不相交的最近边界——两个片段都保留、不重复输出碱基；
> 仅当无法单侧夹取（新输出完整包含某既有片段）或夹取后为空时才按失败处理。

**终止性（S-TERM）**：每次失败把与 `B` 不相交的配对闭跨度并入 `C`（由 S-PAIR 的封堵
约束保证不相交），每次成功至多使片段数加一；`|F| ≤ 64` 且 `|F| + failures` 在失败时严格
递增且被 64 封顶，故循环至多执行有限步。可实现性由实现中的 `MAX_FRAGMENTS` 上限保证。

## 3. 待验证性质

| 编号 | 性质 | 类别 |
|------|------|------|
| S1 | **良构性**：每个片段 `0 ≤ out.start < out.end ≤ n`，且 `inner_len ≥ min_inner_len` | 安全性 |
| S2 | **包含性**（精确模式 `max_edits = 0`）：每片段输出区间 ⊆ 其消费区间 | 安全性 |
| S3 | **无重复提取**：所有片段的输出区间两两不相交 | 安全性 |
| S4 | **耗尽性**：`split_multi` 且抽取已开始（结果为 `Matched`/`Multi`）且 `¬truncated` 时，用最终封堵集 `C` 再调用 select 必返回 ⊥（不存在可再提取的配对）。首次切割即失败（`Unmatched`）时读段被整体放弃，不承诺耗尽性 | 完备性 |
| S5 | **终止性**：`classify` 在有限步内返回 | 终止性 |
| S6 | **容量语义**：`|fragments| ≤ 64`；`truncated ⇒ |fragments| = 64`；尝试次数 `|trace| = |fragments| + failures` | 容量 |
| S7 | **确定性**：同一读段两次分类结果完全一致 | 确定性 |
| S8 | **失败隔离**：某配对切割失败只封堵其自身跨度，其余片段仍被提取（`failures > 0 ∧ |fragments| ≥ 1` 可同时成立） | 鲁棒性 |
| S9 | **模式兼容**：`split_multi = false` 时行为与规约的单片段路径逐字段一致；`split_multi = true` 的首片段与单片段模式的首选片段一致（除 `multi_pair` 标志语义外） | 兼容性 |
| S10 | **参考模型一致性**：对生成的全部读段，实现输出与 S-MAIN 参考模型的输出（片段序列、failures、truncated、reason、rescued、multi_pair）逐字段相等 | 一致性 |

## 4. 验证方法

1. **独立参考模型**：`Spec`（`src/cutter_formal_tests.rs`）直接按 §2 的数学定义实现；
   精确命中不经 `Matcher` 的种子索引，而是对每个模式做暴力全位置扫描后按
   `(start, end, edits)` 排序重建；近似命中按"每终点最小距离 + 全局最优门限"的朴素
   定义独立重算（昂贵，仅在实现进入近似阶段时才惰性计算）。
2. **差分验证（S10）**：随机装配读段（随机 ACGT 填充 + 随机引物对/插入/突变/边界截断）
   与穷举拓扑读段上，逐字段比对实现与参考模型。
3. **轨迹不变量（S1–S9）**：通过测试专用钩子 `classify_traced` 取得每次尝试的消费区间
   序列，直接检查各性质。
4. **穷举测试**：
   - 单扩增子：前导填充 0..=6 × 插入长度 ∈ {10,15,21} × 尾部填充 0..=6 全组合；
   - 双扩增子拓扑：引物组合 {P1,P2}² × 插入 ∈ {21,12,4}² × 间隔 ∈ {1,3,7} ×
     正/反向构造全组合；
   - 串联拷贝：间隔 ∈ {1,3,7,20,25}；
   - 容量截断：65 个串联扩增子（超过 `MAX_FRAGMENTS = 64`）。
5. **随机性质测试**：确定性 xorshift 种子，约 2500 条精确模式读段 + 定向近似救援用例，
   覆盖 `max_edits ∈ {0,1,2}`、`trim_primer` 两态、多种 span/inner 参数。

## 5. 验证结果

### 5.1 发现并修复的缺陷

**S3 违例（片段输出重叠）**。验证在随机差分测试（iter=621，`max_edits=1`、
`trim_primer=false`）中发现：一条 164 bp 读段上，P2 反向片段消费 `[1,81)` 后，
P1 的近似救援配对（右引子 1 个替换，hit `[82,101]`）经 Partial 锚定移位后输出
`[74,162)`，与前者重叠 7 个碱基——即同一段序列被写出两次。根因：`select_pair`
按 hit 跨度做封堵判断，而切割输出边界取**锚定后**的位置，Partial/Approx 锚定可
把边界移出跨度（每侧至多 12 bp）；实现与参考模型一致地复现，属规约与实现的共同
缺陷。

**修复**：在 `split_rest` 的 cut 成功路径上增加输出重叠守卫——新片段输出与既有片段
输出相交时，把输出<b>夹取</b>到不重叠的最近边界（重叠在左则起点取既有片段终点，
重叠在右则终点取既有片段起点），两个片段都保留、无重复碱基；仅当无法单侧夹取
（新输出完整包含某既有片段）或夹取后为空时才按失败处理（封堵配对跨度、计入
`failures`）。不采用扩大封堵跨度的方案，因为那会误杀间隔 <12 bp 的紧邻正常串联
片段。修复不影响精确模式（可证输出 ⊆ 配对跨度，S3 本就成立）。按需求确认，
首个修复方案（重叠即放弃整段）已改为夹取保留，以保证每个真实扩增子都有输出。

**S4 性质修正**。初次验证将耗尽性检查也应用于首次切割即失败的 `Unmatched` 结果；
按规约 §2.5，此时读段被整体放弃、不承诺耗尽性，已将 S4 的适用条件修正为"抽取已
开始（`Matched`/`Multi`）"。

### 5.2 验证结论

修复后全部性质在下列测试组合上通过（`cargo test`，86+ 个测试全绿）：

| 套件 | 规模 | 覆盖的性质 |
|------|------|-----------|
| `randomized_reads_conform_to_the_spec_model` | 1500 条随机装配读段（ACGT 填充、1–3 个扩增子、正/反向、突变、边界截断、参数组合） | S1 S2 S3 S4 S6 S7 S8 S10 |
| `split_mode_is_compatible_with_single_mode` | 800 条读段双模式对照 | S9 |
| `exhaustive_single_amplicon_boundaries` | 1176 条（前导/尾部填充 0..=6 × 插入 {10,15,21} × 方向 × 参数 × trim） | S1–S4 S6 S7 S10 |
| `exhaustive_two_amplicon_topologies` | 1728 条（引物² × 插入³ × 间隔³ × 方向² × 参数） | S1–S4 S6 S7 S10 |
| `exhaustive_instance_placements` | 26880 条（8 模式实例在 40 bp 读段内的全位置摆放 × 2 种填充，含重叠实例） | S1–S4 S6 S7 S10 |
| `exhaustive_tandem_copies_and_cap` | 串联间隔 {1,3,7,20,25} × 拷贝数；容量边界 63/64/65 | S1–S4 S6 S7 S10 |
| `approximate_rescue_conforms_to_the_spec_model` | 定向近似救援用例 + 60 条全突变短读段 | S1–S4 S6 S7 S10 |
| `overlapping_anchor_output_is_clamped_and_both_fragments_kept` | S3 缺陷回归测试：输出夹取后两个片段都保留（[1,81) 与 [81,162)） | S3 |

结论：split-multi 的实现与 §2 的形式化规约逐字段一致（S10），且满足 S1–S9；
此前存在的输出重叠缺陷已被修复并被回归测试固化。终止性（S5）由容量上限与失败
计数的单调性保证，并为所有测试的有限运行所印证。

