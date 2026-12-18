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
  三种构造：
  - `H_exact`（精确命中，`edits = 0`）；
  - `H_best`（全局最优近似：每模式编辑距离 ≤ `max_edits`，且仅保留达到该模式**全局最小**
    编辑距离的终点）；
  - `H_thresh`（阈值近似：每模式保留所有终点最小编辑距离 `d_end ≤ max_edits` 的终点，
    再取达到 `d_end` 的全部起点；即 `d_end ≤ max_edits` 的全部命中）。
  另外定义掩码 `mask(R, C)`：把读段 `R` 中已消费区间 `C` 的碱基替换为非 DNA 字节 0
  （坐标不变；模式与 0 比较为错配）。
- 参数：`min_span, max_span, min_inner_len, max_edits, trim_primer, normalize_orientation`。

### 2.1 锚定函数 anchor（S-ANCHOR）

对模式串 `q` 与近似起点 `s`：

0. 若 `read[s .. s+|q|] = q`（命中起点本身已是精确匹配），直接返回 `(s, Exact)`；
   不得在窗口内左漂到更早的重叠周期重复；
1. 否则在窗口 `W = [max(0, s-6), min(n, s+|q|+6))` 内找 `q` 的 **最左** 精确出现，
   找到则返回 `(该起点, Exact)`；
2. 否则在对角线 `d ∈ [s-12, s+12]` 上扫描最长连续匹配游程，取
   `(游程长度降序, |d-s| 升序)` 最优者；游程 ≥ 10 返回 `(d_best, Partial)`；
3. 否则返回 `(s, Approx)`。

（对精确命中可证：步骤 0 必定命中，返回 `anchor_pos = s`。第二轮验证初版缺少
步骤 0，周期引物可在窗口内产生重叠重复，使精确命中左漂出配对跨度，见 §5.1。）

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
若 found = ⊥ ∧ max_edits > 0:
  H ← H_best(R); found ← select(H, ∅)
  若 found = ⊥ ∧ split_multi: H ← H_thresh(R); found ← select(H, ∅)   # 阈值回退
  rescued₁ ← (found ≠ ⊥)
若 found = ⊥: 返回 Unmatched(reason = H=∅ ? NoPrimerHits : NoValidPair, rescued=false, multi_pair=false)

multi_pair ← ¬split_multi ∧ pairable > 1

若 ¬split_multi:
  cut 成功 (f₁, c₁): 返回 Matched(f₁[rescued←rescued₁, multi_pair])
  cut 失败 r: 返回 Unmatched(reason=r, rescued=rescued₁, multi_pair)

抽取路径 (split_multi = true):
  F ← []; C ← []; failures ← 0; truncated ← false; approx_run ← (rescued₁)
  首次切割 cut(pair):
    成功 (f₁, c₁): f₁.rescued ← rescued₁; F ← [f₁]; C ← [c₁]
    失败 r: first_failure ← r; failures ← 1; C ← [ps(pair)+1]  # 仅封堵自身跨度
  threshold_ready ← false
  循环:
    若 approx_run ∧ ¬threshold_ready ∧ max_edits > 0:
      H ← H_thresh(mask(R, C)); threshold_ready ← true   # 只对未消费序列重算
    found ← select(H, C); rescued ← false
    若 found = ⊥ ∧ max_edits > 0 ∧ ¬approx_run:
      H ← H_thresh(mask(R, C)); approx_run ← true; threshold_ready ← true
      found ← select(H, C); rescued ← (found ≠ ⊥)
    若 found = ⊥: 终止（正常耗尽）
    若 |F| + failures ≥ 64: truncated ← true; 终止（尝试预算耗尽且仍有候选）
    cut(found):
      成功 (f, c):
        将 f 的输出与 F 中既有片段的输出做夹取（overlap 与 f.output_start 同侧
        则起点取该片段终点，与 f.output_end 同侧则终点取该片段起点），
        使输出与所有既有片段互不相交:
        可夹取（夹取后非空）:
          F ← F ∪ f'[rescued ← rescued ∨ edits>0]; C ← C ∪ c
        无法夹取（完整包含某既有片段，或夹取后为空）:
          failures ← failures+1; C ← C ∪ ps(found)+1（半开化）
      失败: failures ← failures+1; C ← C ∪ ps(found)+1（半开化）
  若 F = []: 返回 Unmatched(reason=first_failure, rescued=rescued₁, multi_pair)
  否则若 |F| = 1 ∧ failures = 0: 返回 Matched(F₁[multi_pair←false])
  否则返回 Multi(F, failures, truncated)

其中 trace 记录全部尝试的消费/封堵区间（按尝试顺序）；split-multi 的 Unmatched
（F=[]）trace 可非空（记录首次失败等尝试），其长度 ≤ 64。
```

> **输出重叠守卫**（验证过程中发现并补充，见 §5.1）：近似救援时锚定（S-ANCHOR 步骤
> 2/3）可把输出边界移出配对跨度（每侧至多 `PARTIAL_WINDOW = 12`），使新片段输出与
> 已有片段输出重叠。`select` 的封堵只检查 hit 跨度，无法拦截该情形。守卫将新片段
> 输出<b>夹取</b>到与既有片段互不相交的最近边界——两个片段都保留、不重复输出碱基；
> 仅当无法单侧夹取（新输出完整包含某既有片段）或夹取后为空时才按失败处理。

**终止性（S-TERM）**：每次切割尝试严格使 `|F| + failures` 加一；循环在每次尝试前
检查 `|F| + failures ≥ 64`，故含首次切割在内至多执行 64 次尝试，循环必然有限步终止。
每次失败把与 `B` 不相交的配对闭跨度并入 `C`（由 S-PAIR 的封堵约束保证不相交），
保证同一失败配对不会被重复选中；`|F| ≤ 64`。

> **命中缓冲上限假设（S-CAP）**：实现为每个模式维护有界命中缓冲（精确/近似命中
> ≤ 256 条、近似最优终点 ≤ 256 个）。该上限高于单 read 64 次尝试预算，可保证预算
> 耗尽时仍有一个额外候选可见并正确报告 `truncated`。规约参考模型不建模该上限，
> 差分验证的读段均未触发上限（>256 个同模式命中属于超出验证范围的有界退化，见 §5.3）。

## 3. 待验证性质

| 编号 | 性质 | 类别 |
|------|------|------|
| S1 | **良构性**：每个片段 `0 ≤ out.start < out.end ≤ n`，且 `inner_len ≥ min_inner_len` | 安全性 |
| S2 | **包含性**：每片段输出区间 ⊆ 其自身消费区间（精确模式恒成立；近似模式在引物长度满足 `min|q| - max_edits ≥ PARTIAL_WINDOW` 时成立，夹取只会缩小输出） | 安全性 |
| S3 | **无重复提取**：所有片段的输出区间两两不相交 | 安全性 |
| S4 | **耗尽性**：`split_multi` 且已产出片段（结果为 `Matched`/`Multi`）且 `¬truncated` 时，用最终封堵集 `C` 再调用 select 必返回 ⊥（不存在可再提取的配对）。`Unmatched`（无片段产出，可能因预算在所有失败尝试上耗尽）不承诺耗尽性 | 完备性 |
| S5 | **终止性**：`classify` 在有限步内返回 | 终止性 |
| S6 | **容量语义**：`|fragments| ≤ 64`；`|fragments| + failures ≤ 64`；`truncated ⇒ |fragments| + failures = 64`（且停止时尚有候选）；尝试次数 `|trace| = |fragments| + failures`（`Unmatched` 仅检查 `|trace| ≤ 64`） | 容量 |
| S7 | **确定性**：同一读段两次分类结果完全一致 | 确定性 |
| S8 | **失败隔离**：任意一次配对切割失败（含首次切割）只封堵其自身跨度，其余片段仍被提取（`failures > 0 ∧ |fragments| ≥ 1` 可同时成立） | 鲁棒性 |
| S9 | **模式兼容**：`split_multi = false` 时行为与规约的单片段路径逐字段一致；`split_multi = true` 若产出了首片段，则与单片段模式的首选片段一致（除 `multi_pair` 标志语义外）。单片段模式因首次切割失败或近似遗漏返回 `Unmatched` 时，split-multi 允许救回片段 | 兼容性 |
| S10 | **参考模型一致性**：对生成的全部读段，实现输出与 S-MAIN 参考模型的输出（片段序列、failures、truncated、reason、rescued、multi_pair）逐字段相等 | 一致性 |
| S11 | **首次失败隔离（调优）**：首次切割失败后继续抽取其它扩增子；若最终无片段则返回 `Unmatched(first_reason)` | 鲁棒性 |
| S12 | **阈值近似恢复（调优）**：split-multi 下同模式的精确拷贝或更小编辑数拷贝不再压制其它 `≤ max_edits` 拷贝；首片段仍保持单片段模式选择语义 | 完备性 |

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
   - 模式实例摆放：40 bp 读段内所有位置 × 全部 8 种模式组合；
   - 串联拷贝：间隔 ∈ {1,3,7,20,25}；
   - 容量截断：63/64/65 个串联扩增子；低跨度/短内段/高编辑随机差分 400 条。
5. **随机性质测试**：确定性 xorshift 种子，约 2900 条随机读段（含低 span 10/20/30、
   min_inner 1/5/10、有突变），覆盖 `max_edits ∈ {0,1,2}`、`trim_primer` 两态、
   多种 span/inner 参数；另有定向测试固化容量预算、周期引物锚定与两项已知调优限制。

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
片段。早期版本曾错误声称"精确模式输出 ⊆ 配对跨度、无需夹取"；第二轮验证已
证明该断言不成立（见下方周期引物锚定缺陷），并修复了其根因。按需求确认，
首个修复方案（重叠即放弃整段）已改为夹取保留，以保证每个真实扩增子都有输出。

**S4 性质修正**。初次验证将耗尽性检查也应用于首次切割即失败的 `Unmatched` 结果；
按规约 §2.5，此时读段被整体放弃、不承诺耗尽性，已将 S4 的适用条件修正为"抽取已
开始（`Matched`/`Multi`）"。

#### 第二轮验证（2026-12-18）新增发现并修复的缺陷

**S6 违例（容量/截断语义不一致）**。旧实现把 64 次预算只写在失败分支
（`|F| + failures >= 64` 时立即 `truncated = true` 并退出），成功分支仅在
`|F| >= 64` 处截断。形式化构造反例：
- 1 个成功片段 + 63 个可配对但切割失败的短内段配对：旧实现 `|F|=1, failures=63`
  即报 `truncated=true`，违反 `truncated ⇒ |F|=64`；且若此前先累计 failures 再连续
  成功，总尝试次数可超过 64（最多 126）；
- 反过来，63 个成功片段 + 1 个失败配对在预算边界耗尽后并无剩余候选，仍被标志为
  `truncated=true`（误报截断）。

**修复**：把 `MAX_FRAGMENTS = 64` 明确定义为 **切割尝试预算** `|F| + failures`，在每次
尝试前统一检查；预算耗尽且 `select` 仍找到候选时才置 `truncated=true`。S6 性质改为
`|F| + failures ≤ 64`、`truncated ⇒ |F| + failures = 64`；日志/README 的 "64-fragment
limit" 同步改为 "64-attempt limit"。新增 `attempt_budget_with_failures_is_consistent`
覆盖 1 片段+63 失败（恰耗尽、不截断）、1 片段+64 候选（截断）、63 片段+1 失败（不截断）。

**精确命中的周期引物锚定左漂（输出吞入间隔、消费区间重叠）**。旧 S-ANCHOR 对任何
命中都在 `±6 bp` 窗口找**最左**精确出现，不先检查命中起点本身。对周期引物
`F1 = ACGT*5`，在第一个扩增子后放 3 bp 间隔 `CGT` 时，第二个扩增子的 F1 起点前
4 bp 处恰好也是一个完整 F1 精确匹配；精确命中 `start = s` 被锚到 `s-4`，使默认
with-primer 输出从间隔中部开始（多输出 3 bp 间隔），且相邻两片段的**消费区间**
重叠 1 bp。该场景在精确模式（`max_edits=0`）即出现，证明"精确模式输出 ⊆ 配对跨度"
不成立。**修复**：`anchor` 在步骤 0 先检查 `read[s..s+|q|] == q`，命中则直接返回
`(s, Exact)`；规约参考模型同步更新。新增回归测试
`exact_periodic_primer_anchor_stays_at_the_selected_hit` 验证输出边界精确落在
两个扩增子的引物起点、消费区间互不重叠。

**近似命中缓冲上限过小导致漏报截断**。`Matcher` 的
`MAX_APPROX_ENDS_PER_PATTERN = 64` 与 `MAX_HITS_PER_PATTERN = 128` 中，前者恰好等于
单 read 片段上限。65 个带 1 个替换的 F1 串联拷贝全部进入近似救援时，第 65 个拷贝的
近似命中被缓冲上限截掉；提取完前 64 个片段后 `select` 返回空，实现报告
`truncated=false`，而真实候选仍存在（参考模型会报告 `truncated=true`）。**修复**：
将每模式命中/近似终点上限统一提高到 256（高于 64 次尝试预算，留出额外候选可见性）。
新增 `approximate_rescue_sees_pair_beyond_fragment_cap` 固化 65 拷贝边界。

### 5.2 第三轮：已实施的调优项（2026-12-18）

1. **首次切割失败隔离（已实施）**：原实现中首次切割失败（如最短跨度候选
   `InnerTooShort`）直接返回 `Unmatched` 放弃整条 read；现 split-multi 下首次失败
   同样只封堵该配对跨度并计入 `failures`，继续抽取其它扩增子，仅当最终无片段时
   返回 `Unmatched(first_failure_reason)`（trace 可包含失败封堵区间）。单片段模式
   行为不变。新增回归测试 `split_multi_first_cut_failure_is_isolated_and_continues`，
   S4/S6/S8/S9 性质与参考模型同步更新。
2. **近似救援全局最优语义（已实施阈值/掩码方案）**：原实现每模式只保留全 read 全局
   最优编辑距离位置，精确拷贝会压制同引物 1 编辑拷贝。现在：
   - 首片段选择保持单片段模式兼容：先走全局最优 `H_best`；split-multi 若未找到
     配对则回退到阈值 `H_thresh`；
   - 后续片段进入近似救援时，先对已消费区间做掩码 `mask(R, C)`，再在剩余序列上
     计算阈值命中 `H_thresh`（保留所有 `d_end ≤ max_edits` 的终点）并缓存复用；
   - 单片段模式仍保持原全局最优语义。
   新增回归测试：
   `approximate_rescue_recovers_mutated_tandem_copy`（精确+1 编辑串联）、
   `approximate_rescue_recovers_amplicon_suppressed_by_unpaired_exact_hit`（未配对
   精确命中压制）、`approximate_rescue_recovers_copies_with_different_edit_counts`
   （1 编辑 + 2 编辑副本），均通过 S10 参考模型差分。

### 5.3 剩余已知限制与调优项

1. **贪心选序与相邻重叠**：`select` 按 `(edits, 匹配碱基数降序, span)` 贪心，不保证
   全局最大片段数；当相邻两个扩增子首尾重叠 1–9 bp 时只能保留先切到的片段
   （真实数据约 300 对片段出现此差异）。可按需评估"允许仅引物重叠的相邻配对"或
   按 read 坐标从左到右切分；当前 S3 要求输出两两不相交，改变需重新定义 S3/S4。
2. **有界命中缓冲**：>256 个同模式命中（极端重复/超长串联）仍会触发上限截断，
   参考模型未建模该上限；这是性能保护设计，超过验证范围。
3. **日志统计文案**：`'{label}': N read(s) contained multiple amplicons (M fragments
   extracted)` 中的 `M` 是全文件片段总数，不是 N 条多片段 read 的片段之和；已改为
   `M fragments extracted in this file` 以免误读自连比例/平均片段数。

### 5.4 验证结论

第三轮修复/调优后全部性质在下列测试组合上通过（`cargo test`，全部测试绿）：

| 套件 | 规模 | 覆盖的性质 |
|------|------|-----------|
| `randomized_reads_conform_to_the_spec_model` | 1500 条随机装配读段（ACGT 填充、1–3 个扩增子、正/反向、突变、边界截断、参数组合） | S1 S2 S3 S4 S6 S7 S8 S10 |
| `randomized_low_span_reads_conform_to_the_spec_model` | 400 条低 span(10/20/30)/短 inner(1/5/10)/突变读段 | S1–S4 S6 S7 S10 |
| `split_mode_is_compatible_with_single_mode` | 800 条读段双模式对照 | S9 |
| `exhaustive_single_amplicon_boundaries` | 1176 条（前导/尾部填充 0..=6 × 插入 {10,15,21} × 方向 × 参数 × trim） | S1–S4 S6 S7 S10 |
| `exhaustive_two_amplicon_topologies` | 1728 条（引物² × 插入³ × 间隔³ × 方向² × 参数） | S1–S4 S6 S7 S10 |
| `exhaustive_instance_placements` | 26880 条（8 模式实例在 40 bp 读段内的全位置摆放 × 2 种填充，含重叠实例） | S1–S4 S6 S7 S10 |
| `exhaustive_tandem_copies_and_cap` | 串联间隔 {1,3,7,20,25} × 拷贝数；容量边界 63/64/65 | S1–S4 S6 S7 S10 |
| `approximate_rescue_conforms_to_the_spec_model` | 定向近似救援用例 + 60 条全突变短读段 | S1–S4 S6 S7 S10 |
| `attempt_budget_with_failures_is_consistent` | 1 片段+63 失败(不截断)、1 片段+64 候选(截断)、63 片段+1 失败(不截断) | S6 |
| `exact_periodic_primer_anchor_stays_at_the_selected_hit` | 周期引物精确锚定/消费区间回归 | S2 S3 |
| `approximate_rescue_sees_pair_beyond_fragment_cap` | 65 个近似拷贝触发 truncated=true | S6 S10 |
| `split_multi_first_cut_failure_is_isolated_and_continues` | 首次切割 `InnerTooShort` 后继续提取 P2 片段（failures=1） | S8 S10 S11 |
| `approximate_rescue_recovers_mutated_tandem_copy` | 精确拷贝 + 1 编辑同引物拷贝均提取，后者 rescued | S10 S12 |
| `approximate_rescue_recovers_amplicon_suppressed_by_unpaired_exact_hit` | best-only 被未配对精确命中压制时阈值回退救回 | S10 S12 |
| `approximate_rescue_recovers_copies_with_different_edit_counts` | 1 编辑 + 2 编辑同引物拷贝均提取 | S10 S12 |
| `overlapping_anchor_output_is_clamped_and_both_fragments_kept` | S3 缺陷回归测试：输出夹取后两个片段都保留（[1,81) 与 [81,162)） | S3 |
| `matcher::tests::infix_below_matches_brute_force_per_end` | 300 条随机小串验证阈值近似逐终点结果与暴力 DP 完全一致 | S12 |

结论：split-multi 的实现与 §2 的形式化规约逐字段一致（S10），且满足 S1–S12；
第一轮修复输出重叠；第二轮修复容量截断语义、精确周期引物锚定左漂和近似命中缓冲
漏报截断；第三轮实施了首次切割失败隔离与 split-multi 阈值/掩码近似救援。终止性
（S5）由统一尝试预算（64 次）直接保证。`cargo test --release` 全部通过（88 个库测试
+ 8 个 CLI 测试 + 2 个库集成测试 + 2 个 doctest）。

