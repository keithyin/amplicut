# Amplicut

[![CI](https://github.com/keithyin/amplicut/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/keithyin/amplicut/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/amplicut.svg)](https://crates.io/crates/amplicut)
[![docs.rs](https://docs.rs/amplicut/badge.svg)](https://docs.rs/amplicut)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![MSRV](https://img.shields.io/badge/MSRV-1.85%2B-orange.svg)](Cargo.toml)

**Amplicut** = *amplicon* + *cut*：把长读长 FASTQ 中每条 read 两端的 SSR 引物切掉，
只保留引物之间的产物序列，并统一到 **F → R** 方向。它是本目录既有 primer-cut
Python 脚本的 Rust 重实现，目标是**更快、更可监控、更容易审计**。

- 输入：FASTQ 文件 / 文件夹 / FASTQ 路径列表 + 引物表
- 输出：每个输入文件 × 引物一个 FASTQ、unmatched FASTQ、可选的按引物合并视图
- 报告：逐文件/逐引物统计 TSV、文本报告、JSON 运行清单、内段长度/read Q 直方图
- 默认先做 read 级 Q 过滤：base Q → 错误概率 → 求均值 → 转回 Phred（默认 Q20）
- 默认把反向 read 反向互补成 F → R；`--no-orient` 保留 read 原方向
- 默认输出完整产物 `F + 内段 + rc(R)`；`--trim-primer` 只保留内段
- 精确匹配优先；可选 `--max-edits`（默认 2）做近似救援
- `--min-read-q 0` 可关闭 QC，用于与旧版结果对齐

---

## 1. 构建

```bash
cd amplicut
cargo build --release
./target/release/amplicut --help
```

Rust 1.85+（edition 2024）。依赖只有 `clap`、`console`、`indicatif`、`log`、`anyhow`、`serde_json`。

---

## 2. 快速开始

```bash
# 单个 FASTQ + 棉花 SSR 引物表（宽表格式会被自动识别）
./target/release/amplicut \
  -p "../04.SSR引物-棉花.csv" \
  -o test_output/demo \
  --progress auto \
  "../20261030_260202Y0006_Run0001_called_barcode_v_new_model_gapaffine/demuxed/Adaptor-barcode201-1.fastq"

# 整个 demuxed 文件夹，8 个文件并行（默认不写 unmatched）
./target/release/amplicut \
  -p "../04.SSR引物-棉花.csv" \
  -o test_output/folder_demo \
  --workers 8 --merge-by-primer \
  "../20261030_260202Y0006_Run0001_called_barcode_v_new_model_gapaffine/demuxed"

# 文件列表（列表里的相对路径相对列表文件所在目录解析）
./target/release/amplicut -p primers.tsv -o out test_output/inputs/list.txt

# 保留 read 原方向（默认输出完整产物）
./target/release/amplicut -p primers.tsv -o out --no-orient reads.fastq

# 只保留内段（切掉两端引物）
./target/release/amplicut -p primers.tsv -o out --trim-primer reads.fastq

# 关闭 read Q 过滤（复现旧版/无 QC 结果）
./target/release/amplicut -p primers.tsv -o out --min-read-q 0 reads.fastq
```

测试产出统一写在 `amplicut/test_output/`，不会改动上一级的原始数据。

---

## 3. 引物表格式

三种格式自动识别，序列统一按 **5' → 3'** 填写。

### 3.1 三列标准格式（推荐）

```text
name	forward	reverse
PC01F	CCACCAGCCTTACCTTATACGC	GTGCTTGGCCTCGCTAAGTG
```

- 分隔符自动识别：Tab / 逗号 / 分号 / 空白
- 表头可省略；表头别名包括 `name/id/primer/primer_id/引物名称`、
  `forward/fwd/f/正向引物`、`reverse/rev/r/反向引物`
- 支持 UTF-8 BOM、空行、`#` 注释

### 3.2 宽表格式（本目录既有的 SSR 引物 CSV）

```text
引物名称,正向引物5'-3',,引物名称,反向引物5'-3'
PC01F,CCACCAGCCTTACCTTATACGC,,PC01R,GTGCTTGGCCTCGCTAAGTG
```

`01.SSR引物-小麦.csv`、`02.SSR引物-玉米.csv`、`04.SSR引物-棉花.csv`、
`05.SSR引物-小麦WPM.csv`、`06.SSR引物-牛A2.csv` 都可以直接作为 `-p` 输入。

### 3.3 长表格式（如 `soy_primer_info.txt`）

```text
PrimerID	PrimerName	Chrom	Tm	F	R	ExpectLength
PG01	Gm016	9	60	AGTTAGGGTGATCAGAAAACTGTAA	GATTGCTCCAACGTATTAAGCACTT	327-372
```

按表头里的 `F` / `R` 列配对；`PrimerID` 作为引物名。

### 3.4 校验规则

- 只接受 `A/C/G/T/N`，自动转大写
- 长度 8–60 bp（近似救援的位向量实现上限为 63 bp）
- 名称不区分大小写去重；重复名称直接报错，避免输出文件互相覆盖

---

## 4. 输入

`INPUT` 可以出现多次，每个参数可以是：

| 形式 | 行为 |
|---|---|
| `x.fastq` / `x.fq` | 直接处理 |
| 目录 | 处理目录下所有 `.fastq`/`.fq`；`--recursive` 递归子目录 |
| 文本列表 | 每行一个路径，`#` 开头为注释；相对路径相对列表文件解析 |

- 路径会去重（按 canonical path），重复输入只警告一次并跳过
- 输出标签默认取文件名 stem；不同目录下同名文件会得到 `same`、`same__2`
- 不支持 `.gz`：检测到会明确报错，请先解压
- 只解析标准四行 FASTQ；seq/qual 长度不一致、header 不以 `@` 开头等记录会计入
  `malformed` 并跳过；如果文件开头连续 100 条都坏掉则中止该文件

---

## 5. 输出

以输入 `sample.fastq`、引物 `PC01/PC02/...` 为例：

```text
<out-dir>/
  sample__PC01.fastq          每个输入 × 引物，按需创建（无命中不创建）
  sample__PC02.fastq
  sample__unmatched.fastq     QC 通过但未切成功的 read（默认不写；--keep-unmatched 启用）
  by_primer/                  可选：把各输入的同一个引物拼在一起
    PC01.fastq
    ...
    unmatched.fastq
  amplicut_summary.tsv        逐文件统计（含 QC/read Q）+ 逐引物计数矩阵（含 TOTAL 行）
  amplicut_primers.tsv        逐引物统计（reads/fwd/rev/rescued/长度）
  amplicut_inner_length_hist.tsv  内段长度直方图
  amplicut_read_q_hist.tsv    read 级 Q 直方图（按整数 Q 分箱，>60 单独一箱）
  amplicut_frag_count_hist.tsv    每 read 片段数直方图（--split-multi 场景）
  amplicut_report.txt         Human-readable English report（英文文本报告）
  amplicut_run.json           参数、逐文件、逐引物、总计、阶段耗时
```

### 5.1 切后 FASTQ

| 字段 | 内容 |
|---|---|
| read 名 | 原样保留（不含 `@`）；`--split-multi` 拆出的第 i 个片段追加 `/i`（plus 行带名字时同步追加） |
| 序列 | 默认：`F + 内段 + rc(R)` 完整产物；`--trim-primer`：两引物之间的内段 |
| plus 行 | 原样保留（通常是 `+`，也可以是 `+readname`） |
| 质量 | 与序列逐碱基对应；反向 read 归一化时质量串同步反向 |
| unmatched | 序列、质量、read 名、plus 行都保持输入原样 |

- 反向 read 默认做反向互补，得到 F → R 方向；`--no-orient` 时保留 read 原方向
  （`--trim-primer` 时输出 `rc(内段)`，默认输出 read 顺序的完整产物；质量串同步按 read 顺序）
- 默认每条 read 只归一个最优引物，不会在多个引物文件里重复出现；
  `--split-multi` 时一条 read 内的多个扩增子片段会分别写入各自的引物文件
  （片段顺序按最优对排序逐段切分，同名 read 可能出现在多个引物文件中）
- 默认先做 read 级 Q 过滤；未通过 QC 的 read 不进入引物匹配，也不写 unmatched
- QC 只按 read Q 过滤，不做长度过滤；质量串保留给下游自行筛选

---

## 6. 参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `-p, --primers <FILE>` | 必填 | 引物表 |
| `-o, --out-dir <DIR>` | 必填 | 输出目录；非空需 `--force` |
| `--trim-primer` | 关 | 只保留两引物之间的内段；默认输出完整 `F + 内段 + rc(R)` 产物 |
| `--no-orient` | 关 | 不把 read 归一化为 F → R |
| `--min-read-q <Q>` | 20 | read 级 Q 阈值：`-10*log10(mean(10^(-Qbase/10)))`；低于阈值过滤，0 = 关闭 |
| `--max-edits <N>` | 2 | 近似救援每个引物端最大编辑数；0 = 只做精确匹配 |
| `--min-inner-len <N>` | 15 | 内段短于该值归 unmatched |
| `--min-span <N>` / `--max-span <N>` | 50 / 800 | 产物跨度（外侧引物起点之间）范围 |
| `--seed-len <N>` | 12 | 精确匹配种子长度，4–20 |
| `--workers <N>` / `--threads` | min(8, CPU) | 并行处理文件数 |
| `--batch-size <N>` | 20000 | 读/算/写每批 read 数 |
| `--recursive` | 关 | 递归扫描目录 |
| `--merge-by-primer` / `--merge` | 关 | 额外写 `by_primer/` 合并视图 |
| `--split-multi` | 关 | 一条 read 内含多个扩增子时全部拆出，分别写入各引物文件（记录名加 `/i` 后缀） |
| `--keep-unmatched` | 关 | 写出 unmatched FASTQ（默认不写，统计仍保留） |
| `--max-reads <N>` | 不限 | 每个文件最多处理 N 条（调试/抽样） |
| `--force` | 关 | 允许写入非空输出目录 |
| `--progress <MODE>` | auto | `auto`（仅终端绘制）/ `always`（强制绘制，含管道）/ `never` |
| `--log-level <LEVEL>` | info | error / warn / info / debug / trace |
| `--log-file <FILE>` | 无 | 日志同时写入文件 |

---

## 7. 算法与三阶段架构

### 7.1 读（read）

- `discover.rs`：展开文件/目录/列表，去重、稳定排序、生成唯一输出标签
- `primers.rs`：识别三种引物表格式，校验序列与重名
- `fastq.rs`：流式四行 FASTQ 读取，记录级容错，序列转大写
- 按 `--batch-size` 分批，控制内存占用

### 7.2 算（compute）

0. **Read Q 过滤**（`qc.rs`）
   - 每个 base Phred 转错误概率 `p=10^(-Q_base/10)`，对 read 内所有 base 求 `mean(p)`，
     再转回 `Q_read=-10*log10(mean(p))`
   - 默认 `--min-read-q 20`；低于阈值的 read 只计入 QC 统计，不参与引物匹配、不写 unmatched
   - 无论是否启用过滤，都会统计 read Q 的 mean/median/min/max 与直方图
1. **精确匹配**
   - 每个引物生成 4 条模式：`F`、`rc(R)`（F 方向），`R`、`rc(F)`（R 方向）
   - 2-bit 编码种子索引（默认 12 bp），命中后做全长逐字节校验
   - 只做完全匹配，不猜
2. **近似救援**（仅当精确阶段找不到合法配对，且 `--max-edits > 0`）
   - Myers 位并行算法，**HW/infix 模式**（水平增量 `hin = 0`，允许自由前缀）
   - 默认（单片段模式及 split-multi 的首片段尝试）每个模式只保留**最优编辑距离**的
     结束位置，与 edlib `task=locations` 的语义一致
   - `--split-multi` 下若最优距离语义找不到可配对结果，或在后续片段抽取阶段，改为
     **阈值语义**：保留每个模式所有 `d_end ≤ max_edits` 的终点（对已消费区间做掩码），
     避免一个精确命中/更近命中压制同引物的其它拷贝
   - 由结束位置枚举可能的起点，用带上界的 DP 还原真实起点与编辑数
   - 支持替换、插入、删除；每个引物端最多 `--max-edits` 个编辑
3. **配对选择**
   - F 方向要求 `right.start >= left.start`；R 方向要求 `left.start >= right.start`
   - 产物跨度必须在 `--min-span..=--max-span`
   - 排序键：编辑数少 → 匹配碱基多 → 跨度短
   - 同时统计该 read 能配上的引物数，>1 记为 multi-pair（嵌合/重复）
3b. **多片段拆分**（仅 `--split-multi`）
   - 单条 read 的切割尝试预算为 64（`fragments + failures ≤ 64`）：把片段覆盖的产物
     区间标记为已消耗，在剩余 hit 中重复"配对选择 → 切割"，直到没有合法配对；预算
     耗尽时若仍有候选则置 `truncated` 并告警
   - 任意一次切割失败（包括首次切割，如 `InnerTooShort`）只封堵该配对跨度并继续，
     失败计入 `frag_failures`；仅当最终没有任何片段被切出时才返回 `Unmatched`
   - 后续片段进入近似救援时，在已消费区间被掩码的剩余序列上用阈值命中（`≤ max_edits`）
     重新计算一次，避免精确拷贝压制同引物的突变拷贝
   - 近似锚定移位可能使切割输出越出配对跨度、与已切出片段重叠：此时把输出夹取到
     不重叠的最近边界，两个片段都保留；无法夹取时按切割失败处理（封堵该配对跨度
     并继续，失败计入 `frag_failures`）
   - ≥2 个片段时 read 计入 `multi_frag_reads`，各片段分别写出（记录名加 `/i`）
4. **切割**
   - 边界锚定：命中起点本身精确匹配则直接用该起点；否则 ±6 bp 窗口找引物全长精确匹配；
     找不到时在 ±12 bp 内找最长精确共有段（≥10 bp）；仍找不到则用比对起点
   - 内段边界取**对齐后的引物末端**，避免近似比对中的 indel 让内段整体偏移 1 bp
   - 内段 < `--min-inner-len` → `inner_too_short`；边界异常 → `boundary_anomaly`
   - 反向 read 归一化时序列反向互补、质量串同步反向
   - 引物被 read 边界截断时，内段仍然可切；输出只包含 read 中实际存在的碱基

### 7.3 写（write）

- `output.rs`：每个输入文件惰性创建引物输出，`BufWriter` 顺序写
- `merge.rs`：`--merge-by-primer` 时按输入顺序做字节拼接，内容与逐文件输出完全一致
- `stats.rs`：逐文件计数器 → 全局聚合，含逐引物、方向、救援、锚定方式、长度直方图
- `report.rs`：TSV / 文本 / JSON 三种报告
- `progress.rs`：`indicatif` 总进度条 + 每 worker 文件进度；日志行会自动 suspend 进度条
- `logging.rs`：带耗时、级别、线程名的结构化日志，可 tee 到文件

模块职责单一，但**没有引入 trait 层或泛型插件体系**：matcher 只依赖引物数据，
cutter 只依赖 matcher + 参数，output/report 只依赖结果结构；I/O 与算法可以独立测试。

---

## 8. 监控与报告

- 启动日志：版本、全部参数、引物数量/平均长度、输入文件数
- 文件日志：开始/结束、reads、QC-filtered、matched 率（占 QC-passed）、unmatched、rescued、reads/s、耗时
- 异常日志：坏 FASTQ 记录前 5 条、空文件、`--max-reads` 截断、无 read 引物
- 阶段计时：读取/计算/写出（文件级累计）与墙钟耗时、吞吐
- 英文文本报告包含：参数、输入、QC 通过率、read Q 统计、切割结果（含 4 类未命中原因）、
  方向、嵌合、锚定方式、内段长度 mean/median/mode/min/max、逐引物表、逐文件表、错误列表
- `amplicut_run.json` 可直接接入监控/流水线，字段包括 `totals`、`files[]`、
  `primers[]`、`parameters`、`merge`

QC 未通过、未命中、matched 的关系：`total_reads = qc_filtered + matched + unmatched`；
`matched_pct` 和 4 类未命中原因的分母都是 **QC-passed**。
`matched` 始终按 read 计数；`fragments`（拆出的片段总数）≥ `matched`，
两者仅在未启用 `--split-multi` 时相等。

未命中原因（互斥）：

| 原因 | 含义 |
|---|---|
| `no_primer_hits` | read 上没有任何引物端模式命中 |
| `no_valid_pair` | 有命中，但无法组成方向/跨度合法的引物对 |
| `boundary_anomaly` | 配对成立但边界重叠或越界 |
| `inner_too_short` | 配对成立但内段短于 `--min-inner-len` |

---

## 9. 验证结果（2026-12-02，棉花数据）

参考实现：`../cut_barcode_primers.py`（精确匹配 + edlib `HW, k=2` 救援）。
下表的 9.1–9.3 使用 `--min-read-q 0 --trim-primer`（关闭 QC、内段模式），用于和旧版结果逐字节/逐计数对比；
9.4–9.5 是默认 Q20 QC 的结果。
引物表 `../04.SSR引物-棉花.csv`，数据
`20261030_260202Y0006_Run0001_called_barcode_v_new_model_gapaffine/demuxed/`。

### 9.1 单文件精确匹配（QC off，`--min-read-q 0 --trim-primer --max-edits 0`）

| 指标 | Python 参考 | Amplicut |
|---|---:|---:|
| reads | 2,846 | 2,846 |
| matched | 2,221 | 2,221 |
| unmatched | 625 | 625 |
| unmatched_closed | 60 | 60 |
| fwd / rev | 1,139 / 1,082 | 1,139 / 1,082 |

- 60 个引物的逐引物计数完全一致
- 54 个引物输出 + unmatched 共 **55 个 FASTQ 文件逐字节相同**

### 9.2 单文件近似救援（QC off，`--min-read-q 0 --trim-primer --max-edits 2`）

| 指标 | Python 参考 | Amplicut |
|---|---:|---:|
| matched | 2,465 | 2,465 |
| unmatched | 381 | 381 |
| unmatched_closed | 60 | 60 |
| rescued | 244 | 244 |
| fwd / rev | 1,262 / 1,203 | 1,262 / 1,203 |

### 9.3 整个 demuxed 文件夹（QC off，`--trim-primer`，100 个 FASTQ，8 workers）

| 指标 | Python 参考 | Amplicut |
|---|---:|---:|
| reads | 397,389 | 397,389 |
| matched | 338,469 | 338,469 |
| unmatched | 58,920 | 58,920 |
| unmatched_closed | 6,152 | 6,152 |
| fwd / rev | 170,490 / 167,979 | 170,490 / 167,979 |

- **100 个文件的逐文件统计、全部 100 × 60 个“文件 × 引物”计数完全一致**
- 5,178 个引物输出 FASTQ 的记录名集合完全一致，无多出、无遗漏
- 序列/质量层面有 4,641 条（占全部 1.371%，占救援 read 14.17%）救援 read 的边界与 Python 原始切点相差 ±1 bp；
  这是本工具按既有 amplicon 脚本的做法加入了**边界锚定**（±6 bp 精确 /
  ±12 bp 局部共有段）导致的，属于切割边界校准，不是归属或计数差异
- 运行：约 6–9 s，约 **5–7 万 reads/s**（随磁盘缓存和机器负载变化），输出 5,178 个 FASTQ / 136.0 MB（本机 8 workers，耗时随机器/磁盘缓存变化）

> 精确匹配阶段的输出与参考逐字节一致；差异只可能出现在近似救援 read 的边界上。

### 9.4 单文件默认 QC（`Adaptor-barcode201-1.fastq`，Q20）

| 指标 | Python 参考 | Amplicut |
|---|---:|---:|
| total reads | 2,846 | 2,846 |
| QC filtered | 529 | 529 |
| QC passed | 2,317 | 2,317 |
| matched（of QC-passed）| 2,125 | 2,125 |
| unmatched | 192 | 192 |
| unmatched_closed | 56 | 56 |
| rescued | 108 | 108 |
| fwd / rev | 1,084 / 1,041 | 1,084 / 1,041 |

- 60 个引物的逐引物计数完全一致

### 9.5 整个 demuxed 文件夹默认 QC（Q20，100 个 FASTQ，8 workers）

| 指标 | Python 参考 | Amplicut |
|---|---:|---:|
| total reads | 397,389 | 397,389 |
| QC filtered | 67,234 | 67,234 |
| QC passed | 330,155 | 330,155 |
| matched（of QC-passed）| 300,501 | 300,501 |
| unmatched | 29,654 | 29,654 |
| unmatched_closed | 5,633 | 5,633 |
| rescued | 16,314 | 16,314 |
| fwd / rev | 151,515 / 148,986 | 151,515 / 148,986 |

- **100 个文件的逐文件统计、全部 100 × 60 个“文件 × 引物”计数完全一致**
- QC 公式与 Python 参考逐 read 一致（base Q → 错误概率 → 均值 → Phred）

---

## 10. 作为 Rust 库使用

`amplicut` 同时提供库（`lib`）和命令行程序，其他 Rust 项目可以直接依赖：

```toml
[dependencies]
amplicut = { path = "../amplicut" }   # 或 git = "https://github.com/keithyin/amplicut"
```

两层 API：

- **低层（逐 read）**：`load_primers` 或在内存中构造 `Primer`，用 `Cutter::new`
  和 `Cutter::classify` 得到 `Outcome`；`Matched::extract` 返回已按输出方向
  处理好的序列和质量值。不写任何文件，适合嵌进自己的 read 循环。
- **高层（批处理）**：填好 `Config`（`Config::default()` 提供与命令行一致的默认值）
  后调用 `amplicut::pipeline::run(&config)`，完成 FASTQ 发现、并行处理、
  per-primer FASTQ 与报告输出，返回 `RunSummary`。

```rust
use amplicut::{Config, ProgressMode};

let mut config = Config::default();
config.inputs = vec!["reads.fastq".into()];
config.primer_file = "primers.tsv".into();
config.out_dir = "out".into();
config.progress = ProgressMode::Never;

let summary = amplicut::pipeline::run(&config)?;
println!("{} reads, {} matched", summary.reads, summary.matched);
```

库只通过 `tracing` 发出事件，不会安装全局 subscriber；日志由调用方决定。
完整 API 文档见 <https://docs.rs/amplicut>，也可运行 `cargo doc --no-deps --open` 本地查看。

## 11. 测试

```bash
cargo test          # 69 个单元测试 + 8 个 CLI 集成测试
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```

测试产出目录：

```text
amplicut/test_output/
  inputs/           小规模测试输入（3 个 barcode fastq + 列表文件）
  parity_exact/     单文件精确匹配
  parity_exact_final/ 与 Python 逐字节对比的精确输出
  ref_exact/        Python 参考输出
  parity_rescue/    单文件近似救援
  folder_run/       文件夹 + 多 worker + merge + debug 日志
  list_run/         列表 + --no-orient + 默认完整产物
  qc_run/           单文件 Q20 QC（内段）
  noqc_run/         单文件 QC off（内段）
  full_run/         整个 demuxed 文件夹 100 文件，默认 Q20
  full_run_noqc/    整个 demuxed 文件夹 100 文件，QC off
```

这些目录都在 `amplicut/test_output/` 下，不写回任何既有数据目录。

---

## 12. GitHub Actions / 发布

- **CI**（`.github/workflows/ci.yml`）：push/PR 到 `main` 时运行
  - `cargo fmt --check`
  - `cargo clippy --all-targets --locked -- -D warnings`
  - 在 Ubuntu / Windows / macOS 三个平台运行 `cargo test --locked`
  - 构建 release binary
- **CD**（`.github/workflows/publish.yml`）：只发布到 crates.io，不创建 GitHub Release、不推送二进制
  - 触发：push 形如 `v*` 的 tag
  - 先校验 tag 与 `Cargo.toml` 的 `version` 一致
  - 运行测试 + `cargo publish --dry-run --locked`
  - 用仓库 secret `CARGO_REGISTRY_TOKEN` 执行 `cargo publish --locked`

发布步骤：

```bash
# 1) 修改 Cargo.toml 的 version，提交
# 2) 打 tag 并推送（tag 必须是 v + version）
git tag v0.2.0
git push origin v0.2.0
```

在 GitHub 仓库的 **Settings → Secrets and variables → Actions** 中添加
`CARGO_REGISTRY_TOKEN`（crates.io API token）。`cargo publish` 不会覆盖已发布版本，
重复推送同一个 tag 会失败。

---

## 13. 限制

- 只支持标准四行 FASTQ；不支持 gzip/bzip2（会明确报错）
- 引物序列只支持 `A/C/G/T/N`；不支持简并碱基
- 单端数据；不做 barcode/接头拆分（那是上游 demux 的职责）
- QC 只做 read 级 Q 过滤（默认 Q20），不做长度过滤；未通过 QC 的 read 不写出（只计数）
- 近似救援在单片段模式默认采用“每个模式取最优距离位置”的 edlib 语义；与原始 edlib
  在极少数多个同分起点的情况下可能选择不同起点
- 引物被 read 末端截断时，输出只包含 read 中实际存在的碱基
- `--split-multi` 按贪心顺序（编辑数少 → 匹配碱基多 → 跨度短）逐段切分，
  不做全局最优分段；高度重叠/嵌套的扩增子按先切到的片段为准
- `--split-multi` 的近似救援在首片段之后使用阈值命中（`≤ max_edits`）；单片段模式仍
  保持全局最优距离语义。单条 read 的切割尝试预算为 64（片段数 + 失败配对数 ≤64，
  无失败时最多 64 个片段），预算耗尽且仍有候选时置 `truncated` 并输出警告；
  每模式命中缓冲上限 256（极端重复 read 可能被截断）
- 单条 read 的片段数直方图按 1..=10 分箱，≥10 归入最后一箱
- `--force` 只覆盖同名输出，不清理输出目录里的旧文件；需要干净结果时请换新目录
- `test_output/` 是本次验证生成的示例产物，可随时删除，不影响源码和原始数据

---

## 14. 名字

`Amplicut` = amplicon + cut，读作 “am-pli-cut”；命令名即 `amplicut`。
