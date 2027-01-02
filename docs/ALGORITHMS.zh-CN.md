# gatkrs 怎样复现 GATK 的变异检测算法

**中文** | [README](../README.zh-CN.md) | [源码结构](SOURCE-LAYOUT.md)（英文） | [和 GATK 的比对](CONCORDANCE.zh-CN.md)

这篇文档按数据流动的顺序，讲清楚从 BAM/CRAM 到单样本 GVCF、再到多样本联合 VCF 的每一步：输入输出是什么，原理是什么，代码实际用的公式和默认参数是多少，写在哪个文件的哪个函数里，以及要和 GATK 逐字节相同，哪些细节必须对上。

对照的版本是 GATK 4.7.0.0 和它自带的 Intel GKL 0.9.1。文中的参数、公式都按 gatkrs 的源码写，并和 GATK 4.7.0.0 的源码核对过。源码路径都相对于 `src/calling/`，写成 `文件::函数`。命令怎么用见 [README](../README.zh-CN.md)，规则清单、速度和测试数据见 [GENERAL-PIPELINE.md](GENERAL-PIPELINE.md)（英文），这里不重复。

## 目录

- [总览](#总览)
- [第 1 步：读段过滤、降采样和修剪](#第-1-步读段过滤降采样和修剪)
- [第 2 步：找活跃区域](#第-2-步找活跃区域)
- [第 3 步：局部组装](#第-3-步局部组装)
- [第 4 步：PairHMM 计算读段似然](#第-4-步pairhmm-计算读段似然)
- [第 5 步：判定基因型](#第-5-步判定基因型)
- [第 6 步：参考置信度和 GVCF](#第-6-步参考置信度和-gvcf)
- [第 7 步：合并 GVCF](#第-7-步合并-gvcf)
- [第 8 步：联合分型](#第-8-步联合分型)
- [怎样做到逐字节相同](#怎样做到逐字节相同)
- [实现上和 GATK 不同的地方](#实现上和-gatk-不同的地方)
- [已知还不一样的地方](#已知还不一样的地方)
- [默认参数一览](#默认参数一览)
- [自己验证](#自己验证)
- [参考文献](#参考文献)

## 总览

```text
BAM / CRAM
  │  HaplotypeCaller（每个样本单独跑）
  ├─ 1 读段过滤、降采样、修剪
  ├─ 2 活跃区域        每个位点有多像“有变异” → 切成不超过 300 bp 的区域
  ├─ 3 局部组装        活跃区域里的 reads → de Bruijn 图 → 候选单倍型
  ├─ 4 PairHMM        每条 read 对每条单倍型的似然
  ├─ 5 判定基因型      似然 → GT、PL、GQ、QUAL
  └─ 6 参考置信度      没有变异的位置也给出“有多确定没有变异”
  ▼
单样本 GVCF
  │  CombineGVCFs
  └─ 7 合并           对齐位点和等位基因，只搬动 PL 和 AD，不重新计算
  ▼
多样本 GVCF
  │  GenotypeGVCFs
  └─ 8 联合分型        所有样本一起估计等位基因频率、QUAL，再定基因型和注释
  ▼
联合 VCF
```

全文反复用到下面几个量：

| 记号 | 含义 |
|---|---|
| `Q` | Phred 质量值，错误概率 `e = 10^(-Q/10)` |
| `P` | 倍性（`-ploidy`，默认 2） |
| `GL` | 基因型似然的 log10 值 |
| `PL` | `round(-10 × (GL - 最大的 GL))`，整数，最可能的基因型是 0 |
| `GQ` | 第二小的 PL 减去最小的 PL，写出时最大为 99 |
| `<NON_REF>` | GVCF 里的占位等位基因，代表“没有列出来的任何其他等位基因” |

基因型按 VCF 规定的顺序排列。二倍体两个等位基因是 `0/0, 0/1, 1/1`，三个等位基因是 `0/0, 0/1, 1/1, 0/2, 1/2, 2/2`。`P` 倍体、`n` 个等位基因共有 `C(P+n-1, P)` 种基因型（`genotype.rs::genotypes`、`genotype_count`）。

HaplotypeCaller 对基因组走两遍（`hc/mod.rs::run`）。第一遍算每个位点的活跃度并切出区域（第 2 步），第二遍对活跃区域做第 3 到 5 步，对其余位置做第 6 步。

## 第 1 步：读段过滤、降采样和修剪

| | |
|---|---|
| **输入** | 按坐标排序、有索引的 BAM 或 CRAM，参考基因组 FASTA |
| **输出** | 干净的 reads：边缘低质量碱基、接头、重复计算的重叠部分都已处理 |
| **源码** | `io.rs`、`read.rs`、`hc/input.rs`、`hc/clip.rs` |
| **对应的 GATK 类** | `HaplotypeCallerEngine.makeStandardHCReadFilters`、`PositionalDownsampler`、`ReservoirDownsampler`、`AssemblyBasedCallerUtils.finalizeRegion`、`FragmentUtils` |

### 1.1 过滤

`read.rs::passes_default_filters` 去掉下面这些 reads：

- 没有比对上、次要比对（secondary）、标记为重复、未通过测序质控的。补充比对（supplementary）会保留。
- 比对质量（MAPQ）小于 20，或者是表示“未知”的 255。
- CIGAR 有问题的：为空、有长度为 0 的操作、插入和缺失紧挨着、以缺失开头或结尾、含跳跃（`N`）、不消耗参考碱基。
- 没有质量值，或者质量值、CIGAR 和序列的长度对不上。
- 没有读组标签 `RG`。

参考序列一律转成大写，`ACGT` 以外的字母当作 `N`。

### 1.2 降采样

同一个起点上超过 50 条 reads 时，只留 50 条（`--max-reads-per-alignment-start`），用的是蓄水池抽样（reservoir sampling）。前 50 条先占满 50 个位置，之后第 `k` 条抽一个 `[0, k)` 之间的随机整数，小于 50 就替换掉那个位置上的 read，否则丢弃（`read.rs::reservoir`）。

随机数来自 Java 的 `java.util.Random`，种子固定为 47382911。例如程序遇到的第一个拥挤起点有 53 条 reads，三次抽到的是 36、25、46，于是第 51、52、53 条依次替换 36、25、46 号位置（从 0 数）。

> **要对上的细节：** GATK 整次运行共用一个随机数发生器，前面多抽一次，后面全部跟着变。所以 gatkrs 不管用几个线程，都按参考基因组的顺序决定每个拥挤起点留哪些 reads（`hc/input.rs::Thinner`）。用 `-L` 时，只有和区间（两侧各加 100 bp）重叠的 reads 才参与抽样。

### 1.3 修剪

`hc/clip.rs::finalize` 和 `region_reads` 按固定顺序处理每条 read：

1. **软剪切（soft clip）：** 片段长度可信时，把软剪切的碱基还原成比对上的碱基，否则直接剪掉。“可信”指 reads 成对、两端都比对上、方向相反，并且位置和片段长度不矛盾（`read.rs::well_defined_fragment`）。
2. **低质量末端：** 从两端向内剪掉质量值 ≤ 9 的碱基。
3. **接头：** 剪掉超出片段另一端的碱基，它们来自测序接头（`read.rs::clip_adaptor`）。
4. **区域：** 剪到活跃区域加两侧各 100 bp 的范围内，然后排序。
5. **配对重叠：** 同一片段的两条 read 重叠时，同一个分子被读了两遍，不能当作两份独立的证据。两边碱基一致时，质量值都压到不超过 20；不一致时，都改成 0（`correct_overlaps`）。这里的 20 是 PCR 替换错误质量值 40 的一半。

> **要对上的细节：** 顺序本身会影响结果。例如区域收哪些 reads，看的是文件里原来的比对范围，所以由软剪切还原出来的碱基不会把一条 read 带进新的区域。

## 第 2 步：找活跃区域

| | |
|---|---|
| **输入** | 每个位点上堆叠的碱基（pileup） |
| **输出** | 一串首尾相接的区域，每个标为活跃或不活跃，最长 300 bp |
| **源码** | `pileup.rs::activity_at`、`ref_vs_any`、`Partitioner`，`activity.rs::NonReference`，`hc/activity.rs` |
| **对应的 GATK 类** | `HaplotypeCallerEngine.isActive`、`ReferenceConfidenceModel`、`BandPassActivityProfile`、`AssemblyRegionIterator` |

组装和 PairHMM 很慢，所以先用便宜的办法找出“可能有变异”的地方。

### 2.1 每个位点的活跃度

每个碱基只分成“和参考相同”与“不同”两类。下面几种都算不同：碱基和参考不一样，这里是缺失，旁边有插入或缺失，紧挨着软剪切。质量值 ≤ 10 的碱基不计，缺失的质量值按 30 算。一个质量值为 `Q` 的观察对两类的似然是：

```math
p_{\text{相符}} = 1 - 10^{-Q/10}, \qquad p_{\text{不符}} = \frac{10^{-Q/10}}{3}
```

`P` 份拷贝里有 `i` 份是非参考时，全部 `n` 个观察的似然是：

```math
GL_i = \sum_{r=1}^{n} \log_{10}\!\big[(P-i)\,p_r(\text{ref}) + i\,p_r(\text{alt})\big] - n\log_{10}P
```

倍性设为 1 时，这一步仍按 2 计算。

`GL` 先变成整数 PL，再乘上先验。先验是 beta 二项分布，伪计数为参考 10、非参考 0.01，来自杂合率 0.001 和标准差 0.01：`10 = 0.001 / 0.01²`，`0.01 = 0.001 × 10`。活跃度等于 `1 - P(全部是参考)`。如果“全部是参考”本来就是最可能的，活跃度直接记为 0。

举例，二倍体，碱基质量值都是 30（用 `ref_vs_any` 和 `NonReference` 实际算出）：

| 总数 | 非参考 | PL（0、1、2 份非参考） | 活跃度 |
|--:|--:|---|--:|
| 30 | 1 | 0, 55, 973 | 0 |
| 30 | 3 | 14, 0, 848 | 0（乘上先验后仍是纯合参考最可能） |
| 20 | 3 | 44, 0, 531 | 0.9786 |
| 28 | 8 | 194, 0, 611 | 约 1 |

### 2.2 平滑

单个位点的活跃度再用高斯核摊到两侧，标准差 17 bp，两侧各 50 bp，核的总和归一为 1（`pileup.rs::kernel`）。核的中心是 0.0235，边缘是 0.0003，所以一个活跃度为 1 的位点，会让左右大约 37 bp 内的值都超过下面的阈值 0.002。

如果软剪切旁边的非参考 reads 平均有超过 6 个高质量（> 28）的软剪切碱基，说明附近可能有大的插入或缺失，这个位点会被加重。平均值取整为 `n`，它的贡献就乘以 `2n+1`。

> **要对上的细节：** 从 GATK 的代码看，这 `2n+1` 份像是要分别放到两侧的位置上，但 `BandPassActivityProfile` 实际把每一份都以原位点为中心去平滑。gatkrs 照实际行为做。

### 2.3 切成区域

平滑后大于 0.002 的位点是活跃的，连续的同类位点合成一个区域。活跃区域连续达到 300 bp 时要切开，切点选活跃度最低的局部低谷，并且切下的一段不短于 50 bp。没有被切开的区域可以更短，例如一个孤立的、活跃度为 1 的位点得到 75 bp 的区域，活跃度 0.09 的只有 11 bp。每个区域两侧再各加 100 bp，供后面组装使用。

> **要对上的细节：** GATK 边读边切。攒够 400 个位点（最大长度 300，加上活跃度最远能传播的 100）就在加入下一个位点之前尝试切出一个区域。这时后面的位点还没有读到，切点可能和“看完全部再切”不同。`Partitioner::feed` 用同样的时机切。
>
> 几个低谷一样低时，切在哪里取决于浮点数的最后一位，所以活跃度本身也要和 GATK 每一位都相同，包括它用的 commons-math `logGamma`（`cmath.rs::log_gamma`）。0.1.8 及以前用的公式在数学上相等，但约 4% 的值最后一位不同。连续活跃超过 300 bp、变异间隔又很均匀时，偶尔会切在别处，切口两侧的 reads 和单倍型也就跟着变。

## 第 3 步：局部组装

| | |
|---|---|
| **输入** | 一个活跃区域的 reads 和这段参考序列 |
| **输出** | 候选单倍型（一段段完整的序列），每条带有和参考的比对 |
| **源码** | `rta.rs::assemble`、`create_graph`、`k_best_paths`，`gsw.rs`，`align.rs::events`，`caller/trim.rs` |
| **对应的 GATK 类** | `ReadThreadingAssembler`、`ReadThreadingGraph`、`SeqGraph`、`GraphBasedKBestHaplotypeFinder`、`EventMap`、`AssemblyRegionTrimmer` |

原来的比对在插入缺失附近经常是错的。组装不看原来的比对，只用 reads 的序列重新拼出这一段可能有哪几种样子。

### 3.1 建图

用 de Bruijn 图，k-mer 长度是 10 和 25，各建一张。节点是长度为 `k` 的片段，相邻片段连成边，边的权重是支持它的 reads 数。

1. 先把参考序列串进图里，再串 reads。reads 去掉软剪切，在质量值 < 10 或 `N` 的地方断开，只用长度不小于 `k` 的小段。
2. 在同一条序列里出现不止一次的 k-mer 不合并，否则重复序列会把图绕成环。
3. 参考序列本身有重复 k-mer、图里有环、或者重复的 k-mer 超过四分之一时，这个 `k` 作废。
4. 10 和 25 都作废时，依次试 35、45 直到 85，成功一个就停。最后一次（85）放宽要求，允许参考里有重复 k-mer，也允许重复 k-mer 较多。

### 3.2 清理

1. **剪枝：** 一条不分叉的链，如果每条边的权重都小于 2 并且不属于参考，就删掉。测序错误多半只出现一次。
2. **接回断头：** 变异靠近 read 末端时，分支可能没能回到参考路径。把这样的断头和参考做 Smith-Waterman 比对，分支至少 4 个节点、比对足够简单，就接回去（`recover_dangling_tails`、`recover_dangling_heads`）。
3. **化简：** 去掉连不到参考的部分，把不分叉的链压成一个节点，再反复合并共同的前缀和后缀，直到图不再变化，最多 100 轮。

### 3.3 取路径

从参考的起点到终点，每条路径就是一条候选单倍型。路径的得分是沿途每条边所占比例的对数之和：

```math
\text{score} = \sum_{e \in \text{path}} \log_{10}\frac{w_e}{\sum_{e' \text{ 与 } e \text{ 同起点}} w_{e'}}
```

每张图取得分最高的 128 条（`k_best_paths`）。参考单倍型总是在候选里。

每条单倍型再用 Smith-Waterman 比对回参考，匹配 200、错配 −150、开口 −260、延伸 −11，插入缺失统一左对齐。例如参考里连续 8 个 `T`，单倍型里只有 6 个，结果写成 `4M2D25M`，缺失放在最左边。比对里和参考不同的地方就是变异事件（`align.rs::events`）。

> **要对上的细节：**
> - 得分相同的路径谁先谁后，决定了谁进前 128。GATK 按碱基顺序打破平局，而得分是浮点数，对数函数最后一位不同就可能把“相等”变成“不等”。这正是必须复现 Java 数学函数的原因之一。
> - GATK 用的图库按加入的先后遍历节点和边，化简的顺序由它决定。`rta.rs::Graph` 保持同样的先后顺序。

### 3.4 裁剪到变异附近

组装时用的范围较宽，计算似然时只需要变异附近。`trim_span` 在变异两侧各留一段：SNP 留 20 bp，插入缺失留 75 bp，落在短串联重复里的插入缺失再加上重复区的长度。单倍型裁剪后变得相同的合并，然后按长度、再按碱基排序。

如果只剩下参考单倍型，或者没有任何变异事件，这个区域就按第 6 步写成参考。

## 第 4 步：PairHMM 计算读段似然

| | |
|---|---|
| **输入** | 裁剪后的 reads 和候选单倍型 |
| **输出** | 一张表：每条 read 来自每条单倍型的概率（log10） |
| **源码** | `caller/mod.rs::score_reads`、`hmm_inputs`，`gkl.rs`，`pcr_error.rs`，`realign.rs` |
| **对应的 GATK 类** | `PairHMMLikelihoodCalculationEngine`、`VectorLoglessPairHMM`（调用 GKL 的本地代码）、`AlleleLikelihoods` |

### 4.1 输入的质量值

- **碱基质量：** 取碱基质量值和 MAPQ 中较小的一个，小于 18 的一律改成 6。
- **缺口开口（gap open）：** 基础值 45，在短串联重复里降低，因为 PCR 在那里容易多拷或少拷一个单元。重复 `n` 次时上限是：

```math
\text{cap}(n) = \max\!\Big(10,\ \operatorname{round}\big(41 - e^{\,n/(3\pi)}\big)\Big), \qquad n \le 20
```

- **缺口延伸：** 固定为 10。

例如 `AAAA` 的开口质量是 `39,39,39,45`，最后一个碱基不调整。12 个 `A` 是 11 个 37 加一个 45。重复 20 次时降到 33。

### 4.2 递推

`M`、`X`、`Y` 三个状态分别是对齐、read 上多出的碱基、read 上缺少的碱基。行 `i` 走 read，列 `j` 走单倍型：

```math
\begin{aligned}
M_{i,j} &= \pi_{i,j}\,\big[M_{i-1,j-1}\,t_{MM} + (X_{i-1,j-1} + Y_{i-1,j-1})\,t_{GM}\big] \\
X_{i,j} &= M_{i-1,j}\,t_{MX} + X_{i-1,j}\,t_{XX} \\
Y_{i,j} &= M_{i,j-1}\,t_{MY} + Y_{i,j-1}\,t_{YY}
\end{aligned}
```

| 量 | 取值 |
|---|---|
| `π`（发射概率） | 碱基相同或有一个是 `N`：`1 - e`；不同：`e / 3` |
| `t_MX`、`t_MY` | `10^(-插入开口/10)`、`10^(-缺失开口/10)` |
| `t_MM` | `1 - (t_MX + t_MY)` |
| `t_XX`、`t_YY` | `10^(-10/10) = 0.1` |
| `t_GM` | `1 - 0.1 = 0.9` |

第 0 行的 `Y` 全部是 `1 / 单倍型长度`，意思是 read 可以从单倍型的任何位置开始，不扣分。结果是最后一行 `M` 和 `X` 的总和：

```math
\log_{10} P(\text{read} \mid \text{hap}) = \log_{10} \sum_{j} \big(M_{R,j} + X_{R,j}\big)
```

一个能手算的例子。单倍型 `GATTACAGGCTAACCGTTAG`，碱基质量都是 30：

| read | 和单倍型的差别 | log10 似然 |
|---|---|--:|
| `TACAGGCTAA` | 完全相同 | −1.3518 |
| `TACAGTCTAA` | 一个错配 | −4.8284 |
| `TACAGCTAA` | 少一个 `G` | −5.0954 |

第一行约等于 `log10(1/20) = −1.30` 再加一点测序错误的代价。错配多付了约 `log10(0.001/3) = −3.48`。

> **要对上的细节：** 这里要和 GKL 的机器指令对齐，而不只是和公式对齐。
> - 用单精度浮点计算，初值乘上 `2^120` 防止下溢。结果小于 `1e-28` 时，换双精度、初值 `2^1020` 重算。
> - 乘加合并成一条指令（FMA），只舍入一次；哪些项合并、按什么次序，都和 GKL 相同。
> - 打开 flush-to-zero：小到不能用正常单精度表示的数直接变成 0。
> - `t_MM` 是查表得来的，表本身用近似的对数加法和常数 `0.434294` 建成，和精确的 `1 - (t_MX + t_MY)` 有极小的差别。

### 4.3 算完之后

1. **封底：** 一条 read 对任何单倍型的似然，不低于它最好的那个减 4.5。意思是这条 read 有 `10^-4.5` 的机会根本比对错了地方，不能让它一条就否决某个等位基因。
2. **丢弃：** 最好的似然仍低于 `-4 × min(2, ceil(0.02 × 长度))` 的 read 丢掉。长度超过 50 bp 时这个界线是 −8，相当于两个以上的高质量错误，说明没有一条单倍型能解释它。
3. **重新比对：** 每条 read 按最像的单倍型重新比对回参考（`realign.rs::realign`）。似然相差不到 0.2 时，优先选参考，其次选和参考差异简单的。后面的注释和参考置信度都用新的比对。

## 第 5 步：判定基因型

| | |
|---|---|
| **输入** | 读段似然表、单倍型上的变异事件 |
| **输出** | 变异记录：`REF`、`ALT`、`QUAL`、`GT`、`AD`、`DP`、`GQ`、`PL`、`SB` 和注释 |
| **源码** | `caller/site.rs`、`genotype.rs`、`caller/rank_sum.rs`、`caller/phase.rs` |
| **对应的 GATK 类** | `HaplotypeCallerGenotypingEngine`、`GenotypingEngine`、`GenotypeLikelihoodCalculator`、`AlleleFrequencyCalculator`、`AlleleSubsettingUtils` |

### 5.1 从单倍型到等位基因

对每个变异位置（`site_alleles`）：

- 所有单倍型在这里的写法合并成一组等位基因。`REF` 取最长的一个，较短的用参考碱基补齐。
- 如果某条单倍型在这里处于上游缺失的内部，它的等位基因写成 `*`（spanning deletion）。
- 一条 read 对某个等位基因的似然，取携带这个等位基因的所有单倍型里最大的一个（`allele_likelihoods`）。
- `<NON_REF>` 的似然取其他等位基因中低于最好值的那些的中位数；没有更低的，就等于最好值（`non_ref_likelihood`）。
- 只用和 `REF` 所在位置（两侧各多 2 bp）重叠的 reads。配对的另一条比对到别的染色体上的 reads 参与组装，计入 `DP` 和 `RAW_MQandDP`，但不用来定基因型。

### 5.2 基因型似然

基因型 `g` 含有等位基因 `a` 共 `c_a` 份：

```math
GL_g = \sum_{r} \log_{10}\Big[\sum_{a \in g} c_a \cdot 10^{\,L_{r,a}}\Big] - n\log_{10}P
```

`L` 是上一小节得到的 read 对等位基因的似然。这和第 2 步的公式是同一个模型，只是等位基因可以有很多个。含两种等位基因的基因型用查表的近似对数加法，含三种以上的用线性空间求和，都和 GATK 一样（`genotype_likelihoods`）。

`GL` 立刻四舍五入成整数 PL，后面的 QUAL 都从整数 PL 换算回来计算。基因型数超过 1,024 时，先去掉支持最少的等位基因；超过 6 个 ALT（`--max-alternate-alleles`）时，只保留最可能的 6 个。如果连同 `REF` 和 `<NON_REF>` 仍超过 50 个等位基因，整个位点跳过；按 1,024 的上限推算，这只会发生在单倍体（`-ploidy 1`）上。

### 5.3 等位基因频率和 QUAL

单样本和联合分型用同一个计算器（`genotype.rs::allele_frequency_grouped`）。它把等位基因频率 `f` 当作未知数，用 EM 迭代求出。先验是 Dirichlet 分布，伪计数为：

| 等位基因 | 伪计数 `α` |
|---|--:|
| 参考 | 10 |
| 长度和 `REF` 相同（SNP） | 0.01 |
| 长度不同（插入缺失），以及 `<NON_REF>` | 0.00125 |

从 `f_a = 1/等位基因数` 开始，重复下面三步，直到期望拷贝数的变化不超过 0.1：

```math
\begin{aligned}
\text{后验：}\quad & p_{s,g} \propto \frac{P!}{\prod_a c_a!}\; 10^{GL_{s,g}} \prod_a f_a^{\,c_a} \\
\text{期望拷贝数：}\quad & N_a = \sum_{s}\sum_{g} c_a(g)\, p_{s,g} \\
\text{新的频率：}\quad & f_a = \frac{\alpha_a + N_a}{\sum_b (\alpha_b + N_b)}
\end{aligned}
```

`QUAL` 是“所有样本都是纯合参考”这个概率的 Phred 值：

```math
\text{QUAL} = -10 \sum_{s} \log_{10} p_{s,\,\text{纯合参考}}
```

位点含有 `*` 时，只由参考和 `*` 组成的基因型也算“没有变异”。每个等位基因还单独算一个“不存在”的概率，第 8 步决定去留时用。`MLEAC` 是期望拷贝数四舍五入。

**算一遍。** 仓库自带的测试样本 `S0` 在 `chr1:652`，`G` 变 `A`，参考 reads 17 条、非参考 14 条：

```text
PL   = 430,0,581,482,623,1104        基因型顺序 0/0 0/1 1/1 0/2 1/2 2/2，2 是 <NON_REF>
N    = 1.000, 1.000, 0.000           两轮后收敛
f    = 0.91581, 0.08409, 0.00010     例如 (10 + 1) / (10.01125 + 2)
QUAL = 422.64                        和 GVCF 里写出的相同
```

纯合参考的 PL 是 430，QUAL 却是 422.64。少掉的 7.36 来自频率：`10·log10(f_G / (2·f_A)) = 7.36`，参考等位基因更常见，“没有变异”就没有 PL 显示的那么不可能。

### 5.4 定基因型

取 `GL` 最大的基因型，`GQ` 是第二好和最好的差（`call_genotype`）。三个特例：

- 最好的基因型含有 `<NON_REF>`：写成纯合参考，PL 全部为 0。
- 是纯合参考，但和第二名几乎打平（GQ 约等于 0）：写成 `./.`。
- 整个区域没有任何一个位点定出基因型：这个区域按参考写。

GVCF 模式下，只要有一个 ALT 可能存在就写出记录，不要求 QUAL 达到 30，这个门槛留给联合分型。

### 5.5 注释和定相

- **`AD`、`SB`：** 只数“说得清”的 reads，即最好和第二好的等位基因的似然相差超过 0.2。`SB` 再按正负链分开。
- **`BaseQRankSum`、`MQRankSum`、`ReadPosRankSum`：** 比较支持 ALT 和支持 REF 的 reads 在碱基质量、比对质量、位置上有没有系统差别，用 Mann-Whitney 秩和检验。两组都少于 10 条时枚举所有排列，否则用正态近似（`caller/rank_sum.rs::mann_whitney_z`）。
- **`RAW_MQandDP`：** 比对质量的平方和与 reads 数，留给联合分型算 `MQ`。
- **`PGT`、`PID`、`PS`：** 物理定相。两个变异总是出现在同一组单倍型上，就标成同相；总是出现在互补的两组上，就标成反相（`caller/phase.rs::phase_calls`）。和 GATK 一样只对二倍体做。

## 第 6 步：参考置信度和 GVCF

| | |
|---|---|
| **输入** | 不活跃区域、活跃区域里没有变异的位置，以及那里的 reads |
| **输出** | GVCF：变异记录之间由参考块（reference block）填满 |
| **源码** | `pileup.rs::ref_confidence`、`indel_bits`，`hc/chunk.rs`，`hc/blocks.rs` |
| **对应的 GATK 类** | `ReferenceConfidenceModel`、`GVCFBlockCombiner`、`HomRefBlock` |

一个位点没有报变异，可能是真的没有，也可能是没测到。联合分型需要分清这两种情况，所以每个位置都要给出“有多确定是参考”。

### 6.1 两个模型取更没把握的

**SNP 模型** 和第 2 步的公式相同，但只有碱基不同或缺失才算非参考，质量值要大于 6。非参考基因型的似然不允许超过纯合参考。

**插入缺失模型** 数有多少条 reads 能排除插入缺失：假设 read 里藏着一个不超过 10 bp 的插入或缺失，比对得分一定变差，这样的 read 才算数，最多数到 40 条（`indel_bits`）。设这个数是 `n`，每条 read 出错的概率是 `ε = 10^-4.5`，有 `k` 份拷贝带插入缺失时：

```math
GL_k = n \log_{10}\frac{(P-k)(1-\varepsilon) + k\,\varepsilon}{P}
```

两个模型里 `GQ` 较小的一个写进结果。二倍体的插入缺失模型只由 `n` 决定：

| `n` | PL |
|--:|---|
| 1 | 0, 3, 45 |
| 10 | 0, 30, 450 |
| 28 | 0, 84, 1260 |
| 40（上限） | 0, 120, 1800 |

所以 30x 数据里大多数参考位点的 PL 都是这个样子，每条 read 贡献约 3，也就是抛一次硬币的 `-10·log10(1/2)`。

### 6.2 合成参考块

相邻位置的 `GQ` 落在同一档时合成一块。档位是：0 到 59 每个值一档，60 到 69、70 到 79、80 到 89、90 到 98 各一档，99 单独一档（`hc/blocks.rs::gq_bands`）。

| 字段 | 一块的取值 |
|---|---|
| `DP` | 各位置深度的中位数，有小数时进位 |
| `MIN_DP` | 最小深度 |
| `PL` | 逐个基因型取最小值 |
| `GQ` | 由上面的 PL 重新算，最大 99 |

用 `-ERC BP_RESOLUTION` 可以看到合并之前每个位置的值。

> **要对上的细节：** 缺失记录的 `REF` 盖住的位置不再写参考块。GATK 只记得最近写出的那条记录在哪里结束，一条长缺失内部如果又写了一条短记录，参考块会从短记录之后恢复，和长缺失重叠。gatkrs 保持这个行为。

## 第 7 步：合并 GVCF

| | |
|---|---|
| **输入** | 每个样本一个 GVCF，也可以是之前合并过的 |
| **输出** | 一个多样本 GVCF，基因型都是 `./.` |
| **源码** | `combine/`：`queue.rs`、`walk.rs`、`merger.rs`、`site.rs`、`sample.rs`、`info.rs`、`pieces.rs` |
| **对应的 GATK 类** | `CombineGVCFs`、`ReferenceConfidenceVariantContextMerger` |

这一步不看 reads，也不重新估计似然，只把各样本的记录对齐到同一套位点和等位基因上。

### 7.1 哪里起一行

各样本的参考块长短不一。合并后，任何一个样本的记录开始或结束的地方都要断开，变异记录覆盖的每个位置还要各写一行（`walk.rs::Walk`）。同一个样本有新记录开始时，它之前的记录就此结束。

### 7.2 统一等位基因

- `REF` 取这个位置最长的一个。例如一个样本是 `A→G`，另一个是 `ATC→A`，合并后 `REF=ATC`，第一个样本的 ALT 要写成 `GTC`。
- 变异记录盖住的后续位置，ALT 里总会有 `*`。那个样本的缺失改写成 `*`，它的其他 ALT 不再出现。
- `<NON_REF>` 总在最后。

ALT 的先后由各输入记录被取出的先后决定，最后取出的排在最前。

> **要对上的细节：** GATK 用 Java 的 `PriorityQueue` 取记录，只按位置比较。位置相同时谁先出来，由堆内部怎么移动元素决定，既不是输入顺序，也不是样本名顺序。例如 4 个输入位置都相同时，出来的次序是 0、3、2、1。`queue.rs::MergeQueue` 按同样的规则移动元素，所以 ALT 的顺序也相同。

### 7.3 搬动 PL 和 AD

样本没有见过的等位基因，用它自己的 `<NON_REF>` 顶替。设合并后的第 `a` 个等位基因对应这个样本原来的第 `m(a)` 个，那么：

```math
PL'(a_1,\dots,a_P) = PL\big(m(a_1),\dots,m(a_P)\big), \qquad AD'(a) = AD\big(m(a)\big)
```

例子：样本原来是 `REF, T, <NON_REF>`，PL 是 `0,1,2,3,4,5`。合并后是 `REF, C, T, <NON_REF>`，对应关系 `m = [0, 2, 1, 2]`，结果是 `0,3,5,1,4,2,3,5,4,5`。这就是保留 `<NON_REF>` 的用处：别的样本新发现的等位基因，不用回头看 BAM，也能给出这个样本的似然。

### 7.4 INFO

| 字段 | 怎么合并 |
|---|---|
| `DP` | 变异记录的 `DP` 加上参考块样本的 `MIN_DP` |
| `RAW_MQandDP` | 分别相加 |
| 其他数值（各种 RankSum 等） | 取中位数 |
| `AC`、`AF`、`AN`、`MLEAC`、`MLEAF` | 去掉，联合分型时重新算 |

## 第 8 步：联合分型

| | |
|---|---|
| **输入** | 多样本 GVCF（或单个样本的 GVCF）；gatkrs 也可以直接读多个 GVCF，边合并边分型 |
| **输出** | 联合 VCF |
| **源码** | `joint/mod.rs`、`joint/samples.rs`、`joint/write.rs`、`annotation.rs` |
| **对应的 GATK 类** | `GenotypeGVCFs`、`GenotypeGVCFsEngine`、`GenotypingEngine` 和各注释类 |

### 8.1 位点和等位基因的去留

1. 没有真正的 ALT，INFO 里 `DP` 为 0，或者包括 `REF`、不算 `<NON_REF>` 在内超过 50 个等位基因的位点跳过。最后一种多见于样本很多时的长串联重复，跳过后程序会给出警告。
2. 去掉 `<NON_REF>` 和相应的 PL。超过 6 个 ALT 时，按各样本最可能的基因型给每个 ALT 累加支持度，留下前 6 个。
3. 所有样本一起进入 [5.3 的计算器](#53-等位基因频率和-qual)，得到 `QUAL`。低于 30（`-stand-call-conf`）的位点不写。
4. 每个 ALT 单独过同一道门槛：它“不存在”的概率要低于 `10^-3`。`*` 还要求上游确实写出了一个覆盖这里的缺失。
5. 留下的等位基因如果末尾有共同的碱基，就一起剪短。

联合分型的好处就在第 3 步：很多样本都有的等位基因会把频率 `f` 抬高，于是低深度样本里不太确定的信号也能得到支持。

### 8.2 每个样本的基因型

PL 只保留写出的等位基因，重新减去最小值，取 PL 最小的基因型，`GQ` 最大 99（`joint/write.rs::call_genotype`）。写成 `./.` 的情况有：

- 纯合参考但和第二名打平（GQ 约等于 0）；
- 所有基因型的似然几乎一样，说明没有信息，而输入里本来就没有定基因型（合并过的 GVCF 都是这样；直接用 HaplotypeCaller 的 GVCF 时，沿用它定的基因型）；
- 深度和 `GQ` 都是 0，这时连 `DP`、`AD`、`PL` 也去掉。

来自参考块的样本没有 `AD`，用 `MIN_DP` 补成 `(MIN_DP, 0, …)`。

### 8.3 注释

设链偏倚表为 `[参考正链 a, 参考负链 b, 非参考正链 c, 非参考负链 d]`，由各样本的 `SB` 相加：

| 注释 | 公式和规则 |
|---|---|
| `MQ` | `sqrt(平方和 / reads 数)`，来自 `RAW_MQandDP` |
| `QD` | `QUAL / 有变异的样本的总深度`，优先只算非参考 reads 超过 1 条的样本。达到 35 时，改成均值 30、标准差 3 的正态随机数 |
| `FS` | Fisher 精确检验的 Phred 值，只加总数大于 2 的样本。总数超过 400 时，整张表按比例缩到约 200 |
| `SOR` | `ln(R + 1/R) + ln(min(a,b)/max(a,b)) - ln(min(c,d)/max(c,d))`，`R = ad/(bc)`，每格先加 1 |
| `ExcessHet` | 杂合子是否多于 Hardy-Weinberg 平衡的预期，精确检验的 Phred 值，只算二倍体。GATK 舍去相对概率低于 1e-16 的情形，p 值小于 1e-59 时一律写 160 |
| `InbreedingCoeff` | `1 - 杂合子数 / (2pq × 样本数)`，至少 10 个二倍体样本 |
| `AC`、`AF`、`AN` | 由定出的基因型数出来 |
| `MLEAC`、`MLEAF` | 来自 5.3 的计算器 |

### 8.4 算一遍

还是 `chr1:652`，三个测试样本，合并后去掉 `<NON_REF>` 的 PL 是：

| 样本 | PL（0/0、0/1、1/1） | `SB` | 结果 |
|---|---|---|---|
| S0 | 430, 0, 581 | 9,8,9,5 | `0/1`，GQ 99 |
| S1 | 1225, 96, 0 | 0,0,16,16 | `1/1`，GQ 96 |
| S2 | 0, 90, 1229 | 参考块 | `0/0`，GQ 90 |

- 期望拷贝数：参考 3、非参考 3。频率 `f = (13/16.01, 3.01/16.01) = (0.8120, 0.1880)`。
- 代回去得到 `QUAL = 1638.95`。
- `QD = 1638.95 / (31 + 32) = 26.02`，S2 是纯合参考，不算在内。
- 链偏倚表是 `[9, 8, 25, 21]`，`FS = 0.000`，`SOR = 0.757`。
- `RAW_MQandDP = 237600,66`，`MQ = sqrt(3600) = 60.00`。

写出的记录是：

```text
chr1  652  .  G  A  1638.95  .  AC=3;AF=0.500;AN=6;…;FS=0.000;…;MQ=60.00;…;QD=26.02;…;SOR=0.757
      GT:AD:DP:GQ:PL  0/1:17,14:31:99:430,0,581  1/1:0,32:32:96:1225,96,0  0/0:31,0:31:90:0,90,1229
```

> **要对上的细节：** `QD` 的随机数按位点的先后从同一个种子（47382911）抽取。前两个是 25.36 和 28.73，也就是第一、第二个 `QD` 达到 35 的位点写出的值。gatkrs 并行算完各位点后，再按顺序抽随机数填进去。所以多写或少写一个这样的位点，后面所有的随机 `QD` 都会跟着变。

## 怎样做到逐字节相同

公式对了，结果只是“很接近”。要逐字节相同，还需要下面这些。

| 问题 | 为什么有影响 | gatkrs 的做法 |
|---|---|---|
| **数学函数的最后一位** | Java 的 `log`、`log10`、`exp`、`pow` 用 Intel LIBM，和 Rust 的函数最后一位有时不同，足以改变并列路径的先后 | `intel_libm.rs`、`jmath.rs` 逐步复现同一套算法；ARM 等其他处理器由 `sse.rs` 模拟所用的指令，结果相同 |
| **commons-math 的函数** | RankSum 和 `FS` 用的是另一套对数、误差函数和超几何分布 | `cmath.rs` |
| **近似的对数加法** | GATK 的 `log10(10^a + 10^b)` 有些地方查表，步长 0.0001，差超过 8 时直接取大的 | `genotype.rs::approx_log10_sum_log10`，在同样的地方用同样的表 |
| **求和顺序** | 浮点加法换个顺序，最后一位会变 | 从最大值开始、按原来的次序加（`log10_sum_log10`）；样本始终按列的次序累加 |
| **提前取整** | QUAL 从整数 PL 算，不从原始似然算 | `through_pls` |
| **随机数** | 降采样和 `QD` 共用 Java 的随机数算法 | `jmath.rs::JavaRandom`，按参考顺序抽取 |
| **并列时的先后** | 组装路径、图的遍历、合并时的堆 | 保持加入的先后，或按同样的规则打破平局 |
| **数字的写法** | Java 的 `%.2f` 从最短的十进制写法四舍五入，和 C、Rust 的规则不同；`-0.000` 会保留负号 | `number.rs` |
| **处理器** | GKL 用 AVX-512 时做 FMA 和 flush-to-zero | `gkl.rs` 的三种内核（AVX-512、AVX2、标量）给出相同的位 |

## 实现上和 GATK 不同的地方

下面这些改了做法，没有改结果。

| 地方 | 不同在哪里 | 为什么结果不变 |
|---|---|---|
| **多线程** | GATK 按顺序走基因组，gatkrs 把区域分成小批并行 | 降采样在并行之前按顺序决定。上游缺失的状态由每批自己先重建，写出时再和前一批的真实状态比较，不一致就重算这一批（`hc/chunk.rs`） |
| **PairHMM** | 单倍型按碱基排序，和前一条相同的前缀不重算 | 每一格的输入相同，运算相同 |
| **Smith-Waterman** | 一次算 16 列，也复用相同的前缀 | 都是整数运算 |
| **联合分型** | PL 完全相同的样本只算一次后验 | 后验只取决于 PL；求和仍然逐个样本进行 |
| **CombineGVCFs** | 把基因组分段并行合并 | 每段开头都带着当时还没结束的记录（`combine/pieces.rs`） |
| **查表** | 只由质量值或重复次数决定的项预先算好 | 用的是同样的表达式 |
| **数学函数的来源** | 没有使用 OpenJDK 的代码，改用 Intel 以 BSD 许可证发布的同一套函数 | 用 3,400 万个输入和 Java 21 比较过，没有不同（[LICENSES.md](LICENSES.md)，英文） |
| **优先队列** | 自己写的二叉堆 | 用同样的规则移动元素，和 Java 的输出核对过 |

各项优化的速度见 [GENERAL-PIPELINE.md](GENERAL-PIPELINE.md#speed)（英文）。

不支持的参数和功能见 README 的[使用限制](../README.zh-CN.md#使用限制)，还没有比对过的数据类型见[和 GATK 的比对](CONCORDANCE.zh-CN.md)。

## 已知还不一样的地方

0.1.4 发布前逐段对照过 GATK 4.7.0.0 的源码，并用随机造的异常数据让两个程序各跑一遍。查到的差别都已改好，做成了 `scripts/general/rare_cases.py` 里的固定测试。0.1.4 之后又用同样的办法单独查了一遍 CombineGVCFs 和 GenotypeGVCFs。

0.1.10 又单独查了一遍 HaplotypeCaller、CombineGVCFs、GenotypeGVCFs 和 MarkDuplicates：找出以前的比对从没走到的代码，逐个造数据走到，或对照源码确认，并随机组合参数比对。默认参数下的 GVCF 和联合 VCF 没有发现不同，改了参数才会碰到的几处都已对齐，见 [CHANGELOG](../CHANGELOG.md)。

0.1.9 把剩下几处会写出不同记录的也对齐了：几个 `-I` 里有相同的 read、CRAM 里的配对信息、一个样本在同一位置有两条记录、很早的 GATK 写的 `<*:DEL>`。下面这些是两个程序停不停下不一样，或者和变异记录无关，没有改：

| 情况 | GATK | gatkrs |
|---|---|---|
| 联合分型时，一个位点的所有样本都没有可用的似然（常见于把 `--max-alternate-alleles` 设得很小） | 报错停下 | 跳过这个位点 |
| INFO 或 FORMAT 里有文件头没有声明的字段（三个检测命令） | 报错停下 | 继续 |
| 同一个样本出现在 CombineGVCFs 的几个输入里 | 合成一列，位置重叠时只留其中一个文件的记录 | 报错停下；按染色体分开的 GVCF 请逐条染色体合并 |
| `--max-genotype-count` 不大于倍性，一个 ALT 都放不下 | `-ERC NONE` 时在第一个变异处报错停下，输出 GVCF 时不写任何变异 | 开始时就报错 |
| 一个 GVCF 里有两列同名样本，或记录没有按位置排序 | 继续，结果不可靠 | 报错停下 |
| CombineGVCFs 的输入里有不带 `<NON_REF>` 的记录 | 继续，GenotypeGVCFs 可能报错 | 报错停下 |
| GVCF 里有空行，或样本列的值比 FORMAT 的字段多 | 报错停下 | 继续 |
| 几个 `-I` 的 BAM 是不同的样本，又用 `-ERC NONE` | 写出每个样本一列的 VCF | 报错停下；输出 GVCF 时两个程序都停下 |
| 同一个 BAM 用 `-I` 给了两次 | 每条 read 算两次 | 记录相同，另外给出警告 |
| 文件头 | 写 `##GATKCommandLine` | 写 `##gatkrsCommandLine` |
| 输出是未压缩的 `.vcf` | 同时写 `.idx` 索引 | 不写索引 |
| BAM 文件头里有参考序列没有的染色体，又没有用 `-L` 避开它 | 跑到那条染色体才报错 | 开始时就报错 |

下面这些输入两个程序都会停下：CombineGVCFs 遇到多碱基替换（MNP），GenotypeGVCFs 遇到没有 `<NON_REF>` 的记录或只有旧的 `RAW_MQ` 的 GVCF，记录超出染色体末端或在参考序列没有的染色体上，等位基因含 A、C、G、T、N 以外的碱基，`-L` 切断记录后又接到下一条染色体。

## 默认参数一览

“可改”一列是 gatkrs 支持的参数，写“固定”的不能改，值等于 GATK 的默认值。

| 步骤 | 参数 | 值 | 可改 |
|---|---|--:|---|
| 1 | 最低 MAPQ | 20 | `--minimum-mapping-quality` |
| 1 | 每个起点最多的 reads | 50 | `--max-reads-per-alignment-start` |
| 1 | 末端修剪的质量值 | ≤ 9 | 固定 |
| 1 | 配对重叠处的质量上限 | 20 | 固定 |
| 2 | 参与计算的碱基质量 | > 10 | 固定 |
| 2 | 高斯核标准差、半径 | 17、50 bp | 固定 |
| 2 | 活跃阈值 | 0.002 | 固定 |
| 2 | 切开时的最短长度，区域最大长度，两侧加宽 | 50、300、100 bp | 固定 |
| 3 | k-mer 长度 | 10、25，然后 35 到 85 | 固定 |
| 3 | 剪枝权重 | 2 | 固定 |
| 3 | 断头最短长度 | 4 | 固定 |
| 3 | 每张图的单倍型数 | 128 | 固定 |
| 3 | Smith-Waterman，单倍型对参考 | 200 / −150 / −260 / −11 | 固定 |
| 3 | Smith-Waterman，断头 | 25 / −50 / −110 / −6 | 固定 |
| 3 | 裁剪留边，SNP、插入缺失 | 20、75 bp | 固定 |
| 4 | 缺口开口、延伸质量 | 45、10 | 固定 |
| 4 | 碱基质量下限 | 小于 18 改为 6 | 固定 |
| 4 | PCR 模型 | conservative | 固定 |
| 4 | 似然封底 | 4.5（Q45） | 固定 |
| 4 | Smith-Waterman，read 对单倍型 | 10 / −15 / −30 / −5 | 固定 |
| 5 | 倍性 | 2 | `-ploidy`（1 到 20） |
| 5、8 | SNP 杂合率、标准差 | 0.001、0.01 | `--heterozygosity`；标准差只在 GenotypeGVCFs 可改 |
| 5、8 | 插入缺失杂合率 | 0.000125 | `--indel-heterozygosity` |
| 5、8 | 最多的 ALT 数 | 6 | `--max-alternate-alleles` |
| 5 | 最多的基因型数 | 1,024 | 固定 |
| 6 | 插入缺失的最大长度、reads 上限 | 10 bp、40 | 固定 |
| 8 | 写出位点的最低 QUAL | 30 | `-stand-call-conf` |
| 5、8 | 一个位点最多的等位基因数 | 50 | 固定 |

倍性指参考基因组里一条染色体对应的拷贝数。同源多倍体按实际倍性设置；异源多倍体的参考基因组里各亚基因组是分开的染色体，每条都按二倍体分析，用默认值。

## 自己验证

仓库带了一套很小的模拟数据和 GATK 4.7.0.0 对它的输出，几秒钟就能比完，不需要安装 GATK：

```sh
cargo build --release --locked
python3 scripts/general/release_check.py -- target/release/gatkrs
```

文中的例子都来自这套数据或对应的函数。写这篇文档时，另外用 Python 按上面的公式独立算了一遍，和 gatkrs 的输出比较：

| 核对的内容 | 数量 | 不同 |
|---|--:|--:|
| HaplotypeCaller 的 `QUAL`（5.3） | 673 条变异，二倍体和六倍体 | 0 |
| GenotypeGVCFs 的 `QUAL`（5.3、8.1） | 319 个位点 | 0 |
| `GT`、`GQ`（8.2） | 858 个样本基因型 | 0 |
| `MQ`、`FS`、`SOR`（8.3） | 各 319 个位点 | 0 |
| `QD`（8.3，不含换成随机数的 51 个） | 268 个位点 | 0 |
| `ExcessHet`（8.3，双等位的二倍体位点） | 211 个位点 | 0 |
| CombineGVCFs 搬动的 `PL` 和 `AD`（7.3） | 682 条记录 | 0 |
| 由 `BP_RESOLUTION` 合成的参考块（6.2） | 1,640 行 GVCF | 0 |
| PairHMM 的三个例子（4.2） | 3 | 相差不到 0.00001 |

在更大的模拟群体和真实数据上和 GATK 的逐条比对，见 [CONCORDANCE.zh-CN.md](CONCORDANCE.zh-CN.md)。

## 参考文献

- DePristo MA, et al. A framework for variation discovery and genotyping using next-generation DNA sequencing data. *Nature Genetics* 43, 491–498 (2011).
- Poplin R, et al. Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv* 201178 (2017). HaplotypeCaller 和 GVCF 流程。
- Li H. A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data. *Bioinformatics* 27, 2987–2993 (2011). 任意倍性的基因型似然。
- Durbin R, Eddy S, Krogh A, Mitchison G. *Biological Sequence Analysis*. Cambridge University Press (1998). Pair HMM。
- Smith TF, Waterman MS. Identification of common molecular subsequences. *Journal of Molecular Biology* 147, 195–197 (1981).
- Gotoh O. An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162, 705–708 (1982). 仿射缺口罚分。
- Wigginton JE, Cutler DJ, Abecasis GR. A note on exact tests of Hardy-Weinberg equilibrium. *American Journal of Human Genetics* 76, 887–893 (2005). `ExcessHet` 的检验。
- Mann HB, Whitney DR. On a test of whether one of two random variables is stochastically larger than the other. *Annals of Mathematical Statistics* 18, 50–60 (1947).
- [GATK 4.7.0.0 源码](https://github.com/broadinstitute/gatk/tree/4.7.0.0)和 [Intel GKL 0.9.1 源码](https://github.com/Intel-HLS/GKL/tree/0.9.1)。
