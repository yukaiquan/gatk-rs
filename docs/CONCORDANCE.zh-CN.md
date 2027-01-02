# 和 GATK 4.7.0.0 的比对

[English](CONCORDANCE.md) | **中文** | [README](../README.zh-CN.md)

比对了什么、用了哪些数据、耗时多少，以及哪些还没有比过。

**怎么比。** 每个样本分别用 `HaplotypeCaller -ERC GVCF` 和 GATK 的 `HaplotypeCaller -ERC GVCF` 出 GVCF，再各自用 `CombineGVCFs` 合并、用 `GenotypeGVCFs` 联合分型，两边都只用自己前一步的输出。所有不以 `#` 开头的行逐字节比较，包括所有列和字段。头部信息里是命令行、日期和程序名，不比较。

**数据。** 四组 30x 的模拟群体，由 `scripts/general/simulate_cohort.py` 生成（两条染色体，40 kb 和 25 kb，150 bp 双端 reads）；两组低深度的由 `scripts/general/simulate_population.py` 生成，像自然群体一样多数变异是稀有的，有些样本在某些位点没有 reads：

| 群体 | 模拟参数 | 样本数 | 倍性 | 深度 | 变异密度 |
|---|---|---|---|---|---|
| sim2 | （默认，seed 7） | 4 | 2 | 30x | 每 300 bp 1 个 |
| sim12 | `--samples 12` | 12 | 2 | 30x | 每 300 bp 1 个 |
| dense | `--samples 10 --density 0.04` | 10 | 2 | 30x | 每 25 bp 1 个 |
| hex12 | `--samples 12 --ploidy 6 --density 0.01` | 12 | 6 | 30x | 每 100 bp 1 个 |
| low3x | `--samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21` | 20 | 2 | 3x | 每 33 bp 1 个 |
| tetra5x | `--samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22` | 14 | 4 | 5x | 每 33 bp 1 个 |

**结果。** gatkrs 分别用 1 和 4 个线程，对照 GATK 4.7.0.0（Java 21），数据为新模拟的（pysam 0.24.1，mappy 2.31）：

| 群体 | 单样本 GVCF 记录数 | 合并 GVCF 记录数 | 联合分型 VCF 记录数 | 不同（1 线程） | 不同（4 线程） |
|---|---|---|---|---|---|
| sim2 | 41,976 | 32,112 | 200 | 0 | 0 |
| sim12 | 126,366 | 55,850 | 208 | 0 | 0 |
| dense | 139,484 | 54,834 | 2,597 | 0 | 0 |
| hex12 | 230,936 | 62,933 | 642 | 0 | 0 |
| low3x | 103,942 | 54,069 | 1,707 | 0 | 0 |
| tetra5x | 76,304 | 38,836 | 1,159 | 0 | 0 |

72 个样本在两种线程数下全部相同，包括 dense 群体三步输出里和六倍体合并 GVCF 里的跨越缺失 `*` 等位基因。

同一个模拟程序生成的另外 5 组低深度群体（60 kb，共 80 个样本）每一步也都相同：16 个二倍体 1.5x、30 个二倍体 2x、12 个四倍体 2x、10 个六倍体 4x、12 个二倍体 7x。

**旧版本需要重跑的情况：**

- **低深度样本：** 加入低深度群体之前的版本（HaplotypeCaller 到 main `5d94942` 为止，另外两步到 `70698c1` 为止）在 30x 数据上和 GATK 相同，在低深度数据上有差异。low3x 里，HaplotypeCaller 有 4 个样本在几乎没有 reads 的位点上不同，后两步的 1,707 条记录里有 1,242 条不同。用这些版本跑过的低深度样本请重跑。
- **真实样本：** main `b8454dc` 及更早的版本处理真实 reads 时和 GATK 有差异，用它们做的真实样本 GVCF 请重做。之后用公开样本又查出两处更少见的差异，在 main `657b2af` 之后修好：32x 人类样本的一处 reads 堆积里，210 万条记录中有 106 条不同；CombineGVCFs 在个别没有 reads 的位点多写了 `DP=0`，联合分型的结果不受影响。
- **倍性大于 8，或改过杂合率：** main `4a9f36e` 及更早的版本，`-ploidy` 大于 8 时一个变异都不会报出；改了 `--heterozygosity` 或 `--indel-heterozygosity` 时，HaplotypeCaller 仍按默认值选活跃区间，多倍体样本有一些记录会不同。这样跑过的样本请从 HaplotypeCaller 重跑。修复后，倍性 1、3、4、8、10、12、20，杂合率 0.005、0.01、0.1，各用一两个样本比对，全部相同；倍性 10 的后两步也相同。
- **等位基因很多的位点：** 0.1.2 及更早的版本会写出包括 `REF` 在内超过 50 个等位基因的位点，GATK 会跳过。这样的位点如果 `QD` 达到 35，后面位点的随机 `QD` 也会不同。样本很多时请用修复后的版本重跑 GenotypeGVCFs，之前的 GVCF 可以接着用；只有 `-ploidy 1` 的样本，个别位点在 HaplotypeCaller 里就不同。同时修好的还有 `QD` 正好等于 35 的位点，GATK 会换成随机值，默认参数下几乎不会遇到。修复后，构造的数据和新模拟的 4 组群体（倍性 1、2、6，共 23 个样本，303,540 条记录）在 1 和 4 线程下都和 GATK 相同。

CombineGVCFs 和 GenotypeGVCFs 还在更大的群体上比过，两个程序读同一批 gatkrs 的 GVCF，1 和 4 线程的所有记录都相同：100 个二倍体（150 kb，10x；合并 149,879 条，联合分型 1,503 条）、30 个二倍体（600 kb，10x；584,380 和 3,671）、24 个六倍体（200 kb，18x；197,109 和 1,610）、1,000 个二倍体（15 kb，10x；15,020 和 157）。

另外专门找过 CombineGVCFs 和 GenotypeGVCFs 的特殊情况，用小的随机 GVCF 和群体，两个程序各跑了 5,000 多次：倍性 1 到 6 和混合倍性，1 到 300 个样本，最多 60 个 ALT，缺失、为 0 和特别大的数值，写法不同的文件头，`-L` 的边界落在记录中间，以及一条 700 Mb 的染色体。二倍体样本按 HaplotypeCaller、CombineGVCFs、GenotypeGVCFs 的顺序做，没有差异，已有的 GVCF 和联合 VCF 可以继续用。main `7c89761` 及更早的版本在下面几种情况下和 GATK 不同：单倍体的缺失基因型 `.` 写成了 `./.`；不经 CombineGVCFs 直接联合分型的 GVCF，样本不按名字排序，或者留下的等位基因的似然没有信息（多见于 `-stand-call-conf` 接近 0）；大于 99 的 `GQ` 等 HaplotypeCaller 不会写的数值；几个输入的文件头写法不同。[还不一样的地方](ALGORITHMS.zh-CN.md#已知还不一样的地方)都出现在不合规范的 GVCF 上。

其他检查：

- 多线程会把输入切成小段，而 GATK 会把已报出的缺失从一个区间带到下一个区间。每一小段会先从前面的区间重建这个状态，写出时如果发现状态不符就按准确的状态重算。30x 群体的 38 个样本，改用 2 kb 和 10 kb 的小段，或者关掉重建、全部靠重算，结果也都相同。
- 一条 600 Mb 的测试染色体（reads 在 550 Mb 附近，BAM 用 CSI 索引）：其中 60 kb 的区间在 1 和 4 线程下都和 GATK 相同。
- 向量化计算和标量版本用随机输入对照：PairHMM（AVX-512 和 AVX2，单精度和双精度）4 万对 read 和单倍型，Smith-Waterman（AVX-512）约 3.6 万次比对，结果逐位相同。测试套件会跑较小的版本（`cargo test --release`）。

**真实 reads。** 上面几组群体的 reads 都很干净。第一次用真实植物样本比对时，27,937 条记录里有 229 条不同，原因是软剪切、接头和配对 read 离得很远的 reads 处理得和 GATK 不一样。这些都已修好：现在 4 小段在 1 和 4 线程下全部相同；另外 6 组带真实文库特征的模拟数据（29 个二倍体、四倍体和六倍体样本，6x 到 60x），从 GVCF 到联合分型也全部相同（[原因和数字](GENERAL-PIPELINE.md#real-reads)，英文）。这些修正之后，又用 8 个真实植物样本，在随机选的 21 段（每段 100 kb）上比到联合分型，和 GATK 4.7.0.0、4.6.2.0 都没有一条不同（[数字](GENERAL-PIPELINE.md#eight-plant-samples)，英文）。

之后又用真实植物样本做了两次更大的比对，都在支持 AVX-512 的 AMD EPYC 上，按二倍体分析：

| 样本 | gatkrs | GATK | 比对的内容 | 记录数 | 不同 |
|---|---|---|---|---|---|
| 38 个，随机选 21 段各 50 kb | 0.1.2 | 4.7.0.0 | 单样本 GVCF，从 BAM 和直接从 CRAM | 4,909,065 | 0 |
| | | | 合并 GVCF | 810,403 | 0 |
| | | | 联合 VCF | 10,318 | 0 |
| 21 个，覆盖度很低，整条染色体 | 0.1.4 | 4.6.2.0 | 单样本 GVCF，其中 780,971 条有变异 | 22,145,342 | 0 |

38 个样本里，GATK 读的是从这些区间附近截取的 BAM，gatkrs 读了同样的 BAM，也直接读了 CRAM，结果都相同。21 个样本里，20 个用 1 和 2 个线程各跑一遍，1 个只用 1 个线程；GATK 的 GVCF 是之前已经做好的，所以这一次只对照了 4.6.2.0。几次真实植物样本的比对里可能有相同的样本，样本数不能直接相加。

0.1.10 发布前，从 reads 到联合 VCF 的四个命令（包括 MarkDuplicates）又用 32 个公开水稻样本比对过，没有不同（[数字](GENERAL-PIPELINE.md#32-rice-samples)，英文）。

**HaplotypeCaller 的速度和内存**（每个样本），机器是 4 核 Intel Xeon 虚拟机，支持 AVX-512（Sapphire Rapids 指令集），15 GB 内存。1 线程时 4 个样本同时跑，4 线程时一次跑一个样本：

| 群体 | 1 线程 | 4 线程 | 内存峰值（1 / 4 线程） | GATK 4.7.0.0 |
|---|---|---|---|---|
| sim12 | 0.5 秒 | 0.2 秒 | 35 / 56 MB | 5.7 秒 |
| dense | 9.3 到 9.9 秒 | 3.2 到 3.7 秒 | 40 / 58 MB | 20 秒 |
| hex12 | 1.5 秒 | 0.6 秒 | 41 / 99 MB | 8.2 秒 |

每次运行的时间约有 10% 的波动，dense 一行是两次运行的结果。GATK 在同一台机器上跑，用默认的 4 个 PairHMM 线程，一次一个样本（[详情](GENERAL-PIPELINE.md#speed)，英文）。600 Mb 的测试染色体上，单个样本的内存峰值是 1 线程 0.27 GB、4 线程 0.81 GB。

**CombineGVCFs 和 GenotypeGVCFs 的速度和内存**，同一台机器，GATK 用 `-Xmx8g`：

| 群体（模拟） | 步骤 | 1 线程 | 4 线程 | GATK 4.7.0.0 |
|---|---|---|---|---|
| 100 个二倍体，150 kb，10x | CombineGVCFs | 2.5 秒，32 MB | 1.1 秒，38 MB | 32.7 秒，908 MB |
| | GenotypeGVCFs | 0.7 秒，6 MB | 0.3 秒，52 MB | 18.2 秒，854 MB |
| 30 个二倍体，600 kb，10x | CombineGVCFs | 3.0 秒，18 MB | 1.1 秒，26 MB | 36.6 秒，539 MB |
| | GenotypeGVCFs | 0.7 秒，6 MB | 0.3 秒，34 MB | 22.4 秒，886 MB |
| 24 个六倍体，200 kb，18x | CombineGVCFs | 1.3 秒，17 MB | 0.4 秒，35 MB | 17.1 秒，476 MB |
| | GenotypeGVCFs | 0.6 秒，6 MB | 0.2 秒，34 MB | 12.0 秒，629 MB |
| 1,000 个二倍体，15 kb，10x | CombineGVCFs | 2.3 秒，178 MB | 1.4 秒，188 MB | 47.8 秒，3,777 MB |
| | GenotypeGVCFs | 0.6 秒，6 MB | 0.2 秒，75 MB | 17.9 秒，940 MB |

GATK 的时间是单次运行，每次约有 3 秒是 Java 启动，所以全基因组上的倍数会不一样。1,000 个样本是把 100 个样本换名重复 10 次得到的（[群体的做法](GENERAL-PIPELINE.md#joint-steps-on-larger-cohorts)，英文）。合并后的 GVCF 在 100 个样本以内比 GATK 的小 12% 到 24%，1,000 个样本时大 6%。

**重复这些比对：**

```
cargo build --release
python3 scripts/general/simulate_cohort.py --out tests/work/sim2
python3 scripts/general/simulate_cohort.py --out tests/work/sim12 --samples 12
python3 scripts/general/simulate_cohort.py --out tests/work/dense --samples 10 --density 0.04
python3 scripts/general/simulate_cohort.py --out tests/work/hex12 --samples 12 --ploidy 6 --density 0.01
python3 scripts/general/simulate_population.py --out tests/work/low3x --samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21
python3 scripts/general/simulate_population.py --out tests/work/tetra5x --samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22
for c in sim2:2 sim12:2 dense:2 hex12:6 low3x:2 tetra5x:4; do
  python3 scripts/general/identical.py --dir tests/work/${c%%:*} --gatk path/to/gatk-4.7.0.0/gatk --ploidy ${c##*:} --threads 1,4
done
```

`identical.py` 会列出每一步的记录数和不同的条数、gatkrs 的运行时间，以及 HaplotypeCaller 的内存峰值；只要有一条不同就以状态 1 退出。GATK 的输出保存在 `<群体>/identical/gatk/` 下，再次运行时直接使用。模拟程序用 mappy 比对 reads，换了 pysam 或 mappy 的版本，reads 可能略有不同，记录数会变，但比对仍然有效。

**还没有覆盖的情况：**

- 真实 reads：正常覆盖度下，没有从头到尾比过 150 Mb 以上的染色体；没有比过真实的同源多倍体样本；也没有在不支持 AVX-512 的处理器上比过。
- 600 Mb 的染色体只和 GATK 比了 60 kb 的区间，因为 GATK 4.7.0.0 用 13 GB 内存跑不完整条染色体。超过 512 Mb 的染色体，GATK 也写不出 `.tbi`，运行时要加 `--create-output-variant-index false`。
- 正常覆盖度下，多线程在最长 63 Mb 的整条染色体上检查过，更长的还没有。
- CombineGVCFs 和 GenotypeGVCFs 还没在 19 Mb 以上的染色体上比过，所有步骤都没试过 4 个以上的线程。
- GATK 的结果来自支持 AVX-512 的机器。AVX2 的计算用随机输入和自己的标量版本对照过，也在只支持 AVX2 的处理器上用发布时的小测试数据和这些 GATK 结果对照过，但没有在只支持 AVX2 的机器上运行 GATK 来比。
