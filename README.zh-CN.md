# gatkrs

[English](README.md) | **中文**

`gatkrs` 是一个独立编写的 Rust 程序，在目前比对过的数据上，输出的变异记录和 **GATK 4.7.0.0** 一模一样。它不需要 Java，在测试数据上比 GATK 快 2 到 20 倍（[耗时](#通用模式和-gatk-4700-的比对)），只有一个文件，支持 Linux、macOS 和 Windows。

## 快速上手

从每个样本的 BAM 文件，得到一个包含所有样本基因型的 VCF。以 64 位 Linux 为例。

### 1. 下载程序

```sh
gh auth login   # 只需一次，仓库是私有的
gh release download --repo yukaiquan/gatk-rs --pattern '*linux-x86_64*'
tar -xzf gatkrs-*-linux-x86_64.tar.gz
mkdir -p ~/bin && cp gatkrs-*-linux-x86_64/gatkrs ~/bin/
export PATH=~/bin:$PATH
gatkrs --help
```

没有 `gh` 的话，用浏览器从 [Release](https://github.com/yukaiquan/gatk-rs/releases) 页面下载（[选哪个文件](docs/DOWNLOADS.md)，英文，也有 macOS 和 Windows 版）。也可以自己编译：`cargo build --release --locked`，程序在 `target/release/gatkrs`。

### 2. 准备输入文件

需要参考基因组 `ref.fa`，以及每个样本一个排好序的 BAM，这里叫 `S0.bam`、`S1.bam`、`S2.bam`。手头没有数据，可以用仓库里自带的小测试数据，文件名是一样的：

```sh
gh repo clone yukaiquan/gatk-rs
cp -r gatk-rs/tests/fixtures/release-check/diploid gatkrs-test && cd gatkrs-test
```

参考基因组和 BAM 都要有索引，已经有的可以跳过：

<!-- examples -->
```sh
samtools faidx ref.fa
samtools dict ref.fa -o ref.dict
for s in S0 S1 S2; do samtools index $s.bam; done
```

染色体超过 512 Mb 时（例如燕麦、小麦），BAM 用 `samtools index -c` 建索引。

### 3. 运行三条命令

```sh
# 第 1 步：每个样本单独检测变异
for s in S0 S1 S2; do
  gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I $s.bam -O $s.g.vcf.gz -ERC GVCF --threads 4
done

# 第 2 步：合并所有样本
gatkrs CombineGVCFs --rust-mode general -R ref.fa \
  -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz --threads 4

# 第 3 步：所有样本一起定基因型（joint calling）
gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz --threads 4
```
<!-- /examples -->

| 步骤 | 输入 | 输出 |
|---|---|---|
| 1. `HaplotypeCaller` | `ref.fa` 和一个 `S0.bam` | `S0.g.vcf.gz`，每个样本一个 |
| 2. `CombineGVCFs` | 所有的 `.g.vcf.gz` | `cohort.g.vcf.gz`，所有样本合成一个 |
| 3. `GenotypeGVCFs` | `cohort.g.vcf.gz` | `cohort.vcf.gz`，**最终结果**：所有变异位点，以及每个样本的基因型 |

每个输出都会自动建好索引。用 `zcat cohort.vcf.gz | grep -v '^##' | head` 看结果，用 `gatkrs CountVariants -V cohort.vcf.gz` 数变异个数（小测试数据是 220 个）。接下来可以[过滤变异](#硬过滤)，或者[导出成表格](#导出表格用-r-或-excel-打开)。

### 常见改法

| 你的情况 | 怎么改 |
|---|---|
| 输入是 CRAM | 第 1 步写 `-I S0.cram`，参考基因组要和生成 CRAM 时用的一致，并且有 `.crai`（`samtools index S0.cram`） |
| 同源多倍体，例如四倍体马铃薯 | 第 1 步加 `-ploidy 4`，后两步会从 GVCF 里读出倍性。异源多倍体（例如燕麦、普通小麦）不用改：参考基因组里各亚基因组是分开的染色体，每条都按二倍体分析，也就是默认值 |
| 只跑一条染色体或一段区间 | 任何一步都可以加 `-L chr1` 或 `-L chr1:1-10000000` |
| 样本很多 | 第 2 步写 `-V gvcfs.list`，这个文本文件每行写一个 GVCF 的路径 |
| 调整线程数 | `--threads N`，结果不变 |
| 其他参数 | `gatkrs HaplotypeCaller --help` 列出这个命令的全部参数（英文） |

## 哪些功能和 GATK 4.7.0.0 结果一模一样

“一模一样”是指：在同一台机器上用同样的参数运行，输出的每一行记录都相同，包括所有列和所有字段；表格和文本输出逐字节相同。VCF 的头部信息不同（命令行、日期、程序名）。

这个说法的依据：

- **模拟数据：** 按倍性 1 到 20 分析的样本，既有干净的 reads，也有带真实文库特征的 reads（接头、软剪切、嵌合片段、重复 reads、重复序列）。下表的内容都在模拟数据上比对过。
- **真实数据：** 8 个燕麦样本（异源六倍体，按二倍体分析），21 条染色体各随机取 100 kb，从 HaplotypeCaller 一直比到联合分型：GVCF 1,767,174 条、合并 1,031,886 条、联合分型 16,657 条记录，没有一条不同。另外还有公开的人类、拟南芥、水稻和玉米样本共 337 Mb（1.5x 到 32x，1,939 万条记录），其中 4 个样本比了整条染色体。CombineGVCFs 和 GenotypeGVCFs 用其中 5 个样本比过。**150 Mb 以上的染色体还没有从头到尾比过，真实的同源多倍体样本也还没有比过**，建议先用 `scripts/general/compare_regions.py` 拿自己数据的一段和 GATK 对一下。

| 命令 | 和 GATK 比对过的内容 |
|---|---|
| `HaplotypeCaller --rust-mode general` | BAM 或 CRAM 到 GVCF：`-ERC GVCF` 和 `BP_RESOLUTION`；倍性 1 到 4、6、8、10、12、20；深度 1.5x 到 60x；`-L`；改动杂合率、比对质量和降采样参数 |
| `CombineGVCFs --rust-mode general` | 2 到 1000 个样本，倍性 2、4、6、10 以及混合倍性；`-L` |
| `GenotypeGVCFs --rust-mode general` | 同样的群体；`-L`、`-stand-call-conf`、`--max-alternate-alleles`、杂合率 |
| `SelectVariants` | `-select-type`、`--restrict-alleles-to`、`--exclude-filtered` |
| `VariantFiltration` | 按 QUAL、QD、FS、SOR、MQ、MQRankSum、ReadPosRankSum、DP 过滤位点 |
| `VariantsToTable` | `-F`、`-GF`、`-SMA`、`--moltenize` |
| `CountVariants`、`CountReads`、`GetSampleName`、`Pileup`、`FastaReferenceMaker`、`MakeVcfSampleNameMap` | 输出的文本或 FASTA |

前三步必须加 `--rust-mode general`。不加的话会进入早期的实验模式，只接受很小的测试数据。

## 更多用法

下面接着用[快速上手](#快速上手)得到的 `cohort.vcf.gz`。这里和快速上手里的每条命令，都用两个程序在模拟的二倍体和六倍体样本上跑过，干净的 reads 和接近真实的 reads 都试了，所有输出都相同。想用 GATK 跑同一条命令，把 `gatkrs` 换成 `gatk`，去掉 `--rust-mode general` 和 `--threads` 就行。

<!-- examples -->
### 硬过滤

```sh
# SNP 和 indel 分开，下一步要读的文件先建索引
gatkrs SelectVariants -V cohort.vcf.gz -O snps.vcf.gz -select-type SNP \
  -OVI false --add-output-vcf-command-line false
gatkrs SelectVariants -V cohort.vcf.gz -O indels.vcf.gz -select-type INDEL \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.vcf.gz

# 按 GATK 建议的阈值标记不合格的 SNP
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --filter-expression 'QUAL < 30.0' --filter-name QUAL30 \
  --filter-expression 'SOR > 3.0' --filter-name SOR3 \
  --filter-expression 'FS > 60.0' --filter-name FS60 \
  --filter-expression 'MQ < 40.0' --filter-name MQ40 \
  --filter-expression 'MQRankSum < -12.5' --filter-name MQRankSum-12.5 \
  --filter-expression 'ReadPosRankSum < -8.0' --filter-name ReadPosRankSum-8 \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.marked.vcf.gz

# 只留下通过过滤的双等位 SNP
gatkrs SelectVariants -V snps.marked.vcf.gz -O snps.pass.vcf.gz \
  --exclude-filtered --restrict-alleles-to BIALLELIC \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.pass.vcf.gz
```

### 导出表格，用 R 或 Excel 打开

```sh
# 每个位点一行，带每个样本的 GT、AD、DP、GQ 和 PL
gatkrs VariantsToTable -V snps.pass.vcf.gz -O snps.tsv \
  -F CHROM -F POS -F REF -F ALT -F QUAL -F QD -F AC -F AF -GF GT -GF AD -GF DP -GF GQ -GF PL
```

### 小工具

```sh
# 数一段区间里的变异记录
gatkrs CountVariants -V cohort.vcf.gz -O variants.txt -L chr1:1-20000
# 数一段区间里的 reads
gatkrs CountReads -I S0.bam -O reads.txt -L chr1:1-20000
# 查 BAM 里的样本名
gatkrs GetSampleName -I S0.bam -O sample.txt
# 列出每个位置上的碱基和质量值
gatkrs Pileup -I S0.bam -R ref.fa -O pileup.txt -L chr1:1000-2000
# 从参考基因组里截取一段
gatkrs FastaReferenceMaker -R ref.fa -O part.fa -L chr1:1001-3000
```
<!-- /examples -->

想自己重复这个比对，先装好 pysam 和 mappy，解压 GATK 4.7.0.0，然后运行：

```sh
python3 scripts/general/simulate_cohort.py --out tests/work/readme --samples 3 --density 0.02 --cram
python3 scripts/general/readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk
```

## 使用前要知道的限制

- **处理器：** 一致性是在 x86-64 Linux 上、和同一台机器上的 GATK 比对的。ARM 版用的是另一套数学函数，只在一小份测试数据上确认过一致（[说明](docs/DOWNLOADS.md)，英文）。
- **大文件：** `SelectVariants`、`VariantFiltration`、`VariantsToTable` 和 `Pileup` 的输出解压后超过 64 MiB 会报错退出。在 Linux 上，`SelectVariants` 和 `VariantsToTable` 加 `--rust-stream-output true` 就没有这个限制。`VariantFiltration` 请先用 `GenotypeGVCFs -L` 分区间出 VCF，再逐个过滤。
- **样本：** `SelectVariants -sn` 和 `ValidateVariants` 目前还不能处理 GenotypeGVCFs 输出的 VCF。
- **HaplotypeCaller：** 一个 BAM 只能有一个样本，不支持 `--bam-output`、`--alleles`、`--dbsnp`，也不支持改动组装和 PairHMM 的参数。
- **GATK 的其他功能**（BQSR、Mutect2、GenomicsDB、VQSR 等）都没有实现。

遇到不支持的参数，程序会报错退出，不会悄悄忽略。

## 通用模式和 GATK 4.7.0.0 的比对

想把 CombineGVCFs 拆成多个任务，请让每个任务跑一条完整的染色体（`-L chr1A`）。任何区间的结果都和 GATK 相同，但如果一次运行的区间在几条染色体上都截断了记录，GATK 会把被截断的记录带到下一条染色体，GenotypeGVCFs 可能因此拒绝读这个文件，gatkrs 遇到时会给出警告（[说明](docs/GENERAL-PIPELINE.md#combinegvcfs)，英文）。

**怎么比。** 每个样本分别用 `HaplotypeCaller --rust-mode general -ERC GVCF` 和 GATK 的 `HaplotypeCaller -ERC GVCF` 出 GVCF，再各自用 `CombineGVCFs` 合并、用 `GenotypeGVCFs` 联合分型，两边都只用自己前一步的输出。所有不以 `#` 开头的行逐字节比较，包括所有列和字段。头部信息里是命令行、日期和程序名，不比较。

**数据。** 四组 30x 的模拟群体，由 `scripts/general/simulate_cohort.py` 生成（两条染色体，40 kb 和 25 kb，150 bp 双端 reads）；两组低深度的由 `scripts/general/simulate_population.py` 生成，像自然群体一样多数变异是稀有的，有些样本在某些位点没有 reads：

| 群体 | 模拟参数 | 样本数 | 倍性 | 深度 | 变异密度 |
|---|---|---|---|---|---|
| sim2 | （默认，seed 7） | 4 | 2 | 30x | 每 300 bp 1 个 |
| sim12 | `--samples 12` | 12 | 2 | 30x | 每 300 bp 1 个 |
| dense | `--samples 10 --density 0.04` | 10 | 2 | 30x | 每 25 bp 1 个 |
| hex12 | `--samples 12 --ploidy 6 --density 0.01` | 12 | 6 | 30x | 每 100 bp 1 个 |
| low3x | `--samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21` | 20 | 2 | 3x | 每 33 bp 1 个 |
| tetra5x | `--samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22` | 14 | 4 | 5x | 每 33 bp 1 个 |

**结果。** 通用模式分别用 1 和 4 个线程，对照 GATK 4.7.0.0（Java 21），数据为新模拟的（pysam 0.24.1，mappy 2.31）：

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

CombineGVCFs 和 GenotypeGVCFs 还在更大的群体上比过，两个程序读同一批通用模式的 GVCF，1 和 4 线程的所有记录都相同：100 个二倍体（150 kb，10x；合并 149,879 条，联合分型 1,503 条）、30 个二倍体（600 kb，10x；584,380 和 3,671）、24 个六倍体（200 kb，18x；197,109 和 1,610）、1,000 个二倍体（15 kb，10x；15,020 和 157）。

其他检查：

- 多线程会把输入切成小段，而 GATK 会把已报出的缺失从一个区间带到下一个区间。每一小段会先从前面的区间重建这个状态，写出时如果发现状态不符就按准确的状态重算。30x 群体的 38 个样本，改用 2 kb 和 10 kb 的小段，或者关掉重建、全部靠重算，结果也都相同。
- 一条 600 Mb 的测试染色体（reads 在 550 Mb 附近，BAM 用 CSI 索引）：其中 60 kb 的区间在 1 和 4 线程下都和 GATK 相同。
- 向量化计算和标量版本用随机输入对照：PairHMM（AVX-512 和 AVX2）4 万对 read 和单倍型，Smith-Waterman（AVX-512）约 3.6 万次比对，结果逐位相同。测试套件会跑较小的版本（`cargo test --release`）。

**真实 reads。** 上面几组群体的 reads 都很干净。第一次用真实燕麦样本比对时，27,937 条记录里有 229 条不同，原因是软剪切、接头和配对 read 离得很远的 reads 处理得和 GATK 不一样。这些都已修好：现在 4 小段在 1 和 4 线程下全部相同；另外 6 组带真实文库特征的模拟数据（29 个二倍体、四倍体和六倍体样本，6x 到 60x），从 GVCF 到联合分型也全部相同（[原因和数字](docs/GENERAL-PIPELINE.md#real-reads)，英文）。这些修正之后，又用 8 个真实燕麦样本，在 21 条染色体各随机 100 kb 上比到联合分型，和 GATK 4.7.0.0、4.6.2.0 都没有一条不同（[数字](docs/GENERAL-PIPELINE.md#eight-oat-samples)，英文）。

**HaplotypeCaller 的速度和内存**（每个样本），机器是 4 核 Intel Xeon 虚拟机，支持 AVX-512（Sapphire Rapids 指令集），15 GB 内存。1 线程时 4 个样本同时跑，4 线程时一次跑一个样本：

| 群体 | 1 线程 | 4 线程 | 内存峰值（1 / 4 线程） | GATK 4.7.0.0 |
|---|---|---|---|---|
| sim12 | 0.5 秒 | 0.2 秒 | 35 / 56 MB | 5.7 秒 |
| dense | 9.3 到 9.9 秒 | 3.2 到 3.7 秒 | 40 / 58 MB | 20 秒 |
| hex12 | 1.5 秒 | 0.6 秒 | 41 / 99 MB | 8.2 秒 |

每次运行的时间约有 10% 的波动，dense 一行是两次运行的结果。GATK 在同一台机器上跑，用默认的 4 个 PairHMM 线程，一次一个样本（[详情](docs/GENERAL-PIPELINE.md#speed)，英文）。600 Mb 的测试染色体上，单个样本的内存峰值是 1 线程 0.27 GB、4 线程 0.81 GB。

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

GATK 的时间是单次运行，每次约有 3 秒是 Java 启动，所以全基因组上的倍数会不一样。1,000 个样本是把 100 个样本换名重复 10 次得到的（[群体的做法](docs/GENERAL-PIPELINE.md#joint-steps-on-larger-cohorts)，英文）。合并后的 GVCF 在 100 个样本以内比 GATK 的小 12% 到 24%，1,000 个样本时大 6%。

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

- 真实 reads：没有从头到尾比过 150 Mb 以上的染色体；没有比过真实的同源多倍体样本；燕麦只比过一个样本的 4 小段，以及 8 个样本各 2.1 Mb；也没有在不支持 AVX-512 的处理器上比过。
- 600 Mb 的染色体只和 GATK 比了 60 kb 的区间，因为 GATK 4.7.0.0 用 13 GB 内存跑不完整条染色体。超过 512 Mb 的染色体，GATK 也写不出 `.tbi`，运行时要加 `--create-output-variant-index false`。
- 多线程在最长 63 Mb 的整条染色体上检查过，更长的还没有。
- CombineGVCFs 和 GenotypeGVCFs 还没在 19 Mb 以上的染色体上比过，所有步骤都没试过 4 个以上的线程。
- GATK 的结果来自支持 AVX-512 的机器。AVX2 的计算用随机输入和自己的标量版本对照过，也在只支持 AVX2 的处理器上用发布时的小测试数据和这些 GATK 结果对照过，但没有在只支持 AVX2 的机器上运行 GATK 来比。

## 其他文档

早期严格模式和各个工具的逐项记录只有英文，见[英文 README 的后半部分](README.md#strict-modes-and-development-notes)和 [docs](docs) 目录。通用模式的实现细节见 [GENERAL-PIPELINE.md](docs/GENERAL-PIPELINE.md)，各命令支持的参数见 [COMPATIBILITY.md](docs/COMPATIBILITY.md)。
