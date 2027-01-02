<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/hero-zh-dark.svg">
  <img src="docs/images/hero-zh-light.svg" alt="gatkrs：用 Rust 重新实现的 GATK 4.7 胚系变异检测。图中是一个测试样本在 chr1:652 处的 reads，以及 GATK 和 gatkrs 给出的同一条记录。" width="100%">
</picture>

<p align="center">
  <a href="#已和-gatk-严格对齐的子功能">已对齐的子功能</a> ·
  <a href="#快速上手">快速上手</a> ·
  <a href="#和-gatk-一模一样的结果">和 GATK 一模一样</a> ·
  <a href="#速度">速度</a> ·
  <a href="#更多用法">更多用法</a> ·
  <a href="#引用">引用</a> ·
  <a href="https://github.com/yukaiquan/gatk-rs/releases">下载</a> ·
  <a href="README.md">English</a>
</p>

`gatkrs` 从每个样本的 BAM 或 CRAM 出发，得到一个包含所有样本的 VCF。在目前比对过的数据上，它输出的变异记录和 **GATK 4.7.0.0** 一模一样。程序只有一个文件，支持 Linux、macOS 和 Windows，不需要 Java，在 8 个真实植物样本上的速度约是 GATK 的 3 倍。

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/pipeline-zh-dark.svg">
  <img src="docs/images/pipeline-zh-light.svg" alt="HaplotypeCaller 逐个检测 BAM，CombineGVCFs 合并 GVCF，GenotypeGVCFs 输出 cohort.vcf.gz。" width="100%">
</picture>

## 已和 GATK 严格对齐的子功能

表里的功能，`gatkrs` 的输出都和 GATK 4.7.0.0 逐条比过。途中发现的差异都已修好，修好后的比对没有一条记录或一行不同。有些命令会拒绝 GATK 能接受的少见输入，这时会报错退出。

| | 命令 | 已对齐的子功能 | 比对用的数据 |
|:-:|---|---|---|
| ✅ | `HaplotypeCaller` | 输入 BAM 或 CRAM；`-ERC GVCF`、`BP_RESOLUTION` 和 `NONE`（输出 VCF）；倍性 1 到 4、6、8、10、12、20；`-L`；1 到 4 个线程；改动杂合率、比对质量、降采样和 `--max-alternate-alleles`；read 过滤（`-DF`、`-RF`）、`--dbsnp`、`--alleles`、`--output-mode` | 真实样本和模拟样本 |
| ✅ | `CombineGVCFs` | 2 到 1000 个样本；倍性 2、4、6、10 以及混合倍性；合并过的 GVCF 再次合并；同一样本分在几个文件里；`-L`、`--break-bands-at-multiples-of`、`--variant-output-filtering` | 真实样本和模拟样本 |
| ✅ | `GenotypeGVCFs` | 对同样的群体联合分型，也可以只有一个样本；`-L`、`-all-sites`、`-stand-call-conf`、`--max-alternate-alleles`、杂合率、`--dbsnp` | 真实样本和模拟样本 |
| ✅ | `SelectVariants` | **选位点：** `-select-type`、`--restrict-alleles-to`、`--exclude-filtered`、`--exclude-non-variants`、indel 长度、ID、`-L`、`-XL`、`-select` 表达式<br>**选样本和等位基因：** `-sn`、`--remove-unused-alternates`、`--set-filtered-gt-to-nocall`、`--keep-original-ac`、`--keep-original-dp` | 模拟的联合 VCF、小测试文件 |
| ✅ | `VariantFiltration` | **过滤位点：** 把 QUAL 或 INFO 字段同数字或文字比较，用 `&&`、`\|\|`、`!` 和括号连接<br>**过滤基因型：** 写法相同，可用 DP、GQ、`isHet` 等；`--set-filtered-genotype-to-no-call` | 模拟的联合 VCF、小测试文件 |
| ✅ | `VariantsToTable` | `-F`、`-GF`、`-SMA`、`-ASGF AD`、`--moltenize`、`-L` | 小测试文件 |
| ✅ | `GatherVcfs` | 按顺序拼接 VCF 或 GVCF 的各个部分 | 小测试文件 |
| ✅ | `MarkDuplicates` | 输入 BAM 或 CRAM，按坐标或 read 名排序；同一样本的几个文件；标记或去除 PCR 重复和光学重复；三种打分方式；统计文件 | 公开的水稻和人类 reads、模拟 reads |
| ✅ | `CountVariants`、`CountReads`、`Pileup` | 整个文件，或用 `-L` 指定区间 | 小测试文件 |
| ✅ | `GetSampleName`、`FastaReferenceMaker`、`MakeVcfSampleNameMap` | 输出的文本或 FASTA | 小测试文件 |

**接近，但还不算严格对齐：**

- **`IndexFeatureFile`：** 用它的索引查到的记录和 GATK 相同，但索引文件的字节不同。
- **`ValidateVariants`：** 测试文件通过与否和 GATK 一致，但还不能处理 GenotypeGVCFs 输出的 VCF。

表里没有的参数和工具见[使用限制](#使用限制)。怎么比的、比了多少数据，见[和 GATK 一模一样的结果](#和-gatk-一模一样的结果)。

> **版本：** 这几项要用 0.1.5 或更新的版本：`MarkDuplicates`；对任意联合 VCF 用 `SelectVariants -sn` 或过滤基因型；`VariantFiltration` 输出超过 64 MiB，或在过滤条件里用 `&&` 和 `||`。用 `gatkrs --version` 可以查看手头的版本。
>
> 0.1.4 及更早的版本，`SelectVariants` 和 `VariantFiltration` 还要加 `-OVI false --add-output-vcf-command-line false`，输出再用 `IndexFeatureFile` 建索引。0.1.2 之前的版本，前三步要加 `--rust-mode general`。新版本不用加，写了也能照常运行。

## 快速上手

### 1. 下载程序

```sh
curl -s https://api.github.com/repos/yukaiquan/gatk-rs/releases/latest |
  grep -o 'https://[^" ]*linux-x86_64.tar.gz' | xargs curl -LO
tar -xzf gatkrs-*-linux-x86_64.tar.gz
mkdir -p ~/bin && cp gatkrs-*-linux-x86_64/gatkrs ~/bin/
export PATH=~/bin:$PATH
gatkrs --help
```

以上适用于 64 位 Linux。也可以用浏览器从 [Release](https://github.com/yukaiquan/gatk-rs/releases) 页面下载，macOS、Windows 和 ARM 版见[选哪个文件](docs/DOWNLOADS.md)（英文）。想自己编译，运行 `cargo build --release --locked`。

### 2. 准备输入文件

需要参考基因组，以及每个样本一个排好序的 BAM。仓库里有一套很小的测试数据，可以先拿来试：

```sh
git clone https://github.com/yukaiquan/gatk-rs
cp -r gatk-rs/tests/fixtures/release-check/diploid gatkrs-test && cd gatkrs-test
```

给参考基因组和 BAM 建索引，已经有的可以跳过：

<!-- examples -->
```sh
samtools faidx ref.fa
samtools dict ref.fa -o ref.dict
for s in S0 S1 S2; do samtools index $s.bam; done
```

染色体超过 512 Mb 时（例如普通小麦），BAM 用 `samtools index -c` 建索引。

### 3. 运行三条命令

```sh
# 第 1 步：每个样本单独检测变异
for s in S0 S1 S2; do
  gatkrs HaplotypeCaller -R ref.fa -I $s.bam -O $s.g.vcf.gz -ERC GVCF --threads 4
done

# 第 2 步：合并所有样本
gatkrs CombineGVCFs -R ref.fa \
  -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz --threads 4

# 第 3 步：所有样本一起定基因型（joint calling）
gatkrs GenotypeGVCFs -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz --threads 4
```
<!-- /examples -->

`cohort.vcf.gz` 就是最终结果：所有变异位点，以及每个样本的基因型。小测试数据会得到 220 个变异（`gatkrs CountVariants -V cohort.vcf.gz`）。每个输出都会自动建好索引。

### 常见改法

| 你的情况 | 怎么改 |
|---|---|
| 输入是 CRAM | 第 1 步写 `-I S0.cram`，参考基因组要和生成 CRAM 时用的一致，并且有 `.crai`（`samtools index S0.cram`） |
| 同源多倍体，例如四倍体马铃薯 | 第 1 步加 `-ploidy 4`，后两步会从 GVCF 里读出倍性。异源多倍体（例如普通小麦）不用改：参考基因组里各亚基因组是分开的染色体，每条都按二倍体分析，也就是默认值 |
| 只跑一条染色体或一段区间 | 任何一步都可以加 `-L chr1` 或 `-L chr1:1-10000000` |
| 样本很多 | 第 2 步写 `-V gvcfs.list`，这个文本文件每行写一个 GVCF 的路径 |
| 不需要合并后的 GVCF | 跳过第 2 步，第 3 步直接读列表：`gatkrs GenotypeGVCFs -R ref.fa -V gvcfs.list -O cohort.vcf.gz`，记录一样，用时更短，0.1.8 起可用（只有 gatkrs 支持，GATK 这一步只能读一个文件） |
| 调整线程数 | `--threads N`，结果不变 |
| 运行时间很长 | 0.1.9 起，这三步每 10 秒在标准错误里报一次进度，第 1 步跑得久时，结束时还会列出最慢的区段。加 `--seconds-between-progress-updates 60` 可以报得少一些，加 `--QUIET` 就不报 |
| 运行中途被停掉 | 重新运行即可。0.1.9 起，输出写完才会有正式的文件名，写完之前以 `.partial` 结尾；不完整的 BAM、CRAM 和 GVCF 会被拒绝，不会被当成完整的文件读 |
| 其他参数 | `gatkrs HaplotypeCaller --help` 列出这个命令的全部参数（英文） |

## 和 GATK 一模一样的结果

在同一台机器上用同样的参数运行，每一行记录都相同，包括所有列和所有字段。只有 VCF 的头部信息不同：命令行、日期、程序名。

| 和 GATK 4.7.0.0 比对过的数据 | 记录数 | 不同 |
|---|--:|--:|
| **8 个真实植物样本**，21 段各 100 kb，从 BAM 到联合 VCF | 2,815,717 | **0** |
| **公开的人类、拟南芥、水稻和玉米样本**，共 337 Mb，1.5x 到 32x | 1,939 万 | **0** |
| **38 个真实植物样本**，21 段各 50 kb，从 BAM 和 CRAM 到联合 VCF | 5,729,786 | **0** |
| **32 个公开水稻样本**，6 条染色体上各 0.2 到 0.4 Mb，从 BAM 到联合 VCF；另有 3,145 万条 read 的 `MarkDuplicates` | 1,160 万，另加这些 read | **0** |
| **21 个真实植物样本**，覆盖度很低的整条染色体，`HaplotypeCaller`（对照 GATK 4.6.2.0） | 22,145,342 | **0** |
| **72 个模拟样本**，倍性 2、4、6，3x 到 30x，从 BAM 到联合 VCF | 1,024,155 | **0** |

> **还没有比过的：** 在真实数据上，正常覆盖度下 150 Mb 以上的染色体还没有从头到尾比过，同源多倍体样本和不支持 AVX-512 的处理器也还没有比过。建议先拿自己数据的一段对一下：`scripts/general/compare_regions.py` 会用两个程序各跑一遍并比较。

数据、方法、全部数字和还没覆盖的部分，见[完整比对](docs/CONCORDANCE.zh-CN.md)。涉及的命令和参数[列在开头](#已和-gatk-严格对齐的子功能)，两个过滤工具另有[单独的说明](docs/JOINT-VCF-FILTERING.zh-CN.md)。

## 速度

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/speed-zh-dark.svg">
  <img src="docs/images/speed-zh-light.svg" alt="gatkrs 用 1 个线程和 GATK 4.7.0.0 的耗时。8 个植物样本三步合计：98 秒和 276 秒。HaplotypeCaller，1 个二倍体样本：9.9 秒和 20 秒；1 个六倍体样本：1.5 秒和 8.2 秒。CombineGVCFs，100 个样本：2.5 秒和 32.7 秒。GenotypeGVCFs，100 个样本：0.7 秒和 18.2 秒。" width="100%">
</picture>

每一组都以 GATK 的耗时为满格。最上面一组是真实数据，其余是很小的模拟数据，GATK 启动 Java 要花约 3 秒，在小数据上占的比例比全基因组大。GATK 用默认线程数运行。gatkrs 加 `--threads 4` 还能再快 2 到 3 倍，结果不变。合并 100 个样本用了 32 MB 内存，GATK 用了 908 MB（[全部耗时](docs/CONCORDANCE.zh-CN.md)）。

## 更多用法

下面接着用[快速上手](#快速上手)得到的 `cohort.vcf.gz`。想用 GATK 跑同一条命令，把 `gatkrs` 换成 `gatk`，去掉 `--threads` 就行。

<!-- examples -->
<details>
<summary><b>硬过滤</b>：按 GATK 建议的阈值标记不合格的 SNP，留下合格的</summary>

```sh
# SNP 和 indel 分开
gatkrs SelectVariants -V cohort.vcf.gz -O snps.vcf.gz -select-type SNP
gatkrs SelectVariants -V cohort.vcf.gz -O indels.vcf.gz -select-type INDEL

# 按 GATK 建议的阈值标记不合格的 SNP
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --filter-expression 'QUAL < 30.0' --filter-name QUAL30 \
  --filter-expression 'SOR > 3.0' --filter-name SOR3 \
  --filter-expression 'FS > 60.0' --filter-name FS60 \
  --filter-expression 'MQ < 40.0' --filter-name MQ40 \
  --filter-expression 'MQRankSum < -12.5' --filter-name MQRankSum-12.5 \
  --filter-expression 'ReadPosRankSum < -8.0' --filter-name ReadPosRankSum-8

# 只留下通过过滤的双等位 SNP
gatkrs SelectVariants -V snps.marked.vcf.gz -O snps.pass.vcf.gz \
  --exclude-filtered --restrict-alleles-to BIALLELIC
```

</details>

<details>
<summary><b>过滤基因型、挑出部分样本</b>：深度或质量太低的基因型改成缺失，再取出要用的样本</summary>

```sh
# 深度低于 5 或 GQ 低于 20 的基因型改成 ./.
gatkrs VariantFiltration -V cohort.vcf.gz -O cohort.genotypes.vcf.gz \
  --genotype-filter-expression 'DP < 5' --genotype-filter-name DP5 \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name GQ20 \
  --set-filtered-genotype-to-no-call

# 取两个样本，去掉它们都没有变异的位点和没用到的等位基因
gatkrs SelectVariants -V cohort.genotypes.vcf.gz -O subset.vcf.gz \
  -sn S0 -sn S2 --exclude-non-variants --remove-unused-alternates
```

</details>

<details>
<summary><b>导出表格，用 R 或 Excel 打开</b>：每个位点一行，带每个样本的基因型和深度</summary>

```sh
# 每个位点一行，带每个样本的 GT、AD、DP、GQ 和 PL
gatkrs VariantsToTable -V snps.pass.vcf.gz -O snps.tsv \
  -F CHROM -F POS -F REF -F ALT -F QUAL -F QD -F AC -F AF -GF GT -GF AD -GF DP -GF GQ -GF PL
```

</details>

<details>
<summary><b>小工具</b>：数变异和 reads、查样本名、列出碱基、截取参考序列、标记重复</summary>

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
# 标记 PCR 重复和光学重复
gatkrs MarkDuplicates -I S0.bam -O S0.markdup.bam -M S0.markdup.metrics.txt
```

</details>
<!-- /examples -->

<details>
<summary><b>自己重复比对</b>：用两个程序跑这里的每条命令，再比较输出</summary>

先装好 pysam 和 mappy，解压 GATK 4.7.0.0，然后运行：

```sh
python3 scripts/general/simulate_cohort.py --out tests/work/readme --samples 3 --density 0.02 --cram
python3 scripts/general/readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk
```

</details>

## 使用限制

- **处理器：** 一致性是在 x86-64 Linux 上、和同一台机器上的 GATK 比对的。其他系统的下载版本只在一小份测试数据上确认过一致（[说明](docs/DOWNLOADS.md)，英文）。
- **大文件：** `Pileup` 的输出超过 64 MiB 会报错退出。其他命令不限大小，其中 `GatherVcfs` 从 0.1.8 起、`VariantsToTable` 从 0.1.9 起不限。
- **过滤条件和 `SelectVariants -select`：** 把字段同数字或文字比较，或者用 `vc.isSNP()` 这样的函数提问，用 `&&`、`||`、`!` 和括号连接。不支持算术运算和一部分函数。和 GATK 一样，写 `QD < 2` 会报错退出，要写成 `QD < 2.0`。字段缺失时怎么算，详见[说明](docs/JOINT-VCF-FILTERING.zh-CN.md#过滤条件)。
- **检查 VCF：** `ValidateVariants` 目前还不能处理 GenotypeGVCFs 输出的 VCF。
- **HaplotypeCaller：** 一次只能跑一个样本，这个样本可以有一个或多个 BAM、CRAM 文件。不支持 `--bam-output`、按等位基因分开的注释和一次跑多个样本。GATK 的每个参数在这里的情况见[参数列表](docs/ARGUMENTS.md#haplotypecaller)（英文）。
- **拆分 CombineGVCFs：** 想拆成多个任务，请让每个任务跑一条完整的染色体（`-L chr1`）。任何区间的结果都和 GATK 相同，但一次运行的区间如果在几条染色体上都截断了记录，GATK 会把被截断的记录带到下一条染色体，GenotypeGVCFs 可能因此拒绝读这个文件，gatkrs 遇到时会给出警告（[说明](docs/GENERAL-PIPELINE.md#combinegvcfs)，英文）。
- **GATK 的其他功能**（BQSR、Mutect2、GenomicsDB、VQSR 等）都没有实现。

遇到不支持的参数，程序会报错退出，不会悄悄忽略。

## 引用

如果在论文中用到了结果，请引用官方的 GATK4，不需要引用本仓库。

- **GATK：** Van der Auwera GA & O'Connor BD. (2020). *Genomics in the Cloud: Using Docker, GATK, and WDL in Terra* (1st Edition). O'Reilly Media.
- **HaplotypeCaller 和 joint calling：** Poplin R, Ruano-Rubio V, DePristo MA, et al. (2017). Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv*, 201178. [doi:10.1101/201178](https://doi.org/10.1101/201178)

这两篇是 GATK 官方建议引用的文献（[官方说明](https://gatk.broadinstitute.org/hc/en-us/articles/360035530852-How-should-I-cite-GATK-in-my-own-publications)，英文）。

## 文档

| 文档 | 内容 |
|---|---|
| [更新记录](CHANGELOG.md) | 每个版本的主要改进 |
| [选哪个下载文件](docs/DOWNLOADS.md)（英文） | 平台、校验码、macOS 和 Windows 的安全提示 |
| [和 GATK 的比对](docs/CONCORDANCE.zh-CN.md) | 数据、记录数、耗时、内存、还没覆盖的部分 |
| [算法讲解](docs/ALGORITHMS.zh-CN.md) | 从 BAM 到联合 VCF 每一步的原理、公式、默认参数和源码位置 |
| [变异检测流程](docs/GENERAL-PIPELINE.md)（英文） | 每一步怎么做，遵循哪些规则 |
| [GATK 的参数](docs/ARGUMENTS.md)（英文） | GATK 每个命令的全部参数，以及在 gatkrs 里的情况 |
| [支持的参数](docs/COMPATIBILITY.md)（英文） | 按命令列出 |
| [VCF 和 BAM 工具说明](docs/TOOLS.md)（英文） | 每个功能一页：参数、限制、怎么验证的 |
| [源码结构](docs/SOURCE-LAYOUT.md)（英文） | 每个文件做什么，改完怎么测试 |

`gatkrs` 是独立项目，采用 [Apache License 2.0](LICENSE)，不是 Broad Institute 的官方发布（[代码来源和许可证](docs/LICENSES.md)，英文）。ChatGPT（OpenAI）协助了实现、测试、文档和代码审查。
