# 过滤和拆分 joint VCF

[English](JOINT-VCF-FILTERING.md) | **中文** | [README](../README.zh-CN.md)

`SelectVariants` 和 `VariantFiltration` 可以直接处理 GenotypeGVCFs 的输出：任意多个等位基因和 `*`、任意倍性、带相位的基因型，文件大小也不限。0.1.4 及更早的版本限制更多；这两个工具的旧说明里，凡是关于等位基因、倍性、字段、样本和文件大小的限制，都以这一页为准。

## 能用什么

```sh
# 标记不合格的位点和基因型，不合格的基因型改成 ./.
gatkrs VariantFiltration -V cohort.vcf.gz -O marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name GQ20 \
  --set-filtered-genotype-to-no-call

# 取部分样本，去掉它们都没有的位点和等位基因
gatkrs SelectVariants -V marked.vcf.gz -O subset.vcf.gz -sn samples.list \
  --exclude-filtered --exclude-non-variants --remove-unused-alternates
```

- **SelectVariants：** `-sn`（样本名或 `.list` 文件）、`--exclude-non-variants`、`--remove-unused-alternates`、`--set-filtered-gt-to-nocall`、`--keep-original-ac`、`--keep-original-dp`、`--sites-only-vcf-output`、`-select-type`、`--restrict-alleles-to`、`--exclude-filtered`、`--min-indel-size`、`--max-indel-size`、`-ids`、`-xl-ids`、`-L`、`-XL` 和 `-R`，可以任意组合。
- **VariantFiltration：** 最多 128 个位点条件和 128 个基因型条件，另有 `--invert-filter-expression`、`--invert-genotype-filter-expression`、`--invalidate-previous-filters`、`--missing-values-evaluate-as-failing`、`--set-filtered-genotype-to-no-call` 和 `-R`。
- **索引和头部：** 和 GATK 一样，输出 `.vcf.gz` 时同时写好索引，头部记下所用的命令。加 `-OVI false` 和 `--add-output-vcf-command-line false` 可以关掉。索引是 `.tbi`；有染色体超过 512 Mb 时是 `.csi`，GATK 自己读不了这种索引。

程序一边读一边写，先写到输出旁边的临时文件，最后才改成正式的名字。中途出错时，原来的输出文件不变。

## 和 GATK 还有哪些不同

- **位点条件**只能拿 QUAL、QD、FS、SOR、MQ、MQRankSum、ReadPosRankSum、DP 中的一个和带小数点的数比较。`QD < 2`、`||`、`&&` 和其他 JEXL 写法会报错退出（见[下文](#组合条件)）。
- **基因型条件**只能拿 DP 或 GQ 和一个数比较，或者写 `isHet == 1`。
- **没有做的：** VariantFiltration 的 mask、SNP 聚集和按等位基因过滤；SelectVariants 的 `-select`（JEXL）、`--max-nocall-number`、`--concordance`、`--discordance`、`-se`、`-xl-sn` 和 `--preserve-alleles`。遇到不支持的参数会报错退出。
- **不接受的字段：** 需要重写基因型时不接受 FORMAT/GL，删等位基因时不接受 FORMAT/SAC。
- **输出不压缩的 `.vcf` 时，不写 `.idx` 索引。**
- `-L` 会读完整个文件，不用索引跳转。

## 组合条件

位点和基因型过滤都不支持在一个条件里写 `A || B` 或 `A && B`。几个过滤条件是各自标记的，所以：

- **`A || B`** 可以拆成两个过滤条件，FILTER 列会写出是哪个条件不合格。字段齐全时，标记的位点和合在一起写相同。有字段缺失时（`MQRankSum` 和 `ReadPosRankSum` 经常没有）会不同：合在一起写，GATK 算到缺失的字段就放弃整个条件，不标记；拆开写，另一个条件照常起作用。
- **`A && B`** 不能拆。拆开后，只满足其中一个条件的位点也会被标记，比 GATK 标记的多得多。

## 怎么比的

`scripts/general/compare_vcf_tools.py` 对每个 VCF 用 38 组参数分别跑两个程序，比较包括头部在内的全部输出，只排除记录命令的那几行。另外让 GATK 通过 gatkrs 写的索引去数几段区间里的记录。

一共 13 个 VCF：8 个由 `scripts/general/simulate_joint_vcf.py` 生成（倍性 1、2、4、6，最多 6 个变异等位基因，部分带混合倍性、半缺失的基因型、FT 和缺失的字段），5 个来自仓库里的测试文件，由 GenotypeGVCFs 写出或模仿其他程序的写法。**共运行 494 次，比较 421,205 行，0 处不同。**

另外用一个大一些的文件（38 个样本，50,000 条记录，解压后 80 MB，`.vcf.gz` 25 MB）跑了下面四种情况，解压后的内容和 GATK 逐字节相同。输入输出都是压缩的，1 个线程，4 核 Xeon 虚拟机，每个时间是一次运行：

| 情况 | gatkrs | GATK 4.7.0.0 |
|---|---|---|
| 两个位点过滤条件 | 0.9 秒，11 MB | 2.8 秒，371 MB |
| `-select-type SNP` | 0.6 秒，11 MB | 2.3 秒，400 MB |
| 38 个样本取 4 个，去掉没用到的等位基因和位点 | 0.8 秒，11 MB | 3.8 秒，627 MB |
| 基因型过滤 `DP < 5` | 1.3 秒，11 MB | 5.2 秒，470 MB |

GATK 的时间里约有 2 秒是启动 Java，所以全基因组上的倍数会比这里小。

自己重复：

```sh
python3 scripts/general/simulate_joint_vcf.py joint.vcf.gz --records 2000 --samples 6 --seed 1
path/to/gatk-4.7.0.0/gatk IndexFeatureFile -I joint.vcf.gz
python3 scripts/general/compare_vcf_tools.py --gatk path/to/gatk-4.7.0.0/gatk joint.vcf.gz
```

`scripts/general/release_check.py` 会用存好的 GATK 输出检查其中两种情况，不需要 GATK。
