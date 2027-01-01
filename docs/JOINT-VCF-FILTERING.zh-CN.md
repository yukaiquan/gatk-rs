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

- **条件表达式**可以把字段同数字或文字比较，或者对记录提问，再用 `&&`、`||`、`!` 和括号连起来。JEXL 的其他写法会报错退出（见[下文](#过滤条件)）。
- **没有做的：** VariantFiltration 的 mask、SNP 聚集和按等位基因过滤；SelectVariants 的 `--concordance`、`--discordance`、`-se` 和 `-xl-se`。遇到不支持的参数会报错退出。
- **不接受的字段：** 需要重写基因型时不接受 FORMAT/GL，删等位基因时不接受 FORMAT/SAC。
- **输出不压缩的 `.vcf` 时，不写 `.idx` 索引。**
- `-L` 会读完整个文件，不用索引跳转。

## 过滤条件

```sh
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0 || FS > 60.0 || MQ < 40.0' --filter-name hard \
  --filter-expression 'ExcessHet > 54.69 && !(QUAL > 1000.0)' --filter-name het \
  --genotype-filter-expression 'DP < 5 || isHet == 1 && GQ < 20' --genotype-filter-name shallow
```

- **比较：** 一个字段和一个数，谁在前都行，可用 `<`、`<=`、`>`、`>=`、`==`、`!=`。字段也可以和 `'...'` 或 `"..."` 里的文字比，用 `==` 或 `!=`。
- **连接：** `&&`、`||`、`!( )` 和括号，`&&` 比 `||` 先算。也可以写小写的 `and`、`or`、`not`、`lt`、`le`、`gt`、`ge`、`eq`、`ne`；符号两边可以不加空格。
- **位点的字段：** QUAL 和任意 INFO 字段（flag 类型的字段算 1），以及 CHROM、POS、FILTER、TYPE（`SNP`、`INDEL`、`MIXED`、`MNP`、`SYMBOLIC`、`NO_VARIATION`）和 N_ALLELES。
- **对位点提问：** `vc.isSNP()`、`vc.isIndel()`、`vc.isMixed()`、`vc.isBiallelic()`、`vc.isVariant()`、`vc.isFiltered()`、`vc.isNotFiltered()`、`vc.hasAttribute('DP')` 等；`vc.getStart()`、`vc.getType()`、`vc.getNAlleles()`、`vc.getPhredScaledQual()`、`vc.getAttribute('DP')` 可以放在比较里。
- **基因型的字段：** DP、GQ、`isHet`、`isHom`、`isHomRef`、`isHomVar`（值为 1 或 0），其他只有一个值的 FORMAT 字段，然后是位点的字段。和 GATK 一样，样本没有 DP 时用 INFO/DP，没有 GQ 时算 -1。

GATK 有几条规则容易让人意外，gatkrs 和它一致：

- **碰到缺失的字段，整个条件就不算了。** 结果是不标记；加了 `--missing-values-evaluate-as-failing` 则标记。条件从左往右算，已经能定结果就不再往后看。所以对没有 MQRankSum 的位点，`QD < 2.0 || MQRankSum < -12.5` 在 QD 小于 2 时会标记，而 `MQRankSum < -12.5 || QD < 2.0` 从不标记。分成几个过滤条件就没有这个问题。
- **有多个值的字段算缺失**，比如有两个变异等位基因的位点的 AF。
- **不带小数点的数只能和整数比。** `DP < 10` 没问题，`QD < 2` 碰到 6.5 这样的 QD 就会报错退出，要写成 `QD < 2.0`。
- **`A && B` 不等于两个过滤条件。** 拆成两个后，只满足其中一个条件的位点也会被标记。

下面这些写法一开始就会报错退出：字段和字段比、算术运算、其他函数、用 `<` 和 `>` 比文字、单独一个字段（请写成 `isHet == 1` 或 `DB == 1`），以及基因型条件里的 AD、PL 和 GT。其中有些 GATK 能用。

### 用表达式挑选

```sh
gatkrs SelectVariants -V cohort.vcf.gz -O good.vcf.gz \
  -select "QD > 10.0 && vc.isSNP()" -select "QUAL > 1000.0"
gatkrs SelectVariants -V cohort.vcf.gz -O het.vcf.gz \
  -select "vc.getGenotype('S1').isHet() && vc.getGenotype('S2').isHomVar()"
```

- **`-select`：** 有一个表达式成立就保留这个位点；加 `--invertSelect` 则保留一个都不成立的。`--select-genotype-expressions` 里写上面那种基因型条件，有一个样本满足其中一个就保留。
- **能问的比 VariantFiltration 多**，可以问到样本：`vc.getGenotype('S1')` 后面接 `.isHet()`、`.isHom()`、`.isHomRef()`、`.isHomVar()`、`.isCalled()`、`.isNoCall()`、`.getDP()`、`.getGQ()` 或 `.getAD().1`（第一个变异等位基因的深度），还有 `homRefCount`、`hetCount`、`homVarCount`、`vc.getNoCallCount()`、`vc.isPolymorphicInSamples()`。这些 VariantFiltration 不接受。
- **和 `-sn` 一起用时，** 表达式看到的是输出里的样子：AC、AF、AN、DP 只统计选中的样本。加 `--apply-jexl-filters-first` 则看到输入里的样子。
- **有多个值的字段和数字比会报错退出，** 和 GATK 一样，比如有两个变异等位基因的位点的 AF。可以用 `--restrict-alleles-to BIALLELIC` 去掉这些位点，或者写 `vc.isBiallelic() && AF > 0.05`。VCF 里没有的样本名也会报错退出。VariantFiltration 则把这样的字段算作缺失。

## 怎么比的

`scripts/general/compare_vcf_tools.py` 对每个 VCF 用 44 组参数分别跑两个程序，比较包括头部在内的全部输出，只排除记录命令的那几行。另外让 GATK 通过 gatkrs 写的索引去数几段区间里的记录。

一共 13 个 VCF：8 个由 `scripts/general/simulate_joint_vcf.py` 生成（倍性 1、2、4、6，最多 6 个变异等位基因，部分带混合倍性、半缺失的基因型、FT 和缺失的字段），5 个来自仓库里的测试文件，由 GenotypeGVCFs 写出或模仿其他程序的写法。**共运行 572 次，比较 501,579 行，0 处不同。**

过滤条件另外用 26,165 个随机条件比过：位点和基因型的条件都有，用 `&&`、`||`、`!` 和括号连接；VCF 也是随机生成的小文件，字段经常缺失或有多个值；加和不加 `--missing-values-evaluate-as-failing`、两种取反参数都试了。输出全部相同。有些值会让 GATK 报错退出，比如拿 6.5 和 `2` 比，gatkrs 也同样退出。

`-select` 和 0.1.9 新增的写法另外用随机表达式比过：两个程序都跑完的，SelectVariants 有 316 次，VariantFiltration 有 246 次；手写的有 66 个。输出全部相同，一个程序因为某个值退出时，另一个也退出。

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
