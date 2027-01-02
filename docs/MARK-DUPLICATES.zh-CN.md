# MarkDuplicates（标记 PCR 重复）

[English](MARK-DUPLICATES.md) | **中文** | [README](../README.zh-CN.md)

`gatkrs MarkDuplicates` 按 `gatk MarkDuplicates`（GATK 4.7.0.0，内部是 Picard 3.5.0）的做法标记 PCR 重复和光学重复，写出的 reads、头部和统计文件都和 GATK 相同。

```sh
gatkrs MarkDuplicates -I S1.sorted.bam -O S1.markdup.bam -M S1.markdup.metrics.txt
# CRAM 输入需要参考序列
gatkrs MarkDuplicates -I S1.cram -R ref.fa -O S1.markdup.bam -M S1.markdup.metrics.txt --CREATE_INDEX true
```

### 一个样本有几个文件

`-I` 可以写多次，也可以给一个每行一个路径的 `.list` 文件，适合分几个 lane 测的样本：

```sh
gatkrs MarkDuplicates -I S1.lane1.bam -I S1.lane2.bam -O S1.markdup.bam -M S1.markdup.metrics.txt
```

这些文件会边读边合并，顺序和头部都和 GATK 一样：两个文件里的 read group 用了同一个 ID、内容却不同时，后一个会换成新的 ID。重复会在所有文件之间一起找。各文件要用同一个参考序列、同一种排序。

参数沿用 GATK 的名字。`gatkrs MarkDuplicates --help` 列出所有参数，以及哪些参数接受但不起作用、哪些不支持。

## 比对了什么

两个程序用同样的输入和参数各跑一遍。输出的 BAM 解压后比较：头部文本（新加的 `@PG` 行里的 `VN` 和 `CL` 除外）、参考序列列表，以及每条记录逐字节比较，所以标记位、标签（`DT`、`DI`、`DS`、`PG`）、标签的顺序和类型都算在内。统计文件逐行比较，只跳过写命令行和日期的两行。比较用 `scripts/general/compare_duplicates.py`。

| 数据 | 记录数 | 参数组合 | 不同 |
|---|---|---|---|
| nf-core 测试数据：两个人类 BAM、一个 CRAM、一个新冠病毒 BAM | 200 到 5,644 | 13 次 | **0** |
| 1000 Genomes NA12878 高深度 CRAM，chr20 的 50,000 条 reads | 50,000 | 默认 | **0** |
| 1000 Genomes NA12878 低深度 BAM（BWA 比对，SRA 风格的 read 名），chr20 开头 | 437,019 | 默认 | **0** |
| 模拟 BAM，按坐标或按 read 名排序（`simulate_duplicates.py`，seed 100 到 230） | 每个约 4,700 | 11 种参数轮流 | 131 个全部 **0** |
| 3000 份水稻基因组项目的 32 个公开样本 | 20,699,068 | 默认 | **0** |
| 其中 6 个样本重新比对后的 reads，按坐标排序或按 read 名归组 | 42 次 | 7 种参数 | **0** |
| 同样的 reads 分在 2 到 9 个文件里，有 BAM 也有 CRAM | 最多 994,933 | 19 次 | **0**：15 次输出相同，2 次两边都报错退出，另 2 次 GATK 自己崩溃 |
| GATK 写出的模拟 CRAM（BWA 风格的 TLEN） | 每个约 4,600 | 4 次 | **0** |
| 重复率 47% 的模拟 BAM | 1,129,111 | 默认 | **0** |
| reads 在 700 Mb 参考序列 600 Mb 之后的模拟 BAM | 561 和 4,661 | 2 次 | **0** |
| 少见输入的小 BAM（格式错误的 read、排序不符、特殊头部） | 3 到 30 | 55 次 | **0**：GATK 能跑完的 34 次输出相同，其余 21 次两边都报错退出 |

模拟数据专门放了真实数据里少见的情况：多个 tile 上的光学重复簇、各种双端方向、5' 端有软剪切或硬剪切、mate 在别的染色体、mate 未比对上、次要和补充比对、QC 失败的 reads、缺失碱基质量、read 名里没有坐标、输入里已有的 `DT` 和 `PG` 标签、各种类型的标签、重复的标签、CIGAR 超过 65,535 个操作的 read，以及长于 512 Mb 的参考序列。参数组合覆盖 `--TAGGING_POLICY`、`--TAG_DUPLICATE_SET_MEMBERS`、`--REMOVE_DUPLICATES`、`--REMOVE_SEQUENCING_DUPLICATES`、`--READ_NAME_REGEX null`、`--OPTICAL_DUPLICATE_PIXEL_DISTANCE`、`--MAX_OPTICAL_DUPLICATE_SET_SIZE`、三种打分方式、`--CLEAR_DT false`、`--ADD_PG_TAG_TO_READS false`、`-PG null`、`-PG_NAME null`、`-CO`、`-CO null`、`-ASO`、`-AS`、`--VALIDATION_STRINGENCY`，以及一个或多个文库。

其中 21 个情况连同 GATK 的结果存在 `tests/fixtures/mark-duplicates`（600 KB），有 5 个是 GATK 拒绝的输入，每次发布检查都会跑：

```sh
python3 scripts/general/mark_duplicates_cases.py -- target/release/gatkrs
```

## 和 GATK 不一样的地方

- **压缩后的字节。** 记录相同，但 BGZF 块由另一个压缩库压缩，所以文件本身、`.md5` 和 `.bai` 里的偏移不同。GATK 能正常读 gatkrs 写的 `.bai`（用 `gatk CountReads -L` 试过）。
- **长于 512 Mb 的参考序列。** 这时 `--CREATE_INDEX true` 写 `out.bam.csi`，因为 BAI 存不下 512 Mb 以后的位置，samtools 可以读；GATK 仍写 `.bai`，有 read 在 512 Mb 之后时会报错退出。
- **提示信息。** 日志不同，统计文件里写的是 gatkrs 自己的命令行。

0.1.8 及以前的版本，CRAM 里没有存 TLEN、两条 read 起点又相同的 read 对，TLEN 的正负号可能和 GATK 相反；输入里标错的“配对 read 反向”标志也不会改正。现在都和 HTSJDK 读出来的一样：24 组随机的 CRAM 3.0 和 3.1，记录和 GATK 相同。

## 少见的输入

GATK 报错退出的地方，gatkrs 也报错退出，提示文字相同：

- **格式错误的 read。** 默认 `--VALIDATION_STRINGENCY STRICT` 时，每条 read 都按 HTSJDK `SAMRecord.isValid` 的顺序做同样的检查，遇到第一个问题就退出：CIGAR 不合法、标记位互相矛盾（未比对上的次要比对、单端 read 带 mate 标记）、mate 字段不对、read group 不在头部、序列长度和 CIGAR 不符等。`LENIENT` 打印每个问题后继续，`SILENT` 不检查。参考序列编号超出头部时，三种模式都退出，和 GATK 一样。
- **文件里重复出现的 read**，例如把同一个文件合并了两次。一对 read 在两条参考序列上时，GATK 会停下，提示 “Value was put into PairInfoMap more than once”，gatkrs 也停下并写出 read 的名字；0.1.9 及以前会继续。两条 read 在同一条参考序列上时，两个程序都继续。
- **排序。** 输出按头部写的排序方式检查，和 HTSJDK 写文件时一样，所以头部写 `SO:queryname`、但 read 名按数字排（`r2` 在 `r10` 前面）的文件会用 HTSJDK 的提示退出。
- **`-ASO`。** 输出头部采用假定的排序（`-ASO queryname` 写 `GO:query SO:unknown`，和 Picard 一样），只有按坐标排序的输出才写索引。

## 不支持的功能

下面这些遇到就报错退出，不会悄悄算出不同的结果：条形码和 UMI（`--BARCODE_TAG`、`--READ_ONE_BARCODE_TAG`、`--READ_TWO_BARCODE_TAG`、`--MOLECULAR_IDENTIFIER_TAG`、`--DUPLEX_UMI`）、flow 模式（`--FLOW_MODE` 和其他 `--FLOW_` 参数）、默认值和 `null` 以外的 `--READ_NAME_REGEX`、输入 SAM、输出 SAM 或 CRAM，以及带 `DT`（日期）字段的 read group。

`--TMP_DIR`、`--MAX_RECORDS_IN_RAM` 等内存设置、`--VERBOSITY`、`--QUIET`、`--USE_JDK_DEFLATER`、`--USE_JDK_INFLATER` 可以写，但不起作用。

## 还没有比过的

- 512 Mb 以后的真实 reads（只比过模拟的）。
- 正常深度的全基因组文件。
- x86-64 Linux 以外的处理器；发布检查会在每个打包平台上跑存好的那些情况。

## 速度

gatkrs 单线程，4 核 Intel Xeon 2.3 GHz；GATK 4.7.0.0 用 Java 21，时间包括 Java 启动。默认压缩级别 2。

| 输入 | GATK | gatkrs |
|---|---|---|
| NA12878 CRAM，50,000 条 reads | 3.5 秒，1.6 GB | 0.8 秒，154 MB |
| NA12878 BAM，437,019 条 reads | 5.0 秒，1.8 GB | 1.7 秒，21 MB |
| 模拟 BAM，1,129,111 条 reads | 9.1 秒，2.0 GB | 5.6 秒，24 MB |

gatkrs 每个 read 端只在内存里留一条很小的记录，并且和 Picard 一样把输入读两遍。剩下的时间约 40% 是解压，其余大部分是压缩输出。

## 怎么做的

代码在 `src/tools/mark_duplicates`。

1. **第一遍**（`mod.rs`、`ends.rs`）。每条主比对 read 变成一个 read 端：文库、染色体、去掉剪切后的 5' 位置、方向、分数（质量不低于 15 的碱基质量之和，或比对长度）和它在文件里的序号。一对 reads 等第二条到了合成一个端。Picard 把所有端排序，位置相同的一串就是一个重复组；重复组不会跨染色体，所以 gatkrs 一条染色体一条染色体地做，结果相同，内存也小。每组里分数最高的第一个保留，其余是重复；单条 read 如果和某对 reads 起点相同，也算重复。
2. **光学重复**（`optical.rs`）。tile、x、y 按 Picard 默认的方式从 read 名里取。三条以内的组直接两两比较，更大的组建图再用并查集；两种都照做，包括 Java 遍历哈希表的顺序，因为它会影响计数。
3. **统计**（`metrics.rs`、`java.rs`）。每个文库的计数、文库大小估计和直方图，数字按 Java 的格式写。
4. **第二遍**（`record.rs`、`write.rs`）。每条记录按 HTSJDK 的方式写出：设置或清除重复标记，标签按 HTSJDK 的顺序排，整数标签存成最小的类型，重新计算 bin，长 CIGAR 和 `CG` 标签互相转换。标签不变的记录像 HTSJDK 一样原样复制。
5. **头部**（`header.rs`）。新的 `@PG` 行接在 reads 指向的 `@PG` 行后面，ID 按 Picard 的规则（`MarkDuplicates.1` 等）。

CRAM 用 noodles 解码（`source.rs`），并在 HTSJDK 会补 `MD` 和 `NM` 的地方补上。

## 自己再比一次

```sh
python3 scripts/general/simulate_duplicates.py work/in.bam 7 2500 --dense
python3 scripts/general/compare_duplicates.py --gatk path/to/gatk-4.7.0.0/gatk \
  --gatkrs target/release/gatkrs --work work/cmp -- -I work/in.bam --TAGGING_POLICY All
```

`mark_duplicates_cases.py --update --gatk path/to/gatk` 用 GATK 重新生成存好的结果。
