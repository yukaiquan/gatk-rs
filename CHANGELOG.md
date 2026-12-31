# Changes

The section of a version goes to the top of its [Release](https://github.com/yukaiquan/gatk-rs/releases) page.

## 0.1.8

GVCFs made with 0.1.4 or later stay valid, and so do the genotypes, `QUAL` and filters of joint VCFs. Only `ExcessHet` changes, at a few sites of large cohorts (below).

- **`GatherVcfs` joins files of any size.** It stopped with an error when the output passed 64 MiB uncompressed. It now writes record by record and needs about 11 MB of memory.
- **BAM and CRAM indexes under all of GATK's names.** `HaplotypeCaller` finds the index of `S.bam` as `S.bai`, `S.csi`, `S.bam.bai` or `S.bam.csi`, in this order, and that of `S.cram` as `S.crai` or `S.cram.crai`. Before, it knew only the names with `.bam` and `.cram` in them. For a symbolic link it also looks beside the file the link leads to.
- **`GenotypeGVCFs` is faster:** 20% to 27% less time on simulated data and one thread ([timings](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)). `CombineGVCFs` takes about 4% less.
- **Fixed: `ExcessHet` at sites with very many heterozygotes.** From about 70 samples on, a value above about 110 could differ from GATK's, and one above 160 was not cut to 160 as GATK does. No other field was affected, nor is a filter such as `ExcessHet > 54.69` in a cohort of up to about 1,000 samples. Now all of 60,000 combinations of genotype counts, for up to 3,000 samples, give exactly GATK 4.7.0.0's value.

### 中文

用 0.1.4 或更新版本做的 GVCF 可以继续用，联合 VCF 的基因型、`QUAL` 和过滤结果也不变。只有样本多的群体里少数位点的 `ExcessHet` 会变，见下面。

- **`GatherVcfs` 不再限制大小。** 以前输出解压后超过 64 MiB 就报错。现在逐条写出，内存约 11 MB。
- **BAM 和 CRAM 索引认 GATK 认的所有名字。** `HaplotypeCaller` 依次查找 `S.bai`、`S.csi`、`S.bam.bai`、`S.bam.csi`，CRAM 是 `S.crai`、`S.cram.crai`。以前只认带 `.bam`、`.cram` 的名字。输入是软链接时，也会到它指向的文件旁边找。
- **`GenotypeGVCFs` 更快：** 模拟数据、一个线程，用时少 20% 到 27%（[计时](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)）。`CombineGVCFs` 少约 4%。
- **修复：杂合子特别多的位点的 `ExcessHet`。** 大约 70 个样本以上时，高于约 110 的值可能和 GATK 不同，高于 160 的没有像 GATK 那样写成 160。其他字段不受影响；1,000 个样本以内，`ExcessHet > 54.69` 这类过滤的结果也不受影响。现在 60,000 种基因型计数组合（最多 3,000 个样本）的值都和 GATK 4.7.0.0 完全相同。

## 0.1.7

GVCFs and joint VCFs made with 0.1.6, 0.1.5 or 0.1.4 stay valid: with the default options the records are the same.

- **Faster, with the same records.** On simulated data and one thread, `HaplotypeCaller` takes about 45% to 55% less time from BAM and 50% to 85% less from CRAM, whose blocks were decoded several times before; where nearly every region has variants it is about 15%. `CombineGVCFs` takes 30% to 45% less with 48 to 540 samples, and its compressed output is about 2% to 8% larger, the size GATK's has. `GenotypeGVCFs` takes as long as before. `HaplotypeCaller` also needs about half the memory with one thread ([timings](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)).
- **Includes the fix described under 0.1.6**, which was not released on its own: `CombineGVCFs` wrote only the header to a compressed output with the index switched off.
- **GATK's options in `HaplotypeCaller`, `CombineGVCFs` and `GenotypeGVCFs`.** Values that were fixed in the code can now be changed with GATK's own option names, and the defaults stay GATK's: assembly regions (`--active-probability-threshold`, `--min-assembly-region-size`, `--assembly-region-padding` ...), base and mapping qualities (`-mbq`, `--base-quality-score-threshold`, `--mapping-quality-threshold-for-genotyping`), the assembler (`--kmer-size`, `--min-pruning`, `--min-dangling-branch-length` ...), the PairHMM (`--pcr-indel-model`, `--phred-scaled-global-read-mismapping-rate` ...), the reference model and GQ bands (`-GQB`, `--floor-blocks`), the Smith-Waterman scores and `--do-not-run-physical-phasing`. 64 runs with changed values gave the same records as GATK 4.7.0.0 ([every option](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ARGUMENTS.md)).
- **Intervals as in GATK.** `-L` takes `.bed`, `.interval_list` and `.list` files, and `-XL`, `-ip`, `-ixp` and `-isr INTERSECTION` work in all three commands.
- **GATK's command lines run unchanged.** Options that change nothing in GATK's output (`--java-options`, `--tmp-dir`, `--verbosity` and others) are taken, also by the VCF and BAM tools. Options that gatkrs does not have yet are taken at GATK's default value and stop with a clear error otherwise, instead of being ignored.
- `-OVM` writes the `.md5` of the output, and `--add-output-vcf-command-line false` leaves the command line out of the header.
- **More of GATK's options in the VCF tools**, each compared with GATK 4.7.0.0 on the same input:
  - `SelectVariants`: `-xl-sn`, `--allow-nonoverlapping-command-line-samples`, `--max-nocall-number`/`-fraction`, the four bounds on filtered genotypes, `--select-random-fraction` (the same sites as GATK), `-DA`, `-DGA`, `--preserve-alleles`, `--suppress-reference-path`, `--fail-on-unsorted-genotype`, `-ip`, `-ixp`, `-isr` and `-imr`.
  - `VariantFiltration`: `-L` and `-XL` with their padding, `--cluster-window-size` and `--cluster-size` (SnpCluster), `--sites-only-vcf-output`, and no filter at all.
  - `GatherVcfs`: `--CREATE_INDEX false` is needed only when a part or the output is a plain `.vcf`; `--REORDER_INPUT_BY_FIRST_VARIANT` and `--COMPRESSION_LEVEL` work.

### 中文

用 0.1.6、0.1.5 或 0.1.4 做的 GVCF 和联合 VCF 都可以继续用：默认参数下记录不变。

- **更快，记录不变：** 在模拟数据上用一个线程，`HaplotypeCaller` 从 BAM 读入时用时少约 45% 到 55%，从 CRAM 读入时少 50% 到 85%（以前会重复解码 CRAM 的数据块）；几乎每个区段都有变异的数据少约 15%。`CombineGVCFs` 合并 48 到 540 个样本时少 30% 到 45%，压缩后的输出大约 2% 到 8%，和 GATK 的文件差不多大。`GenotypeGVCFs` 用时不变。`HaplotypeCaller` 单线程的内存约为原来的一半（[计时](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)）。
- **包含下面 0.1.6 的修复**（0.1.6 没有单独发布）：关掉索引、输出压缩文件时，`CombineGVCFs` 只写出文件头。
- **`HaplotypeCaller`、`CombineGVCFs` 和 `GenotypeGVCFs` 使用 GATK 的参数：** 原来写死在代码里的值，现在可以用 GATK 原来的参数名修改，默认值和 GATK 一致。包括组装区段（`--active-probability-threshold`、`--min-assembly-region-size`、`--assembly-region-padding` 等）、碱基和比对质量（`-mbq`、`--base-quality-score-threshold`、`--mapping-quality-threshold-for-genotyping`）、组装（`--kmer-size`、`--min-pruning`、`--min-dangling-branch-length` 等）、PairHMM（`--pcr-indel-model`、`--phred-scaled-global-read-mismapping-rate` 等）、参考模型和 GQ 分段（`-GQB`、`--floor-blocks`）、Smith-Waterman 打分和 `--do-not-run-physical-phasing`。改动参数的 64 次运行，记录和 GATK 4.7.0.0 完全相同（[全部参数](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ARGUMENTS.md)）。
- **区间用法和 GATK 一样：** `-L` 可以接 `.bed`、`.interval_list` 和 `.list` 文件，三个命令都支持 `-XL`、`-ip`、`-ixp` 和 `-isr INTERSECTION`。
- **GATK 的命令行可以直接用：** 不影响 GATK 结果的参数（`--java-options`、`--tmp-dir`、`--verbosity` 等）会被接受，VCF 和 BAM 工具也一样。gatkrs 还没有的参数，写成 GATK 的默认值可以运行，写成其他值会明确报错，不会被悄悄忽略。
- `-OVM` 会写出输出文件的 `.md5`，`--add-output-vcf-command-line false` 不在文件头里写命令行。
- **VCF 工具支持更多 GATK 参数**，每个都在同样的输入上和 GATK 4.7.0.0 对比过：
  - `SelectVariants`：`-xl-sn`、`--allow-nonoverlapping-command-line-samples`、`--max-nocall-number`/`-fraction`、四个按过滤基因型数目筛选的参数、`--select-random-fraction`（抽到的位点和 GATK 相同）、`-DA`、`-DGA`、`--preserve-alleles`、`--suppress-reference-path`、`--fail-on-unsorted-genotype`、`-ip`、`-ixp`、`-isr` 和 `-imr`。
  - `VariantFiltration`：`-L`、`-XL` 及其扩展、`--cluster-window-size` 和 `--cluster-size`（SnpCluster）、`--sites-only-vcf-output`，也可以不写任何过滤条件。
  - `GatherVcfs`：只有某一部分或输出是未压缩的 `.vcf` 时才需要 `--CREATE_INDEX false`；支持 `--REORDER_INPUT_BY_FIRST_VARIANT` 和 `--COMPRESSION_LEVEL`。

## 0.1.6

GVCFs and joint VCFs made with 0.1.5 or 0.1.4 stay valid.

- **Fixed: `CombineGVCFs` with a compressed output and the index switched off.** With `-O x.g.vcf.gz` and `--create-output-variant-index false` (or `-OVI false`), 0.1.5 wrote only the header and ended without an error. The records are now all there. Runs with the index on, the default, and runs to an uncompressed `.g.vcf` were not affected, nor were the other commands.

### 中文

用 0.1.5 或 0.1.4 做的 GVCF 和联合 VCF 都可以继续用。

- **修复：`CombineGVCFs` 输出压缩文件又关掉索引时为空。** 用 `-O x.g.vcf.gz` 加 `--create-output-variant-index false`（或 `-OVI false`）时，0.1.5 只写出文件头，也不报错。现在记录都会写出。默认打开索引，或输出未压缩的 `.g.vcf`，都不受影响，其他命令也不受影响。

## 0.1.5

GVCFs that 0.1.4 made from diploid samples stay valid, and so do the joint VCFs made from them with `CombineGVCFs` and `GenotypeGVCFs`.

- **New: `MarkDuplicates`.** Marks duplicates in a BAM or CRAM with the same records and metrics as GATK 4.7.0.0, in little memory ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/MARK-DUPLICATES.md)).
- **Filtering joint VCFs of any size.** `SelectVariants` and `VariantFiltration` take what `GenotypeGVCFs` writes: files over 64 MiB, any number of samples and alternate alleles, any ploidy ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/JOINT-VCF-FILTERING.md)).
- **Combined filters.** `--filter-expression 'QD < 2.0 || FS > 60.0'` works, with `&&`, `||`, `!`, parentheses and any INFO field.
- **Faster `HaplotypeCaller`.** On simulated data with one thread, 1.3 times as fast on ordinary 60x and 200x samples, and 2 to 6 times on sparse data and on reads that are hard to align. The records are the same.
- **`CombineGVCFs` and `GenotypeGVCFs` match GATK on more unusual input:** haploid no-calls, GVCFs genotyped without `CombineGVCFs`, and headers that differ between the inputs. Files that are not valid GVCFs of the reference are refused with a clear message ([what still differs](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ALGORITHMS.zh-CN.md#已知还不一样的地方), in Chinese).

### 中文

用 0.1.4 做的二倍体 GVCF，以及用 `CombineGVCFs` 和 `GenotypeGVCFs` 从它们得到的联合 VCF，都可以继续用。

- **新增 `MarkDuplicates`：** 标记 BAM 或 CRAM 里的重复 reads，记录和统计结果与 GATK 4.7.0.0 相同，占用内存很少（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/MARK-DUPLICATES.zh-CN.md)）。
- **能过滤任意大小的联合 VCF：** `SelectVariants` 和 `VariantFiltration` 可以直接处理 `GenotypeGVCFs` 的输出，不再受 64 MiB 限制，样本数、ALT 数和倍性也不限（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/JOINT-VCF-FILTERING.zh-CN.md)）。
- **过滤条件可以组合：** 支持 `--filter-expression 'QD < 2.0 || FS > 60.0'` 这样的写法，可用 `&&`、`||`、`!`、括号和任意 INFO 字段。
- **`HaplotypeCaller` 更快：** 模拟数据、单线程下，普通的 60x 和 200x 样本约为原来的 1.3 倍，稀疏的数据和难比对的 reads 约为 2 到 6 倍。结果不变。
- **`CombineGVCFs` 和 `GenotypeGVCFs` 在更多少见输入上和 GATK 一致：** 单倍体的缺失基因型、不经合并直接分型的 GVCF、文件头写法不同的输入。不合规范的 GVCF 会报错并说明原因（[还不一样的地方](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ALGORITHMS.zh-CN.md#已知还不一样的地方)）。
