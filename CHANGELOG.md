# Changes

The section of a version goes to the top of its [Release](https://github.com/yukaiquan/gatk-rs/releases) page.

## 0.1.10

GVCFs and joint VCFs made with 0.1.9 and the default options stay as they are. Only joint VCFs with all sites, made from several GVCFs at once with `-L` inside a contig, have other lines beside the ends of the interval now.

This version is about the four commands from the reads to the joint VCF: `HaplotypeCaller`, `CombineGVCFs`, `GenotypeGVCFs` and `MarkDuplicates`. They have more of GATK's options, and were compared with GATK 4.7.0.0 on 32 public rice samples: 31.5 million reads in `MarkDuplicates`, 2.6 million GVCF records and 8.9 million lines of combined GVCFs and joint VCFs, 0 of them different.

New, each compared with GATK on the rice samples (3.4 million lines, 0 different):

- **Read filters in `HaplotypeCaller`.** `-DF NotDuplicateReadFilter` keeps reads marked as duplicates, as GBS, RAD and amplicon data need it. `-RF`, `-XRF` and `--disable-tool-default-read-filters` work too, with about 30 of GATK's filters and their options ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#read-filters)).
- **Several files of one sample.** `MarkDuplicates` takes `-I` more than once, for a sample on several lanes, and `CombineGVCFs` and `GenotypeGVCFs` take a sample whose GVCF is split by chromosome.
- **`--alleles`** calls given alleles in every sample, such as the markers of a panel, and **`--dbsnp`** writes the IDs of known variants, in `GenotypeGVCFs` too.
- **Output of the joint steps:** `--break-bands-at-multiples-of`, `--convert-to-base-pair-resolution`, `--variant-output-filtering`, `--only-output-calls-starting-in-intervals`, `--sites-only-vcf-output` and `-imr`. `HaplotypeCaller` has `--output-mode`.

Not in this version: several samples in one `HaplotypeCaller` run, `--bam-output`, and annotations beside the standard ones (`-A`, `-AX`, `AS_StandardAnnotation`). They still stop with an error.

Corrected on the way, all rare:

- **`-ip` with several `-L`.** Each `-L` is padded before the intervals are joined or intersected, as in GATK. Only `-isr INTERSECTION` together with `-ip` gave other intervals.
- **`MarkDuplicates`, a read with one tag twice.** The format forbids it. GATK loses some of the tags behind it then, and gatkrs does the same now.
- **`CombineGVCFs`** no longer declares `MIN_DP` in the header when no input does.

The four commands were also checked once more for what earlier comparisons could not show: the code that none of them had reached was listed, and each part either run on data made for it or read beside GATK's. With the default options no difference was found. What was found takes other options or unusual input:

- **`HaplotypeCaller` with changed options.** About 40 options were combined at random, and four differences from GATK corrected. They are the phasing (`PGT`, `PID`, `PS` and the order of `GT`) where `--max-alternate-alleles` or `--max-genotype-count` leaves one of several deletions that start together; sites that lose all alternate alleles to these options, which GATK writes as reference; `--reference-model-deletion-quality`, which also counts in finding active regions; and the entry of `<NON_REF>` in `MLEAC` and `MLEAF`, which was always 0 (seen with `--heterozygosity 0.00001` only). Afterwards 400 random runs with a million records have no difference.
- **`--max-genotype-count` has to leave room for an alternate allele**, so it must be at least the ploidy + 1. A smaller value is an error at the start; GATK stops at the first variant, or calls none with `-ERC GVCF`.
- **`GenotypeGVCFs -all-sites` with several files and `-L` inside a contig** wrote positions next to the ends of an interval otherwise than GATK does after `CombineGVCFs` with the same `-L`: some more at the end, and with another depth where a deletion reaches in from before the interval. Whole contigs were not affected, nor were runs without `-all-sites`. `MLEAF` of a site whose samples are all left without a genotype is now `NaN`, as in GATK.
- **`MarkDuplicates` stops when a pair over two contigs is in the file twice**, as after merging a file with itself. GATK stops there too; gatkrs went on and wrote a file.
- **Damaged or old indexes.** A `.bai` or `.csi` that points where its file can't have reads is an error, and an index older than its BAM or CRAM gives a warning. A `.bai` has no checksum, so that some damage still goes unnoticed, in GATK too. In 1,700 runs with an input damaged on purpose, a full disk, too little memory or a stop in the middle, only such an index and changed bases in the reference, which no program can notice, led to a wrong output.

A whole real plant sample, called after the cut of long regions was corrected (see 0.1.9), has GATK's records on every chromosome, with 35.6 million variants among them. What this last list has was compared with GATK 4.7.0.0 on simulated data.

### 中文

用 0.1.9 和默认参数做的 GVCF、联合 VCF 都不变。只有一种情况例外：直接读多个 GVCF、写出全部位点（`-all-sites`）、`-L` 又只取染色体的一部分，这时区间两端附近的行会和以前不同。

这一版专注于从 reads 到联合 VCF 的四个命令：`HaplotypeCaller`、`CombineGVCFs`、`GenotypeGVCFs` 和 `MarkDuplicates`。它们补上了更多 GATK 参数，并用 32 个公开水稻样本和 GATK 4.7.0.0 比对：`MarkDuplicates` 3,145 万条 read，GVCF 260 万条记录，合并的 GVCF 和联合 VCF 共 890 万行，没有一处不同。

新功能，每一项都用这些水稻样本和 GATK 比过（共 340 万行，0 处不同）：

- **`HaplotypeCaller` 可以开关 read 过滤。** `-DF NotDuplicateReadFilter` 会保留标记为重复的 read，GBS、RAD 和扩增子数据需要这样做。`-RF`、`-XRF` 和 `--disable-tool-default-read-filters` 也能用，支持 GATK 的约 30 种过滤和各自的参数（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#read-filters)，英文）。
- **一个样本可以有几个文件。** `MarkDuplicates` 的 `-I` 可以写多次，适合分几个 lane 测的样本；`CombineGVCFs` 和 `GenotypeGVCFs` 可以直接读按染色体分开的同一个样本的 GVCF。
- **`--alleles`** 在每个样本里都对给定的等位基因分型，例如一套标记；**`--dbsnp`** 写出已知变异的 ID，`GenotypeGVCFs` 也可以用。
- **合并和联合分型的输出：** `--break-bands-at-multiples-of`、`--convert-to-base-pair-resolution`、`--variant-output-filtering`、`--only-output-calls-starting-in-intervals`、`--sites-only-vcf-output` 和 `-imr`。`HaplotypeCaller` 有了 `--output-mode`。

这一版没有做的：`HaplotypeCaller` 一次跑多个样本、`--bam-output`，以及标准注释以外的注释（`-A`、`-AX`、`AS_StandardAnnotation`）。遇到它们仍然会报错退出。

顺带改正的地方，都很少见：

- **`-ip` 和多个 `-L` 一起用。** 现在和 GATK 一样，先把每个 `-L` 各自向两边延长，再合并或取交集。只有 `-isr INTERSECTION` 和 `-ip` 同时用时，以前的区间会不同。
- **`MarkDuplicates` 遇到同一个标签出现两次的 read。** 格式不允许这样写。GATK 这时会丢掉它后面的一部分标签，现在 gatkrs 也一样。
- **`CombineGVCFs`** 在所有输入的头部都没有声明 `MIN_DP` 时，不再自己补上这一行。

这四个命令又单独查了一遍，专门找以前的比对看不到的问题：先列出以前从没走到的代码，再逐个造数据走到，或对照 GATK 的源码确认。默认参数下没有发现不同。下面这些要改了参数或者输入特别才会碰到：

- **`HaplotypeCaller` 改了参数时。** 随机组合约 40 个参数，改正了 4 处和 GATK 不同的地方：`--max-alternate-alleles` 或 `--max-genotype-count` 使同一起点的几个缺失只留下一个时的定相（`PGT`、`PID`、`PS` 和 `GT` 的先后）；因为这两个参数失去全部 ALT 的位点，GATK 按参考位点写出；`--reference-model-deletion-quality` 在找活跃区域时也要用到；`MLEAC` 和 `MLEAF` 里 `<NON_REF>` 那一项以前总是写 0（只在 `--heterozygosity 0.00001` 时见过不同）。改正后随机运行 400 次、约 100 万条记录，没有不同。
- **`--max-genotype-count` 至少要是倍性加 1**，否则一个 ALT 都放不下。太小时开始就报错；GATK 是在第一个变异处停下，用 `-ERC GVCF` 时则一个变异都不写。
- **`GenotypeGVCFs -all-sites` 直接读多个文件，`-L` 又只取染色体的一部分时**，区间两端附近的位点以前和 GATK 用同样的 `-L` 先合并再分型的结果不同：末尾会多写几个位点；有缺失从区间外伸进来时，深度也不同。整条染色体不受影响，不用 `-all-sites` 也不受影响。所有样本都没有基因型的位点，`MLEAF` 现在和 GATK 一样写 `NaN`。
- **一对 read 在两条染色体上、又在文件里出现两次时，`MarkDuplicates` 会停下**，例如把同一个文件合并了两次。GATK 也会停下，以前 gatkrs 会继续并写出文件。
- **损坏或过旧的索引。** `.bai` 或 `.csi` 指向文件里不可能有 read 的地方时会报错；索引比 BAM 或 CRAM 旧时会警告。`.bai` 没有校验码，所以有些损坏仍然看不出来，GATK 也一样。故意损坏输入、写满磁盘、限制内存或中途停掉，共 1,700 次运行，只有这样的索引，以及参考序列的碱基被改掉（哪个程序都看不出来），才会写出错误的结果。

一个真实植物样本的全基因组，在改正了长区域的切口（见 0.1.9）以后重跑，每条染色体的记录都和 GATK 相同，其中变异 3,560 万个。后面这一组各项是用模拟数据和 GATK 4.7.0.0 比对的。

## 0.1.9

GVCFs and joint VCFs made with 0.1.8 can be used further. In `HaplotypeCaller` a few rare differences from GATK are corrected (at the end of the list); only where every record has to be GATK's is it worth making a GVCF again. This version stops more often where input is incomplete, tells how far it is, and uses its threads in two cases where they stood idle.

- **Cut-off files are refused.** A BAM, CRAM or `.vcf.gz` whose end is missing, because the run or the copy that made it was stopped, is now an error in every command that reads it whole. Before, `CombineGVCFs` and `GenotypeGVCFs` could take such a GVCF without a word, depending on where the cut fell, and the joint VCF lacked the sample's sites from there on. To look for such files among those you have: `samtools quickcheck -v *.bam *.cram`, and for GVCFs run the joint step again.
- **An output has its name only once it is complete.** Until then it ends in `.partial`. A run that is killed leaves no file that looks like a result, and the next run replaces what it left.
- **An output that is also an input is refused** by `HaplotypeCaller`, `CombineGVCFs`, `GenotypeGVCFs` and `MarkDuplicates`. It destroyed the input before.
- **All threads work on one very deep region.** Where thousands of reads pile up, one thread used to do that region alone while the others waited. On simulated data with such a pile, four threads take 8.6 seconds instead of 25.4, GATK 51 ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#deep-regions-and-small-intervals)).
- **Many small intervals or contigs are faster.** The reads near several of them are decoded once, and the threads go on to the next one without waiting. From BAM, 1,000 intervals of 200 bases take 0.6 seconds instead of 4.1 with one thread, and 0.25 with four; from CRAM, 250 contigs of 4,000 bases take 1.5 seconds instead of 6.0, and 0.5 with four. Whole chromosomes take as long as before. A VCF (`-ERC NONE`) gains from the decoding only.
- **Progress.** `HaplotypeCaller`, `CombineGVCFs` and `GenotypeGVCFs` tell on standard error every 10 seconds how far they are, and a longer `HaplotypeCaller` run ends with the regions that took longest. `--seconds-between-progress-updates` changes the interval, as in GATK; `--QUIET` or `--verbosity ERROR` turns it off.
- **`VariantsToTable` writes tables of any size**, record by record, in about 6 MB of memory. It stopped at 64 MiB before, unless told otherwise. It is also about 7 times as fast: the genotypes of 500 simulated samples at 16,000 sites take 0.9 seconds instead of 6.5.
- **Errors name the file they are about**, also in the middle of a run, and say when a directory does not exist. `-L` on a GVCF without an index gives a warning, because the whole file is read then.
- **An option with one value must be given once** in `HaplotypeCaller`, `CombineGVCFs` and `GenotypeGVCFs`, on the command line and in an `--arguments_file` together, as in GATK. Before, the last one counted. A command line that gives `-O` twice, for example, now stops.
- **Several files of one sample.** `HaplotypeCaller -I lane1.bam -I lane2.cram`, or a `.list` file, calls one sample from several BAM and CRAM files without merging them first. About 140 random runs gave GATK 4.7.0.0's records ([how](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#several-files-of-one-sample)).
- **`SelectVariants -select`** keeps sites by an expression, as in `-select "QD > 10.0 && vc.isSNP()"` or `-select "vc.getGenotype('S1').isHet()"`, with `--invertSelect`, `--select-genotype-expressions` and `--apply-jexl-filters-first`. Filters in `VariantFiltration` can compare with texts too and ask the site, as in `TYPE == 'SNP'`. Over 500 random runs of the two commands gave GATK 4.7.0.0's output ([what is there](https://github.com/yukaiquan/gatk-rs/blob/main/docs/JOINT-VCF-FILTERING.md#filter-expressions)).
- **Fixed: where a long active region is cut.** Active stretches over 300 bases are cut at the quietest place. Where several places are equally quiet, which takes evenly spaced variants or the like, the last bit of a number decides, and that bit was not always GATK's. The cut then fell elsewhere, and DP, QUAL, PL and phasing of a few records beside it could differ. 20,000 random activity profiles are now cut where GATK 4.7.0.0 cuts them; before, 336 were not. All earlier versions are affected, but very rarely: a whole real plant sample had two such places, of about 100 bases each, among 524 million records, with the same genotypes. Both are now GATK's.
- **Fixed: `ExcessHet` in a joint VCF** at a few sites with two or more ALT alleles, where a sample's two best genotypes have the same PL (GQ 0). One program could write 0.0405 and the other 0.0000. Genotypes, QUAL and all other fields were GATK's.
- **Fixed: records that stand twice in the input.** Where a BAM holds the very same record twice, as after merging a file with itself, GATK counts it once in DP if its mapping quality is below 20 or its mate lies on another contig. gatkrs counted it twice.
- **Fixed: files of one sample that have reads in common.** Where the same read is in two `-I` files, as after aligning or recalibrating it twice, the order of the copies was not GATK's. Where more reads start at one place than `--max-reads-per-alignment-start`, other ones stayed, and DP, QUAL and PL could differ. Files with different reads, such as lanes, were never affected. 212 random sets of 2 to 8 BAMs and 44 that mix BAM and CRAM have GATK's records.
- **Fixed: mates in a CRAM.** A CRAM can leave out TLEN, which the reader then works out. Where both reads of a pair start at one position, its sign was not always GATK's in the BAM that `MarkDuplicates` writes, and a "mate reverse" flag that is wrong in the input stayed. In `HaplotypeCaller` from CRAM, soft-clipped bases of such reads could be used or left out otherwise than in GATK, and a few records beside them differed: about 10 of 8,000 in two of eight data sets where at least a tenth of all pairs were made to start at one position. In ordinary data such pairs are much rarer. Duplicates and metrics were GATK's.
- **Fixed: unusual GVCFs.** `CombineGVCFs` and `GenotypeGVCFs` give GATK's records also where a sample has two records at one position, which `HaplotypeCaller` never writes, and where GATK before 3.5 wrote `<*:DEL>` for `*`. With `-all-sites`, a site without any reads could have AD where GATK writes none. Over 2,000 random runs have no difference.
- **Fixed: the last digits on ARM.** The ARM downloads for Linux and macOS took logarithms and powers from the operating system, whose last bit is not always that of GATK's. With `-all-sites`, sites without a variant could get another `QUAL`: 2,215 of 75,000 records of 12 random data sets made for this. They now compute them as on an Intel processor, and none differs. The x86-64 downloads were not affected.
- **Fixed: reads still longer than 4,096 bases after clipping**, which takes an insertion of thousands of bases, get the repeat correction of `--pcr-indel-model` too. It was left out for them without a word; the records of six small data sets with long reads are the same with and without it, and GATK's.
- **Every formula and every tie checked against GATK's own code.** The cut above came down to one bit, so all places of the kind were gone through, from BAM to joint VCF: about 11 million values of the formulas behind PL, GQ, QUAL and the annotations, and 900,000 read likelihoods are GATK's bit for bit. Three more spots were made the same that have never changed a record here: the last bit of SOR before it is rounded, the order in which the likelihoods of clipped reads are added, and the order of equal paths in the assembly.
- **Fixed: `HaplotypeCaller` without `-ERC GVCF` could stop** with "reads were called before they were downsampled" when `-L` intervals lay close together and many reads began at one place. In the same mode, the QD of a few sites, those of 35 or more, could differ from GATK's.
- **Fixed: `GenotypeGVCFs -all-sites` with several `-V`** wrote some sites inside a long deletion otherwise than GATK does after `CombineGVCFs`.
- **Fixed: the header of `-ERC BP_RESOLUTION`** had the lines for reference blocks, which GATK writes for `-ERC GVCF` only.

Besides, two pieces of a real plant sample were varied at random (other SNPs and indels, repeats, depth, errors, a second haplotype; `scripts/general/remix_reads.py`): over 2 million records of more than 600 sets have no difference from GATK 4.7.0.0, nor have the active regions, haplotypes and read likelihoods they come from. The same sets show the wrong cut of 0.1.8.

For the other changes, simulated data only: about 70 random runs of `HaplotypeCaller` against GATK 4.6.2.0 and 330 against 0.1.8 (intervals, BAM and CRAM, GVCF and VCF, 1 to 7 threads, deep places), 1.8 million GVCF records of four samples against GATK 4.6.2.0, and the release check against GATK 4.7.0.0 have no difference.

### 中文

用 0.1.8 做的 GVCF 和联合 VCF 都可以继续用。`HaplotypeCaller` 改正了几处很少见的、和 GATK 不一样的地方（见列表末尾），只有要求每条记录都和 GATK 相同时才值得重跑。这一版遇到不完整的输入会停下来，会显示进度，并且在两种原来用不上多线程的情况下也能用上。

- **不完整的文件会被拒绝。** BAM、CRAM 或 `.vcf.gz` 如果因为生成或拷贝中途被停掉而缺了结尾，凡是要读完整个文件的命令现在都会报错。以前看断在哪里，`CombineGVCFs` 和 `GenotypeGVCFs` 有时会照常读完，不给任何提示，联合 VCF 里这个样本从断点往后就没有位点。想检查手头的文件：BAM 和 CRAM 用 `samtools quickcheck -v *.bam *.cram`，GVCF 重新跑一遍联合分型即可。
- **输出写完才有正式的文件名。** 写完之前以 `.partial` 结尾。运行被强行停掉，不会留下看起来像结果的文件；重新运行会覆盖没写完的文件。
- **输出和输入是同一个文件时会报错**，包括 `HaplotypeCaller`、`CombineGVCFs`、`GenotypeGVCFs` 和 `MarkDuplicates`。以前会把输入毁掉。
- **特别深的区段所有线程一起算。** 几千条 read 堆在一处时，以前只有一个线程在算，其他线程都在等。在带这种堆叠的模拟数据上，四个线程从 25.4 秒降到 8.6 秒，GATK 是 51 秒（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#deep-regions-and-small-intervals)，英文）。
- **小区间或小 contig 很多时更快。** 相邻区间的 read 只解码一次，线程也不用等前一个区间写完。BAM 输入、1,000 个 200 bp 的区间，一个线程从 4.1 秒降到 0.6 秒，四个线程 0.25 秒；CRAM 输入、250 个 4,000 bp 的 contig，一个线程从 6.0 秒降到 1.5 秒，四个线程 0.5 秒。整条染色体的用时不变。输出 VCF（`-ERC NONE`）时只省下重复解码的时间。
- **显示进度。** `HaplotypeCaller`、`CombineGVCFs` 和 `GenotypeGVCFs` 每 10 秒在标准错误里报一次进度；`HaplotypeCaller` 跑得久时，结束时会列出最慢的区段。用 `--seconds-between-progress-updates` 改间隔，和 GATK 一样；加 `--QUIET` 或 `--verbosity ERROR` 就不显示。
- **`VariantsToTable` 不再限制大小**，逐条写出，内存约 6 MB。以前默认超过 64 MiB 就报错。速度也快了约 7 倍：500 个模拟样本、16,000 个位点的基因型，从 6.5 秒降到 0.9 秒。
- **报错会写出是哪个文件**，运行到一半出错也一样；输出目录不存在时会直接说明。GVCF 没有索引又用了 `-L` 时会有警告，因为这时要读完整个文件。
- **只能取一个值的参数只能写一次。** `HaplotypeCaller`、`CombineGVCFs` 和 `GenotypeGVCFs` 的命令行和 `--arguments_file` 合在一起算，和 GATK 一样。以前以最后一个为准。比如 `-O` 写了两次，现在会报错。
- **一个样本可以有多个文件。** `HaplotypeCaller -I lane1.bam -I lane2.cram`，或者给一个 `.list` 文件，就能直接用一个样本的多个 BAM 和 CRAM，不用先合并。约 140 次随机运行的记录和 GATK 4.7.0.0 相同（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#several-files-of-one-sample)，英文）。
- **`SelectVariants -select`** 可以用表达式挑位点，例如 `-select "QD > 10.0 && vc.isSNP()"`、`-select "vc.getGenotype('S1').isHet()"`，也支持 `--invertSelect`、`--select-genotype-expressions` 和 `--apply-jexl-filters-first`。`VariantFiltration` 的条件也能和文字比较、对位点提问，例如 `TYPE == 'SNP'`。两个命令共 500 多次随机运行，输出和 GATK 4.7.0.0 相同（[能写什么](https://github.com/yukaiquan/gatk-rs/blob/main/docs/JOINT-VCF-FILTERING.zh-CN.md#过滤条件)）。
- **修复：长的活跃区域切在哪里。** 连续活跃超过 300 bp 时，要在最平静的地方切开。有几个地方一样平静时（例如变异间隔很均匀），由一个数的最后一位决定，而这一位以前和 GATK 不总是相同。这时会切在别处，切口旁边少数记录的 DP、QUAL、PL 和定相可能不同。现在 20,000 条随机的活跃度曲线都和 GATK 4.7.0.0 切在同一处，以前有 336 条不同。以前的版本都有这个问题，但非常少见：一个真实植物样本全基因组 5.24 亿条记录里有两处，每处约 100 bp，基因型没有变；现在这两处也和 GATK 相同。
- **修复：联合 VCF 的 `ExcessHet`**，只涉及有两个以上 ALT、并且有样本前两种基因型 PL 相同（GQ 0）的少数位点，例如一个写 0.0405，另一个写 0.0000。基因型、QUAL 和其他字段一直和 GATK 相同。
- **修复：输入里完全重复的记录。** BAM 里同一条记录出现两次时（例如把同一个文件合并了两次），如果它的比对质量低于 20，或者配对的 read 在别的 contig 上，GATK 在 DP 里只算一次，以前 gatkrs 算两次。
- **修复：一个样本的几个文件里有相同的 read。** 同一条 read 出现在两个 `-I` 文件里时（例如比对或重校正了两次），两份的先后以前和 GATK 不同。某个位置开始的 read 超过 `--max-reads-per-alignment-start` 时，留下的就不是同一批，DP、QUAL 和 PL 可能不同。各文件的 read 互不相同时（例如不同的 lane）一直没有影响。2 到 8 个 BAM 的 212 组随机数据，以及 BAM 和 CRAM 混用的 44 组，记录都和 GATK 相同。
- **修复：CRAM 里的配对信息。** CRAM 可以不存 TLEN，读的时候再算。一对 read 起点相同时，`MarkDuplicates` 写出的 BAM 里 TLEN 的正负号以前和 GATK 不总是相同；输入里标错的“配对 read 反向”标志也没有改正。`HaplotypeCaller` 从 CRAM 读取时，这样的 read 的软剪切碱基用不用，也可能和 GATK 不同，使旁边的少数记录不一样：特意让至少十分之一的 read 对起点相同，8 组数据里有 2 组各有约 10 条（共约 8,000 条）不同。平常的数据里这样的 read 对少得多。重复的判断和统计一直和 GATK 相同。
- **修复：少见的 GVCF。** 一个样本在同一位置有两条记录（`HaplotypeCaller` 不会这样写），或者 3.5 以前的 GATK 把 `*` 写成 `<*:DEL>`，这时 `CombineGVCFs` 和 `GenotypeGVCFs` 的记录现在也和 GATK 相同。用 `-all-sites` 时，完全没有 read 的位点以前可能多写一个 AD。2,000 多次随机运行没有不同。
- **修复：ARM 版的最后一位。** Linux 和 macOS 的 ARM 版以前用操作系统自带的对数和幂函数，最后一位和 GATK 的不总是相同。用 `-all-sites` 时，没有变异的位点可能写出不同的 `QUAL`：专门造的 12 组随机数据里，75,000 条记录有 2,215 条不同。现在和 Intel 处理器上算出来的一样，0 条不同。x86-64 的版本不受影响。
- **修复：剪切后仍超过 4,096 bp 的 read**（要有几千 bp 的插入才会这样）现在也做 `--pcr-indel-model` 的重复序列校正。以前会跳过这一步，也没有提示；6 组含长 read 的小数据，做不做这一步记录都一样，也都和 GATK 相同。
- **每个公式、每处并列都和 GATK 自己的代码核对过。** 上面那处切口的差别只差在一个二进制位上，所以从 BAM 到联合 VCF 把同类的地方全部查了一遍：PL、GQ、QUAL 和各个注释背后的公式，约 1,100 万个数值，加上 90 万个 read 似然值，和 GATK 逐位相同。另有三处也改成了和 GATK 一样，它们在测试里从没改变过任何记录：SOR 取整前的最后一位、剪切后的 read 似然值的相加顺序、组装里并列路径的先后。
- **修复：`HaplotypeCaller` 不写 `-ERC GVCF` 时可能报错退出**，提示 “reads were called before they were downsampled”。条件是几个 `-L` 区间离得很近，又有很多 read 从同一个位置开始。同样的用法下，少数 QD 在 35 以上的位点，QD 可能和 GATK 不同。
- **修复：`GenotypeGVCFs -all-sites` 用几个 `-V` 直接读多个 GVCF 时**，长缺失里的个别位点和 GATK 先合并再分型的写法不同。
- **修复：`-ERC BP_RESOLUTION` 的文件头** 多了参考块的几行，GATK 只在 `-ERC GVCF` 时才写。

另外，把一个真实植物样本的两小段 reads 随机改造（换 SNP 和插入缺失、重复序列、深度、错误、加第二条单倍型，脚本是 `scripts/general/remix_reads.py`），600 多组、200 多万条记录和 GATK 4.7.0.0 没有不同，中间的活跃区域、单倍型和 read 似然值也都相同。同样的数据能查出 0.1.8 切错的地方。

其余改动只用模拟数据比过：`HaplotypeCaller` 随机运行，和 GATK 4.6.2.0 比了约 70 次，和 0.1.8 比了约 330 次（各种区间、BAM 和 CRAM、GVCF 和 VCF、1 到 7 个线程、特别深的位置）；四个样本的 180 万条 GVCF 记录和 GATK 4.6.2.0 比过；发布检查和 GATK 4.7.0.0 比过。都没有不同。

## 0.1.8

GVCFs made with 0.1.4 or later stay valid, and so do the genotypes, `QUAL` and filters of joint VCFs. Only `ExcessHet` changes, at a few sites of large cohorts (below). GVCFs of GATK 4.6.2.0 and of gatkrs 0.1.2, 0.1.4, 0.1.5 and 0.1.7, also mixed in one cohort, were read by this version and by GATK 4.7.0.0, with the same records in the merged GVCF and the joint VCF.

- **`GenotypeGVCFs --include-non-variant-sites` (`-all-sites`)** writes the sites without a variant too, as π and dxy need them, from one GVCF or several. About 950,000 records of random runs are GATK 4.7.0.0's ([how](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#genotypegvcfs)).
- **`HaplotypeCaller` writes a VCF directly** with `-ERC NONE`, or without `-ERC`, which is GATK's default. Before, it stopped with an error then. For `CombineGVCFs` and `GenotypeGVCFs`, go on using `-ERC GVCF`; a warning tells when a file named `.g.vcf` is written without it. About 270 runs on simulated samples gave GATK's records, also where many reads start at one place and GATK picks among them at random.
- **`--arguments_file`** in every command: options from a file, read as GATK reads it ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ARGUMENTS.md)).
- **More threads are of use.** Work that only one thread did is now shared. `HaplotypeCaller` had 11% of it, so that more than about nine threads gained nothing; 2% are left. `CombineGVCFs` of 144 simulated samples takes 1.1 seconds instead of 1.5 with four threads. The output is the same byte for byte, and one thread is as fast as before. Only four cores were available for timing ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#more-than-four-threads)).
- **`GatherVcfs` joins files of any size.** It stopped with an error when the output passed 64 MiB uncompressed. It now writes record by record and needs about 11 MB of memory.
- **BAM and CRAM indexes under all of GATK's names.** `HaplotypeCaller` finds the index of `S.bam` as `S.bai`, `S.csi`, `S.bam.bai` or `S.bam.csi`, in this order, and that of `S.cram` as `S.crai` or `S.cram.crai`. Before, it knew only the names with `.bam` and `.cram` in them. For a symbolic link it also looks beside the file the link leads to.
- **`GenotypeGVCFs` takes several GVCFs and does without `CombineGVCFs`:** `gatkrs GenotypeGVCFs -R ref.fa -V gvcfs.list -O cohort.vcf.gz`, or a `-V` for each. The records are those of the two commands one after the other, compared with GATK 4.7.0.0 too, and the merged GVCF, by far the largest file of the pipeline, is not written. On simulated data the joint step of 540 samples takes 1.2 seconds instead of 3.0 with one thread and 0.4 instead of 1.6 with four, that of 120 samples 0.8 instead of 2.6 and 0.3 instead of 1.0 ([how](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#several-gvcfs-at-once)). This is an addition: GATK takes one file here, and commands with one file work as before.
- **`HaplotypeCaller` is faster:** 6% to 20% less time from CRAM on simulated data and one thread, with the same records. Its compressed GVCFs are about 6% larger, still smaller than GATK's.
- **`GenotypeGVCFs` of one merged file is faster:** 20% to 27% less time on simulated data and one thread ([timings](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)). `CombineGVCFs` takes about 4% less.
- **Fixed: a list of GVCFs had to be named `.list` or `.args`.** `CombineGVCFs -V gvcfs.txt` read the list itself as a GVCF and stopped with "malformed header line" ([#48](https://github.com/yukaiquan/gatk-rs/issues/48)). In `CombineGVCFs` and `GenotypeGVCFs`, a text file with one path per line now works under any name, and the error for a file that is no GVCF says what is expected. GATK itself takes only the two names.
- **Fixed: `HaplotypeCaller` could hang on a damaged CRAM.** In 0.1.7, with three or more threads, a read that reaches past the end of its contig stopped one thread and left the others waiting for it, without a message. It is now an error that names the read, and any other failure of a thread ends the run too.
- **Fixed: `ExcessHet` at sites with very many heterozygotes.** From about 70 samples on, a value above about 110 could differ from GATK's, and one above 160 was not cut to 160 as GATK does. No other field was affected, nor is a filter such as `ExcessHet > 54.69` in a cohort of up to about 1,000 samples. Now all of 60,000 combinations of genotype counts, for up to 3,000 samples, give exactly GATK 4.7.0.0's value.

### 中文

用 0.1.4 或更新版本做的 GVCF 可以继续用，联合 VCF 的基因型、`QUAL` 和过滤结果也不变。只有样本多的群体里少数位点的 `ExcessHet` 会变，见下面。GATK 4.6.2.0 和 gatkrs 0.1.2、0.1.4、0.1.5、0.1.7 做的 GVCF，包括混在一个群体里的，都用这一版和 GATK 4.7.0.0 各读了一遍，合并后的 GVCF 和联合 VCF 记录相同。

- **`GenotypeGVCFs --include-non-variant-sites`（`-all-sites`）** 把没有变异的位点也写出来，算 π 和 dxy 要用。输入一个或多个 GVCF 都可以。随机测试的约 95 万条记录和 GATK 4.7.0.0 相同（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#genotypegvcfs)，英文）。
- **`HaplotypeCaller` 可以直接输出 VCF：** 用 `-ERC NONE`，或者不写 `-ERC`，这也是 GATK 的默认方式。以前不写会报错退出。后面要接 `CombineGVCFs` 和 `GenotypeGVCFs` 的，仍然要写 `-ERC GVCF`；没写而输出文件又叫 `.g.vcf` 时会有警告。模拟样本上约 270 次运行的记录和 GATK 相同，包括很多 read 从同一个位置开始、GATK 要随机取舍的情况。
- **`--arguments_file`：** 所有命令都能从文件里读参数，读法和 GATK 一样（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ARGUMENTS.md)，英文）。
- **线程多了也用得上。** 以前有些工作只能由一个线程做，现在分给了所有线程。`HaplotypeCaller` 里这部分占 11%，所以超过九个线程左右就不会更快，现在只剩 2%。144 个模拟样本的 `CombineGVCFs` 用四个线程从 1.5 秒降到 1.1 秒。输出逐字节相同，单线程和以前一样快。测试用的机器只有四个核心，更多线程没有计时（[说明](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#more-than-four-threads)，英文）。
- **`GatherVcfs` 不再限制大小。** 以前输出解压后超过 64 MiB 就报错。现在逐条写出，内存约 11 MB。
- **BAM 和 CRAM 索引认 GATK 认的所有名字。** `HaplotypeCaller` 依次查找 `S.bai`、`S.csi`、`S.bam.bai`、`S.bam.csi`，CRAM 是 `S.crai`、`S.cram.crai`。以前只认带 `.bam`、`.cram` 的名字。输入是软链接时，也会到它指向的文件旁边找。
- **`GenotypeGVCFs` 可以直接读多个 GVCF，不用先跑 `CombineGVCFs`：** `gatkrs GenotypeGVCFs -R ref.fa -V gvcfs.list -O cohort.vcf.gz`，或者每个文件写一个 `-V`。记录和先合并再分型的一样，也和 GATK 4.7.0.0 对比过。合并后的 GVCF 是整个流程里最大的文件，现在不用写出来。模拟数据上，540 个样本的联合分型一个线程从 3.0 秒降到 1.2 秒，四个线程从 1.6 秒降到 0.4 秒；120 个样本从 2.6 秒降到 0.8 秒，从 1.0 秒降到 0.3 秒（[做法](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#several-gvcfs-at-once)，英文）。这是新增的用法：GATK 这一步只能读一个文件，原来只给一个文件的命令照常使用。
- **`HaplotypeCaller` 更快：** 模拟数据、CRAM 输入、一个线程，用时少 6% 到 20%，记录不变。压缩后的 GVCF 大约 6%，仍比 GATK 的小。
- **`GenotypeGVCFs` 读一个合并好的文件也更快：** 模拟数据、一个线程，用时少 20% 到 27%（[计时](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#speed)）。`CombineGVCFs` 少约 4%。
- **修复：GVCF 列表必须以 `.list` 或 `.args` 结尾。** 以前 `CombineGVCFs -V gvcfs.txt` 会把列表本身当成 GVCF 来读，报 “malformed header line” 后退出（[#48](https://github.com/yukaiquan/gatk-rs/issues/48)）。现在 `CombineGVCFs` 和 `GenotypeGVCFs` 的列表叫什么名字都可以，每行写一个路径；文件不是 GVCF 时，报错也会说明该怎么写。GATK 自己只认这两种名字。
- **修复：CRAM 有损坏时 `HaplotypeCaller` 可能一直卡住。** 0.1.7 用三个或更多线程时，遇到超出染色体末端的 read，一个线程会停下，其他线程一直等它，也不报错。现在会报错并写出 read 的名字；线程因为别的原因出错，程序也会停下。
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
