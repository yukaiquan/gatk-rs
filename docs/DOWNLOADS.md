# gatkrs downloads

`gatkrs` is an independent, experimental Rust program that follows GATK 4.7.0.0. One file, no Java or Python needed. Unpack and run:

```sh
tar -xzf gatkrs-<version>-linux-x86_64.tar.gz
./gatkrs-<version>-linux-x86_64/gatkrs --version
```

From the BAMs of your samples to one VCF (`ref.fa` with its `.fai`, each BAM with its index):

```sh
gatkrs HaplotypeCaller -R ref.fa -I S1.bam -O S1.g.vcf.gz -ERC GVCF --threads 4
gatkrs HaplotypeCaller -R ref.fa -I S2.bam -O S2.g.vcf.gz -ERC GVCF --threads 4
gatkrs CombineGVCFs -R ref.fa -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz
gatkrs GenotypeGVCFs -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz
```

`gatkrs --help` lists all tools. The [quick start](https://github.com/yukaiquan/gatk-rs#quick-start) explains each step ([中文](https://github.com/yukaiquan/gatk-rs/blob/main/README.zh-CN.md)).

`SHA256SUMS` holds the checksums (`sha256sum -c --ignore-missing SHA256SUMS`).

| Download | Runs on |
|---|---|
| `linux-x86_64.tar.gz` | 64-bit Intel or AMD Linux with glibc 2.17 or later: CentOS/RHEL 7, Ubuntu 14.04 and anything newer |
| `linux-arm64.tar.gz` | 64-bit ARM Linux with glibc 2.17 or later |
| `macos-arm64.tar.gz` | Macs with Apple silicon |
| `macos-x86_64.tar.gz` | Intel Macs |
| `windows-x86_64.zip` | 64-bit Windows 10 or later, Windows Server 2016 or later |

## New in 0.1.10

- **`HaplotypeCaller`** gives GATK's records also with a few rarely changed options, such as a small `--max-alternate-alleles`. With the default options nothing changes.
- **`GenotypeGVCFs -all-sites`** of several files has GATK's lines also where `-L` begins or ends inside a contig.
- **`MarkDuplicates`** stops, as GATK does, when the same reads are in the file twice.
- **Damaged or old BAM indexes** are noticed more often.

## New in 0.1.9

- **Cut-off BAM, CRAM and `.vcf.gz` files** are refused instead of being read as if they were complete, and an output has its name only once it is complete (until then it ends in `.partial`).
- **`HaplotypeCaller`** uses all threads in a very deep region, and is several times as fast with many small intervals or contigs.
- **`HaplotypeCaller`** also takes several BAM or CRAM files of one sample, and cuts long active regions where GATK does in rare cases that differed.
- **`SelectVariants -select`** keeps sites by an expression.
- **Progress** is told on standard error every 10 seconds by the three calling commands (`--QUIET` turns it off).
- **`VariantsToTable`** writes tables of any size.

## New in 0.1.8

- **`GatherVcfs`** joins files of any size; before, it stopped at 64 MiB of text.
- **`HaplotypeCaller`** also finds the index of `S.bam` as `S.bai` or `S.csi`, and that of `S.cram` as `S.crai`, as GATK does. It takes 6% to 20% less time, with the same records.
- **`GenotypeGVCFs`** also takes many GVCFs (`-V gvcfs.list`) and then needs no `CombineGVCFs` and no merged file, in less than half the time of the two steps. With one merged file it takes 20% to 27% less time, and its `ExcessHet` matches GATK's at sites with very many heterozygotes too.
- **Lists of GVCFs** for `CombineGVCFs` and `GenotypeGVCFs` may have any name, such as `gvcfs.txt`; before, only `.list` and `.args` were taken as lists.

## New in 0.1.7

- **`HaplotypeCaller`, `CombineGVCFs` and `GenotypeGVCFs`** take GATK's own options for what was fixed before, with GATK's defaults, and interval files, `-XL` and `-ip` ([every option](https://github.com/yukaiquan/gatk-rs/blob/main/docs/ARGUMENTS.md)).
- **GATK's command lines run unchanged:** options without effect on the output, such as `--java-options` and `--tmp-dir`, are taken.

## New in 0.1.6

- **`CombineGVCFs`** writes all records to a compressed output with the index switched off (`-OVI false`); 0.1.5 wrote only the header there.

## New in 0.1.5

- **`MarkDuplicates`** marks or removes PCR and optical duplicates in a BAM or CRAM, with the metrics file ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/MARK-DUPLICATES.md)).
- **`SelectVariants` and `VariantFiltration`** work on a joint VCF of any size, ploidy and number of alleles. They write the index themselves, so `IndexFeatureFile` is no longer needed after them ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/JOINT-VCF-FILTERING.md)).
- **Filter expressions** can be joined with `&&`, `||`, `!` and parentheses, for sites and for genotypes, and use any INFO field.
- **`HaplotypeCaller`** is faster on sparse data and on reads that are hard to align. Its records are the same as those of 0.1.4, so GVCFs made with that version stay valid.

## Are the results the same as GATK's?

**Take `linux-x86_64` when the records must equal GATK 4.7.0.0's.** HaplotypeCaller, CombineGVCFs and GenotypeGVCFs had their full comparison there: every record of the simulated cohorts was identical on x86-64 Linux with AVX-512. On real reads, eight plant samples (2.1 Mb of each, to the joint VCF) and public human, *Arabidopsis*, rice and maize samples are identical too, four of the public ones over a whole chromosome ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#real-reads)). The [full comparison](https://github.com/yukaiquan/gatk-rs/blob/main/docs/CONCORDANCE.md) lists the cohorts and what is not covered.

A release is published only when every download, run on its own platform, gives the same records as GATK on two small simulated cohorts (about 18,000 records from BAM and CRAM to the joint VCF, at 1 and at 4 threads). GATK itself ran on x86-64 Linux. For the downloads other than `linux-x86_64` that small check is all there is, and last digits could differ on other data:

- **`linux-arm64`, `macos-arm64`:** since 0.1.9 Java's `log`, `log10`, `exp` and `pow` give the bits that they give on an Intel processor. Up to 0.1.8 the ARM builds used the platform's own functions, whose last bit can differ; `QUAL` at a site could differ for it. ARM builds have no vector code for the two slowest steps: the small check takes 60 seconds on ARM Linux and 40 on Apple silicon, against 6 on x86-64 Linux.
- **`macos-arm64`, `macos-x86_64`, `windows-x86_64`:** the PairHMM takes its final `log10` from the operating system, as GATK's does, and only Linux has the one that GATK used here.
- **Processor model:** Java's functions use an instruction (`rcpps`) whose result depends on the processor, and so do GATK's. When comparing the two, run them on the same machine.

## Commands that need Linux

These stop with an error on macOS and Windows: `RustVcfWorkflow`, `--rust-stream-output true`, `--rust-output-bundle` and `--rust-split-types`. Everything else works everywhere, and `SelectVariants` and `VariantFiltration` need none of these for a large file.

## macOS and Windows warnings

The programs are not signed by Apple or Microsoft. If macOS refuses to open a file downloaded with a browser, run `xattr -d com.apple.quarantine gatkrs` once. Windows SmartScreen offers "Run anyway" under "More info".

## Citation

If you use the results in a publication, please cite the official GATK4. There is no need to cite this repository.

- **GATK:** Van der Auwera GA & O'Connor BD. (2020). *Genomics in the Cloud: Using Docker, GATK, and WDL in Terra* (1st Edition). O'Reilly Media.
- **HaplotypeCaller and joint calling:** Poplin R, Ruano-Rubio V, DePristo MA, et al. (2017). Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv*, 201178. [doi:10.1101/201178](https://doi.org/10.1101/201178)

These are the references the GATK team asks for ([how to cite GATK](https://gatk.broadinstitute.org/hc/en-us/articles/360035530852-How-should-I-cite-GATK-in-my-own-publications)).

## Licenses

See `LICENSE`, `NOTICE`, `third-party-notices` and `THIRD-PARTY-LICENSES.txt` in each download.
