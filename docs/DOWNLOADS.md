# gatkrs downloads

`gatkrs` is an independent, experimental Rust program that follows GATK 4.7.0.0. One file, no Java or Python needed. Unpack and run:

```sh
tar -xzf gatkrs-<version>-linux-x86_64.tar.gz
./gatkrs-<version>-linux-x86_64/gatkrs --version
```

From the BAMs of your samples to one VCF (`ref.fa` with its `.fai`, each BAM with its index):

```sh
gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I S1.bam -O S1.g.vcf.gz -ERC GVCF --threads 4
gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I S2.bam -O S2.g.vcf.gz -ERC GVCF --threads 4
gatkrs CombineGVCFs --rust-mode general -R ref.fa -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz
gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz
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

## Are the results the same as GATK's?

**Take `linux-x86_64` when the records must equal GATK 4.7.0.0's.** The general mode (`--rust-mode general` of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs) had its full comparison there: every record of the simulated cohorts was identical on x86-64 Linux with AVX-512. On real reads, eight plant samples (2.1 Mb of each, to the joint VCF) and public human, *Arabidopsis*, rice and maize samples are identical too, four of the public ones over a whole chromosome ([details](https://github.com/yukaiquan/gatk-rs/blob/main/docs/GENERAL-PIPELINE.md#real-reads)). The [full comparison](https://github.com/yukaiquan/gatk-rs/blob/main/docs/CONCORDANCE.md) lists the cohorts and what is not covered.

A release is published only when every download, run on its own platform, gives the same records as GATK on two small simulated cohorts (about 18,000 records from BAM and CRAM to the joint VCF, at 1 and at 4 threads). GATK itself ran on x86-64 Linux. For the downloads other than `linux-x86_64` that small check is all there is, and last digits could differ on other data:

- **`linux-arm64`, `macos-arm64`:** Java's `log`, `log10`, `exp` and `pow` are reproduced bit for bit on x86-64 only. ARM builds use the platform's own functions, which can differ in the last bit. That can move a likelihood across a rounding boundary or reorder equally good assembly paths. They also have no vector code for the two slowest steps: the small check takes 60 seconds on ARM Linux and 40 on Apple silicon, against 6 on x86-64 Linux.
- **`macos-x86_64`, `windows-x86_64`:** Java's functions are reproduced, but the PairHMM takes its final `log10` from the operating system.
- **Processor model:** Java's functions use an instruction (`rcpps`) whose result depends on the processor, and so do GATK's. When comparing the two, run them on the same machine.

## Commands that need Linux

These stop with an error on macOS and Windows: `RustVcfWorkflow`, `RustRegionBatch`, `--rust-stream-output true`, `--rust-output-bundle` and `--rust-split-types`. On Windows the strict (not general) modes of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs do too. The general modes work everywhere.

## macOS and Windows warnings

The programs are not signed by Apple or Microsoft. If macOS refuses to open a file downloaded with a browser, run `xattr -d com.apple.quarantine gatkrs` once. Windows SmartScreen offers "Run anyway" under "More info".

## Licenses

See `LICENSE`, `NOTICE`, `third-party-notices` and `THIRD-PARTY-LICENSES.txt` in each download.
