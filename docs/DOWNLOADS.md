# gatkrs downloads

`gatkrs` is an independent, experimental Rust program that follows GATK 4.7.0.0. One file, no Java or Python needed. Unpack and run:

```sh
tar -xzf gatkrs-<version>-linux-x86_64.tar.gz
./gatkrs-<version>-linux-x86_64/gatkrs --version
```

`SHA256SUMS` holds the checksums (`sha256sum -c --ignore-missing SHA256SUMS`).

| Download | Runs on |
|---|---|
| `linux-x86_64.tar.gz` | 64-bit Intel or AMD Linux with glibc 2.17 or later: CentOS/RHEL 7, Ubuntu 14.04 and anything newer |
| `linux-arm64.tar.gz` | 64-bit ARM Linux with glibc 2.17 or later |
| `macos-arm64.tar.gz` | Macs with Apple silicon |
| `macos-x86_64.tar.gz` | Intel Macs |
| `windows-x86_64.zip` | 64-bit Windows 10 or later, Windows Server 2016 or later |

## Are the results the same as GATK's?

**Use `linux-x86_64` when the records must equal GATK 4.7.0.0's.** The general mode (`--rust-mode general` of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs) was compared with GATK on this platform only, on x86-64 Linux with AVX-512, where every record of the simulated cohorts was identical. No real sequencing sample has been compared yet. The README of the repository lists the cohorts and what is not covered.

The other downloads run a smaller comparison before each release: about 18,000 GATK records, at 1 and at 4 threads. The table of a release gives its result for each platform. Even where that shows no difference, last digits can differ on other data, for these reasons:

- **`linux-arm64`, `macos-arm64`:** Java's `log`, `log10`, `exp` and `pow` are reproduced bit for bit on x86-64 only. ARM builds use the platform's own functions, which can differ in the last bit. That can move a likelihood across a rounding boundary or reorder equally good assembly paths. They also have no vector code for the two slowest steps, so HaplotypeCaller is several times slower than on a recent x86-64 processor.
- **`macos-x86_64`, `windows-x86_64`:** Java's functions are reproduced, but the PairHMM takes its final `log10` from the operating system, as GATK does, and GATK was not run on these systems for comparison.
- **Processor model:** Java's functions use an instruction (`rcpps`) whose result depends on the processor, and so does GATK. Compare the two on the same machine.

## Commands that need Linux

These stop with an error on macOS and Windows: `RustVcfWorkflow`, `RustRegionBatch`, `--rust-stream-output true`, `--rust-output-bundle` and `--rust-split-types`. On Windows the strict (not general) modes of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs do too. The general modes work everywhere.

## macOS and Windows warnings

The programs are not signed by Apple or Microsoft. If macOS refuses to open a file downloaded with a browser, run `xattr -d com.apple.quarantine gatkrs` once. Windows SmartScreen offers "Run anyway" under "More info".

## Licenses

See `LICENSE`, `NOTICE`, `third-party-notices` and `THIRD-PARTY-LICENSES.txt` in each download.
