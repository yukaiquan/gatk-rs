<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/hero-en-dark.svg">
  <img src="docs/images/hero-en-light.svg" alt="gatkrs: GATK 4.7 germline calling, rewritten in Rust. Reads of a test sample at chr1:652, and the same record from GATK and from gatkrs." width="100%">
</picture>

<p align="center">
  <a href="#strictly-aligned-with-gatk">Aligned functions</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#same-records-as-gatk">Same records as GATK</a> ·
  <a href="#speed">Speed</a> ·
  <a href="#more-examples">Examples</a> ·
  <a href="#citation">Citation</a> ·
  <a href="https://github.com/yukaiquan/gatk-rs/releases">Downloads</a> ·
  <a href="README.zh-CN.md">中文</a>
</p>

`gatkrs` takes the BAM or CRAM files of your samples to one joint VCF, and writes the same variant records as **GATK 4.7.0.0** on everything compared so far. It is a single file for Linux, macOS and Windows, needs no Java, and was about 3 times as fast as GATK on eight real plant samples.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/pipeline-en-dark.svg">
  <img src="docs/images/pipeline-en-light.svg" alt="HaplotypeCaller calls each BAM, CombineGVCFs merges the GVCFs, GenotypeGVCFs writes cohort.vcf.gz." width="100%">
</picture>

## Strictly aligned with GATK

For everything in this table, the output of `gatkrs` was compared with GATK 4.7.0.0 line by line. Differences found on the way are fixed, and since then no record or line differs. Some of these commands refuse unusual input that GATK accepts; they then stop with an error.

| | Command | Aligned functions | Compared on |
|:-:|---|---|---|
| ✅ | `HaplotypeCaller` | BAM and CRAM input; `-ERC GVCF`, `BP_RESOLUTION` and `NONE` (a VCF); ploidy 1 to 4, 6, 8, 10, 12 and 20; `-L`; 1 to 4 threads; other heterozygosity, mapping-quality, downsampling and `--max-alternate-alleles` settings; read filters (`-DF`, `-RF`), `--dbsnp`, `--alleles`, `--output-mode` | Real and simulated samples |
| ✅ | `CombineGVCFs` | 2 to 1,000 samples; ploidy 2, 4, 6 and 10, and mixed; combined GVCFs combined again; one sample in several files; `-L`, `--break-bands-at-multiples-of`, `--variant-output-filtering` | Real and simulated samples |
| ✅ | `GenotypeGVCFs` | Joint calling of the same cohorts, and of a single sample; `-L`, `-all-sites`, `-stand-call-conf`, `--max-alternate-alleles`, heterozygosity, `--dbsnp` | Real and simulated samples |
| ✅ | `SelectVariants` | **Sites:** `-select-type`, `--restrict-alleles-to`, `--exclude-filtered`, `--exclude-non-variants`, indel length, IDs, `-L`, `-XL`, `-select` with expressions<br>**Samples and alleles:** `-sn`, `--remove-unused-alternates`, `--set-filtered-gt-to-nocall`, `--keep-original-ac`, `--keep-original-dp` | Simulated joint VCFs, small test files |
| ✅ | `VariantFiltration` | **Site filters:** QUAL and INFO fields compared with numbers or texts, joined with `&&`, `\|\|`, `!` and parentheses<br>**Genotype filters:** the same with DP, GQ, `isHet` and others; `--set-filtered-genotype-to-no-call` | Simulated joint VCFs, small test files |
| ✅ | `VariantsToTable` | `-F`, `-GF`, `-SMA`, `-ASGF AD`, `--moltenize`, `-L` | Small test files |
| ✅ | `GatherVcfs` | Joining the parts of a VCF or GVCF, in order | Small test files |
| ✅ | `MarkDuplicates` | BAM and CRAM input, by coordinate or read name; several files of one sample; marking or removing PCR and optical duplicates; all three scoring strategies; the metrics file | Public rice and human reads, simulated reads |
| ✅ | `CountVariants`, `CountReads`, `Pileup` | The whole file, or regions with `-L` | Small test files |
| ✅ | `GetSampleName`, `FastaReferenceMaker`, `MakeVcfSampleNameMap` | Their text or FASTA output | Small test files |

**Close, but not strictly aligned:**

- **`IndexFeatureFile`:** its index finds the same records as GATK's, but the bytes of the file differ.
- **`ValidateVariants`:** it passed and refused the same test files as GATK, but does not accept GenotypeGVCFs output yet.

Options and tools that are not in the table are under [Limits](#limits). How it was compared, and on how much data: [Same records as GATK](#same-records-as-gatk).

> [!NOTE]
> These need version 0.1.5 or later: `MarkDuplicates`; `SelectVariants -sn` and genotype filters on any joint VCF; `VariantFiltration` output over 64 MiB; `&&` and `||` in filter expressions. `gatkrs --version` tells which one you have.
>
> Up to version 0.1.4, `SelectVariants` and `VariantFiltration` also need `-OVI false --add-output-vcf-command-line false`, and `IndexFeatureFile` on each of their outputs. Versions before 0.1.2 need `--rust-mode general` on the three calling steps. Newer versions accept it too, but it is no longer needed.

## Quick start

### 1. Get the program

```sh
curl -s https://api.github.com/repos/yukaiquan/gatk-rs/releases/latest |
  grep -o 'https://[^" ]*linux-x86_64.tar.gz' | xargs curl -LO
tar -xzf gatkrs-*-linux-x86_64.tar.gz
mkdir -p ~/bin && cp gatkrs-*-linux-x86_64/gatkrs ~/bin/
export PATH=~/bin:$PATH
gatkrs --help
```

This is for 64-bit Linux. In a browser, take the file from [Releases](https://github.com/yukaiquan/gatk-rs/releases); [which one](docs/DOWNLOADS.md) lists macOS, Windows and ARM too. To build it yourself, run `cargo build --release --locked`.

### 2. Prepare the input

You need a reference and one sorted BAM per sample. The repository has a tiny set to try:

```sh
git clone https://github.com/yukaiquan/gatk-rs
cp -r gatk-rs/tests/fixtures/release-check/diploid gatkrs-test && cd gatkrs-test
```

Index the reference and the BAMs, unless they have an index:

<!-- examples -->
```sh
samtools faidx ref.fa
samtools dict ref.fa -o ref.dict
for s in S0 S1 S2; do samtools index $s.bam; done
```

With chromosomes over 512 Mb, as in bread wheat, use `samtools index -c`.

### 3. Run three commands

```sh
# Step 1: call each sample
for s in S0 S1 S2; do
  gatkrs HaplotypeCaller -R ref.fa -I $s.bam -O $s.g.vcf.gz -ERC GVCF --threads 4
done

# Step 2: merge the samples
gatkrs CombineGVCFs -R ref.fa \
  -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz --threads 4

# Step 3: genotype all samples together
gatkrs GenotypeGVCFs -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz --threads 4
```
<!-- /examples -->

`cohort.vcf.gz` is the result: the variants, with a genotype for every sample. The tiny set gives 220 of them (`gatkrs CountVariants -V cohort.vcf.gz`). Every output gets its index.

### Common changes

| You have | Change |
|---|---|
| CRAM files | `-I S0.cram` in step 1, with the reference they were made with, and a `.crai` (`samtools index S0.cram`) |
| An autopolyploid, such as tetraploid potato | Add `-ploidy 4` in step 1; the other steps read it from the GVCFs. An allopolyploid, such as bread wheat, needs no change: with its subgenomes as separate chromosomes in the reference, each is called as diploid, the default |
| Only one chromosome or region to run | Add `-L chr1` or `-L chr1:1-10000000` to any step |
| Many samples | `-V gvcfs.list` in step 2: a text file with the path of one GVCF per line |
| No use for the merged GVCF | Skip step 2 and give step 3 the list: `gatkrs GenotypeGVCFs -R ref.fa -V gvcfs.list -O cohort.vcf.gz` writes the same records in less time, from version 0.1.8 on (only gatkrs; GATK takes one file here) |
| More or fewer processors | `--threads N`; the output stays the same |
| A long run | From version 0.1.9 on, steps 1 to 3 tell on standard error every 10 seconds how far they are, and a long step 1 ends with the regions that took longest. `--seconds-between-progress-updates 60` makes it less often, `--QUIET` stops it |
| A run that was stopped | Start it again. From version 0.1.9 on, an output has its name only once it is complete (until then it ends in `.partial`), and a cut-off BAM, CRAM or GVCF is refused |
| Another question | `gatkrs HaplotypeCaller --help` shows all options of a command |

## Same records as GATK

With the same options on the same machine, every record line is identical, in all its columns and fields. Only the VCF header differs: command line, date, program.

| Compared with GATK 4.7.0.0 | Records | Different |
|---|--:|--:|
| **Eight real plant samples**, 21 windows of 100 kb, BAM to joint VCF | 2,815,717 | **0** |
| **Public human, *Arabidopsis*, rice and maize samples**, 337 Mb at 1.5x to 32x | 19.4 million | **0** |
| **38 real plant samples**, 21 windows of 50 kb, BAM and CRAM to joint VCF | 5,729,786 | **0** |
| **32 public rice samples**, 0.2 to 0.4 Mb on each of six chromosomes, BAM to joint VCF, and `MarkDuplicates` on 20.7 million reads | 11.6 million, and the reads | **0** |
| **21 real plant samples**, whole chromosomes at very low coverage, `HaplotypeCaller` (against GATK 4.6.2.0) | 22,145,342 | **0** |
| **72 simulated samples**, ploidy 2, 4 and 6, 3x to 30x, BAM to joint VCF | 1,024,155 | **0** |

> [!IMPORTANT]
> On real data, chromosomes over 150 Mb from end to end at normal coverage, autopolyploid samples and processors without AVX-512 have not been compared yet. Check a region of your own data first: `scripts/general/compare_regions.py` runs both programs on it.

The [full comparison](docs/CONCORDANCE.md) has the data, the method, every number and what is still open. The commands and options it covers are [listed at the top](#strictly-aligned-with-gatk), and the filtering tools have [a page of their own](docs/JOINT-VCF-FILTERING.md).

## Speed

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/speed-en-dark.svg">
  <img src="docs/images/speed-en-light.svg" alt="Run time with gatkrs on one thread and with GATK 4.7.0.0. All three steps on 8 plant samples: 98 and 276 seconds. HaplotypeCaller on a diploid sample: 9.9 and 20. On a hexaploid sample: 1.5 and 8.2. CombineGVCFs on 100 samples: 2.5 and 32.7. GenotypeGVCFs on 100 samples: 0.7 and 18.2." width="100%">
</picture>

Each pair is scaled to GATK's time. The upper pair is real data, the others are small simulated sets, where Java's start of about 3 seconds weighs more than on a whole genome. GATK ran with its default threads. `--threads 4` makes gatkrs about 2 to 3 times faster again, with the same output. Merging 100 samples took 32 MB of memory, and GATK 908 MB ([all timings](docs/CONCORDANCE.md)).

## More examples

These go on from the `cohort.vcf.gz` of the [quick start](#quick-start). To run one with GATK, write `gatk` for `gatkrs` and leave out `--threads`.

<!-- examples -->
<details>
<summary><b>Hard filtering</b>: mark the SNPs that fail GATK's suggested thresholds, keep the rest</summary>

```sh
# SNPs and indels apart
gatkrs SelectVariants -V cohort.vcf.gz -O snps.vcf.gz -select-type SNP
gatkrs SelectVariants -V cohort.vcf.gz -O indels.vcf.gz -select-type INDEL

# Mark the SNPs that fail GATK's suggested thresholds
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --filter-expression 'QUAL < 30.0' --filter-name QUAL30 \
  --filter-expression 'SOR > 3.0' --filter-name SOR3 \
  --filter-expression 'FS > 60.0' --filter-name FS60 \
  --filter-expression 'MQ < 40.0' --filter-name MQ40 \
  --filter-expression 'MQRankSum < -12.5' --filter-name MQRankSum-12.5 \
  --filter-expression 'ReadPosRankSum < -8.0' --filter-name ReadPosRankSum-8

# Keep the biallelic SNPs that passed
gatkrs SelectVariants -V snps.marked.vcf.gz -O snps.pass.vcf.gz \
  --exclude-filtered --restrict-alleles-to BIALLELIC
```

</details>

<details>
<summary><b>Genotype filters and fewer samples</b>: turn shallow or uncertain genotypes into missing ones, then take the samples you need</summary>

```sh
# Genotypes with a depth below 5 or a GQ below 20 become ./.
gatkrs VariantFiltration -V cohort.vcf.gz -O cohort.genotypes.vcf.gz \
  --genotype-filter-expression 'DP < 5' --genotype-filter-name DP5 \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name GQ20 \
  --set-filtered-genotype-to-no-call

# Two samples, without the sites and alleles that neither of them has
gatkrs SelectVariants -V cohort.genotypes.vcf.gz -O subset.vcf.gz \
  -sn S0 -sn S2 --exclude-non-variants --remove-unused-alternates
```

</details>

<details>
<summary><b>A table for R or Excel</b>: one row per site, with the genotypes and depths of every sample</summary>

```sh
# One row per site, with GT, AD, DP, GQ and PL of every sample
gatkrs VariantsToTable -V snps.pass.vcf.gz -O snps.tsv \
  -F CHROM -F POS -F REF -F ALT -F QUAL -F QD -F AC -F AF -GF GT -GF AD -GF DP -GF GQ -GF PL
```

</details>

<details>
<summary><b>Small tools</b>: count variants or reads, read a sample name, list bases, cut a reference, mark duplicates</summary>

```sh
# Number of records in a region
gatkrs CountVariants -V cohort.vcf.gz -O variants.txt -L chr1:1-20000
# Number of reads in a region
gatkrs CountReads -I S0.bam -O reads.txt -L chr1:1-20000
# Sample name of a BAM
gatkrs GetSampleName -I S0.bam -O sample.txt
# Bases and qualities at each position
gatkrs Pileup -I S0.bam -R ref.fa -O pileup.txt -L chr1:1000-2000
# Cut a region out of the reference
gatkrs FastaReferenceMaker -R ref.fa -O part.fa -L chr1:1001-3000
# Mark PCR and optical duplicates
gatkrs MarkDuplicates -I S0.bam -O S0.markdup.bam -M S0.markdup.metrics.txt
```

</details>
<!-- /examples -->

<details>
<summary><b>Repeat the check</b>: run every command here with both programs and compare the outputs</summary>

With pysam and mappy installed and GATK 4.7.0.0 unpacked:

```sh
python3 scripts/general/simulate_cohort.py --out tests/work/readme --samples 3 --density 0.02 --cram
python3 scripts/general/readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk
```

</details>

## Limits

- **Processor:** identity was checked on x86-64 Linux, with GATK on the same machine. The downloads for other systems matched on a small test set only ([details](docs/DOWNLOADS.md)).
- **Large files:** `Pileup` stops with an error when its output passes 64 MiB. The other commands have no such limit, `GatherVcfs` from version 0.1.8 on and `VariantsToTable` from 0.1.9 on.
- **Expressions** in `VariantFiltration` and `SelectVariants -select`: fields are compared with numbers or texts, records are asked with functions such as `vc.isSNP()`, and these are joined with `&&`, `||`, `!` and parentheses. Arithmetic and some functions are not supported. As in GATK, `QD < 2` stops with an error; write `QD < 2.0`. [This page](docs/JOINT-VCF-FILTERING.md#filter-expressions) has the details, also on missing fields.
- **Checking a VCF:** `ValidateVariants` does not accept GenotypeGVCFs output yet.
- **HaplotypeCaller:** one sample per run, from one or several BAM or CRAM files. `--bam-output`, allele-specific annotations and several samples in one run are not supported. [This list](docs/ARGUMENTS.md#haplotypecaller) has every option of GATK and what it does here.
- **Splitting CombineGVCFs over jobs:** give each job one whole contig (`-L chr1`). Its records are GATK's for any intervals, but when one run has intervals that cut records on several contigs, GATK carries the cut records into the next contig, and GenotypeGVCFs may then refuse the file; gatkrs warns about it ([details](docs/GENERAL-PIPELINE.md#combinegvcfs)).
- **Everything else in GATK** (BQSR, Mutect2, GenomicsDB, VQSR and so on) is not implemented.

An option that isn't supported stops the program with an error rather than being ignored.

## Citation

If you use the results in a publication, please cite the official GATK4. There is no need to cite this repository.

- **GATK:** Van der Auwera GA & O'Connor BD. (2020). *Genomics in the Cloud: Using Docker, GATK, and WDL in Terra* (1st Edition). O'Reilly Media.
- **HaplotypeCaller and joint calling:** Poplin R, Ruano-Rubio V, DePristo MA, et al. (2017). Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv*, 201178. [doi:10.1101/201178](https://doi.org/10.1101/201178)

These are the references the GATK team asks for ([how to cite GATK](https://gatk.broadinstitute.org/hc/en-us/articles/360035530852-How-should-I-cite-GATK-in-my-own-publications)).

## Documentation

| Page | What it has |
|---|---|
| [Changes](CHANGELOG.md) | What is new in each version |
| [Which file to download](docs/DOWNLOADS.md) | Platforms, checksums, macOS and Windows warnings |
| [Comparison with GATK](docs/CONCORDANCE.md) | Cohorts, record counts, timings, memory, what is not covered |
| [The calling pipeline](docs/GENERAL-PIPELINE.md) | How each step works, and its rules |
| [The algorithms](docs/ALGORITHMS.zh-CN.md) (Chinese) | Principle, formulas, defaults and source files of every step from BAM to joint VCF |
| [Options of GATK](docs/ARGUMENTS.md) | Every option of GATK, command by command, and what it does in gatkrs |
| [Supported options](docs/COMPATIBILITY.md) | Command by command |
| [Notes on the VCF and BAM tools](docs/TOOLS.md) | One page per feature: options, limits, how it was checked |
| [Layout of the source](docs/SOURCE-LAYOUT.md) | Which file does what, and how to test a change |

`gatkrs` is an independent project under the [Apache License 2.0](LICENSE), not a release of the Broad Institute ([where the code comes from](docs/LICENSES.md)). ChatGPT (OpenAI) assisted with implementation, testing, documentation, and code review.
