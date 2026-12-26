# gatkrs

**English** | [中文](README.zh-CN.md)

`gatkrs` is an independent Rust program that gives the same variant records as **GATK 4.7.0.0** on everything compared so far, without Java and 2 to 20 times faster on the test data ([timings](#general-mode-comparison-with-gatk-4700)). One file, for Linux, macOS and Windows.

## Quick start

From the BAM files of your samples to one VCF with all their genotypes, on 64-bit Linux.

### 1. Get the program

```sh
gh auth login   # once; the repository is private
gh release download --repo yukaiquan/gatk-rs --pattern '*linux-x86_64*'
tar -xzf gatkrs-*-linux-x86_64.tar.gz
mkdir -p ~/bin && cp gatkrs-*-linux-x86_64/gatkrs ~/bin/
export PATH=~/bin:$PATH
gatkrs --help
```

Without `gh`, download the file from [Releases](https://github.com/yukaiquan/gatk-rs/releases) in a browser ([which file to take](docs/DOWNLOADS.md), also for macOS and Windows). Or build it: `cargo build --release --locked` writes `target/release/gatkrs`.

### 2. Prepare the input

You need the reference `ref.fa` and one sorted BAM per sample, here `S0.bam`, `S1.bam` and `S2.bam`. No data at hand? The repository has a tiny set with these names:

```sh
gh repo clone yukaiquan/gatk-rs
cp -r gatk-rs/tests/fixtures/release-check/diploid gatkrs-test && cd gatkrs-test
```

The reference and the BAMs need an index. Skip this if they have one:

<!-- examples -->
```sh
samtools faidx ref.fa
samtools dict ref.fa -o ref.dict
for s in S0 S1 S2; do samtools index $s.bam; done
```

With chromosomes over 512 Mb, as in oat and wheat, use `samtools index -c`.

### 3. Run three commands

```sh
# Step 1: call each sample
for s in S0 S1 S2; do
  gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I $s.bam -O $s.g.vcf.gz -ERC GVCF --threads 4
done

# Step 2: merge the samples
gatkrs CombineGVCFs --rust-mode general -R ref.fa \
  -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz --threads 4

# Step 3: genotype all samples together
gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz --threads 4
```
<!-- /examples -->

| Step | Takes | Writes |
|---|---|---|
| 1. `HaplotypeCaller` | `ref.fa` and one `S0.bam` | `S0.g.vcf.gz`, one per sample |
| 2. `CombineGVCFs` | all the `.g.vcf.gz` | `cohort.g.vcf.gz`, one for all samples |
| 3. `GenotypeGVCFs` | `cohort.g.vcf.gz` | `cohort.vcf.gz`, **the result**: the variants, with a genotype for every sample |

Each output gets its index. Look at the result with `zcat cohort.vcf.gz | grep -v '^##' | head`, or count its variants with `gatkrs CountVariants -V cohort.vcf.gz` (220 on the tiny set). Next: [filter it](#hard-filtering) or [make a table](#a-table-for-r-or-excel).

### Common changes

| You have | Change |
|---|---|
| CRAM files | `-I S0.cram` in step 1, with the reference they were made with, and a `.crai` (`samtools index S0.cram`) |
| An autopolyploid, such as tetraploid potato | Add `-ploidy 4` in step 1; the other steps read it from the GVCFs. An allopolyploid, such as oat or bread wheat, needs no change: with its subgenomes as separate chromosomes in the reference, each is called as diploid, the default |
| Only one chromosome or region to run | Add `-L chr1` or `-L chr1:1-10000000` to any step |
| Many samples | `-V gvcfs.list` in step 2: a text file with the path of one GVCF per line |
| More or fewer processors | `--threads N`; the output stays the same |
| Another question | `gatkrs HaplotypeCaller --help` shows all options of a command |

## What gives the same result as GATK 4.7.0.0

"Same" means: run with the same options on the same machine, every record line of the output is identical, all columns and fields included. Tables and text outputs are identical byte for byte. VCF header lines differ (command line, date, program).

What this rests on:

- **Simulated data:** samples called at ploidy 1 to 20, with clean reads and with the features of real libraries (adapter, soft clips, chimeras, duplicates, repeats). Everything in the table below was compared there.
- **Real data:** eight oat samples, called as diploid as fits an allopolyploid, on a random 100 kb of each of the 21 chromosomes, from HaplotypeCaller to the joint VCF: 1,767,174 GVCF, 1,031,886 combined and 16,657 joint records, none different. And 337 Mb of public human, *Arabidopsis*, rice and maize samples (1.5x to 32x, 19.4 million records), four of them over a whole chromosome. CombineGVCFs and GenotypeGVCFs were compared on 5 of these. **Chromosomes over 150 Mb from end to end, and real autopolyploid samples, have not been compared yet**, so check a region of your own data against GATK first: `scripts/general/compare_regions.py` does it.

| Command | What was compared with GATK |
|---|---|
| `HaplotypeCaller --rust-mode general` | BAM or CRAM to GVCF: `-ERC GVCF` and `BP_RESOLUTION`; ploidy 1 to 4, 6, 8, 10, 12 and 20; 1.5x to 60x; `-L`; other heterozygosity, mapping-quality and downsampling settings |
| `CombineGVCFs --rust-mode general` | 2 to 1,000 samples, ploidy 2, 4, 6 and 10, and mixed; `-L` |
| `GenotypeGVCFs --rust-mode general` | The same cohorts; `-L`, `-stand-call-conf`, `--max-alternate-alleles`, heterozygosity |
| `SelectVariants` | `-select-type`, `--restrict-alleles-to`, `--exclude-filtered` |
| `VariantFiltration` | Site filters on QUAL, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum, DP |
| `VariantsToTable` | `-F`, `-GF`, `-SMA`, `--moltenize` |
| `CountVariants`, `CountReads`, `GetSampleName`, `Pileup`, `FastaReferenceMaker`, `MakeVcfSampleNameMap` | Their text or FASTA output |

`--rust-mode general` is needed for the three calling steps. Without it they run older experimental modes that only accept tiny test cases.

## More examples

These go on from the `cohort.vcf.gz` of the [quick start](#quick-start). Every command here and there was run with both programs on simulated diploid and hexaploid samples, with clean and with realistic reads, and every output was identical. To run one with GATK, write `gatk` for `gatkrs` and leave out `--rust-mode general` and `--threads`.

<!-- examples -->
### Hard filtering

```sh
# SNPs and indels apart; index what the next command reads
gatkrs SelectVariants -V cohort.vcf.gz -O snps.vcf.gz -select-type SNP \
  -OVI false --add-output-vcf-command-line false
gatkrs SelectVariants -V cohort.vcf.gz -O indels.vcf.gz -select-type INDEL \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.vcf.gz

# Mark the SNPs that fail GATK's suggested thresholds
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --filter-expression 'QUAL < 30.0' --filter-name QUAL30 \
  --filter-expression 'SOR > 3.0' --filter-name SOR3 \
  --filter-expression 'FS > 60.0' --filter-name FS60 \
  --filter-expression 'MQ < 40.0' --filter-name MQ40 \
  --filter-expression 'MQRankSum < -12.5' --filter-name MQRankSum-12.5 \
  --filter-expression 'ReadPosRankSum < -8.0' --filter-name ReadPosRankSum-8 \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.marked.vcf.gz

# Keep the biallelic SNPs that passed
gatkrs SelectVariants -V snps.marked.vcf.gz -O snps.pass.vcf.gz \
  --exclude-filtered --restrict-alleles-to BIALLELIC \
  -OVI false --add-output-vcf-command-line false
gatkrs IndexFeatureFile -I snps.pass.vcf.gz
```

### A table for R or Excel

```sh
# One row per site, with GT, AD, DP, GQ and PL of every sample
gatkrs VariantsToTable -V snps.pass.vcf.gz -O snps.tsv \
  -F CHROM -F POS -F REF -F ALT -F QUAL -F QD -F AC -F AF -GF GT -GF AD -GF DP -GF GQ -GF PL
```

### Small tools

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
```
<!-- /examples -->

To repeat the check, with pysam and mappy installed and GATK 4.7.0.0 unpacked:

```sh
python3 scripts/general/simulate_cohort.py --out tests/work/readme --samples 3 --density 0.02 --cram
python3 scripts/general/readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk
```

## Limits to know about

- **Processor:** identity was checked on x86-64 Linux, with GATK on the same machine. ARM builds use other math functions; they matched on a small test set only ([details](docs/DOWNLOADS.md)).
- **Large files:** `SelectVariants`, `VariantFiltration`, `VariantsToTable` and `Pileup` stop with an error when their output passes 64 MiB uncompressed. On Linux, `--rust-stream-output true` lifts this for `SelectVariants` and `VariantsToTable`. For `VariantFiltration`, run `GenotypeGVCFs` by region with `-L` and filter each part.
- **Samples:** `SelectVariants -sn` does not accept GenotypeGVCFs output yet, and neither does `ValidateVariants`.
- **HaplotypeCaller:** one sample per BAM. `--bam-output`, `--alleles`, `--dbsnp` and non-default assembly or PairHMM options are not supported.
- **Everything else in GATK** (BQSR, Mutect2, GenomicsDB, VQSR and so on) is not implemented.

An option that isn't supported stops the program with an error rather than being ignored.

## General mode: comparison with GATK 4.7.0.0

To split CombineGVCFs over jobs, give each job one whole contig (`-L chr1A`). Its records are GATK's for any intervals, but when one run has intervals that cut records on several contigs, GATK carries the cut records into the next contig, and GenotypeGVCFs may then refuse the file; gatkrs warns about it ([details](docs/GENERAL-PIPELINE.md#combinegvcfs)).

**What is compared.** For each sample, `HaplotypeCaller --rust-mode general -ERC GVCF` and GATK's `HaplotypeCaller -ERC GVCF`; then `CombineGVCFs` over the cohort's GVCFs and `GenotypeGVCFs` on the combined GVCF, each tool on its own outputs. Every record line (every line not starting with `#`) is compared byte for byte, all columns and fields included. Header lines are not compared: they carry command lines, dates and the writing program.

**Data.** Four simulated cohorts at 30x from `scripts/general/simulate_cohort.py` (two contigs of 40 kb and 25 kb, 150 bp paired reads), and two at low depth from `scripts/general/simulate_population.py`, where most variants are rare, as in a population, and some samples have no reads at a site:

| Cohort | Simulator arguments | Samples | Ploidy | Depth | Variant density |
|---|---|---|---|---|---|
| sim2 | (defaults, seed 7) | 4 | 2 | 30x | 1 per 300 bp |
| sim12 | `--samples 12` | 12 | 2 | 30x | 1 per 300 bp |
| dense | `--samples 10 --density 0.04` | 10 | 2 | 30x | 1 per 25 bp |
| hex12 | `--samples 12 --ploidy 6 --density 0.01` | 12 | 6 | 30x | 1 per 100 bp |
| low3x | `--samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21` | 20 | 2 | 3x | 1 per 33 bp |
| tetra5x | `--samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22` | 14 | 4 | 5x | 1 per 33 bp |

**Results** with general mode at 1 and 4 threads, GATK 4.7.0.0 (Java 21) and freshly simulated data (pysam 0.24.1, mappy 2.31):

| Cohort | Per-sample GVCF records | Combined GVCF records | Joint VCF records | Different (1 thread) | Different (4 threads) |
|---|---|---|---|---|---|
| sim2 | 41,976 | 32,112 | 200 | 0 | 0 |
| sim12 | 126,366 | 55,850 | 208 | 0 | 0 |
| dense | 139,484 | 54,834 | 2,597 | 0 | 0 |
| hex12 | 230,936 | 62,933 | 642 | 0 | 0 |
| low3x | 103,942 | 54,069 | 1,707 | 0 | 0 |
| tetra5x | 76,304 | 38,836 | 1,159 | 0 | 0 |

All 72 samples are identical at both thread counts. The dense cohort includes spanning-deletion `*` alleles in its per-sample, combined and joint records, and the hexaploid cohort in its combined GVCF; they match too. Each thread count runs all three steps on its own outputs.

Five more low-depth cohorts from the same simulator (60 kb, 80 samples) are identical at every step and both thread counts too: 16 diploid samples at 1.5x, 30 diploid at 2x, 12 tetraploid at 2x, 10 hexaploid at 4x and 12 diploid at 7x.

Builds from before the low-depth cohorts were added (up to and including main `5d94942` for HaplotypeCaller, `70698c1` for the other two steps) match GATK on the 30x cohorts but not at low depth. On low3x, HaplotypeCaller differed at a few sites with almost no reads, in 4 of the 20 samples, and the joint steps in 1,242 of the 1,707 records, nearly all in the columns of samples without reads and in `InbreedingCoeff`. Rerun low-depth samples called with those builds. The rules are in the documentation of [each step](docs/GENERAL-PIPELINE.md).

CombineGVCFs and GenotypeGVCFs were also compared on larger cohorts, both tools reading the same general-mode GVCFs. Every record was identical at 1 and 4 threads: 100 diploid samples (150 kb, 10x; 149,879 combined and 1,503 joint records), 30 diploid (600 kb, 10x; 584,380 and 3,671), 24 hexaploid (200 kb, 18x; 197,109 and 1,610) and 1,000 diploid (15 kb, 10x; 15,020 and 157).

Two more differences turned up while checking the examples above, and are fixed. Builds up to main `4a9f36e` called no variants at all with `-ploidy` above 8. With `--heterozygosity` or `--indel-heterozygosity` changed, HaplotypeCaller still picked its active regions with the default values, so some records of polyploid samples differed. Rerun HaplotypeCaller for samples called that way. Every record is now identical on one or two samples each at ploidy 1, 3, 4, 8, 10, 12 and 20 and at heterozygosity 0.005, 0.01 and 0.1, and in the joint steps at ploidy 10.

Other checks behind these results:

- Threads cut the input into chunks, and GATK carries emitted deletions from one region to the next. Each chunk rebuilds that state from the regions before it, and the writer calls a chunk again from the exact state when its guess differs. The 38 samples of the 30x cohorts were also identical with 2 kb and 10 kb chunks and with the rebuild switched off (every mismatch then called again).
- A 600 Mb test chromosome (reads near 550 Mb, BAM with a CSI index): a 60 kb interval is identical to GATK at 1 and 4 threads.
- The vector kernels against their scalar versions on random inputs: PairHMM (AVX-512 and AVX2) on 40,000 read and haplotype pairs, Smith-Waterman (AVX-512) on about 36,000 alignments, all bit-identical. The test suite runs smaller versions (`cargo test --release`).

**Real reads.** The cohorts above have clean reads. The first comparison on a real oat sample showed 229 different records of 27,937, from how reads with soft clips, adapter or a distant mate are handled. All were fixed, and the four stretches are now identical at 1 and 4 threads, as are six simulated data sets with the features of real libraries (29 diploid, tetraploid and hexaploid samples, 6x to 60x) from GVCF to joint VCF ([causes and numbers](docs/GENERAL-PIPELINE.md#real-reads)). GVCFs of real samples made with builds up to main `b8454dc` have these differences; make them again. Public samples of other species then showed two rarer ones, fixed after main `657b2af`: 106 of 2.1 million records in one pile-up of a 32x human sample, and `DP=0` written by CombineGVCFs at a few sites without reads, which left the joint VCF unchanged. After these fixes, eight real oat samples were identical on 21 random windows of 100 kb, one per chromosome, at every step to the joint VCF, to GATK 4.7.0.0 and to 4.6.2.0 ([numbers](docs/GENERAL-PIPELINE.md#eight-oat-samples)).

**Speed and memory** of general-mode HaplotypeCaller per sample, on a 4-core Intel Xeon VM with AVX-512 (Sapphire Rapids feature set) and 15 GB RAM. One thread runs 4 samples at a time; four threads run one sample at a time:

| Cohort | 1 thread | 4 threads | Peak memory, 1 / 4 threads | GATK 4.7.0.0 |
|---|---|---|---|---|
| sim12 | 0.5 s | 0.2 s | 35 / 56 MB | 5.7 s |
| dense | 9.3 to 9.9 s | 3.2 to 3.7 s | 40 / 58 MB | 20 s |
| hex12 | 1.5 s | 0.6 s | 41 / 99 MB | 8.2 s |

The times vary by about 10% from run to run on this VM; the dense row gives two runs. GATK's times are from the same machine with its default 4 PairHMM threads, one sample at a time ([details and history](docs/GENERAL-PIPELINE.md#speed)). On the 600 Mb test chromosome a sample peaks at 0.27 GB with one thread and 0.81 GB with four.

**Speed and memory** of CombineGVCFs and GenotypeGVCFs on the same VM, GATK with `-Xmx8g`:

| Cohort (simulated) | Step | 1 thread | 4 threads | GATK 4.7.0.0 |
|---|---|---|---|---|
| 100 diploid, 150 kb, 10x | CombineGVCFs | 2.5 s, 32 MB | 1.1 s, 38 MB | 32.7 s, 908 MB |
| | GenotypeGVCFs | 0.7 s, 6 MB | 0.3 s, 52 MB | 18.2 s, 854 MB |
| 30 diploid, 600 kb, 10x | CombineGVCFs | 3.0 s, 18 MB | 1.1 s, 26 MB | 36.6 s, 539 MB |
| | GenotypeGVCFs | 0.7 s, 6 MB | 0.3 s, 34 MB | 22.4 s, 886 MB |
| 24 hexaploid, 200 kb, 18x | CombineGVCFs | 1.3 s, 17 MB | 0.4 s, 35 MB | 17.1 s, 476 MB |
| | GenotypeGVCFs | 0.6 s, 6 MB | 0.2 s, 34 MB | 12.0 s, 629 MB |
| 1,000 diploid, 15 kb, 10x | CombineGVCFs | 2.3 s, 178 MB | 1.4 s, 188 MB | 47.8 s, 3,777 MB |
| | GenotypeGVCFs | 0.6 s, 6 MB | 0.2 s, 75 MB | 17.9 s, 940 MB |

GATK's times are single runs and include about 3 s of JVM start-up each, so on a whole genome the ratios will differ. The 1,000 samples are the 100 taken ten times under new names ([how the cohorts were made](docs/GENERAL-PIPELINE.md#joint-steps-on-larger-cohorts)). A combined GVCF is 12% to 24% smaller than GATK's up to 100 samples, and 6% larger with 1,000.

**Reproduce:**

```
cargo build --release
python3 scripts/general/simulate_cohort.py --out tests/work/sim2
python3 scripts/general/simulate_cohort.py --out tests/work/sim12 --samples 12
python3 scripts/general/simulate_cohort.py --out tests/work/dense --samples 10 --density 0.04
python3 scripts/general/simulate_cohort.py --out tests/work/hex12 --samples 12 --ploidy 6 --density 0.01
python3 scripts/general/simulate_population.py --out tests/work/low3x --samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21
python3 scripts/general/simulate_population.py --out tests/work/tetra5x --samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22
for c in sim2:2 sim12:2 dense:2 hex12:6 low3x:2 tetra5x:4; do
  python3 scripts/general/identical.py --dir tests/work/${c%%:*} --gatk path/to/gatk-4.7.0.0/gatk --ploidy ${c##*:} --threads 1,4
done
```

`identical.py` prints the record counts and differences per stage, the wall times of the gatkrs runs and HaplotypeCaller's peak memory, and exits 1 if any record differs. GATK outputs are kept under `<cohort>/identical/gatk/` and reused on later runs. The simulator aligns reads with mappy, so other pysam or mappy versions can give slightly different reads. The comparison still holds, but the record counts change.

**Not covered yet:**

- On real reads, no chromosome over 150 Mb has been compared from end to end, no autopolyploid sample, no more of oat than four stretches of one sample and 2.1 Mb of eight, and nothing on a processor without AVX-512.
- The 600 Mb chromosome was compared with GATK only on a 60 kb interval: GATK 4.7.0.0 ran out of a 13 GB heap on the whole chromosome. GATK also fails to write a `.tbi` for chromosomes over 512 Mb, so run it with `--create-output-variant-index false` there.
- Multi-threading was checked on whole chromosomes of up to 63 Mb, not on a longer one.
- CombineGVCFs and GenotypeGVCFs have not been compared on a chromosome over 19 Mb, and no step with more than 4 threads.
- GATK's output was taken on an AVX-512 machine. The AVX2 path was checked against general mode's own scalar kernel with random inputs, and on AVX2-only processors against those GATK records with the small release test set. GATK itself has not been run on an AVX2-only CPU for comparison.

## Strict modes and development notes

The notes below record the strict, bounded modes and tools milestone by milestone, each with its own limits. They are not needed for the examples above.

The executable is now **`gatkrs`**. The private repository remains `yukaiquan/gatk-rs`; the Cargo package identity remains `gatk-rust`, with a single explicitly named binary. See [installation and migration](docs/GATKRS-RENAME.md). Historical evidence and VCF producer identifiers retain their original spelling.

Installed artificial high-coordinate acceptance: [separate Rust example, CSI generation and atomic result bundle](docs/ARTIFICIAL-HIGH-ACCEPTANCE.md). This is not production GenotypeGVCFs support.

Experimental Linux [RustRegionBatch](docs/REGION-BATCH-CLI.md): 1–32 independent bounded region requests share one reference audit; each new output directory is published independently. Not a production GATK replacement.

Experimental native GenotypeGVCFs: [automatic CSI output in a new result directory](docs/GENOTYPE-CSI-BUNDLE.md), within the existing short-reference single-SNP scope.

CSI streaming workflow: [CSI-only full scans, long-coordinate VCF/TSV and atomic directory publication](docs/CSI-WORKFLOW.md).

Native VCF CSI extension: [explicit long-coordinate indexing, HTSlib query evidence and limits](docs/VCF-CSI.md).

Streaming genotype filtration: [bounded DP/GQ → FT → optional no-call workflow and >64 MiB original comparisons](docs/STREAM-GENOTYPE-FILTRATION.md).

Streaming ALT trimming: [bounded stable coordinate windows and original comparisons above 64 MiB](docs/STREAM-TRIMMING.md).

Streaming interval selection: [full-scan inclusion/exclusion and complete original workflow comparisons](docs/STREAM-INTERVALS.md).

Indexed BGZF full-scan streaming: [input contract, corruption rejection and original workflow comparisons](docs/BGZF-STREAM-INPUT.md).

Explicit streaming sample width: [128/129/666/1024-sample original comparisons and limits](docs/STREAM-SAMPLE-WIDTH.md).

Large VCF single-command workflow: [explicit Linux streaming mode and complete original comparison](docs/WORKFLOW-STREAM.md).

Wide TSV disk streaming: [VariantsToTable option, original byte equality and no-replace publication](docs/TABLE-STREAM.md).

Large driving-VCF validation: [bounded traversal and measured remaining TSV blocker](docs/VALIDATE-STREAM.md).

Large native TBI indexing: [bounded BGZF input, exact disk-backed source recheck and limits](docs/INDEX-STREAM.md).

Streaming BGZF output: [SelectVariants `.vcf.gz`, large-file evidence and separate indexing](docs/SELECT-STREAM-BGZF.md).

Plain VCF disk streaming: [explicit SelectVariants option, >64 MiB evidence and limits](docs/SELECT-STREAM.md).

Large final-VCF trimming: [bounded-window ordering and verified 120,005-record workflow](docs/TRIM-WINDOW-REORDER.md).

Trimmed-record reordering: [stable coordinates, Tabix evidence and resource bounds](docs/TRIM-COORDINATE-ORDER.md).

Two-ALT indel trimming: [coordinates, genotype projection and ordering limits](docs/TWO-ALT-INDEL-TRIMMING.md).

Two-ALT short-indel final VCF: [bounded subsets, validation and per-ALT table](docs/TWO-ALT-INDEL-SUBSETS.md).

Short-indel ALT removal: [FT/no-call order and native workflow](docs/SHORT-INDEL-ALT-REMOVAL.md).

Short-indel genotype filtering: [FT/no-call workflow and verified limits](docs/SHORT-INDEL-GENOTYPES.md).

Final VCF short indels: [sample subset → validation → table, scope and commands](docs/SHORT-INDEL-WORKFLOW.md).

Genotype AD/PL preservation and one-command no-call workflow: [usage and verified semantics](docs/GENOTYPE-ARRAYS-WORKFLOW.md).

Genotype hard filtering: [GT/DP/GQ → FT and SelectVariants no-call chain](docs/GENOTYPE-FILTRATION.md).

FILTER TSV enumeration: [pinned collection-order compatibility and verified limits](docs/FILTER-ENUMERATION.md).

Optional native workflow hard filtering: [order, arguments, exact comparisons and remaining TSV difference](docs/WORKFLOW-FILTERING.md).

VariantFiltration: [scalar hard-filter policies, missing values and old FILTER handling](docs/FILTRATION-POLICIES.md).

Installation and detached empty-PATH acceptance: [standard Cargo guide and runnable synthetic example](docs/WORKFLOW-INSTALL.md).

Native single-command VCF workflow: [RustVcfWorkflow](docs/NATIVE-VCF-WORKFLOW.md), with no Python/Java runtime requirement.

Run the local select → validate → table workflow with staged, no-overwrite directory publication: [workflow commands and exact comparison evidence](docs/VCF-WORKFLOW.md). Sample/interval selection now orders metadata like the pinned original while preserving contig order.

VariantsToTable now exports per-ALT reference/alternate depth pairs with `-ASGF AD -SMA`: [TSV examples and select → validate → export workflow](docs/TABLE-ALLELE-DEPTH.md).

ValidateVariants now checks local FASTA REF, indexed known-site IDs, ALT usage and chromosome counts after VCF processing: [explicit exclusions, commands and limitations](docs/VALIDATE-VARIANTS.md).

SelectVariants now supports local BED/interval_list inclusions and exclusions, with corrected interval-mode standard INFO headers: [commands, coordinate rules and limits](docs/SELECT-INTERVAL-FILES.md).

SelectVariants now supports repeated literal `-L` interval unions with sample selection and BGZF I/O: [commands, full-scan limits and exact header differences](docs/SELECT-INTERVALS.md).

SelectVariants sample subsets now support indexed BGZF input and BGZF output, with a native index → select → index/count workflow: [commands, exact scope and index limitations](docs/SELECT-SUBSET-BGZF.md).

SelectVariants now supports one/two-ALT SNP sample subsets combining FT, filtered-GT-to-no-call and unused-ALT removal, including partial GT: [usage and verified boundaries](docs/SELECT-SUBSET-COMBINATIONS.md).

SelectVariants now supports bounded `--set-filtered-gt-to-nocall` for biallelic sample subsets: [command, tested behavior and restrictions](docs/SELECT-SUBSET-NOCALL.md).

SelectVariants now supports bounded `--remove-unused-alternates` for fully called sample subsets without FT, including REF-only results and validated GT/AD/PL/GQ projection. [Command and exact scope](docs/SELECT-SUBSET-REMOVE-ALT.md).

SelectVariants sample subsets now support biallelic FORMAT/FT, retaining filtered genotypes while excluding them from count/depth statistics. [Exact three-row witness, command and limits](docs/SELECT-SUBSET-FT.md).

SelectVariants sample selection now supports ordinary SNPs with two ALT alleles while retaining all ALT and recomputing per-ALT counts. Unused-ALT removal remains refused. [Usage, original counterexamples and scope](docs/SELECT-SUBSET-MULTIALLELIC.md).

SelectVariants sample subsetting now accepts up to128 input samples, reordered sample columns and sparse selections, with original-compatible AF formatting. [Command, resource bound and exhaustive count evidence](docs/SELECT-SUBSET-COHORT.md).

SelectVariants sample subsetting now re-encodes AD/GQ/PL as well as GT/DP, with original-compatible missing fields and GQ capping. [Verified scope and command](docs/SELECT-SUBSET-FORMAT.md).

SelectVariants now supports a strict `-sn` proper sample subset for plain, diploid biallelic SNP VCFs (2–3 input samples), including AC/AN/AF/DP rewriting and original-count retention. [Command and exact scope](docs/SELECT-SAMPLE-SUBSET.md).

SelectVariants now supports `--ignore-non-ref-in-types` for SNP/indel type filtering in records containing `<NON_REF>`, preserving ALT and AC/AN/AF. [Command, verified behavior and limits](docs/SELECT-NONREF-TYPES.md).

SelectVariants now supports inclusive `--min-indel-size` / `--max-indel-size` bounds through the normal CLI. [Commands, mixed-allele semantics and original comparisons](docs/SELECT-INDEL-SIZE.md).

The [pure Rust BAM-to-joint development workflow](docs/RUST-COHORT.md) now supports three to five samples at one isolated SNP, with one or two same-ALT heterozygous contributors and reference-only remaining samples. It uses the existing `rust_joint_dev` command, truthful Rust headers and explicit BAM roles. This is a strict synthetic-validated development scope, not general GATK compatibility.

The single-SNP producers now accept the [continuous BQ20–40 range and within-/between-read mixtures](docs/SINGLE-SNP-QUALITY-RANGE.md), validated at every integer and representative overlapping distributions against complete original-GATK data rows. Lower, higher and unknown quality values remain rejected. Other development bounds remain.

A [paired annotation diagnostic](docs/PAIRED-ANNOTATIONS.md) now matches94 complete gVCF data rows across12 synthetic variant samples, including nonzero RankSum and mixed-strand SB. It publishes no file and does not enable a paired joint workflow. Cross-read-group inputs explicitly reject after a reproduced reference-block PL difference.

A [bounded dangling-tail recovery algorithm](docs/DANGLING-TAIL-RECOVERY.md) now repairs the short-tail SNP assembly gap in the paired diagnostic: all eight baseline variant samples match the checked FORMAT fields. This does not open paired gVCF or joint calling; annotation identity and whole-file validation remain pending.

The [paired assembly/matrix diagnostic](docs/PAIRED-ASSEMBLY-MATRIX.md) carries source/RG/QNAME/mate identity through the shared caller. Four baseline variant samples match original six PLs and supported sample fields; four expose a short downstream-tail assembly gap. It does not publish paired gVCF or joint VCF.

A [reusable paired identity/site/reference component](docs/PAIRED-EVIDENCE.md) now validates complete nonoverlapping pairs and retains both mates for reference evidence. It is a component probe, not an open paired variant caller.

A [proper nonoverlapping paired-read audit](docs/PAIRED-SINGLE-SNP-BOUNDARY.md) now records original gVCF/joint baselines and the first Rust record-identity/statistics blocker. Paired calling remains unsupported; no FLAG rewriting or admission relaxation was used.

The existing single-SNP command also passed an [independent cold-dependency/target build audit](docs/SINGLE-SNP-COLD-BUILD.md) using standard Cargo and the lockfile. For five samples with one contributor:

```sh
cargo build --release --locked --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 1 ALT.bam REF1.bam REF2.bam REF3.bam REF4.bam
```

For two contributors, use `--contributors 2` with both same-ALT heterozygous BAMs first. Retain the [strict single-SNP development bounds](docs/RUST-COHORT.md); output must be new. The compiled command runs without Java/Python, while they remain validation tools.

The [two-SNP whole-interval producer diagnostic](docs/TWO-SNP-PRODUCER.md) matches complete per-sample gVCF rows, but its joint integration remains closed after an automatic approval rejection. It does not extend the runnable joint workflow above.

The [isolated SNP gVCF producer](docs/ISOLATED-SNP-GVCF.md), [reference-only entry](docs/REFERENCE-ONLY-BAM.md) and original-only native gVCF commands retain their separate contracts. The new Rust schema is explicitly selected; unknown or mixed provenance is rejected.

For three to five native gVCFs with one to five separated SNPs, the existing [cohort multi-site developer command](native-gvcf-oracle/COHORT-MIXED.md) now offers `joint-mixed`: one invocation handles single-ALT, two-ALT full-retention and single-retained-ALT sites, with strict limits and all-or-nothing output.

For two existing native gVCFs, try the bounded [unified joint development command](native-gvcf-oracle/NATIVE-JOINT-DEV.md): explicit `snp`, `insertion`, `deletion` or `deletion-snp` profiles, with existing strict input limits and no automatic fallback. This is a Cargo example, not a registered production command.

For the isolated bounded caller developer example, see the [standard Cargo cold-build guide](docs/STANDARD-CARGO-BUILD.md) and [strict input/output contract](docs/DEVELOPER-ENTRY.md). This is not a registered HaplotypeCaller command.

A new reusable [PairHMM likelihood foundation](docs/PAIRHMM.md) matches the pinned exact-log reference engine on a documented bounded input domain. It is exposed as a Rust library and developer example, not an implemented HaplotypeCaller. A separate [quality-capping stage](docs/CALLER-QUALITY.md) now feeds this core. A bounded [terminal soft-clipping stage](docs/READ-CLIPPING.md) now precedes quality capping. A bounded [ordinary activity-probability smoothing unit](docs/ACTIVITY.md) is also available. A [forced region-partitioning and padding stage](docs/ACTIVITY-REGIONS.md) consumes the profile, including the new [HQ soft-clip state propagation](docs/ACTIVITY-HQ.md). A bounded [SNP likelihood evidence stage](docs/ACTIVITY-EVIDENCE.md) now has a synthetic BAM/FASTA differential path. The new [single-sample SNP activity posterior](docs/ACTIVITY-POSTERIOR.md) connects this bounded evidence to smoothing and forced regions. A bounded [unique-kmer threading graph](docs/READ-THREADING.md) now provides an independent assembly foundation with reference-path recovery. A [fixed-chain pruning and bounded candidate-path stage](docs/ASSEMBLY-PATHS.md) extends it, with a documented near-tie ordering limitation. The new [candidate/read likelihood matrix](docs/CANDIDATE-LIKELIHOODS.md) connects those candidates to the exact-log PairHMM core for explicitly prepared reads. [Likelihood flooring and fixed-error filtering](docs/LIKELIHOOD-POSTPROCESS.md) now extend that matrix pipeline. [Bounded candidate-to-reference alignment](docs/HAPLOTYPE-ALIGNMENT.md) now supplies original-checked CIGARs for substitutions and single pure short indels. [Candidate-event extraction](docs/CANDIDATE-EVENTS.md) converts supported alignments into anchored REF/ALT and coordinates, with explicit unresolved-boundary rejection. A [single-site diploid genotyping foundation](docs/DIPLOID-GENOTYPING.md) now combines supported events and haplotype likelihoods with original-checked marginalization, PL and an explicit assignment policy. An [explicitly experimental one-record VCF export](docs/EXPERIMENTAL-VCF.md) now exposes those supported fields, with reproducible synthetic examples and unavailable annotations omitted. A [bounded BAM/FASTA bridge](docs/BAM-EXPERIMENTAL-VCF.md) now reaches that VCF export for explicit regions and exact-span unpaired high-quality reads. General read-derived activity/HQ inference, region-to-assembly read attachment, streaming region readiness, complete assembly, full record-aware clipping, PCR/DRAGstr adjustments and full caller genotyping remain outstanding.

Independent experimental Rust compatibility project targeting GATK 4.7.0.0. **Not a complete or perfect replica.** Also includes header-only MakeVcfSampleNameMap and SAM/BAM GetSampleName slices. Implements a restricted VariantsToTable standard-field/INFO export and CountVariants for local plain/indexed-BGZF VCF (plus an explicit unindexed gzip counting extension), with differential coverage for allele, quality and END boundaries.

`SelectVariants`, `VariantFiltration` and `GatherVcfs` write native standard BGZF when the output ends in `.vcf.gz` (including `.g.vcf.gz`). Compression uses the existing pure-Rust backend; default paths retain their 64 MiB uncompressed output budget, while explicitly supported streaming modes use bounded disk staging. Keep automatic output indexing explicitly disabled. Native `IndexFeatureFile` separately builds default TBI or explicit `--rust-index-format CSI` for sorted standard-BGZF VCF within the documented parser limits. HTSlib validates native CSI queries; GATK 4.7.0.0 CSI-only VCF reading is not claimed. See [CSI workflow](docs/CSI-WORKFLOW.md) and [capacity limits](docs/CSI-CAPACITY.md).

```sh
./target/release/gatkrs SelectVariants -V input.vcf -O selected.vcf.gz \
  -OVI false --add-output-vcf-command-line false
# Create a native TBI before tools that require it:
./target/release/gatkrs IndexFeatureFile -I selected.vcf.gz
```

`GatherVcfs` now joins already ordered same-sample VCF/gVCF shards (plain or standard BGZF) into one VCF (plain or BGZF). It retains genotypes/likelihoods and uses atomic publication; it does not sort, jointly genotype or combine overlapping samples. Missing input indexes are allowed; an existing TBI is checked. The output is capped at 64 MiB.

```sh
./target/release/gatkrs GatherVcfs -I chr1.g.vcf.gz -I chr2.g.vcf.gz \
  -O gathered.g.vcf --CREATE_INDEX false
```

Supply shards in their header dictionary's contig order. Headers must agree except GATK command-line provenance, and sample names must already be sorted ASCII. Automatic output index generation, input lists and automatic reordering remain unsupported. See the detailed compatibility contract and `scripts/gather_*` validation runners.

The ninth command slice, `VariantFiltration`, supports common scalar hard-filter thresholds on QUAL, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum and DP. It changes FILTER while retaining all records and sample payloads. It is a restricted numeric evaluator, not general JEXL; see the compatibility contract for explicit differences and limits.

```sh
./target/release/gatkrs VariantFiltration -V selected.vcf -O filtered.vcf \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --filter-expression 'QUAL < 30.0' --filter-name QUAL30 \
  -OVI false --add-output-vcf-command-line false
```

```sh
./scripts/cargo-local build --release --locked
./target/release/gatkrs CountVariants -V input.vcf -O count.txt
./scripts/cargo-local test
python scripts/differential.py
python scripts/compressed_differential.py
python scripts/index_differential.py
python scripts/interval_differential.py
python scripts/interval_safety.py
python scripts/multi_interval_differential.py
python scripts/compressed_output_safety.py
```

The local wrapper uses the project-isolated Rust installation (.cargo/.rustup), without changing global PATH. On another machine with Rust installed, use `cargo build --release` and `cargo test` directly. The differential runner currently uses the isolated wrapper; restore the pinned official JAR before running it (see scripts/fetch-oracle.py). Python 3 and Java are test-only prerequisites; the Rust binary does not invoke GATK or Java. No public repository was created.

See docs/COMPATIBILITY.md for supported behavior and implementation order, docs/DEPENDENCIES-AND-LICENSES.md for the initial dependency audit, docs/tool-inventory.json for public commands, docs/upstream-lock.json for immutable reference hashes, and docs/differential-results.json for observed results.

Local source and reference downloads are deliberately separated. Official source snippets, tree metadata and binary are in ignored upstream/. Generated test working files/logs are in ignored tests/work/. Checkpoint status is recorded in docs/STATUS.md.

Compressed inputs require a readable, structurally valid `.tbi` by default. The implementation checks standard VCF TBI structure but still counts sequentially; closed-coordinate interval union filtering is supported by a full scan. Indexed seeking, virtual-offset validation and index/data consistency checks are not implemented. Empty and CRC-damaged indices are rejected even though the tested upstream accepts them.

Explicit extension: CountVariants-only `--rust-allow-unindexed-compressed` bypasses index requirements and validation for sequential gzip/BGZF counting. It is not a GATK argument. Dependency licenses and resource limits are recorded in docs/DEPENDENCIES-AND-LICENSES.md.

Multi-interval example (standard BGZF with an adjacent valid TBI and simple VCF contig ID/length headers):

```sh
./target/release/gatkrs CountVariants -V input.vcf.gz -L chr1:100-200 -L chr1:300-400 -O count.txt
```

Repeated `-L`/`--intervals` arguments in `contig` or `contig:start-end` syntax select their union by default; `-isr INTERSECTION` intersects groups after padding. Intersection file groups must currently be sorted, non-overlapping and single-contig. Compressed BED, BED7–12, other unsupported interval-file formats, single-position shorthand, unrestricted intersection groups, ordinary gzip inputs and combining intervals with the unindexed extension are explicitly rejected. All records are parsed; corruption outside the selected interval can fail the command. See the compatibility contract for exact restrictions.

Original small upstream fixtures have been checked locally: the three no-interval inputs produce 26. Whole-contig `-L 1` produces 14 on the BGZF conversion of the dictionary fixture. The original plain-VCF/linear-Tribble interval case also returns 14; see docs/upstream-countvariants-results.json.

Plain VCF intervals require an adjacent **TIDX v3 linear or interval-tree** `.idx`; other Tribble types are rejected. File size and block bounds are checked. Per-contig record counts are checked only for linear indices; tree indices do not contain those counts. This is partial consistency checking, not proof of index identity. Run `python scripts/plain_interval_differential.py` for the synthetic consistency cases.

Local BED3–BED6 files can be mixed with literal selections: `-L regions.bed -L chr1:100-200`. BED is zero-based, end-exclusive; the union selects overlapping records. Empty BED contributes no intervals and, if no other intervals are supplied, GATK-compatible behavior counts all records with an explicit stderr notice. Limits are 8 MiB and 100,000 intervals per file. See docs/bed-differential-results.json and docs/bed-safety-results.json.

`-ip N` / `--interval-padding N` expands selected literal/BED intervals before overlap counting. Negative values behave as zero, as observed upstream. Original intervals must still be valid; coordinate-overflow-risk padding is explicitly rejected. Exclusion padding and non-union interval rules remain unsupported.

`VariantsToTable` exports explicit CHROM, POS, ID, REF, ALT, QUAL and FILTER columns plus exact INFO names from local plain or indexed standard-BGZF VCF 4.0–4.2:

```sh
./target/release/gatkrs VariantsToTable -V input.vcf -O table.tsv -F CHROM -F POS -F REF -F ALT -F AC -F AF
```

Repeated fields preserve order and duplicates. Default export excludes filtered records; `--show-filtered` (alias `-raw`, optional true/false) includes them. Allele-specific arguments and breakends are explicitly unsupported; supported interval selection is described below. Tables are buffered up to 64 MiB to preserve existing output on parse failures. This is a limited command slice, not whole-command compatibility. See `docs/table-differential-results.json`.

INFO values are exported as text, preserving numeric spelling and comma lists. Absent fields become `NA`; explicit dot and empty values become `.`. `--error-if-missing-data` (alias `-EMD`, optional true/false) fails on absent fields in emitted records. Bare declared flags and undeclared keys render `true`; bare declared non-flags render `.`. See `docs/info-differential-results.json` for the tested distinctions, including Flag `=0`. This does not validate INFO types/cardinality or decode percent escapes.

Multi-sample export supports repeated `-GF/--genotype-fields GT`, `DP`, `GQ`, `AD` and `PL`, alone or combined with `-F`. Samples are sorted by ASCII name; genotype columns follow site columns, named `sample.field` (spaces become underscores). GT is rendered using allele strings in original order. DP/GQ are normalized numerically. Missing attributes yield NA or fail with -EMD; no-call GT remains dot notation. Non-ASCII sample names in -GF export and hexadecimal GQ syntax remain unsupported; custom fields are described below.

```sh
./target/release/gatkrs VariantsToTable -V cohort.vcf -O cohort.tsv -F CHROM -F POS -GF GT -GF DP -GF GQ -GF AD -GF PL
```

AD/PL export normalizes signed integer arrays and preserves element order. Matching the fixed official GATK, an invalid element makes the entire attribute missing (`NA`, or an error under `-EMD`); array length is not checked against allele count/ploidy. This is extraction, not a genotype-likelihood validator.

`--split-multi-allelic` (alias `-SMA`, optional true/false) emits one row per ALT. Standard site columns and GT are repeated; INFO/AD/PL lists split only when their actual element count equals the ALT count. This follows the observed GATK table behavior, not full biallelic VCF/genotype decomposition. Reference-only records emit no rows. See the compatibility contract for zero-ALT validation and list-length caveats.

`--moltenize` (alias `-moltenize`, optional true/false) writes the four-column long format `RecordID`, `Sample`, `Variable`, `Value`. Site fields use sample label `site`; genotype fields retain sorted sample order. It combines with `-SMA`: split rows share the original input record ID. Filtered-out records do not consume IDs; reference-only records accepted by the filter still consume an ID even if splitting emits no rows.

CountVariants and VariantsToTable use a shared sequential input layer. `VariantsToTable -V input.vcf.gz` requires standard BGZF framing and an adjacent readable VCF TBI; ordinary indexed gzip is rejected. Index structure is checked, but offsets/data identity are not verified or used for seeking. CRC failures are rejected before publishing output even where the tested official GATK accepts them. Table intervals and the CountVariants-only unindexed extension remain unsupported in table mode.

`MakeVcfSampleNameMap` reads single-sample headers from local plain/gzip/BGZF VCF without an index:

```sh
./target/release/gatkrs MakeVcfSampleNameMap -I sample1.vcf -I sample2.vcf.gz -O samples.tsv
```

Matching the bundled Picard implementation, output is **path first, sample name second**, with no header. Repeated identical paths collapse; distinct paths sharing a sample remain and warn. Rust sorts output paths; GATK's HashMap order can differ. This command reads headers only and does not validate variant records. An existing compressed TBI is validated; plain IDX sidecars are ignored. It supports -I/--INPUT, -O/--OUTPUT and INPUT=/OUTPUT= syntax. URI/BCF inputs, complete VCF header validation and generic Picard options are unsupported. See docs/sample-map-source.json for the separate Picard MIT license/provenance.

Additional command: `GetSampleName -I input.sam -O sample.txt [-encode]` reads one local uncompressed SAM header and emits distinct sample names in encounter order. Standard-BGZF BAM headers are also supported; CRAM, gzip-SAM and merged inputs remain unsupported; see docs/COMPATIBILITY.md for strict header and output-protection differences.

Derived variant properties: `VariantsToTable -V input.vcf -O properties.tsv -F TYPE -F EVENTLENGTH -F TRANSITION -F MULTI-ALLELIC`. Split output retains original-site properties; symbolic event length follows the original getter, not END/SVLEN. See the compatibility contract for details.

Genotype summary fields: `VariantsToTable -V input.vcf -O counts.tsv -F HET -F HOM-REF -F HOM-VAR -F NO-CALL -F VAR -F NSAMPLES -F NCALLED`. NCALLED follows GATK (total minus fully uncalled), so partial/missing-GT samples count toward it.

Interval table export: `VariantsToTable -V input.vcf.gz -O selected.tsv -L chr1:100-200 -F POS -F HET`. Supports repeated interval/BED unions and padding through shared CountVariants logic; requires TBI or supported plain linear/interval-tree IDX and uses a full-file scan. Restricted `-isr INTERSECTION` shares the same grouped-coordinate implementation; see the compatibility contract.

Exclude regions with `-XL/--exclude-intervals` (repeatable literal/BED); `-ixp/--interval-exclusion-padding` expands exclusions independently of `-ip`. These options apply to CountVariants and VariantsToTable. Exclusion-only selection uses the VCF dictionary as the initial territory; removing all territory is an error, while spanning variants survive if any selected base remains.

Canonical Picard `.interval_list` files are supported for `-L` and `-XL` in both commands: local uncompressed UTF-8, SQ dictionary and five tab-separated columns with 1-based closed coordinates. Files are capped at 8 MiB and 100000 intervals/sequences. Missing dictionary entries are rejected rather than silently dropping rows; see compatibility notes for stricter parsing differences.

Additional genotype fields: `-GF FT -GF PS -GF PID -GF PGT`. Unfiltered FT exports as NA; phasing fields retain textual representation. These fields remain scalar in split output. Exact textual custom FORMAT fields are also supported; full genotype-schema validation is not implied.

Custom genotype annotations: use exact selectors such as `-GF MIN_DP -GF RGQ -GF SB -GF GP -GF caller.tag`. Extended values retain their text, including comma lists, rather than receiving special-field numeric conversion. GL inputs convert to PL through the shared decoder; selecting GL itself follows original missing-field behavior.

`VariantsToTable -F SAMPLE_NAME` exports the first sample in VCF header order, preserving spaces/Unicode and repeating it across split rows. All samples are decoded for emitted rows; sample-free records fail with exit 3. Duplicate sample names remain unsupported; GL inputs are decoded within the documented likelihood limits. Sample-order-dependent eager decoding now follows the pinned codec; see the compatibility contract for remaining decoder limits.

Shared VCF parsing eagerly validates genotypes when sample names are not already in Java UTF-16 lexical order, matching HTSJDK 5.0.0. This applies to CountVariants and VariantsToTable before filtering or interval selection; sorted headers retain lazy decoding. Existing GL array-size, hexadecimal numeric and FT token-budget restrictions also apply to this eager path. The reader still scans the full file, including outside selected intervals.

GQ conversion follows the measured Java rounding/long-to-int behavior, including NaN, signed infinity, large decimal values and floating suffixes. Values narrowing to -1 become missing; a repeated missing-sentinel GQ clears its predecessor. See the compatibility contract for examples and remaining syntax limits.

Legacy GL inputs can be exported with `-GF PL`: log10 likelihoods are normalized and converted to phred integers, with explicit PL taking precedence. GL decoding is capped at 100000 values per field; hexadecimal floats remain unsupported. Missing and malformed-array behavior is covered by pinned-oracle tests.

INFO prefix selection: `VariantsToTable -V input.vcf -O annotations.tsv -F CHROM -F POS -F 'AS_*'`. A wildcard produces one column containing sorted, deduplicated matched values; it does not expand into named columns. Use `-F '*'` for all INFO values. Lists use Java-style bracketed rendering, missing matches yield NA even with -EMD, and split output repeats the whole string. Only a single terminal star on INFO selectors is supported; -GF wildcards remain unsupported. The decoded wildcard match set is capped at 100000 keys.

QUAL export: `VariantsToTable -V input.vcf -O quality.tsv -F CHROM -F POS -F QUAL`. This uses the original getter's numeric scaling and Java-style decimal/scientific display, rather than preserving raw spelling. Missing QUAL exports -10.0, including with -EMD. Nonzero subnormal results are explicitly rejected for QUAL display; existing input numeric grammar limits remain. See the deterministic 2661-record floating-point comparison in the test evidence.

Automatic site export: omitting both -F and -GF selects the seven standard columns and declared INFO fields in header order. Header discovery is bounded to 8 MiB and replays the original stream for validation. Declared FORMAT columns are also discovered: GT first, then remaining declarations, with samples sorted as in explicit -GF. GL declarations without PL append an implicit PL output column, matching the original header repair.

GL selection follows the original internal representation: `-GF GL` yields NA (or a missing-data error with -EMD), while `-GF PL` yields converted likelihoods. Automatic discovery retains the declared GL column and appends PL only if absent; an existing PL declaration keeps its order. The VCF itself is not rewritten.

GetSampleName additionally supports bounded local standard-BGZF BAM headers, including binary reference dictionary checks. It does not inspect the alignment body; CRAM and nonstandard BGZF headers remain unsupported. See the BAM compatibility section for resource and encoding restrictions.

`CountReads -I input.bam [-O count.txt]` now traverses one local standard-BGZF BAM through EOF with the fixed GATK default well-formed-read filter. It validates bounded record layouts, CIGAR and auxiliary payloads before emitting a count. This is a sequential BAM slice: no SAM/CRAM counting, custom filters or variant calling; milestone 42 adds BAI interval queries described below. See the compatibility contract for malformed-input differences and limits.

Reference extraction: `FastaReferenceMaker -R reference.fa -O subset.fa -L chr1:100-200 --line-width 60`. Requires matching `.fai` and `.dict`, audits reference layout, then seeks using FAI offsets. Outputs FASTA plus `.fai` and `.dict` with compatible M5 values. Plain `.fa/.fasta/.fna` only; output paths must be new; total selected bases <=64 MiB. Whole-reference validation precedes indexed reads, so startup is linear in reference size. See the reference section of docs/COMPATIBILITY.md for exact restrictions.

`Pileup -I reads.bam -R reference.fa -O pileup.txt` combines the BAM and reference readers to emit GATK-compatible per-position reference bases, read bases and qualities. Omitting -R emits N reference bases. Current scope is one named sample, coordinate-sorted passing reads, default filters, optional repeated -L/--intervals backed by BAI/CSI, and a two-million-reference-position-contribution limit. It includes CIGAR and paired-read adapter handling; see docs/COMPATIBILITY.md for exact scope and deliberate failure-output differences.

Indexed BAM counting: `CountReads -I reads.bam -L chr1:100-200 -L chr1:180-300 -O count.txt`. Rust natively reads BAI and CSI, selects bins, merges candidate chunks, and seeks by BGZF virtual offset without launching external tools. Supply exactly one of `reads.bam.bai`, `reads.bai`, `reads.bam.csi`, or `reads.csi`; multiple sidecars are explicitly rejected. Repeated/overlapping intervals count each physical read once. CSI supports variable bin geometry and positions beyond BAI's 2^29 range, within the supported BAM i32 coordinate limit. Both indexes lack a BAM identity digest: structural checks cannot prove a stale/mismatched index is complete or correct. BAM index creation, BCF, -L unmapped, and interval padding/exclusion/intersection for CountReads remain unsupported. VCF CSI generation and explicit streaming VCF scans are separate supported extensions; CountVariants still requires TBI by default and has no VCF CSI input mode. See the compatibility contract for format/resource bounds.

Indexed pileup: `Pileup -I reads.bam -R reference.fa -L chr1:100-200 -L chr1:180-300 -O region.pileup`. The shared native BAI/CSI reader seeks candidate chunks, and pileup output is clipped to the union of requested positions. Repeated/overlapping intervals do not duplicate observations. BED and canonical interval_list are supported; an explicitly empty interval collection fails with exit 3 while preserving old output. Multi-sample output, interval exclusions/padding/intersection and custom downsampling remain unsupported. Selected terminal-deletion reads are still rejected even where GATK can emit an earlier interval; see the recorded compatibility differences.

Quality-controlled BAM workflows: both `CountReads` and `Pileup` accept additive `-RF` / `--read-filter`. For example, `Pileup -I reads.bam -L chr1:100-200 -O region.pileup -RF MappingQualityReadFilter --minimum-mapping-quality 20 -RF MappingQualityAvailableReadFilter -RF ReadLengthReadFilter --min-read-length 50 --max-read-length 300`. The same rules apply to sequential, BAI and CSI traversal. MAPQ bounds are inclusive (minimum defaults to 10, maximum is absent); MAPQ 255 passes a range unless excluded explicitly by `MappingQualityAvailableReadFilter`. Read length means stored sequence length, including soft-clipped and inserted bases, rather than reference span. `ReadLengthReadFilter` requires a maximum and defaults its minimum to 1. Existing tool defaults remain active; disabling/inverting filters and arbitrary GATK filters are not supported.

## SelectVariants slice

```sh
./target/release/gatkrs SelectVariants -V sites.vcf -O snps.vcf \
  -select-type SNP --exclude-filtered \
  -OVI false --add-output-vcf-command-line false
```

Supports repeated type inclusion/exclusion and ALL/BIALLELIC/MULTIALLELIC restrictions on local sites-only VCF or VCF with sorted, unique ASCII sample names, including indexed standard BGZF input. All samples and original FORMAT payloads are retained; no sample subsetting is performed. Output is plain VCF, preserves input metadata and record text, and is bounded to 64 MiB. Unlike GATK, it does not regenerate canonical annotation headers or format values. Unsorted/non-ASCII/duplicate sample names, sample subsetting, breakends, interval selection, expressions, compressed output and output indexing are explicitly unsupported. See the detailed contract and measured header differences in docs/COMPATIBILITY.md. Native BAM BAI/CSI support in CountReads/Pileup is unchanged; this command does not add VCF CSI support.

To emit only polymorphic sites using all supported samples, add `--sites-only-vcf-output --exclude-non-variants`. This removes FORMAT/sample columns after selection; ALT and INFO (including AC/AF/AN) remain unchanged. Genotype-based selection currently requires sites-only output because canonical genotype rewriting is not yet implemented. See the measured genotype-filter and spanning-deletion semantics in the compatibility contract.

SelectVariants also accepts repeated `-ids/--keep-ids` and `-xl-ids/--exclude-ids` with literal IDs or local `.list`/`.args` files. Matching is case-sensitive against semicolon-separated ID tokens. Exclusion takes precedence; input records, alleles, genotypes and annotations are not remapped or recalculated. Each collection is bounded to 100,000 distinct IDs and 8 MiB of retained ID text; each list file is limited to 8 MiB.


VariantFiltration milestone 56: `python scripts/filtration_differential.py` checks paired scalar filters against the hash-pinned GATK, including original tetraploid input and synthetic BGZF, then compares SelectVariants -> VariantFiltration -> VariantsToTable. Semantic record/header comparisons and intentional QUAL/table FILTER-order differences are classified explicitly. `python scripts/filtration_safety.py` tests unsupported expressions/schema/name collisions, malformed late records, output aliases/sidecars and 64 MiB output protection. Both run in `python scripts/full_regression.py`. Original fixture prerequisites and licenses remain those in select-samples-assets.json.

Command inventory classifications were reconciled to the actual 11 partial dispatch entries; see [TOOL-INVENTORY.md](docs/TOOL-INVENTORY.md). Diagnostic examples/libraries are not additional implemented upstream commands, and command counts are not an overall completion percentage.

Native BAI/CSI querying is now available in the experimental BAM-to-VCF example through [mandatory full-scan audit mode](docs/BAM-INDEXED-VCF.md); this validates evidence completeness without claiming speedup or general caller compatibility.

The experimental bridge additionally supports [bounded partial aligned reads](docs/BAM-PARTIAL-VCF.md) via `--partial-aligned`, with original-checked clipping and BAI/CSI audit equivalence.

A separate [bounded internal-indel clipping mode](docs/BAM-INDEL-VCF.md) extends partial-read input when both gap flanks survive; indel-boundary cuts remain unsupported.

A standalone [known-pair overlap quality component](docs/FRAGMENT-QUALITY.md) matches the original single-M domain; it does not yet enable paired-read calling.

An independent [strict BAM fragment diagnostic](docs/BAM-FRAGMENTS.md) now checks primary paired records and interval/index visibility; default calling remains unchanged.

An opt-in [exact-span paired BAM-to-VCF experiment](docs/BAM-PAIRED-VCF.md) now connects strict mate identity and overlap-quality adjustment; default behavior and general paired-caller limitations remain.

The explicit [partial-region paired experiment](docs/BAM-PARTIAL-PAIRED-VCF.md) supports adapter-free complete single-M pairs with original-checked clipping/order/quality handling.


A separate [multi-region SNP experiment](docs/BAM-MULTI-REGION.md) now connects whole-small-contig BAM activity, assembly and genotyping. It emits one SNP per active core and rejects incomplete mismatch coverage; it is not complete HaplotypeCaller.


The explicit [`--multi-snps` regional extension](docs/REGIONAL-SNPS.md) now supports multiple biallelic SNPs in one active core using complete haplotype likelihood rows. Default limits and fail-closed coverage remain; this is component-validated experimental calling, not full HaplotypeCaller.


An [actual full HaplotypeCaller comparison](docs/HAPLOTYPECALLER-E2E.md) now records default and controlled commands from identical synthetic BAM/FASTA, with every VCF field before/after repair. The explicit `--caller-fixed-likelihoods` option fixes a measured PL flooring gap; remaining default-PCR and missing-confidence/annotation differences are documented.


An explicit [PCR error model](docs/PCR-ERROR-MODEL.md), selected with `--pcr-model CONSERVATIVE`, repairs the prior default-PCR PL residual. Repeat/quality arrays match original methods; full-command comparisons retain a separate right-boundary k-setting residual and long-repeat refusal. Default NONE behavior is preserved.

Milestone 88: mixed SNP/short-indel calling remains blocked; joint assembly evidence and actual original command comparisons are documented in docs/MIXED-EVENT-ACCEPTANCE.md. No production option or default changed; normalized overlapping-event acceptance is unverified.

Milestone 89 adds experimental disjoint mixed-event diagnostic components (`--mixed-events`), not a mixed BAM caller. See docs/MIXED-EVENT-MAPPING.md for per-field full-command differences, normalized overlap refusal and the multiallelic boundary blocker. Existing defaults remain unchanged.

Milestone 90: actual full-command traces locate mixed PL preparation/normalization differences; bounded GQ/AD diagnostics are opt-in with `--mixed-events --annotations`. See docs/MIXED-PL-TRACE.md. Mixed BAM-to-VCF remains refused, with no default changes.

Milestone 91 provides an independent **test-only** BAM mixed-candidate audit. The release gate fails on two controlled repeat-insertion PL differences; no public mixed-calling opt-in is enabled. See docs/INDEPENDENT-MIXED-AUDIT.md for scope, negative cases and reproduction.

Milestone 92 traces the two residual PL failures to differing candidate-window lengths and PairHMM initialization, not a rounding implementation bug. No tolerance or public mixed opt-in is added. See docs/MIXED-ROUNDING-ROOT.md for exact-stage and rounding-boundary evidence.

## Acknowledgments

ChatGPT (OpenAI) assisted with implementation, testing, documentation, and code review.

## Whole-project coverage

The [current command audit](docs/TOOL-INVENTORY.md) reconciles all 312 visible pinned GATK commands against the actual Rust dispatcher: 12 partial same-name entries, three explicitly experimental HaplotypeCaller/CombineGVCFs/GenotypeGVCFs entries, one Rust-only workflow, and no fully implemented command. [CombineGVCFs requires opt-in](docs/COMBINE-EXPERIMENTAL.md) and accepts the verified two-sample single-SNP original gVCF slice, or explicitly `--rust-input-mode rust-pair` for the separately verified Rust SNP/reference pair. [GenotypeGVCFs also requires opt-in](docs/GENOTYPE-EXPERIMENTAL.md) for bounded merged gVCF input. [HaplotypeCaller has a separate opt-in isolated-SNP gVCF contract](docs/HAPLOTYPE-EXPERIMENTAL.md), not a general caller or integrated BAM-to-joint pipeline. See the [machine-readable matrix](docs/command-coverage.json) for material parameter/format gaps, differences and evidence. Command counts are not a completion percentage.

Current core-command handoff: [read-only contract audit](docs/CORE-HANDOFF-AUDIT.md) distinguishes the original-gVCF merge→genotype intersection from the still-unconnected public Rust caller output. No three-command compatibility is claimed.

HaplotypeCaller also has a separately selected [reference-only block experiment](docs/HAPLOTYPE-REFERENCE-EXPERIMENTAL.md) via `--rust-reference-only true`; it preserves the existing strict pure-reference contract and remains independent of SNP failure handling. The explicit Rust-pair merge mode is separate; its saved output is now accepted only with GenotypeGVCFs `--rust-input-mode rust-pair`, verified against six frozen original final outputs. This is artifact handoff validation, not a new cold BAM-to-joint run.

[Two-sample Rust producer audit](docs/RUST-PAIR-CONTRACT.md): natural same-reference/same-interval saved pairs exist, but their pair-level original merge/final baseline and faithful merged-reader schema are not established; public Combine admission remains unchanged.

[Independent original three-pair baseline](docs/ORIGINAL-RUST-PAIR-BASELINE.md) now records CombineGVCFs/GenotypeGVCFs results at reference depths1/3/8 in both orders. This baseline now also validates the explicit Rust-pair merge mode; it is not a three-command pipeline release.

[Independent installed three-stage acceptance](docs/THREE-STAGE-COLD.md) now verifies six fresh unpaired single-SNP/pure-reference chains (three saved depths, both merge orders): 24 stage outputs match frozen original data rows. This narrow cold run uses a fresh install/target and empty runtime PATH outside the repository; it does not expand any input contract.

The experimental CombineGVCFs and GenotypeGVCFs profiles now also accept [bounded standard BGZF gVCF inputs with TBI](docs/CORE-BGZF-INPUT.md); outputs remain ordinary text, with full scans and no claim of index/data association validation.

The two experimental core commands also support [native BGZF output handoff](docs/CORE-BGZF-OUTPUT.md), with explicit separate IndexFeatureFile operations and HTSlib query verification; automatic indexing remains disabled.

The experimental core commands additionally offer [explicit CSI-only gVCF input](docs/CORE-CSI-INPUT.md), retaining existing small-reference/variant limits. This is a Rust input extension, not long-chromosome caller support.

[Core indexed-reference contract audit](docs/CORE-REFERENCE-CONTRACT.md) locates the independent FASTA-size, absolute-coordinate and reference-identity blockers. No long-reference core mode is enabled; CSI structural input support does not lift these restrictions.

A limited [GenotypeGVCFs indexed-reference mode](docs/GENOTYPE-INDEXED-REFERENCE.md) now verifies one contig up to 16384 bases through a full streaming FASTA/FAI/dictionary scan followed by absolute REF fetches; Combine and caller limits remain unchanged.

The [shared bounded-reference component](docs/CORE-REFERENCE-COMPONENT.md) now supplies the existing Genotype path and independently verifies absolute coordinate access. Combine indexed-reference admission remains closed pending a qualifying naturally matched long-reference pair baseline.

[Region-extracted core gVCF audit](docs/CORE-REGION-INPUT.md) documents a standard bcftools overlap-input incompatibility; no additional core input mode is enabled.

[Genotype single-window input](docs/GENOTYPE-REGION-INPUT.md) supports the verified original merged region profile only with indexed-reference opt-in; Combine remains unchanged.

[Explicit single-window Combine → Genotype](docs/COMBINE-REGION-INPUT.md) now handles the verified original region pair with unequal outer coverage, preserving missing sample evidence and truthful Rust provenance.

[Explicit three-sample Combine](docs/COMBINE-THREE-SAMPLE.md) supports the verified single-SNP original-producer cohort; independent public Genotype still refuses three-sample merged input.

[Independent three-sample Genotype](docs/GENOTYPE-THREE-SAMPLE.md) now consumes the validated original/native merged single-SNP files via explicit opt-in, without reading single-sample inputs or remerging.

[Explicit four/five-sample core modes](docs/CORE-FOUR-FIVE-SAMPLES.md) extend the independently validated plain single-SNP Combine and merged-file Genotype commands along the sample axis only.

[Four/five-sample BGZF handoff](docs/CORE-COHORT-BGZF.md) adds selected TBI/CSI inputs and native compressed outputs to the existing cohort modes, with independent indexing and unchanged biological limits.
