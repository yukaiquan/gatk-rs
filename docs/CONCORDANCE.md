# Comparison with GATK 4.7.0.0

**English** | [中文](CONCORDANCE.zh-CN.md) | [README](../README.md)

What was compared, on which data, how long it took and what has not been compared yet.

**What is compared.** For each sample, `HaplotypeCaller -ERC GVCF` and GATK's `HaplotypeCaller -ERC GVCF`; then `CombineGVCFs` over the cohort's GVCFs and `GenotypeGVCFs` on the combined GVCF, each tool on its own outputs. Every record line (every line not starting with `#`) is compared byte for byte, all columns and fields included. Header lines are not compared: they carry command lines, dates and the writing program.

**Data.** Four simulated cohorts at 30x from `scripts/general/simulate_cohort.py` (two contigs of 40 kb and 25 kb, 150 bp paired reads), and two at low depth from `scripts/general/simulate_population.py`, where most variants are rare, as in a population, and some samples have no reads at a site:

| Cohort | Simulator arguments | Samples | Ploidy | Depth | Variant density |
|---|---|---|---|---|---|
| sim2 | (defaults, seed 7) | 4 | 2 | 30x | 1 per 300 bp |
| sim12 | `--samples 12` | 12 | 2 | 30x | 1 per 300 bp |
| dense | `--samples 10 --density 0.04` | 10 | 2 | 30x | 1 per 25 bp |
| hex12 | `--samples 12 --ploidy 6 --density 0.01` | 12 | 6 | 30x | 1 per 100 bp |
| low3x | `--samples 20 --lengths 60000,30000 --depth 3 --density 0.03 --seed 21` | 20 | 2 | 3x | 1 per 33 bp |
| tetra5x | `--samples 14 --ploidy 4 --lengths 40000,20000 --depth 5 --density 0.03 --seed 22` | 14 | 4 | 5x | 1 per 33 bp |

**Results** with gatkrs at 1 and 4 threads, GATK 4.7.0.0 (Java 21) and freshly simulated data (pysam 0.24.1, mappy 2.31):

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

Builds from before the low-depth cohorts were added (up to and including main `5d94942` for HaplotypeCaller, `70698c1` for the other two steps) match GATK on the 30x cohorts but not at low depth. On low3x, HaplotypeCaller differed at a few sites with almost no reads, in 4 of the 20 samples, and the joint steps in 1,242 of the 1,707 records, nearly all in the columns of samples without reads and in `InbreedingCoeff`. Rerun low-depth samples called with those builds. The rules are in the documentation of [each step](GENERAL-PIPELINE.md).

CombineGVCFs and GenotypeGVCFs were also compared on larger cohorts, both tools reading the same general-mode GVCFs. Every record was identical at 1 and 4 threads: 100 diploid samples (150 kb, 10x; 149,879 combined and 1,503 joint records), 30 diploid (600 kb, 10x; 584,380 and 3,671), 24 hexaploid (200 kb, 18x; 197,109 and 1,610) and 1,000 diploid (15 kb, 10x; 15,020 and 157).

Two more differences turned up while checking the examples of the README, and are fixed. Builds up to main `4a9f36e` called no variants at all with `-ploidy` above 8. With `--heterozygosity` or `--indel-heterozygosity` changed, HaplotypeCaller still picked its active regions with the default values, so some records of polyploid samples differed. Rerun HaplotypeCaller for samples called that way. Every record is now identical on one or two samples each at ploidy 1, 3, 4, 8, 10, 12 and 20 and at heterozygosity 0.005, 0.01 and 0.1, and in the joint steps at ploidy 10.

Reading GATK's source beside this one turned up two rare differences, both confirmed with GATK on made-up inputs and fixed. Versions up to 0.1.2 write a joint record for a site with more than 50 alleles (REF counts, `<NON_REF>` does not), which GATK passes over; if its `QD` is 35 or more, the random `QD` values of the sites after it differ too. They also keep a `QD` of exactly 35, which GATK replaces; with the default heterozygosity this hardly ever happens. Rerun GenotypeGVCFs for large cohorts; their GVCFs stay valid. Only at `-ploidy 1` can HaplotypeCaller be affected, by a site with 49 or more ALT alleles in one sample. The fixed build gives GATK's records on these inputs and on four new simulated cohorts (ploidy 1, 2 and 6, 23 samples, 303,540 records from BAM to joint VCF) at 1 and 4 threads.

A search for special cases of CombineGVCFs and GenotypeGVCFs ran each program more than 5,000 times on small random GVCFs and cohorts: ploidy 1 to 6 and mixed, 1 to 300 samples, up to 60 alternate alleles, missing, zero and very large values, headers that differ, `-L` edges inside records, and a contig of 700 Mb. Diploid cohorts that went from HaplotypeCaller through CombineGVCFs to GenotypeGVCFs had no difference, so their GVCFs and joint VCFs stay valid. Builds up to main `7c89761` differ from GATK in these cases: haploid no-calls (`.`), which became `./.`; GenotypeGVCFs on a GVCF that did not go through CombineGVCFs, if its samples are not in name order or, mostly with `-stand-call-conf` near 0, if the likelihoods of the kept alleles say nothing; GQ above 99 and other values that HaplotypeCaller does not write; and header lines when the inputs word them differently. The [remaining differences](ALGORITHMS.zh-CN.md#已知还不一样的地方) are on files that are not valid GVCFs of one reference.

Other checks behind these results:

- Threads cut the input into chunks, and GATK carries emitted deletions from one region to the next. Each chunk rebuilds that state from the regions before it, and the writer calls a chunk again from the exact state when its guess differs. The 38 samples of the 30x cohorts were also identical with 2 kb and 10 kb chunks and with the rebuild switched off (every mismatch then called again).
- A 600 Mb test chromosome (reads near 550 Mb, BAM with a CSI index): a 60 kb interval is identical to GATK at 1 and 4 threads.
- The vector kernels against their scalar versions on random inputs: PairHMM (AVX-512 and AVX2, single and double precision) on 40,000 read and haplotype pairs, Smith-Waterman (AVX-512) on about 36,000 alignments, all bit-identical. The test suite runs smaller versions (`cargo test --release`).

**Real reads.** The cohorts above have clean reads. The first comparison on a real plant sample showed 229 different records of 27,937, from how reads with soft clips, adapter or a distant mate are handled. All were fixed, and the four stretches are now identical at 1 and 4 threads, as are six simulated data sets with the features of real libraries (29 diploid, tetraploid and hexaploid samples, 6x to 60x) from GVCF to joint VCF ([causes and numbers](GENERAL-PIPELINE.md#real-reads)). GVCFs of real samples made with builds up to main `b8454dc` have these differences; make them again. Public samples of other species then showed two rarer ones, fixed after main `657b2af`: 106 of 2.1 million records in one pile-up of a 32x human sample, and `DP=0` written by CombineGVCFs at a few sites without reads, which left the joint VCF unchanged. After these fixes, eight real plant samples were identical on 21 random windows of 100 kb, at every step to the joint VCF, to GATK 4.7.0.0 and to 4.6.2.0 ([numbers](GENERAL-PIPELINE.md#eight-plant-samples)).

Two larger checks on real plant samples followed, both on AMD EPYC with AVX-512, called as diploid:

| Samples | gatkrs | GATK | Compared | Records | Different |
|---|---|---|---|---|---|
| 38, on 21 random windows of 50 kb | 0.1.2 | 4.7.0.0 | Per-sample GVCFs, from BAM and straight from CRAM | 4,909,065 | 0 |
| | | | Combined GVCF | 810,403 | 0 |
| | | | Joint VCF | 10,318 | 0 |
| 21 at very low coverage, whole chromosomes | 0.1.4 | 4.6.2.0 | Per-sample GVCFs, 780,971 of the records with a variant | 22,145,342 | 0 |

GATK read the 38 samples from BAMs cut around the windows; gatkrs read those and the CRAMs, with the same result. Of the 21 samples, 20 ran with 1 and with 2 threads and one with 1 thread. Their GVCFs from GATK existed already, so this check is against 4.6.2.0 only. A sample can be in more than one of the checks on real plants, so the numbers of samples do not add up.

For 0.1.10 the four commands from the reads to the joint VCF were compared on 32 public rice samples, MarkDuplicates among them: no difference ([numbers](GENERAL-PIPELINE.md#32-rice-samples)).

**Speed and memory** of general-mode HaplotypeCaller per sample, on a 4-core Intel Xeon VM with AVX-512 (Sapphire Rapids feature set) and 15 GB RAM. One thread runs 4 samples at a time; four threads run one sample at a time:

| Cohort | 1 thread | 4 threads | Peak memory, 1 / 4 threads | GATK 4.7.0.0 |
|---|---|---|---|---|
| sim12 | 0.5 s | 0.2 s | 35 / 56 MB | 5.7 s |
| dense | 9.3 to 9.9 s | 3.2 to 3.7 s | 40 / 58 MB | 20 s |
| hex12 | 1.5 s | 0.6 s | 41 / 99 MB | 8.2 s |

The times vary by about 10% from run to run on this VM; the dense row gives two runs. GATK's times are from the same machine with its default 4 PairHMM threads, one sample at a time ([details and history](GENERAL-PIPELINE.md#speed)). On the 600 Mb test chromosome a sample peaks at 0.27 GB with one thread and 0.81 GB with four.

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

GATK's times are single runs and include about 3 s of JVM start-up each, so on a whole genome the ratios will differ. The 1,000 samples are the 100 taken ten times under new names ([how the cohorts were made](GENERAL-PIPELINE.md#joint-steps-on-larger-cohorts)). A combined GVCF is 12% to 24% smaller than GATK's up to 100 samples, and 6% larger with 1,000.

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

- On real reads, no chromosome over 150 Mb has been compared from end to end at normal coverage, no autopolyploid sample, and nothing on a processor without AVX-512.
- The 600 Mb chromosome was compared with GATK only on a 60 kb interval: GATK 4.7.0.0 ran out of a 13 GB heap on the whole chromosome. GATK also fails to write a `.tbi` for chromosomes over 512 Mb, so run it with `--create-output-variant-index false` there.
- At normal coverage, multi-threading was checked on whole chromosomes of up to 63 Mb, not on a longer one.
- CombineGVCFs and GenotypeGVCFs have not been compared on a chromosome over 19 Mb, and no step with more than 4 threads.
- GATK's output was taken on an AVX-512 machine. The AVX2 path was checked against gatkrs's own scalar kernel with random inputs, and on AVX2-only processors against those GATK records with the small release test set. GATK itself has not been run on an AVX2-only CPU for comparison.
