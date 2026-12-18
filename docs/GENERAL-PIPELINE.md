# General pipeline (`--rust-mode general`)

The strict bounded profiles elsewhere in this repository only admit shapes that
were proven byte-identical to GATK. The general mode sits beside them and aims
at ordinary short-read data instead: any number of sites, SNPs and indels,
multi-allelic sites, any ploidy from 1 to 20. It is judged by concordance with
GATK 4.7.0.0 rather than byte identity.

The planned chain is:

1. `HaplotypeCaller --rust-mode general` : BAM or CRAM to per-sample GVCF (done).
2. CRAM input through noodles-cram (done, see below).
3. `CombineGVCFs --rust-mode general` : GVCFs to one multi-sample GVCF (done, see below).
4. `GenotypeGVCFs --rust-mode general` : the combined GVCF to a multi-sample VCF (done, see below).
5. End-to-end test and concordance report, diploid and hexaploid (done, see below).

The strict profiles and their commands are unchanged. General mode only runs
when `--rust-mode general` is given.

## HaplotypeCaller

```
gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I sample.bam -O sample.g.vcf.gz -ERC GVCF \
  [-L contig[:start-end]]... [-ploidy N] [--threads N]
```

`-ERC BP_RESOLUTION` writes one reference record per position, which is the
easiest way to compare the reference model with GATK position by position.

Input is a coordinate-sorted, indexed BAM (`.bai` or `.csi`) or CRAM (`.crai`)
with one sample, and an indexed FASTA.

### CRAM

CRAM 3.0 and 3.1 are read with noodles-cram, using the `-R` FASTA to rebuild
read bases. The reference must be the one the CRAM was written against; if its
MD5 does not match the CRAM header, the run stops with an error that says so.
CRAM 2.x is rejected with a message asking for conversion.

On the simulated cohort, converted to CRAM 3.0 and 3.1 with htslib, the GVCF
from each CRAM is identical (apart from the command line in the header) to the
GVCF from the BAM, for all four samples and for `-L` intervals, at the same speed.
Output is a bgzipped GVCF with a tabix index (CSI for very long contigs), or
plain text when `-O` does not end in `.gz`.

### What it follows from GATK 4.7

- Read filters and downsampling defaults, activity profile, active regions and padding.
- Local de novo assembly (read-threading graph, kmer 10 and 25 with GATK's fallbacks, chain pruning, up to 128 haplotypes from each kmer size, as GATK keeps them per graph), haplotype events, PairHMM read likelihoods.
- Poorly modeled read filter: a read is dropped when its best haplotype log10 likelihood is below `-4 * min(2, ceil(0.02 * length))`.
- Realignment of each read to its best haplotype (Smith-Waterman 10/-15/-30/-5, SOFTCLIP, left-aligned); leading and trailing insertions become soft clips, as in GATK.
- Genotyping with Dirichlet allele frequency priors (`--heterozygosity`, `--indel-heterozygosity`), any ploidy, QUAL from the AF calculator, `MLEAC`/`MLEAF`, `ExcessHet`.
- Annotations: `BaseQRankSum`, `MQRankSum`, `ReadPosRankSum` (with GATK's soft-clip-aware read position), `RAW_MQandDP`, `DP`, `AD`, `SB`.
- Multi-allelic ALT order by haplotype length then bases.
- Java `%.Nf` number formatting (half-up on the shortest decimal form).
- Reference confidence model: `<NON_REF>` likelihoods, GQ bands, per-position DP and AD with GATK's base-quality cutoff, the indel-informative read test, and the difference between assembled and pre-assembly reads around variants.

### Concordance with GATK 4.7.0.0

Simulated diploid cohort (`scripts/general/simulate_cohort.py --ploidy 2 --samples 4`,
two contigs, about 65 kb, about 30x paired-end). GATK GVCFs were made with
`gatk HaplotypeCaller -R ref.fa -I S*.bam -O S*.g.vcf.gz -ERC GVCF`, then
compared with `scripts/general/compare_gvcf.py`.

| Sample | Variant records (both) | Same alleles | Same GT | Same PL | Same AD | Whole line same | Reference positions with same GQ band |
|---|---|---|---|---|---|---|---|
| S0 | 156 | 156 | 154 | 156 | 156 | 152 | 64747 / 64748 |
| S1 | 158 | 158 | 156 | 156 | 158 | 151 | 64737 / 64743 |
| S2 | 150 | 150 | 150 | 148 | 150 | 145 | 64734 / 64754 |
| S3 | 157 | 157 | 157 | 157 | 157 | 153 | 64745 / 64749 |

No sample has a variant or reference position that only one tool emits.

The remaining differences are:

- **Phasing.** GATK writes `PGT`/`PID`/`PS` and phased genotypes (`0|1`) for nearby variants on the same haplotype. General mode writes unphased genotypes; the alleles, PL and AD agree. This accounts for the "Same GT" gaps.
- **Rank sums at a few sites** (for example S0 chr1:3095, chr2:5201): `BaseQRankSum` or `ReadPosRankSum` differ in the second or third decimal, because one read's rank differs.
- **PL off by one or a few** at three sites (S1 chr1:3792 and chr1:30321, S2 chr1:17407), and one indel (S2 chr1:8737) with PL about 9 higher.
- **Reference model near two homopolymer indels** (for example S0 chr1:17408): GQ and AD differ by one read at one or two positions.

Hexaploid (`-ploidy 6`) runs and genotypes all six-copy states; its concordance
is measured in step 5.

Runtime on the simulated samples is about 1.3 to 1.6 seconds per sample with
`--threads 4`. Haplotypes are aligned to the reference and scored with the
PairHMM in sorted order, and each step reuses the work for the prefix a
haplotype shares with the one before it. The results are exactly those of
aligning and scoring each haplotype on its own, which matters in dense regions
where a window can hold a few hundred haplotypes.

### Not yet supported in general mode

- Physical phasing (`PGT`/`PID`/`PS`).
- Dangling-end recovery in assembly, so a variant very close to the end of most reads can be missed.
- Multiple samples in one BAM, `--bam-output`, `--alleles`, `--dbsnp`, non-default assembly or PairHMM options.

## CombineGVCFs

```
gatkrs CombineGVCFs --rust-mode general -R ref.fa \
    -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -V S3.g.vcf.gz \
    -O cohort.g.vcf.gz
```

`-V` can be repeated, or point at a `.list`/`.args` file with one path per
line. Inputs are GVCFs from `HaplotypeCaller -ERC GVCF` (GATK's or general
mode's) or earlier CombineGVCFs output, plain or bgzipped and sorted in
reference order. Any ploidy works. `-L` limits the output to intervals.

### What it follows from GATK 4.7

- A new record starts at every input record start and after every input record
  end. Every position covered by a variant gets its own record, including the
  positions inside a deletion, where the deletion shows as `*`.
- REF is the longest REF starting at the position; shorter REFs and their ALTs
  are extended with the reference bases. ALTs are merged in GATK's order, which
  comes from its merging iterator (a Java priority queue keyed on start only,
  read back to front). `<NON_REF>` is last.
- `PL` and `AD` are remapped to the merged alleles; an allele a sample did not
  have takes its `<NON_REF>` value. Reference-block samples keep `DP`, `GQ`,
  `MIN_DP` and a remapped `PL`.
- Genotypes become no-calls with the sample's ploidy; a phased genotype stays
  phased (`.|.`). QUAL and FILTER are `.`.
- INFO `DP` adds the variant records' `DP` and the blocks' `MIN_DP`;
  `RAW_MQandDP` is summed; other numeric annotations take the median; `AC`,
  `AF`, `AN`, `MLEAC` and `MLEAF` are dropped.
- Samples are written in name order. A sample name in two inputs is an error.

### Concordance with GATK 4.7.0.0

On the simulated cohort (two contigs, four samples, from
`scripts/general/simulate_cohort.py`), each output was compared with GATK
4.7.0.0 CombineGVCFs on the same inputs. Records, without the header lines that
name the command:

| Inputs | Records | Different |
|---|---|---|
| GATK HaplotypeCaller GVCFs, diploid | 32,112 | 0 |
| Same, inputs given in reverse order | 32,112 | 0 |
| General-mode HaplotypeCaller GVCFs, diploid | same as GATK's output | 0 |
| General-mode HaplotypeCaller GVCFs, `-ploidy 6` | 47,073 | 0 |
| A combined two-sample GVCF plus two single-sample GVCFs | same as GATK's output | 0 |

It takes about 0.2 seconds for the four samples.

With `-L`, records inside the intervals are the same as GATK's. At the edges,
general mode cuts reference blocks at the interval, while GATK can start a block
before the interval.

## GenotypeGVCFs

```
gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz \
    [-L contig[:start-end]]... [-stand-call-conf 30] [--max-alternate-alleles 6]
```

The input is one GVCF: CombineGVCFs output, or a single-sample HaplotypeCaller
GVCF. Any ploidy works, and samples of different ploidy can be mixed. The
priors can be changed with `--heterozygosity`, `--indel-heterozygosity` and
`--heterozygosity-stdev` (GATK's defaults are 0.001, 1.25e-4 and 0.01).
`-L` genotypes the records whose REF overlaps an interval, as GATK does.

### What it follows from GATK 4.7

- QUAL comes from GATK's allele-frequency calculator over all samples, with
  `<NON_REF>` removed. A site is written when QUAL is at least
  `-stand-call-conf`. An alt allele is kept only when its own posterior also
  passes `-stand-call-conf`; a `*` allele only where a deletion written
  upstream covers the position. With more than `--max-alternate-alleles` alts,
  the most likely ones are genotyped.
- PLs are subset to the kept alleles. GT is the most likely genotype, except
  that a hom-ref call with GQ 0 becomes a no-call. GQ is capped at 99.
  Reference-block samples get `AD` = (MIN_DP, 0, ...) and `DP` = MIN_DP.
  A phased input genotype keeps its phase, following its `PGT`.
- `AC`, `AF`, `AN` come from the calls and `MLEAC`, `MLEAF` from the calculator.
  `MQ` comes from `RAW_MQandDP`. `FS` adds the strand tables of samples with
  more than two reads, and `SOR` those with any reads. `QD` divides QUAL by the
  depth of the samples called non-ref; above 35 it is replaced by GATK's
  random value around 30, drawn from the same Java random seed in site order.
- `ExcessHet` (any diploid site) and `InbreedingCoeff` (10 or more samples)
  follow GATK's diploid genotype counts, so a site of polyploid samples gets
  neither. `DP` and the rank-sum annotations are carried over.
- `SB`, `MIN_DP` and the GVCF block header lines are dropped.

### Concordance with GATK 4.7.0.0

Each cohort was simulated with `scripts/general/simulate_cohort.py`, combined,
and then genotyped by GATK 4.7.0.0 GenotypeGVCFs and by general mode from the
same combined GVCF. Records, without the header lines that name the command:

| Cohort | Sites | Multi-allelic | Different |
|---|---|---|---|
| 4 diploid samples, GATK HaplotypeCaller and CombineGVCFs | 200 | 16 | 0 |
| Same samples, general-mode HaplotypeCaller and CombineGVCFs | 200 | 16 | 0 |
| 4 hexaploid samples, general mode | 204 | 16 | 0 |
| 12 diploid samples, general mode | 218 | 16 | 0 |
| 10 diploid samples, dense variants (1 per 25 bp), general mode | 1,381 | 305 | 0 |
| 12 hexaploid samples, dense variants (1 per 100 bp), general mode | 641 | 143 | 0 |

On the dense diploid cohort, `-L` with interval edges inside a deletion gave
the same records as GATK. The 12 hexaploid samples take about 0.4 seconds, and
GATK about 4 seconds.

None of these cohorts made GATK write a `*` allele, so that path has been
checked only against GATK's code, not its output.

## End-to-end concordance

`scripts/general/e2e.py` runs the whole chain on a simulated cohort twice,
general mode and GATK 4.7.0.0, and compares the two multi-sample VCFs with each
other and with the simulation truth:

```
python3 scripts/general/simulate_cohort.py --out work/sim --samples 12 --ploidy 6 ...
python3 scripts/general/e2e.py --dir work/sim --gatk path/to/gatk --ploidy 6 [--input cram] [--json report.json]
```

Alleles are left-normalized against the reference before they are compared, so
an indel written at a different position in a repeat still matches. Genotypes
are compared by their alleles, so `0|1` and `0/1` count as the same. The truth
columns count genotypes at true sites that were called (no-calls are left out
and counted separately).

| Cohort | Sites, general / GATK | Same genotype as GATK | True alleles found, general / GATK | True genotypes right, general | True genotypes right, GATK |
|---|---|---|---|---|---|
| 4 diploid, BAM | 200 / 200 | 800 / 800 | 216 / 216 of 218 | 792 / 792 | 792 / 792 |
| 4 diploid, CRAM | 200 / 200 | 800 / 800 | 216 / 216 of 218 | 792 / 792 | 792 / 792 |
| 12 diploid | 218 / 218 | 2,615 / 2,615 | 234 / 234 of 234 | 2,615 / 2,615 (1 no-call) | 2,616 / 2,616 |
| 10 diploid, dense (1 variant per 25 bp) | 1,381 / 1,381 | 13,762 / 13,795 | 1,686 / 1,686 of 1,688 | 13,727 / 13,778 (12 no-calls) | 13,731 / 13,783 (7 no-calls) |
| 12 hexaploid (1 variant per 100 bp, 30x) | 641 / 641 | 7,600 / 7,643 | 784 / 784 of 784 | 5,702 / 7,643 (49 no-calls) | 5,706 / 7,662 (30 no-calls) |

Neither tool wrote a site that is not in the truth. Both miss the same two SNPs
in the 4-sample cohort. In the hexaploid cohort both tools get about three in
four genotypes exactly right, because 30x is not enough to tell neighbouring
dosages apart (for example 2 or 3 copies of six); the alleles are all found.

Wall time on 4 cores, samples run 4 at a time, one process per sample:

| Cohort | HaplotypeCaller, general / GATK | CombineGVCFs | GenotypeGVCFs |
|---|---|---|---|
| 4 diploid, BAM | 1.6 s / 20.1 s | 0.1 s / 3.1 s | 0.1 s / 2.8 s |
| 4 diploid, CRAM | 1.2 s / 19.4 s | 0.2 s / 2.8 s | 0.1 s / 3.1 s |
| 12 diploid | 2.5 s / 57.5 s | 0.5 s / 4.1 s | 0.2 s / 3.2 s |
| 10 diploid, dense | 108.8 s / 90.0 s | 0.4 s / 3.3 s | 0.2 s / 3.3 s |
| 12 hexaploid | 22.6 s / 102.6 s | 0.8 s / 5.0 s | 0.4 s / 3.8 s |

GATK uses its native vectorized PairHMM; general mode's PairHMM is plain Rust,
which is why the dense cohort, with a few hundred haplotypes per window, is the
one place GATK is faster.

Where the final records differ, the difference comes from HaplotypeCaller:

- GATK writes physical phasing (`PGT`, `PID`, `PS`) and phased genotypes; general mode does not.
- Rank-sum annotations, `QD` and `QUAL` differ slightly at some sites, and in
  dense regions a sample's `DP` can differ by one to three reads.
- In the 12-sample cohort, GATK's HaplotypeCaller found a one-read allele in one
  sample at chr1:24789 that general mode did not, so that sample is a no-call
  in general mode's VCF.

The dense cohort first showed a real gap (genotypes right 96.9% against GATK's
99.6%, and HaplotypeCaller 4 times slower). The cause was the assembly cutting
the haplotypes of both kmer sizes back to 128 in total, while GATK keeps up to
128 from each kmer size; in dense windows the true haplotype could come only
from kmer 25 and was dropped. With that fixed and the shared-prefix reuse
above, general mode matches GATK on this cohort.

