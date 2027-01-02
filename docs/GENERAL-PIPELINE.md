# The calling pipeline: HaplotypeCaller, CombineGVCFs, GenotypeGVCFs

These three commands take ordinary short-read data: any number of sites, SNPs and indels,
multi-allelic sites, any ploidy from 1 to 20. Its target is the same records
as GATK 4.7.0.0 on the same machine, field for field; on the test cohorts below
every per-sample GVCF, combined GVCF and joint VCF record is identical, and so
is every per-sample GVCF record on four stretches (0.7 Mb) of a real plant
sample ([real reads](#real-reads)).

The chain is:

1. `HaplotypeCaller` : BAM or CRAM to per-sample GVCF (done).
2. CRAM input through noodles-cram (done, see below).
3. `CombineGVCFs` : GVCFs to one multi-sample GVCF (done, see below).
4. `GenotypeGVCFs` : the combined GVCF to a multi-sample VCF (done, see below).
5. End-to-end test and concordance report, diploid and hexaploid (done, see below).

Up to version 0.1.1 this was one of two modes, switched on with
`--rust-mode general`; the early experimental modes beside it have been
removed. The option is still accepted and changes nothing.

## HaplotypeCaller

```
gatkrs HaplotypeCaller -R ref.fa -I sample.bam -O sample.g.vcf.gz -ERC GVCF \
  [-L contig[:start-end]]... [-ploidy N] [--threads N]
```

`-ERC BP_RESOLUTION` writes one reference record per position, which is the
easiest way to compare the reference model with GATK position by position.

Without `-ERC`, or with `-ERC NONE`, the output is a VCF with the variants of
this sample alone, as in GATK. `-stand-call-conf` (30) then decides which are
reported. GATK takes the choice of reads at crowded starts and the `QD` of
records that would be 35 or more from one random generator, in the order in
which it reads and calls, and `src/calling/hc/order.rs` follows that order: a
region with such a start is called only once the records before it are known.

The three commands take GATK's own options for the assembly regions, base and
mapping qualities, the assembler, the PairHMM, the reference model, the GQ
bands and the Smith-Waterman scores, with GATK's defaults, and interval files,
`-XL`, `-ip` and `-isr`. [ARGUMENTS.md](ARGUMENTS.md) lists every option of
GATK and what each does in gatkrs.

Input is a coordinate-sorted, indexed BAM (`S.bai`, `S.bam.bai`, `S.csi` or `S.bam.csi`) or CRAM (`.crai`)
with one sample, and an indexed FASTA. An index that is older than its file gives a warning, and one that points
outside its file is an error. A `.bai` has no checksum, so that other damage in it can go unnoticed, in GATK too; `samtools index` makes a new one in little time.

### Several files of one sample

`-I` can be repeated, or name a `.list` file with one path per line, for a sample whose reads are in several BAM or CRAM files, one for each lane or library:

```
gatkrs HaplotypeCaller -R ref.fa -I S1.lane1.bam -I S1.lane2.cram -O S1.g.vcf.gz -ERC GVCF
```

The reads are taken in the order in which GATK merges the files, so the records are those of GATK with the same `-I` options, and nothing has to be merged first. Each file needs its index and a header with `SO:coordinate` and the same contigs. All read groups must name one sample: with two samples the run stops, where GATK does so for a GVCF too but writes a VCF with a column for each with `-ERC NONE`. The same file given twice gets a warning.

Files can also have reads in common, such as the same reads aligned or recalibrated twice. Which of two equal records comes first then depends on all that was read before, and it decides which reads stay where more than `--max-reads-per-alignment-start` begin. gatkrs follows GATK there too, and reads back as far as that takes. GATK counts every copy, and DP with it: for a real sample, give each read once.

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

- Read filters, the activity profile (with GATK's high-quality soft-clip
  weighting, the requested ploidy, at least 2, and the requested heterozygosity
  in its prior), the streaming band-pass region partition, and padding.
- Downsampling to 50 reads per start position with GATK's reservoir and Java's
  random numbers. GATK draws from one generator for the whole run, so the
  crowded starts are decided in reference order, whatever the thread count.
- Read clipping in GATK's order: soft clips are turned back into aligned bases
  (or cut, where the fragment's size is not well defined), then low-quality
  ends are cut, then bases past the fragment's other end (adapter). A region
  takes the reads whose alignment, as read from the file, overlaps it.
- The read-threading assembler (kmer 10 and 25 with GATK's fallbacks, dangling
  end recovery, chain pruning, k-best paths up to 128 per kmer size) and GATK's
  region trimming.
- GKL's AVX-512 float PairHMM, including its double-precision fallback, so read
  likelihoods match GATK on AVX-512 machines bit for bit.
- The `<NON_REF>` read likelihood (median of the worse alleles), genotype
  likelihoods, the allele frequency calculator, QUAL, `MLEAC`/`MLEAF`,
  `ExcessHet`, and GATK's genotype call rules (a hom-ref call with GQ log10
  above -0.1 is a no-call, and an uncalled sample gets only `GT:GQ:PL`). A
  region without a called genotype is written as reference. A site without reads
  gets no `DP` or `RAW_MQandDP`, and one without a call no `ExcessHet`.
- Read realignment to the best haplotype and the rank-sum tests
  (`BaseQRankSum`, `MQRankSum`, `ReadPosRankSum`), `RAW_MQandDP`, `DP`, `AD`,
  `SB`, and physical phasing (`PGT`/`PID`/`PS`) for diploid calls.
- Reads whose mate maps to another contig take part in the assembly but not in
  the genotype; they still count in `DP` and `RAW_MQandDP`.
- Sites with more than 6 alternate alleles, or more than 1,024 genotypes, lose
  the least supported ones. `AD` then counts reads over the written alleles,
  the strand table and the rank sums over all alleles of the site. A site with
  more than 50 alleles, `<NON_REF>` included, is left out; only a haploid
  sample can have one.
- The reference confidence model: `<NON_REF>` likelihoods, overlapping mate
  correction, the indel-informative read test, flank trimming, GQ bands.

### Matching GATK bit for bit

Getting from close to identical needed GATK's numbers, not only its
algorithms:

- **Java's math library.** Java computes `Math.log`, `Math.log10`,
  `Math.exp` and `Math.pow` with Intel LIBM stubs that differ from Rust's
  functions in the last bit for up to 2% of inputs. That was enough to reorder
  tied assembly paths at the 128-path cap. `src/calling/intel_libm.rs` is a
  mechanical translation of the same functions as Intel released them for
  Android under a BSD license (`tools/libm2rs.py` generates it), and
  `src/calling/jmath.rs` wraps it, with `StrictMath.log` for
  `java.util.Random`. They were checked against Java 21 on 5 to 14 million
  inputs each, special values included, with no difference.
- **commons-math 3.5.** Rank-sum z-scores and `FS` go through commons-math's own
  `FastMath.log`, `Erf.erfInv` and hypergeometric distribution, ported in
  `src/calling/cmath.rs` and checked the same way. `FS` is GATK's
  `FisherExactTest`, not a textbook Fisher test.
- **Summation order and constants**, for example `log10SumLog10` starting from
  the maximum, `pow(10, q / -10.0)` for base qualities, and `-log10(3)`.
- **Number formatting.** Java's `%.Nf` and `%.Ne` round the shortest decimal
  form half-up and keep the sign of a value that rounds to zero (`-0.000`);
  htsjdk writes near-zero values as `0.00`.
- **Flush-to-zero in the PairHMM.** GATK runs GKL's PairHMM with
  flush-to-zero on, so values too small for a normal float become 0. General
  mode does the same. Without it the scalar kernel spent most of its time on
  subnormal floats: on the dense cohort a sample took about 290 seconds, with
  it about 100.
- **htsjdk allele lengths.** The allele frequency calculator gives an allele
  the SNP pseudocount when its length equals the reference allele's. htsjdk
  gives `<NON_REF>` length 0, so it always gets the indel pseudocount (this
  showed only at a 9-base reference allele). The multinomial coefficient is
  computed as GATK does, from commons-math `factorialLog`.
- **Vectorized PairHMM.** The float PairHMM runs 16 columns at a time with
  AVX-512, or 8 with AVX2, along anti-diagonals as GKL does, and the
  double-precision fallback 8 or 4. Each lane does the same multiplies and FMAs
  in the same order as the scalar kernels, so every cell has the same bits; a
  randomized test compares them on read and haplotype pairs (40,000 when the
  kernels were written, 3,782 of which needed double precision). Only each block's last column and the last row
  are kept, which is all the next block and the result read.
- **Vectorized Smith-Waterman.** With AVX-512 the haplotype-to-reference
  fill runs 16 haplotype columns at a time in the same anti-diagonal way;
  the vertical gap state stays in its lane and the horizontal one passes to
  the next lane. It is integer arithmetic, so the matrices are exactly the
  scalar ones; a randomized test checks both against the row-by-row code.
  Other CPUs keep the scalar fill.
- **Haplotype CIGARs, faster.** Each assembled haplotype is aligned to the
  reference with GATK's Java Smith-Waterman. gatkrs fills the matrices
  one haplotype column at a time instead of one reference row at a time (each
  cell gets the same operands) and aligns the haplotypes in sorted order, so
  the columns of a prefix shared with the previous haplotype are reused. On
  the dense cohort this skips most of the cells; a sample takes about 66
  seconds instead of 105, with the same output.
- **Reference blocks after a deletion.** GATK resumes them right after the last
  record it wrote, even where an earlier, longer deletion still reaches.
- **Spanning deletions in allele order.** GATK collects the events at a site
  haplotype by haplotype and turns an upstream deletion into `*` in the same
  pass, so `*` can come before other alt alleles.

The stubs use `rcpps` and GKL picks its PairHMM by CPU, so identity holds
against GATK run on the same kind of CPU (x86-64 with AVX-512 here). On other
architectures `src/calling/sse.rs` stands in for the instructions of the stubs,
`rcpps` as on an Intel processor, so the functions give the same bits there.

### Speed

Per-sample HaplotypeCaller wall time on a 4-core AVX-512 machine, general
mode one thread per sample with 4 samples at a time, GATK one sample at a time
with its default 4 PairHMM threads. Outputs are identical to GATK's at every
step.

| Cohort | Before the speed-up | Flush-to-zero | + shared-prefix Smith-Waterman | + vectorized PairHMM | + vectorized Smith-Waterman, LTO | + leaner vector loops, reused buffers | + fewer shifts, cached tables | GATK 4.7 |
|---|---|---|---|---|---|---|---|---|
| 10 diploid, dense | 287 s | 105 s | 66 s | 18 s | 13.4 s | 10.6 s | 8.8 s | 20 s |
| 12 hexaploid | 19.9 s | 9.0 s | 7.1 s | 3.7 s | 3.1 s | 2.8 s | 1.5 s | 8.2 s |
| 12 diploid | 1.8 s | 1.4 s | 1.4 s | 1.1 s | 1.0 s | 1.0 s | 0.4 s | 5.7 s |

The vector loops keep their array pointers in registers and skip lane
masks once every lane is live. Smith-Waterman keeps only the scores and
traceback for every cell, plus the horizontal-gap state at each block's last
column (all the next block reads), and an aligner reuses the buffers of the
previous one on the same thread. Running two blocks of columns side by side, a
step apart, gave identical output but was about 8% slower: the kernels are
limited by instruction throughput, not by waiting on the previous step.

Each PairHMM step reuses the shifted M and Y of the step before (two shifts
instead of five) and tests a read base against a haplotype base with one
instruction (one bit per base, all bits for N); Smith-Waterman likewise reuses
its shifted score. Outside the two kernels, values that depend only on a base
quality or a repeat count (the reference-confidence terms, the PCR indel
caps) are computed once, and the assembly graph keys k-mers by packed
integers. Now about 80% of a dense sample's time is in the two kernels, whose
multiplies and adds are fixed by GATK's arithmetic.

On a long contig that reads cover only here and there, most positions have no
read, and they all get the same reference confidence. The pileup leaves them
out, and the GVCF writer takes a whole uncovered stretch at once. Simulated
reads, one thread each for gatkrs and GATK's PairHMM:

| Contig | Covered places | Reads | Before | Now | GATK 4.7 |
|---|---|---|---|---|---|
| 100 Mb | 2,500 | 17,340 | 48.9 s | 3.1 s | 60 s |
| 60 Mb | 8,000 | 119,232 | 35.8 s | 6.8 s | 49 s |

Records are identical to GATK's in both, and a densely covered sample takes as
long as before. Which way a position goes depends only on whether a read covers
it, so depth makes no difference. That was also tried on 106 small random files
with soft clips down to one or two aligned bases, hard clips, adapter, long
deletions, reads without qualities and islands of up to 1,500x right beside
bare stretches, at ploidy 1 to 4 and 6, with `BP_RESOLUTION`, `-L` and no
downsampling: 706,930 records, none different from GATK 4.7.0.0 at 1 and 3
threads.

Two later changes, again with the same records. A read that is far from a
haplotype, for example one with a long soft clip or many mismatches, underflows
in single precision and is computed again in double precision. That second
computation now uses vectors too and reuses shared haplotype prefixes. And the
assembly graph keeps the edges and the k-mer of a vertex in place instead of
allocating them one by one, which matters most where many small regions are
assembled. One thread, simulated data, median of 3 to 7 runs:

| Data | Before | Now |
|---|---|---|
| Unusual reads, up to 1,417x | 4.2 s | 0.65 s |
| Unusual reads, up to 430x | 8.4 s | 3.4 s |
| Unusual reads, many soft clips | 0.87 s | 0.38 s |
| 60 Mb contig, 8,000 covered places | 6.8 s | 4.9 s |
| bwa-aligned, 60x | 1.6 s | 1.25 s |
| bwa-aligned, 200x | 1.8 s | 1.3 s |

The 106 files above, 24 new ones and the two bwa-aligned cohorts (BAM to joint
VCF) were compared with GATK 4.7.0.0 again at 1 and 3 threads, and the 106 also
with the AVX2 kernels: 0 different.

The version after that saves most where reads come from CRAM. One thread, wall
time, best of three runs, simulated data; the records are the same as before in
every row:

| Data | BAM before | BAM now | CRAM before | CRAM now |
|---|---|---|---|---|
| 600 kb, 30x | 5.4 s | 3.0 s | 7.7 s | 3.8 s |
| 2 Mb, 8x | 7.3 s | 3.2 s | 10.9 s | 4.1 s |
| 30 Mb, few covered places | 2.8 s | 1.4 s | 10.8 s | 1.6 s |
| 60 kb, 60x, dense variants | 8.5 s | 7.3 s | 8.9 s | 7.6 s |

With four threads the 8x CRAM went from 7.1 to 1.6 seconds, and peak memory with
one thread from 96 to 53 MB. GATK took 40 seconds for the 8x BAM.

- **Reads are decoded once.** A CRAM container holds 10,000 reads, which at low
  depth is far more than a window, and each window used to decode its
  containers again, once per pass, and check them against the reference. Now
  both passes go along the genome together and take the reads from a cache:
  whole containers for CRAM, tiles of 50 kb for BAM. A read's name, bases and
  qualities lie in one buffer that clipped copies share.
- **Smith-Waterman near the diagonal.** A haplotype differs from the reference
  in a few places, so its best path stays close to the diagonal. Only a band
  is filled, and a bound on the score of any path that leaves it shows whether
  the full matrix could have given another result; if it could, the matrix is
  filled as before. Tests compare both on 6,000 random pairs.
- **The reference model goes read by read.** Each read adds its terms to the
  sites it covers in one sweep, in the order in which GATK adds them, and the
  sums that need only counts are kept as counts.
- **Fewer allocations** in the assembly graph, the PCR model and the writer.
  Repeat lengths are found once per sequence, not once per base.

Version 0.1.8 changes smaller things in many places, since no single one takes
most of the time any more. One thread, wall time, best of three runs, simulated
data from CRAM, the records unchanged:

| Data | 0.1.7 | 0.1.8 |
|---|---|---|
| 8 samples, 1 Mb each, 12x | 8.4 s | 6.8 s |
| 1.5 Mb, 12x, few variants | 1.28 s | 1.02 s |
| 600 kb, 30x | 1.90 s | 1.79 s |

- Most reads follow the reference. While they do, they are compared with it 32
  bases at a time and counted in all the edges they take at once, not k-mer by
  k-mer. A read that repeats no 10-mer repeats no 25-mer, and is not searched
  again.
- The exact p-value of the rank-sum tests counts the assignments of the ranks by
  their sum instead of going through all of them, up to 48,620 per test.
- Which indels a read rules out is found from the few bases at its end when the
  read is like the reference.
- A site of the reference model takes 40 bytes on its way to the output, not
  the room of a variant record.
- Reads that the flags or the mapping quality turn down are not decoded further.
- The output is compressed at level 3 instead of 5. It is about 6% larger, still
  smaller than GATK's.

What is left is spread evenly: assembly 20%, the PairHMM 13% to 22%, the
reference model 14%, reading the CRAM 12% to 17%, compression 6% to 15%. The
PairHMM and Smith-Waterman already do GATK's arithmetic with the widest vectors
the processor has. Building for newer processors (`x86-64-v3`) gave 1%, and a
profile-guided build 4%.

With `--threads N`, a genome or interval list too small to give every thread
work is cut into smaller windows than the usual 50 kb. GATK carries the deletions it has
emitted from one region to the next, so each chunk first calls the active
regions just before it to rebuild them; the writer checks that state against
the previous chunk's and calls the chunk again from the exact state when they
differ. The output is the same for any thread count or window (checked on all
38 test samples with 10 kb and 2 kb windows, and with the rebuild switched
off). On the dense sample, 4 threads take 3.6 s against 10.3 s for one.

Memory does not grow with chromosome length: activity is partitioned into
regions one window at a time, and a reference block keeps counts per depth
once it passes 4,096 sites (for its median and minimum DP). On a 600 Mb
chromosome (BAM with a CSI index) a sample peaked at 0.27 GB with one thread
and 0.81 GB with four, against 7.2 GB before; the GVCF gets a CSI index.
GATK 4.7 reads the CSI-indexed BAM but cannot write a .tbi for such a
chromosome, so run it with `--create-output-variant-index false`; it also ran
out of a 13 GB heap on that chromosome's long uncovered stretch.

### More than four threads

One thread hands out the work and writes what comes back, so its own share
limits how many threads are of use. Up to 0.1.7 it also joined the reference
sites into blocks, wrote their lines and compressed them, 11% of all work on
simulated samples at 3x and 15x: no more than about nine threads could be busy.
In 0.1.8 the blocks are made where the sites are called, and only the blocks at
both ends of a chunk are joined afterwards; other threads compress. 2% are left
on the one thread. The bytes of the output and of its index are the same. The
machine used here has four cores, where the gain is small (1.05 to 1.01 s and
0.86 to 0.83 s); more threads were not timed.

### Deep regions and small intervals

Two kinds of input left threads idle up to 0.1.8.

**A region with thousands of reads.** One region was one thread's work, and the
chunks after it waited to be written. Nearly all of its time goes to the PairHMM,
which scores each read on its own. From 50 million cells on (a few milliseconds),
the reads of a region are now cut into pieces, and threads without work take
them (`src/calling/crew.rs`). The result of a read does not depend on who scores it.

**Many small intervals or contigs.** They were worked through one after the
other, each with its own decoding. Now the windows of all of them form one
stream, small ones go to a thread together, and the cache of reads spans them: a
CRAM container with reads of 25 small contigs is decoded once, not 50 times.

Wall time on simulated data, best of three runs (one for the first row), the
records the same as GATK 4.6.2.0's or 0.1.8's:

| Data | Threads | 0.1.8 | 0.1.9 |
|---|---|---|---|
| 1.4 Mb at 15x with one pile of reads | 1 | 27.0 s | 26.9 s |
| | 2 | | 15.0 s |
| | 4 | 25.4 s | 8.6 s |
| 1,000 intervals of 200 bases, BAM | 1 | 4.09 s | 0.56 s |
| | 4 | 4.14 s | 0.25 s |
| 250 contigs of 4,000 bases, CRAM | 1 | 5.95 s | 1.46 s |
| | 4 | 5.92 s | 0.47 s |
| 1.4 Mb at 15x, CRAM | 1 | 2.19 s | 2.17 s |
| | 4 | 0.71 s | 0.68 s |

GATK took 51 s for the first. With `-ERC NONE` the order of GATK's random draws
ties each interval to the one before, so only the decoding is shared there.

### Files that are cut off

The three commands, and the tools that read a BAM or a compressed VCF, first look
at the end of each input: BGZF files have an empty block there, CRAM files a
container with a fixed content. Without it the file was cut off, and the run
stops. Pipes are not checked. Outputs are written as `NAME.partial` and renamed
at the end, the index first. `/dev/stdout`, pipes and devices are written to
directly.

### Read filters

HaplotypeCaller leaves out reads that are duplicates, secondary alignments, of low mapping quality and so on. As in GATK, `-DF` turns one of these filters off and `-RF` turns another one on; `-XRF` keeps what a filter would leave out. In GBS, RAD and amplicon data, reads start at the same places by design, and one marked as a duplicate need not be one:

```
gatkrs HaplotypeCaller -R ref.fa -I S1.bam -O S1.g.vcf.gz -ERC GVCF -DF NotDuplicateReadFilter
```

The filters that look at read groups, samples, tags or flow-based reads are not there yet, and `MappedReadFilter`, `NonZeroReferenceLengthAlignmentReadFilter`, `GoodCigarReadFilter` and `WellformedReadFilter` cannot be turned off: GATK stops on many of the reads that they leave out. Both stop with an error.

### Given alleles and known variants

`--alleles sites.vcf.gz` calls the alleles of a VCF in any case, also where the sample shows nothing of them, so that the same markers can be genotyped in every sample. Filtered records count with `--force-call-filtered-alleles` only. `--dbsnp known.vcf.gz` writes the IDs of known variants and the flag `DB`, here and in GenotypeGVCFs.

`--output-mode EMIT_ALL_CONFIDENT_SITES` and `EMIT_ALL_ACTIVE_SITES` do in GATK 4 less than their names say: they add the sites that differ in an assembled haplotype but not in the call. For a genotype at every position, use `-ERC GVCF` and `GenotypeGVCFs -all-sites`.

### Not yet supported

- **Several samples in one run.** Call each sample with `-ERC GVCF` and genotype the GVCFs together, as GATK recommends too.
- **Annotations beside the standard ones** (`-A`, `-AX`, `-G AS_StandardAnnotation`). The allele-specific ones serve VQSR, which needs truth sets that few species have.
- **`--bam-output`** and other debugging output, `--comparison`, `--force-output-intervals`, adaptive pruning, and the DRAGEN and flow modes.

Each stops with an error. [ARGUMENTS.md](ARGUMENTS.md) has the full list.

## CombineGVCFs

```
gatkrs CombineGVCFs -R ref.fa \
    -V S0.g.vcf.gz -V S1.g.vcf.gz -V S2.g.vcf.gz -V S3.g.vcf.gz \
    -O cohort.g.vcf.gz [-L contig[:start-end]]... [--threads N]
```

`-V` can be repeated, or point at a text file with one path per line. GATK wants
such a list to be named `.list` or `.args`; gatkrs takes it under any name. Inputs are GVCFs from `HaplotypeCaller -ERC GVCF` (GATK's or general
mode's) or earlier CombineGVCFs output, plain or bgzipped and sorted in the
contig order of their header, which is also the order of the output. Any ploidy works. `-L` limits the output to intervals; a
bgzipped input with a `.tbi` or `.csi` beside it is then read only around them.
(An index older than its file is not trusted, and the whole file is read.)
`--threads` does not change the output.

A sample can be spread over files, such as one for each chromosome: `-V S1.chr1.g.vcf.gz -V S1.chr2.g.vcf.gz -V S2.g.vcf.gz`. GenotypeGVCFs takes the same files directly.

`--break-bands-at-multiples-of N` ends the reference blocks at every multiple of N, so that pieces of the genome genotyped alone with `-L` fit together at those places. `--convert-to-base-pair-resolution` writes every position, `--variant-output-filtering` decides what happens to records that reach over the end of an interval, and `--dbsnp` only adds a line to the header, as in GATK.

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
  `MIN_DP` and a remapped `PL`. When a sample's deletion turns into `*` beside
  a `*` it already had, the merged `*` takes the one with the lower hom-alt
  `PL` (GATK `indexOfBestDel`).
- When a sample's record starts, its earlier records leave the merge, even if
  they reach past that position (GATK `endPreviousStates`), so inside two
  overlapping records of one sample the later one is used.
- Past its first base, a record's deletions become `*` and its other ALTs drop
  out, so an insertion written with a deletion does not count as spanning
  (GATK `replaceWithNoCallsAndDels`).
- Genotypes become no-calls with the sample's ploidy; a phased genotype stays
  phased (`.|.`). A sample without a record gets a no-call of the highest
  ploidy at the position. QUAL and FILTER are `.`.
- INFO `DP` adds the variant records' `DP` and the blocks' `MIN_DP`;
  `RAW_MQandDP` is summed; other numeric annotations take the median; `AC`,
  `AF`, `AN`, `MLEAC` and `MLEAF` are dropped.
- Samples are written in name order. A sample name in two inputs is an error.
- One input keeps its header lines. Of several inputs, the first line of a key,
  or of an ID in INFO, FORMAT, FILTER and ALT, counts; a field with different
  numbers of values gets `Number=.`, and one that is a number in one input and
  text in another is an error. In both steps, standard fields such as `AD`
  with another number or type get htsjdk's definition.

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

Larger cohorts and the times are under "Joint steps on larger cohorts" below.

With `-L`, every record is also the same as GATK's, at the edges of the
intervals and between them. A record that reaches into an interval takes part
from its own start, so the output can begin before the interval. One that an
interval's end cuts stays in the merge until its sample's next record, so a line
can cover the gap between two intervals. Checked with 74 random sets of 1 to 15
intervals on seven cohorts (diploid and hexaploid, one of 1,000 samples) at 1
and 3 threads: no record differed.

With intervals on more than one contig, GATK keeps the cut records on the next
contig too. Samples then have the earlier contig's depths and likelihoods until
their next record starts, and a line can have an END before its start, which
GenotypeGVCFs, GATK's and ours, does not accept. gatkrs gives the same
output, with a warning. In rare cases GATK stops, because a line would go back
to the earlier contig, and gatkrs stops too. Combining one contig at a
time, or whole contigs, avoids all of this.

## GenotypeGVCFs

```
gatkrs GenotypeGVCFs -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz \
    [-L contig[:start-end]]... [-stand-call-conf 30] [--max-alternate-alleles 6]
    [--threads N]
```

The input is one GVCF: CombineGVCFs output, or a single-sample HaplotypeCaller
GVCF. gatkrs, unlike GATK, also takes several, with a `-V` for each or a `.list`
file, and then does without CombineGVCFs ([below](#several-gvcfs-at-once)). Any ploidy works, and samples of different ploidy can be mixed. The
priors can be changed with `--heterozygosity`, `--indel-heterozygosity` and
`--heterozygosity-stdev` (GATK's defaults are 0.001, 1.25e-4 and 0.01).
`-L` genotypes the records whose REF overlaps an interval, as GATK does, and
reads only that part of an indexed file. `--threads` does not change the output.

`--include-non-variant-sites` (`-all-sites`) also writes the sites without a
variant, one record per position with the depth of each sample and its `RGQ`, as
GATK does. Diversity within and between populations (π, dxy) needs them, since a
position that is missing from a VCF can be invariant or not covered. The output
is about as long as the genome and has a column per sample: give each job one
contig (`-L chr1`) on large genomes. It works with one GVCF and with several.
Where `-L` ends inside a contig, CombineGVCFs, GATK's and ours, leaves out the
last positions if a reference block reaches over the end, and so does
GenotypeGVCFs with several files and the same `-L`. Whole contigs lose nothing.

### Several GVCFs at once

```
gatkrs GenotypeGVCFs -R ref.fa -V gvcfs.list -O cohort.vcf.gz [-L ...] [--threads N]
```

The records are those of CombineGVCFs with the same inputs and `-L`, followed by
GenotypeGVCFs on its output. The merged GVCF is never written. With many samples
it has a line for nearly every position, and only the few where a variant starts
are genotyped, so that most of the two steps went into lines that are passed
over (`src/calling/combine/sweep.rs`):

- The text of each input is only searched for where its records start and which
  of them have a variant.
- All inputs are gone through in GATK's order, that of its priority queue, since
  the order of the ALT alleles depends on it. This is one thread's work.
- Where a variant starts, the last record of each sample is read and the site is
  merged and genotyped, on any thread.

GVCFs with several samples, two records of one sample at one position and `-L`
on more than one contig go the general way through the same steps, which takes
longer. Where the two commands would stop with an error, such as at a merged
line cut by an interval on an earlier contig, this one does too.

A test compares 24 random cohorts with the two commands at 1 and 3 threads. On
simulated cohorts of ploidy 1 to 6 with 2 to 120 samples, 3,600 runs, most of
them with intervals, gave the 137,131 records of the two commands, and 26 runs
those that GATK 4.7.0.0 CombineGVCFs and GenotypeGVCFs write, at 1, 2 and 4
threads.

### What it follows from GATK 4.7

- QUAL comes from GATK's allele-frequency calculator over all samples, with
  `<NON_REF>` removed. A site is written when QUAL is at least
  `-stand-call-conf`. An alt allele is kept only when its own posterior also
  passes `-stand-call-conf`; a `*` allele only where a deletion written
  upstream covers the position. With more than `--max-alternate-alleles` alts,
  the most likely ones are genotyped. A site without INFO `DP`, where no
  sample ends up with an alt allele, or with more than 50 alleles (REF counts,
  `<NON_REF>` does not) is not written. A warning gives the number of sites
  left out for their alleles.
- When alleles are dropped, last bases that all remaining alleles share are
  trimmed (`TTGGCTA` to `TGTAGATCTGGCTA` becomes `T` to `TGTAGATC`).
- PLs are subset to the kept alleles. GT is the most likely genotype. It
  becomes a no-call when the call would be hom-ref with GQ 0. When the
  likelihoods say next to nothing (their log10 values add up to -0.1 or more,
  like a haploid `1,0`), the call of the input stays: a no-call in a combined
  GVCF, the caller's genotype in one straight from HaplotypeCaller. GQ is
  capped at 99.
  Reference-block samples get `AD` = (MIN_DP, 0, ...) and `DP` = MIN_DP, but no
  `AD` when MIN_DP is 0. A sample with DP 0 and GQ 0 keeps nothing but its
  no-call (`./.`).
  A phased input genotype keeps its phase, following its `PGT`.
- `AC`, `AF`, `AN` come from the calls and `MLEAC`, `MLEAF` from the calculator.
  `MQ` comes from `RAW_MQandDP`. `FS` adds the strand tables of samples with
  more than two reads, and `SOR` those with any reads. `QD` divides QUAL by the
  depth of the samples called non-ref; from 35 on it is replaced by GATK's
  random value around 30, drawn from the same Java random seed in site order.
  It is written with two decimals even below 1 (`0.95`), as GATK formats it
  itself rather than as a VCF double.
- `ExcessHet` (with a called diploid sample) and `InbreedingCoeff` (with 10 or
  more diploid samples that have likelihoods) follow GATK's diploid genotype
  counts, so a site of polyploid samples gets neither. `DP` is carried over, and
  so are the rank-sum annotations, formatted anew.
- `SB`, `MIN_DP` and the GVCF block header lines are dropped. Samples are
  written in name order.
- A GVCF with `RAW_MQ` but no `RAW_MQandDP`, from a GATK before 4.1, is refused.

### Concordance with GATK 4.7.0.0

Each cohort was simulated with `scripts/general/simulate_cohort.py`, combined,
and then genotyped by GATK 4.7.0.0 GenotypeGVCFs and by gatkrs from the
same combined GVCF. Records, without the header lines that name the command:

| Cohort | Sites | Multi-allelic | Different |
|---|---|---|---|
| 4 diploid samples, GATK HaplotypeCaller and CombineGVCFs | 200 | 16 | 0 |
| Same samples, general-mode HaplotypeCaller and CombineGVCFs | 200 | 16 | 0 |
| 4 hexaploid samples, gatkrs | 204 | 16 | 0 |
| 12 diploid samples, gatkrs | 218 | 16 | 0 |
| 10 diploid samples, dense variants (1 per 25 bp), gatkrs | 1,381 | 305 | 0 |
| 12 hexaploid samples, dense variants (1 per 100 bp), gatkrs | 641 | 143 | 0 |

On the dense diploid cohort, `-L` with interval edges inside a deletion gave
the same records as GATK.

None of these first cohorts made GATK write a `*` allele. The re-simulated
cohorts below do: the dense cohort has `*` alleles in per-sample, combined and
joint records, the hexaploid cohort in its combined GVCF, and all of them match
GATK.

## Joint steps on larger cohorts

The cohorts above are small and deep (30x). Larger and shallower ones showed
places where gatkrs still differed from GATK: samples without reads, sites
where an allele is dropped, an insertion beside a deletion, and samples of
different ploidy or coverage. On 20 diploid samples at 3x, 1,242 of 1,707 joint
records differed, nearly all in the columns of samples without reads and in
`InbreedingCoeff`. The rules are listed above. With them, every record of both
steps is identical to GATK 4.7.0.0's at 1 and 4 threads:

| Cohort | Genome | Depth | Combined records | Joint records | Different |
|---|---|---|---|---|---|
| 100 diploid | 150 kb | 10x | 149,879 | 1,503 | 0 |
| 30 diploid | 600 kb | 10x | 584,380 | 3,671 | 0 |
| 24 hexaploid | 200 kb | 18x | 197,109 | 1,610 | 0 |
| 1,000 diploid (the 100, ten times each) | 15 kb | 10x | 15,020 | 157 | 0 |
| 20 diploid | 90 kb | 3x | 54,069 | 1,707 | 0 |
| 14 tetraploid | 60 kb | 5x | 38,836 | 1,159 | 0 |
| 10 of ploidy 1, 2 and 4, two of them covering only a part | 90 kb | 3x | 42,693 | 1,366 | 0 |

Also identical: `-L`, `-stand-call-conf` 0, 1, 5 and 10, `--max-alternate-alleles`
1 and 2, other heterozygosities, a single-sample GVCF, and a combined GVCF
combined again. Most variants in these cohorts are rare, as in a population
(allele frequencies from a beta distribution). All data are simulated, with
`scripts/general/simulate_population.py`: `--samples 100 --lengths 100000,50000
--depth 10 --density 0.012 --seed 11`, `--samples 30 --lengths 400000,200000
--depth 10 --density 0.008 --seed 12`, `--samples 24 --ploidy 6 --lengths
150000,50000 --depth 18 --density 0.01 --seed 13`, `--samples 20 --lengths
60000,30000 --depth 3 --density 0.03 --seed 21` and `--samples 14 --ploidy 4
--lengths 40000,20000 --depth 5 --density 0.03 --seed 22`.

Wall time and peak memory on a 4-core AVX-512 machine, GATK with `-Xmx8g`:

| Cohort | Step | GATK 4.7 | Before | 1 thread | 4 threads |
|---|---|---|---|---|---|
| 100 diploid, 150 kb | CombineGVCFs | 32.7 s, 908 MB | 11.2 s, 118 MB | 2.5 s, 32 MB | 1.1 s, 38 MB |
| | GenotypeGVCFs | 18.2 s, 854 MB | 6.9 s, 6 MB | 0.7 s, 6 MB | 0.3 s, 52 MB |
| 30 diploid, 600 kb | CombineGVCFs | 36.6 s, 539 MB | 13.0 s, 39 MB | 3.0 s, 18 MB | 1.1 s, 26 MB |
| | GenotypeGVCFs | 22.4 s, 886 MB | 5.4 s, 6 MB | 0.7 s, 6 MB | 0.3 s, 34 MB |
| 24 hexaploid, 200 kb | CombineGVCFs | 17.1 s, 476 MB | 4.7 s, 32 MB | 1.3 s, 17 MB | 0.4 s, 35 MB |
| | GenotypeGVCFs | 12.0 s, 629 MB | 2.9 s, 6 MB | 0.6 s, 6 MB | 0.2 s, 34 MB |
| 1,000 diploid, 15 kb | CombineGVCFs | 47.8 s, 3,777 MB | 13.0 s, 1,130 MB | 2.3 s, 178 MB | 1.4 s, 188 MB |
| | GenotypeGVCFs | 17.9 s, 940 MB | 7.1 s, 7 MB | 0.6 s, 6 MB | 0.2 s, 75 MB |

Our times are typical of three runs (two for 1,000 samples) and vary by about
10%; GATK's and "before" are single runs. About 3 s of each GATK time is JVM
start-up. Genotyping one 10 kb interval of the 30-sample GVCF took 4.4 s before
and 0.01 s now, because only that part of the file is read.

"Before" is gatkrs without the changes below. What changed:

- A record keeps its line as read, and values are looked up in it. Before, each
  INFO and FORMAT value became a string of its own.
- In CombineGVCFs a sample's column changes only when one of its records starts
  or ends, so its text is kept from line to line. Which PL goes where is worked
  out once per allele combination.
- In GenotypeGVCFs, samples with the same PLs share their posteriors and calls.
  The sums over samples still run in GATK's order, because their rounding
  depends on it. Terms too small to change a sum are skipped.
- CombineGVCFs wrote at compression level 3 instead of 6 here, because
  compressing had become most of the time.
- With `--threads`, CombineGVCFs puts the records in order on one thread, because
  the order of records that start together decides the ALT order and depends on
  all records before. It cuts the merge into pieces that the threads merge and
  compress. GenotypeGVCFs evaluates sites in parallel, and settles in file order
  the two things that depend on earlier sites: deletions that let a `*` stay,
  and the random QD values.
- Memory no longer includes a megabyte of buffers per input.

A later version goes further with many samples. A reference block of a
single-sample GVCF is read where it lies in the decompressed text and kept in
64 bytes, without a copy of its line. A merged block line is made from the one
before by writing only the columns of the inputs that have another record. And
the output is compressed at level 2, as GATK's own is by default. One thread,
wall time, best of three runs, with the records unchanged:

| Cohort | Lines | Before | Now |
|---|---|---|---|
| 540 samples, 40 kb, every block boundary at its own place | 40,018 | 5.4 s | 3.0 s |
| 540 samples, 100 kb, 48 different ones | 99,909 | 9.3 s | 5.5 s |
| 48 samples, 100 kb | 99,919 | 1.04 s | 0.72 s |

GATK took 72 seconds for the first. The output is as large as GATK's, within 5%
either way. Memory did not change. GenotypeGVCFs took as long as before: most of
its time went into decompressing the merged file.

Version 0.1.8 speeds up that step too, in three places:

- `inflate.rs` decompresses BGZF blocks one at a time in buffers with room to
  spare, so it needs few checks per symbol. Every block's CRC is checked, and
  anything unusual is left to flate2.
- A line without an ALT to genotype is passed over in the decompressed block,
  not copied first.
- 10 to the power of a likelihood is computed by the same steps as Intel's
  `pow`, without those that depend only on the 10. A test compares the bits.

GenotypeGVCFs on one thread, wall time, best of twelve runs:

| Merged file | Text | Before | Now |
|---|---|---|---|
| 540 samples, 40 kb | 451 MB | 0.41 s | 0.30 s |
| 48 samples, 130 kb | 136 MB | 0.21 s | 0.16 s |
| 300 samples, 13.5 kb, dense variants | 87 MB | 0.12 s | 0.09 s |

With four threads the first takes 0.13 s instead of 0.14 s. GATK took 16 s for
it, start-up included. About half of the time is still decompression.
CombineGVCFs, which reads with the same code, takes about 4% less.

Several threads also do more in 0.1.8. CombineGVCFs used to read and decompress
all inputs on one thread, about a third of its work; now any thread reads ahead
for the one that puts the records in order. GenotypeGVCFs reads the next records
and writes the last ones while the others work, and compresses on other threads.
Simulated 144 samples, 300 kb, wall time in seconds on four cores, best of three
or four runs:

| Step | Threads | 0.1.7 with the changes above | 0.1.8 |
|---|---|---|---|
| CombineGVCFs | 1 | 2.87 | 2.80 |
| | 4 | 1.54 | 1.08 |
| GenotypeGVCFs of the merged file | 1 | 0.82 | 0.80 |
| | 2 | 0.78 | 0.55 |
| | 4 | 0.36 | 0.33 |

GenotypeGVCFs of [several GVCFs at once](#several-gvcfs-at-once) replaces both
steps. Wall time in seconds, best of two or three runs, GATK (4.7.0.0, single
runs) with its start-up:

| Simulated cohort | Threads | 0.1.5, two steps | 0.1.8, two steps | 0.1.8, one step | GATK |
|---|---|---|---|---|---|
| 120 samples, 100 kb | 1 | 3.97 | 2.57 | 0.80 | 43.5 |
| | 4 | 1.94 | 1.04 | 0.26 | |
| 540 samples, 30 kb | 1 | 5.61 | 2.96 | 1.24 | 83.4 |
| | 4 | 3.34 | 1.56 | 0.43 | |

The whole way from 8 CRAMs of 1 Mb at 12x to the joint VCF, one sample after the
other; "before" is 0.1.7 with the faster GenotypeGVCFs above. GATK ran with 4
PairHMM threads from the same reads as BAM:

| Seconds | HaplotypeCaller | CombineGVCFs | GenotypeGVCFs | All |
|---|---|---|---|---|
| 0.1.5, 1 thread | 21.8 | 2.3 | 0.3 | 24.3 |
| before, 1 thread | 8.4 | 1.5 | 0.3 | 10.2 |
| 0.1.8, 1 thread | 6.8 | | 0.3 | 7.1 |
| 0.1.5, 4 threads | 11.2 | 0.9 | 0.1 | 12.1 |
| before, 4 threads | 3.8 | 0.5 | 0.1 | 4.5 |
| 0.1.8, 4 threads | 3.5 | | 0.1 | 3.6 |
| GATK 4.7.0.0 | 128.2 | 20.5 | 13.6 | 162.2 |

All 3,177,113 records, the merged ones included, are GATK's, with one thread and
with four.

## Real reads

The cohorts of `simulate_cohort.py` and `simulate_population.py` have clean
reads: no adapter, no soft clips, every mate beside its read. The first
comparison on a real sample (a plant, 2x to 10x, called as diploid, on an AMD
EPYC with AVX-512) therefore showed what they could not: 229 of 27,937
records differed from GATK 4.7.0.0, 5 of them variants only gatkrs had,
2 with another genotype, and most of the rest with another `DP` or
`RAW_MQandDP`. The causes, all in what happens to a read before and after the
assembly:

| Cause | Shows with |
|---|---|
| Order of the clipping steps, and the test for a well-defined fragment | soft clips, adapter |
| Regions took reads by their span with soft clips turned back | soft clips |
| Reads with a mate on another contig missing from `DP` and `RAW_MQandDP` | repeats |
| Bases past the fragment's end counted in the pileups | fragments shorter than the read |
| Reference blocks left out under a longer, earlier deletion | overlapping deletions |

Reading GATK's code for these turned up more that the sample did not reach:
the random numbers of the downsampling, sites with many alleles, reads with
`N` in the CIGAR or without base qualities (GATK filters both), overlapping
`-L` intervals (GATK joins them) and, in GenotypeGVCFs, which 6 alternate
alleles stay when a sample's two best genotypes are equally likely.

With all of them fixed:

| Data | Samples | Per-sample GVCF records | Different before | Combined GVCF | Joint VCF | Different now |
|---|---|---|---|---|---|---|
| Real plant sample, 4 stretches (0.7 Mb) | 1 | 27,937 | 229 | | | 0 |
| real8, 8x | 6 | 763,550 | 2,947 | 358,955 | 16,563 | 0 |
| real30, 30x, unbinned qualities | 3 | 217,097 | 2,768 | 148,483 | 4,607 | 0 |
| realhex, hexaploid, 25x | 3 | 183,441 | 2,511 | 112,308 | 4,951 | 0 |
| str60, tandem repeats and crowded starts, 60x, called as diploid | 3 | 8,282 | 517 | 8,195 | 1,395 | 0 |
| The same, called as hexaploid | 3 | 21,761 | 893 | 17,150 | 1,606 | 0 |
| str4, tandem repeats, tetraploid, 40x | 4 | 32,019 | 848 | 15,872 | 966 | 0 |
| strlow, tandem repeats, 6x | 10 | 46,931 | 120 | 16,408 | 643 | 0 |

each at 1 and 4 threads ("before" counts
per-sample GVCF records with main `b8454dc`). The real
stretches converted to CRAM 3.1 give the same records too. They were cut from
the BAM, so some reads' mates are missing from them. The simulated reads come
from `scripts/general/simulate_realistic.py`, which adds adapter, low-quality
ends, chimeras, duplicates, repeats and structural variants, and are compared
with `identical.py`:

```
python3 scripts/general/simulate_realistic.py --out tests/work/real8 --samples 6 --length 300000 --seed 31
python3 scripts/general/simulate_realistic.py --out tests/work/real30 --samples 3 --depth 30 --binned 0 --seed 32
python3 scripts/general/simulate_realistic.py --out tests/work/realhex --samples 3 --length 100000 --depth 25 --haps 6 --seed 33
python3 scripts/general/simulate_realistic.py --out tests/work/str60 --samples 3 --length 20000 --depth 60 --tandem --haps 6 --piles 6 --seed 34
python3 scripts/general/simulate_realistic.py --out tests/work/str4 --samples 4 --length 12000 --depth 40 --tandem --haps 4 --piles 3 --seed 41
python3 scripts/general/simulate_realistic.py --out tests/work/strlow --samples 10 --length 12000 --depth 6 --tandem --seed 42
python3 scripts/general/identical.py --dir tests/work/real8 --gatk path/to/gatk --ploidy 2 --threads 1,4
```

GVCFs of real samples made with builds up to main `b8454dc` have these
differences; make them again. Speed and memory did not change.

### Public samples

One sample cannot show that gatkrs is right on real data, so public
samples of other species, depths, read lengths and aligners were compared next,
centromeres and pile-ups included:

| Sample | Reads, aligner | Regions | Called as | GVCF records | Variants | Different |
|---|---|---|---|---|---|---|
| Human NA18507, 3x | 1000 Genomes low coverage BAM | the whole chromosome 20 (63 Mb) | diploid | 7,779,569 | 53,562 | 0 |
| Human NA12878 (4.6x), HG00096 (1.5x) | the same | 19 Mb of chromosome 20 | diploid | 1,598,631 | 17,049 | 0 |
| Human NA12718, 32x | 1000 Genomes high coverage CRAM, 2x150 | 17.8 Mb of chromosomes 20 and 21 | diploid | 2,127,249 | 62,479 | 0 |
| The same | | 0.2 and 0.3 Mb of them | tetraploid, hexaploid | 133,989 | 2,111 | 0 |
| *Arabidopsis* SRR1945435 and SRR1946180, 3.4x | 2x100, minimap2 | the whole chromosome 4 (18.6 Mb) | diploid | 3,381,706 | 159,615 | 0 |
| The same | | 20.4 Mb of chromosomes 1, 3 and Mt | diploid | 1,871,887 | 68,810 | 0 |
| The same | | 12 Mb of chromosome 1 | hexaploid | 795,684 | 60,202 | 0 |
| Rice SRR547960, 6x | 2x251, minimap2 | 16 Mb of chromosomes 4 and 11 | diploid | 1,136,792 | 3,326 | 0 |
| The same | | 1 Mb of chromosome 1 | hexaploid | 67,934 | 74 | 0 |
| Maize SRR6849467, 4 million pairs aligned to chromosome 10 alone, so that the repeats of the other chromosomes pile up on it | 2x151, minimap2 | the whole chromosome 10 (150 Mb) | diploid | 493,296 | 41,055 | 0 |
| The same | | 1 Mb of it | hexaploid | 5,774 | 579 | 0 |

| Joint steps, both tools reading GATK's GVCFs | Combined GVCF | Joint VCF | Different |
|---|---|---|---|
| The 2 *Arabidopsis* samples, the whole chromosome 4 | 3,149,825 | 130,430 | 0 |
| The same, 2 Mb of chromosome 1 | 355,091 | 8,490 | 0 |
| The same, 1 Mb called as hexaploid | 151,407 | 12,085 | 0 |
| The 3 human low-coverage samples, 2 Mb of chromosome 20 | 586,144 | 4,329 | 0 |

They showed two more differences, both also in builds from main `657b2af` and
fixed now:

| Difference | Records | Cause |
|---|---|---|
| HaplotypeCaller, 32x human, chr20:31182131-31182272 | 106 | GATK keeps the mean number of soft-clipped bases as a running mean. Its rounding gave 19.999999999999996 where the sum over the count is 20. GATK cuts that to 19, which moved the end of an active region. |
| CombineGVCFs, *Arabidopsis* | 2, and 104 called as hexaploid | `DP=0` written where GATK leaves a depth of 0 out. The joint VCF was the same. |

`scripts/general/compare_regions.py` makes such a comparison for any BAM; run
it on regions of your own data before relying on the result:

```
python3 scripts/general/compare_regions.py -R ref.fa -I sample.bam --gatk path/to/gatk --out compare chr1:1-20000000 [-- -ploidy 6]
```

Every region ran with 2 threads, and the whole chromosome 20 of NA18507 and
chromosome 4 of SRR1945435 also with 1 and 4. Where reads pile up very deep
(chr20:30.8-31.4 Mb of NA12718, the maize chromosome), gatkrs with 2
threads took about two thirds of GATK's time; elsewhere far less.

### 32 rice samples

Before 0.1.10, all four commands were compared on public rice samples of the 3,000 Rice Genomes Project. The regions are six stretches of 200 to 400 kb on as many chromosomes, and GATK 4.7.0.0 and gatkrs read the same BAMs. For MarkDuplicates, reads of six samples were also aligned anew, so that no duplicate was marked yet.

| Step | Files | Records or lines | Different |
|---|---|---|---|
| MarkDuplicates, default options | 32 | 20,699,068 | 0 |
| HaplotypeCaller, `-ERC GVCF` | 52 | 2,632,154 | 0 |
| CombineGVCFs of 2 to 32 samples, and GenotypeGVCFs with the default options, with `-all-sites` and with `-stand-call-conf 0 --max-alternate-alleles 2` | 72 | 8,943,156 | 0 |

The GVCFs were joined both ways, through CombineGVCFs and directly. The options new in 0.1.10 were then compared on the same samples, 3.4 million lines, with the same result.

### Eight plant samples

After those fixes, eight real plant samples were compared on a cluster (AMD
EPYC with AVX-512), from HaplotypeCaller to the joint VCF. They were called as
diploid. The windows are 21 random stretches of 100 kb, 2.1 Mb in all, cut from
the CRAMs into BAMs that every program read. GATK ran in two versions, 4.7.0.0 and 4.6.2.0; both gave the same
records as gatkrs.

| Step | Records | Different from 4.7.0.0 | Different from 4.6.2.0 |
|---|---|---|---|
| HaplotypeCaller, 8 GVCFs | 1,767,174 | 0 | 0 |
| CombineGVCFs | 1,031,886 | 0 | 0 |
| GenotypeGVCFs | 16,657 | 0 | 0 |

The three steps together took 98 seconds with one thread, and GATK 276 (4.7.0.0)
and 271 (4.6.2.0). One of the samples on 21 other windows (97,918 GVCF records)
was identical too.

Later checks on 38 and on 21 real plant samples are in
[the comparison with GATK](CONCORDANCE.md).

Not compared yet: a whole chromosome longer than 150 Mb at normal coverage, real
autopolyploid samples, and real reads on a CPU without AVX-512.

## End-to-end concordance

`scripts/general/e2e.py` runs the whole chain on a simulated cohort twice,
gatkrs and GATK 4.7.0.0, and compares the two multi-sample VCFs with each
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

After a change to `HaplotypeCaller`, `scripts/general/remix_reads.py` looks for
rare differences: it varies a small piece of real reads at random (SNPs, indels,
repeats, depth, errors, a second haplotype), aligns them again with bwa, and
compares every record with GATK's. `simulate_even_spacing.py` makes the kind of
sample in which equally good places to cut a region are common.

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

These times are from before the bit-exact work; see "Speed" below for the
current ones.

### Record-for-record comparison

After the bit-exact work above, every output was compared with GATK 4.7.0.0
record by record (all fields, header lines naming the command left out), run on
the same x86-64 AVX-512 machine:

| Cohort | Per-sample GVCF records | Combined GVCF | Joint VCF | Different |
|---|---|---|---|---|
| 4 diploid | 41,976 | 32,112 | 200 | 0 |
| 12 diploid | 149,057 | 58,085 | 218 | 0 |
| 10 diploid, dense (1 variant per 25 bp) | 78,318 | 29,920 | 1,381 | 0 |
| 12 hexaploid (1 variant per 100 bp) | 230,931 | 62,948 | 641 | 0 |

Simulating the cohorts again on another machine (same script and seed, newer
pysam and mappy, so slightly different reads) turned up four more rules,
all fixed and listed under "Matching GATK bit for bit" and "CombineGVCFs".
With them, on the new cohorts:

| Cohort | Per-sample GVCF records | Combined GVCF | Joint VCF | Different |
|---|---|---|---|---|
| 4 diploid | 41,976 | 32,112 | 200 | 0 |
| 12 diploid | 126,366 | 55,850 | 208 | 0 |
| 10 diploid, dense (1 variant per 25 bp) | 139,484 | 54,834 | 2,597 | 0 |
| 12 hexaploid (1 variant per 100 bp) | 230,936 | 62,933 | 642 | 0 |

The dense cohort first showed a real gap (genotypes right 96.9% against GATK's
99.6%, and HaplotypeCaller 4 times slower). The cause was the assembly cutting
the haplotypes of both kmer sizes back to 128 in total, while GATK keeps up to
128 from each kmer size; in dense windows the true haplotype could come only
from kmer 25 and was dropped. With that fixed and the shared-prefix reuse
above, gatkrs matches GATK on this cohort.

