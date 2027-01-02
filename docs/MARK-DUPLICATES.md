# MarkDuplicates

**English** | [中文](MARK-DUPLICATES.zh-CN.md) | [README](../README.md)

`gatkrs MarkDuplicates` marks PCR and optical duplicates as `gatk MarkDuplicates` does (GATK 4.7.0.0, which runs Picard 3.5.0). It writes the same records, the same header and the same metrics file.

```sh
gatkrs MarkDuplicates -I S1.sorted.bam -O S1.markdup.bam -M S1.markdup.metrics.txt
# CRAM input needs the reference
gatkrs MarkDuplicates -I S1.cram -R ref.fa -O S1.markdup.bam -M S1.markdup.metrics.txt --CREATE_INDEX true
```

### Several files of one sample

`-I` can be repeated, or name a `.list` file with one path per line, for a sample sequenced on several lanes:

```sh
gatkrs MarkDuplicates -I S1.lane1.bam -I S1.lane2.bam -O S1.markdup.bam -M S1.markdup.metrics.txt
```

The files are merged on the way, in GATK's order and with GATK's header: where two files use one read group ID for different read groups, the second gets another ID. Duplicates are found across all files. They need the same reference and the same sort order.

The options keep GATK's names. `gatkrs MarkDuplicates --help` lists them, with what is accepted without effect and what is not supported.

## What was compared

Both programs ran on the same input with the same options. The output BAMs were compared after decompression: the header text (but for `VN` and `CL` of the new `@PG` line), the reference list and every record byte for byte, so flags, tags (`DT`, `DI`, `DS`, `PG`), their order and types all count. The metrics files were compared line by line but for the two lines with the command line and the date. `scripts/general/compare_duplicates.py` does this comparison.

| Data | Records | Option sets | Different |
|---|---|---|---|
| nf-core test data: two human BAMs, one CRAM, one SARS-CoV-2 BAM | 200 to 5,644 | 13 runs | **0** |
| 1000 Genomes NA12878, high-coverage CRAM, 50,000 reads of chr20 | 50,000 | default | **0** |
| 1000 Genomes NA12878, low-coverage BAM (BWA, SRA read names), start of chr20 | 437,019 | default | **0** |
| Simulated BAMs, coordinate and queryname order (`simulate_duplicates.py`, seeds 100 to 230) | about 4,700 each | 11 option sets in turn | **0** of 131 |
| 32 public rice samples of the 3,000 Rice Genomes Project | 20,699,068 | default | **0** |
| Six of them, aligned anew, in coordinate order and grouped by name | 42 runs | 7 option sets | **0** |
| The same reads in two to nine files, BAM and CRAM | up to 994,933 | 19 runs | **0**: 15 give the same output and 2 stop in both; 2 more make GATK crash |
| Simulated CRAMs, written by GATK (BWA-style TLEN) | about 4,600 each | 4 runs | **0** |
| Simulated BAM with 47% duplicates | 1,129,111 | default | **0** |
| Simulated BAMs with reads past 600 Mb on a 700 Mb reference | 561 and 4,661 | 2 runs | **0** |
| Small BAMs with unusual input (malformed reads, wrong sort order, odd headers) | 3 to 30 | 55 runs | **0**: the 34 runs where GATK finishes give the same output, the other 21 stop with an error in both |

The simulated data holds what real data has only now and then: optical clusters on several tiles, every pair orientation, clipped 5' ends, mates on other references, unmapped mates, secondary and supplementary alignments, reads that failed QC, missing qualities, read names without coordinates, old `DT` and `PG` tags, every tag type, repeated tags, a read with more than 65,535 CIGAR operations and a reference longer than 512 Mb. The option sets cover `--TAGGING_POLICY`, `--TAG_DUPLICATE_SET_MEMBERS`, `--REMOVE_DUPLICATES`, `--REMOVE_SEQUENCING_DUPLICATES`, `--READ_NAME_REGEX null`, `--OPTICAL_DUPLICATE_PIXEL_DISTANCE`, `--MAX_OPTICAL_DUPLICATE_SET_SIZE`, all three scoring strategies, `--CLEAR_DT false`, `--ADD_PG_TAG_TO_READS false`, `-PG null`, `-PG_NAME null`, `-CO`, `-CO null`, `-ASO`, `-AS`, `--VALIDATION_STRINGENCY` and one or several libraries.

Twenty-one of these cases are stored with GATK's results in `tests/fixtures/mark-duplicates` (600 KB), five of them inputs that GATK refuses, and run with every release check:

```sh
python3 scripts/general/mark_duplicates_cases.py -- target/release/gatkrs
```

## Where the output differs from GATK

- **Compressed bytes.** The records are the same, but the BGZF blocks are compressed by another library, so the file, its `.md5` and the offsets in its `.bai` differ. GATK reads the `.bai` of gatkrs (checked with `gatk CountReads -L`).
- **References longer than 512 Mb.** `--CREATE_INDEX true` then writes `out.bam.csi`, because a BAI cannot hold positions past 512 Mb; samtools reads it. GATK writes a `.bai`, and stops with an error when a read lies past 512 Mb.
- **Messages.** The log lines differ, and the metrics file has gatkrs' own command line.

Up to version 0.1.8, pairs that a CRAM stores without TLEN and whose reads start at one position could get TLEN with the other sign, and a wrong "mate reverse" flag in the input stayed. Both are now as HTSJDK reads them: 24 random sets of CRAM 3.0 and 3.1 gave GATK's records.

## Unusual input

gatkrs stops where GATK stops, with the same message text:

- **Malformed reads.** With the default `--VALIDATION_STRINGENCY STRICT`, the checks of HTSJDK's `SAMRecord.isValid` run on every read, in HTSJDK's order, and the first problem stops the program: an invalid CIGAR, flags that do not fit together (a secondary unmapped read, mate flags on an unpaired read), mate fields out of place, an unknown read group, a sequence whose length does not match the CIGAR and the like. `LENIENT` prints each problem and goes on, `SILENT` does not check. A reference index outside the header stops the program in every mode, as in GATK.
- **Reads that are in the file twice**, as after merging a file with itself. Where a pair lies on two references, GATK stops with "Value was put into PairInfoMap more than once", and so does gatkrs, with the name of the read. Up to version 0.1.9 it went on. Where both reads of the pair are on one reference, both programs go on.
- **Sort order.** The output is checked against the sort order of its header, as HTSJDK's writer does, so a file whose header says `SO:queryname` but whose names are sorted as numbers (`r2` before `r10`) stops with HTSJDK's message.
- **`-ASO`.** The header of the output takes the assumed order (`-ASO queryname` writes `GO:query SO:unknown`, as Picard does), and an index is written only for coordinate output.

## Not supported

Each of these stops the program with an error, so nothing is silently different: barcodes and UMIs (`--BARCODE_TAG`, `--READ_ONE_BARCODE_TAG`, `--READ_TWO_BARCODE_TAG`, `--MOLECULAR_IDENTIFIER_TAG`, `--DUPLEX_UMI`), flow-based mode (`--FLOW_MODE` and the other `--FLOW_` options), a `--READ_NAME_REGEX` other than the default and `null`, SAM input, SAM or CRAM output, and a read group with a `DT` (date) field.

`--TMP_DIR`, `--MAX_RECORDS_IN_RAM` and the other memory settings, `--VERBOSITY`, `--QUIET`, `--USE_JDK_DEFLATER`, and `--USE_JDK_INFLATER` are accepted and have no effect.

## Not compared yet

- Real reads past 512 Mb (only simulated ones were compared).
- Whole-genome files at normal coverage.
- Other processors than x86-64 Linux; the release check runs the stored cases on every platform it builds for.

## Speed

One thread for gatkrs, on a 4-core Intel Xeon at 2.3 GHz; GATK 4.7.0.0 with Java 21, its time including the start of Java. Default compression (level 2).

| Input | GATK | gatkrs |
|---|---|---|
| NA12878 CRAM, 50,000 reads | 3.5 s, 1.6 GB | 0.8 s, 154 MB |
| NA12878 BAM, 437,019 reads | 5.0 s, 1.8 GB | 1.7 s, 21 MB |
| Simulated BAM, 1,129,111 reads | 9.1 s, 2.0 GB | 5.6 s, 24 MB |

gatkrs keeps one small record per read end in memory and reads the input twice, as Picard does. Of the work left, about 40% is decompression and most of the rest is compression of the output.

## How it works

The code is in `src/tools/mark_duplicates`.

1. **First pass** (`mod.rs`, `ends.rs`). Each primary mapped read becomes a read end: library, reference, unclipped 5' position, strand, score (sum of base qualities of 15 and above, or the aligned length) and its place in the file. A pair becomes one end when its second read arrives. Picard sorts all ends and takes each run of equal positions as a duplicate set; the sets never span two references, so gatkrs does this one reference at a time, which gives the same sets and keeps memory small. In each set the first end with the highest score stays, the others are duplicates; single reads are duplicates when a pair starts at the same place.
2. **Optical duplicates** (`optical.rs`). Tile, x and y come from the read name as Picard's default parser reads them. Picard compares the reads of a set of up to three directly, and builds a graph with union-find for larger sets; both are followed, including the order in which Java walks its hash tables, which decides the counts.
3. **Metrics** (`metrics.rs`, `java.rs`). Counts per library, the library size estimate, and the histograms, written with Java's number formatting.
4. **Second pass** (`record.rs`, `write.rs`). Each record is written as HTSJDK writes it: the flag set or cleared, tags sorted as HTSJDK keeps them, integer tags stored in the smallest type, the bin computed again, long CIGARs moved to and from `CG`. A record whose tags do not change is copied as it was read, as HTSJDK does.
5. **Header** (`header.rs`). The new `@PG` line, chained after the `@PG` lines that reads point to, with Picard's IDs (`MarkDuplicates.1` and so on).

CRAM input is decoded with noodles (`source.rs`), and `MD` and `NM` are added where HTSJDK adds them.

## Repeat the comparison

```sh
python3 scripts/general/simulate_duplicates.py work/in.bam 7 2500 --dense
python3 scripts/general/compare_duplicates.py --gatk path/to/gatk-4.7.0.0/gatk \
  --gatkrs target/release/gatkrs --work work/cmp -- -I work/in.bam --TAGGING_POLICY All
```

`mark_duplicates_cases.py --update --gatk path/to/gatk` rewrites the stored results from GATK.
