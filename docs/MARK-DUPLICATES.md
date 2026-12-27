# MarkDuplicates

**English** | [中文](MARK-DUPLICATES.zh-CN.md) | [README](../README.md)

`gatkrs MarkDuplicates` marks PCR and optical duplicates as `gatk MarkDuplicates` does (GATK 4.7.0.0, which runs Picard 3.5.0). It writes the same records, the same header and the same metrics file.

```sh
gatkrs MarkDuplicates -I S1.sorted.bam -O S1.markdup.bam -M S1.markdup.metrics.txt
# CRAM input needs the reference
gatkrs MarkDuplicates -I S1.cram -R ref.fa -O S1.markdup.bam -M S1.markdup.metrics.txt --CREATE_INDEX true
```

The options keep GATK's names. `gatkrs MarkDuplicates --help` lists them, with what is accepted without effect and what is not supported.

## What was compared

Both programs ran on the same input with the same options. The output BAMs were compared after decompression: the header text (but for `VN` and `CL` of the new `@PG` line), the reference list and every record byte for byte, so flags, tags (`DT`, `DI`, `DS`, `PG`), their order and types all count. The metrics files were compared line by line but for the two lines with the command line and the date. `scripts/general/compare_duplicates.py` does this comparison.

| Data | Records | Option sets | Different |
|---|---|---|---|
| nf-core test data: two human BAMs, one CRAM, one SARS-CoV-2 BAM | 200 to 5,644 | 13 runs | **0** |
| 1000 Genomes NA12878, high-coverage CRAM, 50,000 reads of chr20 | 50,000 | default | **0** |
| 1000 Genomes NA12878, low-coverage BAM (BWA, SRA read names), start of chr20 | 437,019 | default | **0** |
| Simulated BAMs, coordinate and queryname order (`simulate_duplicates.py`, seeds 100 to 230) | about 4,700 each | 11 option sets in turn | **0** of 131 |
| Simulated CRAMs, written by GATK (BWA-style TLEN) | about 4,600 each | 4 runs | **0** |
| Simulated BAM with 47% duplicates | 1,129,111 | default | **0** |
| Simulated BAMs with reads past 600 Mb on a 700 Mb reference | 561 and 4,661 | 2 runs | **0** |

The simulated data holds what real data has only now and then: optical clusters on several tiles, every pair orientation, clipped 5' ends, mates on other references, unmapped mates, secondary and supplementary alignments, reads that failed QC, missing qualities, read names without coordinates, old `DT` and `PG` tags, every tag type, repeated tags, a read with more than 65,535 CIGAR operations and a reference longer than 512 Mb. The option sets cover `--TAGGING_POLICY`, `--TAG_DUPLICATE_SET_MEMBERS`, `--REMOVE_DUPLICATES`, `--REMOVE_SEQUENCING_DUPLICATES`, `--READ_NAME_REGEX null`, `--OPTICAL_DUPLICATE_PIXEL_DISTANCE`, `--MAX_OPTICAL_DUPLICATE_SET_SIZE`, both scoring strategies, `--CLEAR_DT false`, `--ADD_PG_TAG_TO_READS false`, `-PG null`, `-CO`, `-ASO` and one or several libraries.

Nine of these cases are stored with GATK's results in `tests/fixtures/mark-duplicates` (400 KB) and run with every release check:

```sh
python3 scripts/general/mark_duplicates_cases.py -- target/release/gatkrs
```

## Where the output differs from GATK

- **Compressed bytes.** The records are the same, but the BGZF blocks are compressed by another library, so the file, its `.md5` and the offsets in its `.bai` differ. GATK reads the `.bai` of gatkrs (checked with `gatk CountReads -L`).
- **References longer than 512 Mb.** `--CREATE_INDEX true` then writes `out.bam.csi`, because a BAI cannot hold positions past 512 Mb; samtools reads it. GATK writes a `.bai`, and stops with an error when a read lies past 512 Mb.
- **CRAM input, TLEN.** A CRAM may store a pair without its TLEN; the reader then works it out. When both reads of such a pair start at the same position, HTSJDK and the CRAM reader of gatkrs can give TLEN opposite signs. Flags, other fields and metrics are not affected. It showed in one simulated CRAM whose TLEN followed another rule than BWA's (36 of 4,600 records); it did not show in CRAMs with BWA-style TLEN or in the 1000 Genomes CRAM.
- **Messages.** The log lines differ, and the metrics file has gatkrs' own command line.

## Not supported

Each of these stops the program with an error, so nothing is silently different: barcodes and UMIs (`--BARCODE_TAG`, `--READ_ONE_BARCODE_TAG`, `--READ_TWO_BARCODE_TAG`, `--MOLECULAR_IDENTIFIER_TAG`, `--DUPLEX_UMI`), flow-based mode (`--FLOW_MODE` and the other `--FLOW_` options), a `--READ_NAME_REGEX` other than the default and `null`, the `RANDOM` scoring strategy, more than one `-I`, SAM or CRAM output, and a read group with a `DT` (date) field.

`--TMP_DIR`, `--MAX_RECORDS_IN_RAM` and the other memory settings, `--VERBOSITY`, `--QUIET`, `--USE_JDK_DEFLATER`, `--USE_JDK_INFLATER` and `--VALIDATION_STRINGENCY` are accepted and have no effect. gatkrs checks the structure of each record, not everything that `VALIDATION_STRINGENCY=STRICT` checks, so an invalid file that GATK refuses may pass.

## Not compared yet

- Real plant samples, and real reads past 512 Mb (only simulated ones were compared).
- Whole-genome files: the largest real input had 437,019 reads.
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
