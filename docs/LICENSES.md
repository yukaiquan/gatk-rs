# Where the code and data come from

`gatkrs` is under the [Apache License 2.0](../LICENSE). This page lists what in the repository was translated, adapted or copied from elsewhere, under which license, and what that license asks for. [NOTICE](../NOTICE) is the short form that goes with every copy.

## Code

| Part | Comes from | License | What it asks for |
|---|---|---|---|
| `src/calling` except the files below | [GATK 4.7.0.0](https://github.com/broadinstitute/gatk), rewritten in Rust | Apache 2.0, Copyright 2021 Broad Institute | Keep the license and copyright, and say that the code was changed |
| `src/calling/intel_libm.rs`, made by `tools/libm2rs.py` | Intel's `e_log.S`, `e_log10.S`, `e_exp.S`, `e_pow.S` in [Android's C library](https://android.googlesource.com/platform/bionic/+/refs/tags/android-9.0.0_r1/libm/x86_64/) | BSD 3-Clause, Copyright 2014 Intel | Keep the notice in the source and with every program; no use of Intel's name for promotion |
| `strict_log` in `src/calling/jmath.rs` | fdlibm's `e_log.c` | Sun's permissive notice, 1993 | Keep the notice |
| `JavaRandom` in `src/calling/jmath.rs` | Written from the algorithm in the API documentation of `java.util.Random` | | |
| `src/calling/cmath.rs`, factorials in `src/calling/genotype.rs` | [Apache Commons Math 3.5](https://commons.apache.org/math), rewritten in Rust | Apache 2.0 | Keep the license and its NOTICE, and say that the code was changed |
| `src/calling/gkl.rs` | The PairHMM of [Intel GKL 0.9.1](https://github.com/Intel-HLS/GKL/tree/0.9.1) | MIT, Copyright 2016-2024 Intel. GKL's README adds that PairHMM code it took from GATK is under BSD 3-Clause | Keep the notice |
| `src/tools/mark_duplicates` | Picard 3.5.0's MarkDuplicates (`MarkDuplicates.java`, `OpticalDuplicateFinder.java`, `DuplicationMetrics.java` and `markduplicates/util`) and how HTSJDK 5.0.0 checks and writes BAM records, headers and metrics files, rewritten in Rust | MIT, Copyright 2009-2016 Broad Institute | Keep the notice |
| `murmur3_chars` in `src/tools/mark_duplicates/record.rs` | `Murmur3.hashUnencodedChars` of HTSJDK 5.0.0, which took it from Guava | Apache 2.0, Copyright 2011 The Guava Authors | Keep the license and copyright, and say that the code was changed |
| VCF, BAM, TBI and CSI code | Follows the behavior and file layouts of HTSJDK 5.0.0, Picard 3.5.0 and HTSlib 1.21 | MIT in the files used | Keep the notices |
| Linked crates | crates.io, exact versions in `Cargo.lock` | MIT, Apache 2.0, BSD-style, Zlib, Unlicense or Unicode, no copyleft | Keep the license texts; `scripts/release/package.py` puts them into each download |

The license texts are in [third-party-notices](third-party-notices).

### Read, not copied

Some behavior could only be learned from source under stricter licenses. None of that code is in the repository:

- `src/vcf/tribble.rs` reads HTSJDK's `.idx` files. Their layout was read from HTSJDK files with an LGPL 2.1 header; the reader was written for this project.
- `src/vcf/filter_order.rs` lists FILTER values in the order of Java's `HashSet`, and the merge heap in `src/calling/combine/queue.rs` keeps the order of Java's `PriorityQueue` for equal keys. Both are standard structures written for this project and checked against Java's output.

Versions 0.1.0 and 0.1.1, and the source before 0.1.2, held a file that was translated from OpenJDK (GPL version 2 only). `src/calling/intel_libm.rs` replaces it. It gives the same results as Java 21 on 34 million inputs, special values included.

## Data and pictures

- **Test data:** all of it is simulated by scripts in this repository (`scripts/general/simulate_cohort.py` and others), or typed in. No sequencing data of a real sample is included.
- **Stored results:** `tests/fixtures/release-check/*/*.records.gz`, `tests/fixtures/mark-duplicates/expected.json` and most JSON files in `docs` are what GATK 4.7.0.0 or `gatkrs` wrote for such data. `docs/upstream-help.txt` and `docs/gatk-4.7.0.0-visible-help.txt` are GATK's help output (Apache 2.0).
- **Pictures:** drawn by `scripts/readme_images.py`. Their letters are outlines of Inter, JetBrains Mono and Noto Sans CJK (SIL Open Font License 1.1, which leaves pictures made with a font free).
- **`docs/gatk-jar-notices`:** the license files found inside GATK's own program file, kept as a record of what GATK bundles. None of those components is part of `gatkrs`.

[SOURCE-RESEARCH.md](SOURCE-RESEARCH.md) and [DEPENDENCIES-AND-LICENSES.md](DEPENDENCIES-AND-LICENSES.md) are the older, milestone by milestone records.
