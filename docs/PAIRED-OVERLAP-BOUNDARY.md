# Overlapping paired-end boundary (Broad 4.7.0.0)

This stage adds a reproducible differential, not overlap support. Runtime Rust code and public admission are unchanged from a73fc8bf. Only artificial diploid input is used. Both installed Rust calls reject with `overlapping mates unsupported`, exit 2, and no output.

## Independent observations

Starting from the hash-checked nonoverlap fixture, the driver gives each of 30 proper FR pairs two 110-base ends with 80 bases of overlap. Both ends cover the SNP. Agreement has 15 ALT/ALT and 15 REF/REF fragments. Conflict flips the second-end base in three ALT-first and three REF-first fragments. Both retain 60 site observations, raw REF/ALT 30/30, and input qualities 39/40. These are newly generated synthetic inputs, not modified gVCF records.

Fresh Broad HaplotypeCaller runs use the same reference, interval and ERC parameters for both inputs. Its actual `--bam-output` records show:

| Observation | Agreement | Six conflicting fragments |
| --- | --- | --- |
| Site BQ after overlap processing | 60 observations at 20 | 48 at 20; 12 at 0 |
| GT / DP / AD / GQ | 0/1 / 60 / 30,30,0 / 99 | same |
| PL | 562,0,562,652,652,1304 | 476,0,476,563,563,1127 |
| QUAL | 554.64 | 468.64 |
| BaseQRankSum | 0.000 | 0.011 |
| ReadPosRankSum | 0.007 | -0.037 |

Each gVCF has 20 data rows; the first difference is row 13, the variant. All reference rows agree between these two Broad runs. Full rows, commands, hashes and diagnostics are in [paired-overlap-results.json](paired-overlap-results.json). HTSlib/pysam reads both VCFs independently.

These results rule out replacing DP with the fragment count (30) or deleting BQ-zero observations directly from AD. They do not prove that quality adjustment alone is sufficient for Rust equivalence. Pair relationships, assembly/PairHMM evidence, annotation assignment and reference confidence must be preserved together. The next implementation gate is full output equality for both cases through that pipeline; no approximation is emitted now.

## Fixed source cross-check

Broad [FragmentUtils.java at 4.7.0.0](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/fragments/FragmentUtils.java), blob `bd4b57abe0acf52651f85287390237ede5d4bb31`, caps agreeing overlap qualities and optionally zeroes disagreements. [AssemblyBasedCallerUtils.java](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java), blob `b1c226939373f63bb671f99a2becbe93dca5080d`, calls overlap cleaning with conflicting qualities zeroed during region preparation. The actual BAM output above independently confirms the observed 20/0 values; source inspection is not treated as an executed API test.

## Reproduce locally

From the source directory, with the existing local artificial fixtures and pinned jar (not bundled in the patch):

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_paired_overlap_boundary.py \
  --fixture ../same-alt-low --paired-case ../evidence/public-paired-boundary-v1 \
  --binary ../install-paired-genotype-v1/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/paired-overlap-new
```

The output directory must be new. Input/jar hashes are checked before generating inputs; missing or changed fixtures fail. Rust runs with empty PATH. Broad outputs are only comparison evidence, never Rust inputs. Every actual command is recorded in the JSON; `$ROOT` denotes the local parent of this checkout.

The overlap run took 4.04 seconds. Existing nonoverlap Caller regression took 3.70 seconds: original 40 rows and independent 30 rows match fresh Broad; 10 negative cases remain rejected. Existing separated native chain took 9.83 seconds: both sample orders, Caller/Combine/Genotype data comparisons, 54 Rust CSI and 54 Broad TBI queries, 15 negative cases and concurrent single-winner publication passed. See [nonoverlap evidence](paired-overlap-nonoverlap-regression.json) and [native-chain evidence](paired-overlap-native-regression.json) for exact replay commands and outputs. CSI and TBI are not claimed to be interchangeable.

Strict `cargo clippy --offline --locked --all-targets -- -D warnings` passed. No runtime calculation, default, downstream admission, or paired compressed-output support changed. No real data, remote write, upload or deployment was used.
