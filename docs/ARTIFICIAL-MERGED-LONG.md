# Independent artificial merged-file genotyping

The internal `genotype_file` / `genotype_merged` path reopens a complete merged gVCF, validates its source-specific schema and all five records, and derives final inference inputs from its FORMAT/INFO. It receives no single-sample gVCF, Combine state or expected output. The original combined adapter shares only the inference/rendering kernel.

This remains a diagnostic artificial contract, not a new public GenotypeGVCFs mode: two samples, one heterozygous SNP contributor, two ACGT contigs of 20–50 kb, complementary outer coverage and constant per-sample reference-block evidence. The validated contigs are 24/36 kb and positions 20041/35941. Unknown schema, unsupported coverage/FORMAT and inconsistent depths are rejected. Original Combine provenance and honest Rust producer metadata are validated separately. Metadata checking is not authentication.

The reference session still performs complete layout, dictionary and M5 validation, then reads actual absolute REF bases. Every merged record is checked before inference and no-replace output publication. Existing session source-mutation limits remain documented in [REFERENCE-SESSION.md](REFERENCE-SESSION.md).

## Evidence

[Recorded results](artificial-merged-long-results.json): 16 complete final-data-row comparisons (two contigs × two input orders × two producers × plain/BGZF), 16 explicit HTSlib CSI queries (site and empty interval), and 23 rejection/no-overwrite checks. Negative cases include late corruption, truncation, missing last record, unknown schema/source, wrong REF/depth, correctly checksummed different reference, bad M5, CRC/EOF damage, ordinary gzip, missing/bad CSI and conflicting TBI. Headers remain producer-specific; only complete data rows are claimed identical.

The oracle is the fresh pinned GATK 4.7.0.0 evidence from [the previous milestone](ARTIFICIAL-LONG-SHARD.md). This run did not rerun Java or create BAM/Caller inputs. The standalone Rust driver executes with empty PATH and consumes only the merged file plus audited reference. Python/HTSlib orchestrate testing, not inference. The old four merge/final comparisons, eight negatives and two overwrite guards also pass. Cargo all-target tests and Clippy with warnings denied pass; repeated module tests are counted as invocations, not unique features.

## Transport and reproduction

Plain input is bounded to 1 MiB. Explicit BGZF+CSI reuses existing complete BGZF decoding and CSI validation, with 1 MiB encoded/decoded budgets. CRC and canonical EOF are checked. CSI validation is structural only: it does not prove association with the data, and Rust still scans the entire file. HTSlib queries explicitly name the native CSI path. This does not establish high-coordinate, large-file or production compatibility. No automatic index/output pair publication is added.

After producing the original and Rust artifacts using the prior milestone scripts:

```sh
./scripts/cargo-local build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/artificial_merged_long_audit.py \
  --oracle tests/work/artificial-long-shard-v2 \
  --rust tests/work/artificial-long-rust-v3 \
  --out tests/work/NEW-independent-merged
```

The harness builds an isolated driver with offline Cargo. Its generated `driver REF TARGET SOURCE CSI MERGED NEW.vcf` accepts target 0/1, source original/rust and explicit CSI true/false. All output directories must be new. Existing CLI defaults, sample/site limits, licenses and upstream attribution remain unchanged. No other repository or previously refused flow is modified.

Follow-up: a separate [actual >2^29 coordinate experiment](ARTIFICIAL-HIGH-COORDINATE.md) now supplies bounded high-coordinate evidence without widening this original contract.
