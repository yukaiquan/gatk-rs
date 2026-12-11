# Complete four-ploid development gVCF

This closes the separate likelihood and reference-block stages for the locked
artificial low-coordinate balanced SNP sample. The new example accepts only
REF, BAM, explicit guarded interval and a new output path. It never reads Java
outputs or invokes Java. Default HaplotypeCaller CLI remains diploid-only.

The shared read-level annotation path computes RankSum, squared MQ/count and SB
from the discovered read/haplotype evidence. Four-ploid PL and GT use the new
Number=G likelihood stage. AF uses the existing bounded calculator with one
four-ploid sample and all three alleles, including NON_REF, with priors
10,0.01,0.00125. This is the Caller calculation, not the downstream projection
that removes NON_REF first. Its computed QUAL is 558.25, MLEAC 2,0 and MLEAF
0.500,0.00. ExcessHet is omitted for the sole non-diploid sample, as in Broad;
no final-VCF QD/FS/SOR/MQ annotations are invented for this Caller output.

All 22 data rows (one SNP, 21 reference blocks) exactly match the independently
run pinned Broad 4.7.0.0 four-ploid oracle. The header is genuinely Rust:
`gatk-rust-tetraploid-snp-development`; metadata is not Broad-identical.
HTSlib 1.21 parses and rewrites the resulting gVCF. Empty-PATH execution works.
Bad/truncated BAM and unsupported geometry publish nothing; existing output is
unchanged and a missing parent fails without creating it. All records are
computed before the shared no-clobber writer runs. Reference Session audit and
final change check are retained.

The same current binary's diploid Caller still matches 22 rows byte-for-byte.
Six focused tetraploid, annotation and AF tests pass, including diploid AF gold;
strict Clippy and formatting pass. The module is additive; shared serialization
was factored without changing diploid output.

## Run

```sh
cargo build --offline --locked --example check_tetraploid_gvcf_dev
env PATH= "$CHECKER" "$FIXTURE/ref.fa" "$FIXTURE/A.bam" artificialHigh:900-1400 "$NEW_OUTPUT.g.vcf"
python3 scripts/high_coordinate_mixed/check_tetraploid_gvcf.py --fixture "$FIXTURE" --oracle "$SAVED_BLOCK_ORACLE" --checker target/debug/examples/check_tetraploid_gvcf_dev --output "$NEW_REPORT"
```

Set CHECKER to the built example's absolute path. Verification uses the existing
locked `tetraploid-blocks-sha256.json` inputs/oracle and compares only after Rust
finishes. See TETRAPLOID-REFERENCE-BLOCKS.md for the independent Broad command.
No fixture/oracle bytes are included in the patch.

## Limits / next gap

One artificial BAM and balanced 0/0/1/1 SNP, bounded quiet interval containing
all retained unpaired single-M reads, small ACGT reference, existing rank-sum
support bounds. Other dosages explicitly reject in this new branch; no claim
for arbitrary four-ploid discovery, indels, high coordinates, CSI publication,
multiple sites or a complete Rust three-command workflow. BAM input is assumed
stable during the call, as in the existing bounded Caller. Multiple passes over
the input/reference remain; this is not a streaming or performance improvement.

The next minimum interoperability step is validation of this genuine Rust
producer and the matching guarded window by the offline merger. Do not rename
its producer or crop records to satisfy the old Broad-input contract. A separate
independent dose oracle is required before broadening the genotype restriction.
Local only, no push/upload.
