# Independent partial-annotation synthetic VCF

The development example now has `--vcf REF MERGED NEW_OUTPUT`. It uses the same
bounded parser, automatic AF selection, conditional calls, frequency and depth
cleanup components as the field report. It never accepts Broad final output as
an input. This is not a public GenotypeGVCFs mode or complete compatibility claim.
Use the hash-locked runner below: its exact fixture identity checks remain the
source gate. Direct example invocation is a development interface and does not
establish general provenance/schema admission.

Before changes, the preserved field baseline had zero differences in compared
fields and nine absent INFO keys. This stage adds exactly two:

- INFO DP is parsed as a positive bounded integer and preserved from the input.
  GATK 4.7.0.0 `GenotypeGVCFsEngine.addGenotypingAnnotations` carries original
  attributes forward; this is not an unproven sum of final sample depths.
- MQ is independently finalized from RAW_MQandDP as square root of squared-MQ
  sum divided by its own read count, serialized to two decimals. Its denominator
  is not INFO DP. Missing/invalid tuples, zero count, count exceeding DP,
  negative values and values beyond this experiment's budget reject.

Apache-2.0 pinned source attribution:
[GenotypeGVCFsEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java),
[RMSMappingQuality](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/RMSMappingQuality.java).
Deprecated MQ payloads and general annotation reduction are not supported.

## Measured output

Four independently written VCFs (two existing artificial role sets, ABC/CBA
order repeats) contain eight rows / 24 sample comparisons. HTSlib 1.21 reads and
rewrites every file with the expected sample order and audited contig length.
REF/ALT, position, QUAL, missing ID/FILTER, GT/AD/DP/GQ/PL, AC/AF/AN/MLEAC/MLEAF,
INFO DP and MQ match the actual pinned Broad final records. Frequencies retain
the prior 0.0005001 stored-precision tolerance; QUAL/MQ use 1e-5 on parsed floats.
No frozen final values enter the Rust computation.

Remaining INFO: BaseQRankSum, ExcessHet, FS, MQRankSum, QD, ReadPosRankSum, SOR.
These are omitted rather than invented. Headers use a genuine Rust development
source and declare partial annotations, not copied Broad command metadata.
General emission, other variants, sample counts and production use remain
unverified. No CSI or BGZF output is added by this step.

## Publication and failure checks

The example validates all records, computes the complete output, checks the
reference session again, then calls existing `output_pair::write_new_file`.
An existing target remains byte-identical; a late malformed raw MQ record
publishes nothing, as does a missing parent. No stdout VCF is emitted on errors.
Input and output each have 1 MiB budgets; existing line/header/record/window and
sample budgets remain. Publication inherits the Unix writer's ordinary-error
rollback and exclusive-parent assumptions, not a power-loss durability claim.
Four focused tests (including diploid gold) and strict Clippy pass.

## Reproduce

Use the preserved `low-mixed-acgt` fixture as `$WORK`; choose a new `$REPORT`.
Python with pysam is only the independent verifier. No raw fixture is in the
patch. The runner verifies the existing reference/merged/final hashes before
invocation, then reads final files only for comparison after Rust has written.

```sh
cargo build --offline --locked --example check_mixed_fields_dev
python scripts/high_coordinate_mixed/check_vcf.py --workdir "$WORK" \
  --checker target/debug/examples/check_mixed_fields_dev --output "$REPORT"
cargo test --offline --locked --lib narrow_vcf_info
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo clippy --offline --locked --lib --tests --example check_mixed_fields_dev -- -D warnings
```

The earlier TSV and `--numeric` modes remain available. Default `gatkrs`
commands, source guards and resource limits are unchanged. Next acceptance work
is one independently proven remaining annotation, not declaring these partial
VCFs fully equivalent.

## Subsequent bounded extension

[Rank-sum carry-forward](RANKSUM-VCF-CARRY.md) adds the three validated source
scalars without recomputation. Current remaining INFO is ExcessHet, FS, QD and
SOR; the initial seven-field list above records this stage's original result.
