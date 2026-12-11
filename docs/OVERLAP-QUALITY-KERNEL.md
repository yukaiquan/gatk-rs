# Development overlap-quality stage

Follow-up: the separately guarded overlapping profile is now available under the existing experimental switch; see [installed overlap Caller](OVERLAP-CALLER-INSTALLED.md). Historical admission/rejection statements below describe the recorded stage.


Historical stage at 995c0b5c. The reference-block residual below is resolved in the development-only [reference-confidence follow-up](OVERLAP-REFERENCE-CONFIDENCE.md); official overlap admission remains closed.

Base: 16350a2c. No public CLI or downstream admission change. All inputs are artificial, non-pathogen diploid single-SNP data. This stage implements the single-M subset of Broad 4.7.0.0 overlap quality adjustment and measures its effect in the existing paired assembly/PairHMM/annotation diagnostic. It does not claim a complete overlapping-pair Caller.

## Rule and integration

[FragmentUtils at fixed tag 4.7.0.0](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/fragments/FragmentUtils.java) defines the default cap through PCR SNV error probability 1e-4, its Phred score, then integer division by two. Agreeing observations use min(original quality, cap); conflicting observations are zeroed when requested. Disjoint intervals remain unchanged. The component takes real base/quality vectors, offsets and optional cap/conflict policy. It has no coordinates, sample names, expected PL or QUAL embedded. Unit coverage includes below-cap asymmetric qualities, custom cap, conflicts with both policies, nonoverlap and overflow.

The new diagnostic loader first validates complete paired metadata, original BQ20..40, MAPQ40..60, bounded single-M reads and the existing reference/window budget. It then prepares qualities without dropping either mate or changing sequence/identity. The normal loader still rejects overlap. The prepared paired evidence reaches the existing graph/PairHMM and annotation code. AD and DP remain outputs of the existing likelihood/evidence logic, not a new fragment-count formula. Zero prepared qualities are admitted only through that already-validated diagnostic object.

Broad performs cleaning during region preparation. This limited implementation prepares the validated single-M view earlier; equivalence of that placement for arbitrary clipping, assembly or more complex evidence has NOT been established. No such input is admitted publicly. Reference-block aggregation deliberately remains on its original evidence path, and the residual difference below is retained rather than patched with an oracle value.

## Actual fresh comparison

The driver independently runs Broad HaplotypeCaller with bamout and the Rust development binaries from original BAMs. It never passes Broad gVCF to Rust. Every input quality vector is checked against the rule; actual Broad bamout site qualities are checked independently (60 observations in each overlap case, 30 in the nonoverlap control).

| Case | Complete rows Rust/Broad | SNP entire row | Complete-row difference |
| --- | --- | --- | --- |
| agreeing mates, original Q39/40 | 20/20 | identical | row 12 reference PL tail 1447 vs 1330 |
| six conflicting fragments, original Q39/40 | 20/20 | identical | row 12 reference PL tail 1447 vs 1330 |
| agreeing mates, per-base Q20/25/35/40 | 20/20 | identical | row 12 reference PL tail 1127 vs 1057 |
| nonoverlap control | 40/40 | identical | none |

Row 12 is the reference block 1131..1168. All other rows match, including POS/REF/ALT/GT/AD/DP/GQ/PL and variant INFO/QUAL. Agreement SNP PL is 562,0,562,652,652,1304 with QUAL554.64; conflict SNP PL is 476,0,476,563,563,1127 with QUAL468.64. Both have DP60 and AD30,30,0. These are observed results, not implementation constants. Full actual/expected rows and commands are in [results](overlap-quality-results.json).

`overlap_annotation_dev` emits diagnostic data rows on stdout only, with no producer header or output-file publication. Its success exit denotes computation, not Broad equality. The driver explicitly records incomplete equality. All three overlapping inputs remain rejected by the ordinary `gatkrs HaplotypeCaller --rust-experimental true` command without output. The next unresolved boundary is reference-confidence evidence quality; a complete gVCF must not be enabled from the present result.

## Reproduce

From the source checkout, using the existing locked local synthetic fixtures and Broad jar:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --bin gatkrs --example overlap_quality_dev --example overlap_annotation_dev
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_quality_kernel.py \
 --fixture ../same-alt-low --overlap-case ../evidence/paired-overlap-boundary-v2 \
 --paired-case ../evidence/public-paired-boundary-v1 \
 --quality-binary target/debug/examples/overlap_quality_dev \
 --caller-binary target/debug/examples/overlap_annotation_dev --binary target/debug/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/overlap-quality-new
```

The output directory must not exist; fixture and jar hashes are checked. Rust subprocesses use empty PATH. The actual differential took 7.95 seconds. Initial example path-type compilation failure was corrected before this successful run; the earlier failed scratch directory is retained.

194 library tests passed; strict `cargo clippy --offline --locked --all-targets -- -D warnings` passed. The newly built executable passed old nonoverlap Caller 40/30-row comparisons and 10 negative cases in 3.95 seconds ([evidence](overlap-quality-nonoverlap.json)); the native separated three-stage chain passed both orders, 54 Rust CSI/54 Broad TBI queries, 15 negatives and single-winner publication in 9.55 seconds ([evidence](overlap-quality-native.json)). These preserve existing supported shapes, not overlap downstream support. No remote write, upload or deployment. Patch contains code/docs/evidence only, no raw BAM/reference/jar.
