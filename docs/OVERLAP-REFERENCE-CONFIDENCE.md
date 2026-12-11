# Overlap reference-confidence correction (development only)

Follow-up: the separately guarded overlapping profile is now available under the existing experimental switch; see [installed overlap Caller](OVERLAP-CALLER-INSTALLED.md). Historical admission/rejection statements below describe the recorded stage.


Base 995c0b5c. No public Caller or downstream change. This fixes the reference-block residual by giving the development reference-confidence path the already validated prepared pair qualities. No PL, coordinate, DP, quality threshold, or expected output is substituted.

## Evidence before changing emission

Fresh Broad 4.7.0.0 runs on the four locked artificial BAMs used both `-ERC BP_RESOLUTION` and `-ERC GVCF`, same interval/reference/parameters otherwise. The Rust per-base diagnostic computes original and prepared reference-confidence views independently of SNP PairHMM values. Broad files are comparison outputs only.

For agreement and conflict cases the original-quality view differed at exactly three nonvariant positions:

| POS | DP | Raw PL | Prepared PL = Broad BP result | Prepared quality counts |
| --- | --- | --- | --- | --- |
| 1130 | 30 | 0,90,1313 | 0,90,1313 | Q39:30 |
| 1131 | 33 | 0,99,1447 | 0,99,1330 | Q20:6, Q39:27 |
| 1132 | 36 | 0,108,1582 | 0,108,1347 | Q20:12, Q39:24 |
| 1133 | 39 | 0,117,1716 | 0,117,1364 | Q20:18, Q39:21 |

The block 1131..1168 uses componentwise minimum PL, not the SNP likelihood and not a last-position representative. Both nonzero component minima here occur at 1131. Minimum capped GQ remains 99; median DP remains 60; MIN_DP remains 33. At 1168 prepared qualities are Q20:60, PL=0,120,1800, capped GQ99. The variable-quality case similarly changes the block tail 1127→1057; the nonoverlap control has no changed base-level result. All four prepared views match all 500 nonvariant BP records in DP/GQ/PL. Full neighboring sites and before/after blocks are retained in [pre-emission diagnostic](overlap-reference-before.json).

Version-fixed rules: [ReferenceConfidenceModel](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java) evaluates pileup qualities separately from variant PairHMM. [HomRefBlock](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/variant/writers/HomRefBlock.java) accumulates per-component minimum PL; block DP is the median and MIN_DP the minimum. The existing Rust aggregation was correct; its evidence quality source was inconsistent.

## Minimal runtime change and limits

Only `overlap_diagnostic_records` provides prepared reference reads to the shared row builder. Other callers retain the existing raw-evidence branch. A development reference-confidence entry permits zero quality only at a discovered SNP that is excluded from reference-site emission; ordinary reference quality validation remains unchanged. Independent unit coverage verifies ordinary rejection and rejection of a zero quality at a neighboring non-event position. Bases, mate identities and depth observations are retained, not merged into one fragment or deleted.

The diagnostic still emits rows only, no complete producer header or output file. Broader clipping/assembly placement, arbitrary overlapping pairs and downstream use are NOT admitted. Ordinary `gatkrs HaplotypeCaller --rust-experimental true` still rejects the three overlap cases with no output. This is not general GATK compatibility.

## Fresh final results and replay

[Final per-base/full-row evidence](overlap-reference-results.json): agreement 20/20 rows, conflict 20/20, variable qualities 20/20 and nonoverlap 40/40, all exact data-line equality with fresh Broad GVCFs. Each also matches 500 BP reference sites. Variant PL/QUAL/INFO remain exactly matched. Reference/variant boundaries, DP/MIN_DP/GQ are unchanged. Runtime 14.47 seconds.

From the source checkout, existing pinned synthetic fixtures and local jar are required, with new output directories:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --bin gatkrs --example overlap_reference_dev --example overlap_annotation_dev --example overlap_quality_dev
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_reference.py \
 --case ../evidence/overlap-quality-differential-v2 --fixture ../same-alt-low \
 --reference-binary target/debug/examples/overlap_reference_dev \
 --caller-binary target/debug/examples/overlap_annotation_dev \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/overlap-reference-new
```

The driver checks BAM/jar hashes, records every actual command, and asserts all prepared BP fields and all GVCF data rows. `$ROOT` in committed records denotes the checkout parent. Initial diagnostic compilation exposed private BAM/reference modules; moving the diagnostic into the existing internal component fixed it without exporting those modules. Original failed scratch directories are retained.

195 library tests passed. Strict Clippy passed after moving the new diagnostic before the test module, without suppressing the warning. [Quality/formal-guard regression](overlap-reference-quality.json) passed in 8.59 seconds; [nonoverlap 40/30-row regression](overlap-reference-nonoverlap.json) and 10 negatives in 3.98 seconds; [native compressed three-step regression](overlap-reference-native.json), 54 Rust CSI / 54 Broad TBI queries, 15 negatives and one-winner publication in 10.30 seconds. No raw fixture, upstream jar or reference is included in the patch. Local only; no push/upload/deployment.
