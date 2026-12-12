# Canonical zero anchor with covered interior SNP

The existing explicit plain diploid overlap-trio contract now additionally accepts its reference-only third track with canonical zero information at the deletion anchor and positive reference evidence at the interior SNP. It still requires exactly one nonrepeat one-base deletion, one separate SNP at the deleted base, the same audited reference and complete interval. The existing fully covered third track remains accepted. Interior zero information, arbitrary missing fields, other event combinations, other ploidies, compression and default-mode expansion are not added.

## Independent result

Both engines independently cold-run the artificial BAMs using pinned Broad GATK4.7.0.0 or installed Rust. Each consumes only its own intermediate files. ABC and CBA orders each match the complete sample header and data rows:

- Caller: deletion22 rows, SNP21 rows, asymmetric reference9 rows.
- Combine:47 rows, including reference-block splits and six/ten-value PL projections.
- Independent Genotype:2 rows, byte-for-byte including INFO ordering and all samples. Runtime metadata is excluded from comparison.
- Third sample: anchor `./.` with AN4 and QUAL406.58; interior `0/0:2,0,0:2:6:0,6,90,6,90,90`, AN6, QUAL456.92. These are measured outputs, not runtime constants.

The input is the already recorded `snp-only` synthetic BAM geometry. No Broad merged/final file becomes a Rust computation input. The first retained implementation difference was anchor QUAL406.53 versus Broad406.58, with the other final fields matching. The correction projects REF/real-ALT PL before AF, removing NON_REF exactly as the existing GenotypeGVCFs callRegion model requires, retains the flat sample, and uses the established indel pseudocount. It does not adjust confidence thresholds or rounded values.

## Checked boundaries

Combine accepts the third reference block at the anchor only when DP=MIN_DP=GQ=0 and all reference PL are zero, or when it meets the previous covered-reference contract. The interior must remain covered. The complete merged-input validator binds this role to the same reference-only sample, validates the zero anchor tuple and rejects zero anchors on the deletion/SNP contributors. It still validates full metadata, contiguous blocks, REF, star geometry and projection before inference.

The zero-information likelihood participates in AF but its projected no-call contributes neither AN nor QD/ExcessHet genotype evidence. Interior star inference is unchanged. The original pair, ordinary SNP, and covered-anchor paths preserve their previous dispatch. Genotype does not infer a reference call merely from sample presence or raw read coverage.

## Reproduce

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
 ../tools/cargo/bin/cargo install --locked --offline --path . --root ../install-overlap-asymmetric
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_trio.py \
 --reference-coverage snp-only \
 --binary ../install-overlap-asymmetric/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/asymmetric-new
```

Output must not exist; Python/pysam and Java are required. This is acceptance mode, without `--record-blocker`. Exact installed command arguments, raw input hashes and full independent output comparisons are retained by the driver. Both downstream commands use the existing explicit `--rust-input-mode rust-pair --rust-single-deletion true --rust-three-sample true` selectors, with experimental mode enabled and ordinary plain output. No new runtime option is introduced.

The `both` test mode retains the prior56-row merge/two-row final; the `anchor-only --record-blocker` control still rejects because its emitted reference block is zero-information at both events. Its raw anchor read depth is not substituted for gVCF confidence. Pair cold regressions and36 negatives run within each invocation. The accepted trios retain10 Combine negatives and now18 Genotype negatives, including malformed anchor PL/GQ/AD, star mapping, source/interval/reference, late records, no-overwrite and unsupported bundle cases. All failures publish no new result.

No real or pathogen data, deployment, main update, general compatibility claim, or trio compression is involved. Source and focused synthetic test/report changes alone are synchronized to the experiment branch. Reports distinguish first-failure evidence from the final passing build.

## Final checks

460 locked offline Rust tests pass,10 remain ignored; strict all-target Clippy and formatting checks pass. Fresh six/twelve-sample ordinary SNP plain chains and native compressed chains pass, with1071/1711 HTSlib region queries and27 native rejection checks each. These verify preserved old transport, not newly supported overlap compression. Final cold runs for the new SNP-only and old both-covered trios each complete in about19 seconds on this machine; these timings are not benchmarks. `diploid-overlap-asymmetric-results.json` preserves the initial0.05 QUAL difference, final full-row comparisons, exact negative errors, hashes and independent regression digests.
