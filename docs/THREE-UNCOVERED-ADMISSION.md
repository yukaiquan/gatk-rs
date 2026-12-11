# Three diploid samples: covered SNP, covered reference, uncovered site

Follow-up: [validated three-sample zero-information joint path](THREE-UNCOVERED-JOINT.md) resolves the blockers below; this document preserves the original failed admission evidence.

Base 70f74482; same runtime as c674b98a. This is an installed-command differential, not newly enabled compatibility. Runtime guards and algorithms are unchanged. The completed two-sample [cold chain](OVERLAP-COLD-CHAIN.md) remains intact.

Inputs are entirely artificial/non-pathogen. The variant and covered reference gVCFs are the actual newly verified conflict-case Caller products from that cold run, separately for Broad and Rust. The third BAM is generated deterministically from the original synthetic reference-read geometry, shifted 200 bases upstream, with independently fetched exact reference bases, explicit sample N, MAPQ60/BQ40 and its own BAM index. It retains reads inside the requested interval but none at the SNP. No gVCF is edited to create missing coverage.

Both implementations reran Caller on this third BAM with the same 900–1400 interval and GVCF parameters (Rust's explicit experimental reference-only option additionally required). All 18 data lines match, including the zero-depth block at the SNP. Fresh Broad 4.7.0.0 Combine and Genotype runs use P-R-N and N-P-R input orders. Each produces 45 merged rows and one final variant row. Final header sample order is taken from the actual VCF, not assumed to follow argument order.

At POS1169, the merged N sample is `./.:.:0:0:0:0,0,0,0,0,0` under GT:AD:DP:GQ:MIN_DP:PL. Final N is `./.` with absent remaining FORMAT values. Broad reports AC=1, AN=4, AF=0.250, MLEAC=1, MLEAF=0.250, DP=90, QUAL=468.63 and QD=7.81 in both orders. Covered reference and variant fields remain as in the two-sample case. The zero-information sample is excluded from AN but is not equivalent to removing it from inference: the two-sample baseline had QUAL=467.91 and QD=7.80. These observed changes identify a numerical acceptance requirement; they are not constants to copy into Rust.

## First actual Rust blockers

- Rust's own three Caller products: Combine rejects unsupported native producer declarations, before producing a result. The three-sample contract currently accepts original input, not this Rust-pair source family.
- Original-input interoperability test using the real Broad single-sample gVCFs: installed Combine rejects `three-sample positive SNP depth required` in both orders. This is separate from the Rust-native chain, not a substituted successful run.
- Installed Genotype reading the real Broad merged gVCF in its existing original-input mode: rejects `site depth budget` in both orders. No final Rust record is emitted and no approximate equality is claimed.

The complete [evidence](three-uncovered-admission-results.json) includes commands, hashes, errors, third-Caller comparisons, Broad merged rows and final rows. The differential took 8.37 seconds. All six rejected downstream operations left no result. Completion means the differential ran, not that Rust supports the queue.

The source checks at `src/combine_gvcfs.rs` and `native-gvcf-oracle/merged_input.rs` intentionally reject zero depth in cohorts. The existing `native_zero_depth_snp` calculation is specifically restricted to two samples, while the three-sample dispatch selects `native_three_joint`. Deleting the guards would therefore not establish correct three-sample inference. The next necessary change is a tested per-sample zero-information likelihood path preserving prior participation while excluding no-call alleles from AN, followed by native producer admission with full record validation. Five-sample work is deferred until this three-sample case is correct.

## Reproduce

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_three_uncovered_gate.py \
 --fixture ../same-alt-low --case ../evidence/overlap-cold-chain-v2/conflict-cold \
 --reference-bam ../evidence/public-forward-reference-v1/FWD.bam \
 --binary ../install-overlap-genotype-v1/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/three-uncovered-gate-new
```

New output directory required. Input/reference/jar hashes are verified. Rust commands use empty PATH. Only synthetic fixture generation, comparison scripts and evidence are added; no production/default/format admission changes, push, upload or deployment. Python syntax and diff checks pass. No new Rust test/Clippy run is claimed for this script-only increment; the runtime is exactly the previously tested build.
