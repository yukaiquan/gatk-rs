# Isolated SNP NON_REF likelihood foundation

From private main `2f877ee`, `nonref_likelihoods::from_biallelic` implements a bounded reusable Rust stage over two concrete-allele likelihood rows. It computes the NON_REF likelihood per evidence item, six diploid PLs, genotype/GQ and informative AD. **No variant-gVCF writer or three-sample caller-to-joint pipeline is enabled.**

## Shared caller integration and scope

`bounded_caller::call_with_allele_evidence` executes the same validated activity/assembly/PairHMM/postprocessing/marginalization path as `call`, optionally retaining its final concrete-allele matrices. The original entry calls the same implementation without a sink; normal VCF and trace serialization are unchanged. Failed calls return no evidence result. There is no Java/Python fallback, event hint or imported original intermediate.

The NON_REF module requires exactly two real alleles,1–128 evidence items, finite log10 likelihoods in[-10000,0] and equal row lengths. It rejects NaN/infinity, malformed shapes and unsupported resource bounds. With two concrete alleles, the original median of likelihoods strictly below the best is their minimum; an exact tie uses the common likelihood. This simplification is not valid as a generic multi-allelic algorithm. Six PLs follow canonical00,01,11,02,12,22 order and reuse the existing quantized log-sum arithmetic. Informative AD applies the original strict0.2 likelihood-difference boundary; no-call AD is absent. `evidence_count` is a matrix count, **not** a general implementation of locus-specific BAM DP.

The BAM diagnostic requires one isolated SNP accepted by the existing ordinary caller. It emits the actual candidate POS/REF/ALT plus a diagnostic TSV matrix/result, not VCF or gVCF. The native acceptance fixtures have all retained reads overlapping the SNP, so their matrix count equals original DP. Partial/nonspanning reads, read disqualification, other ploidies/allele counts, ambiguous candidates and full variant annotations are not newly admitted.

```sh
./scripts/cargo-local build --locked --example nonref_likelihoods_probe
# Existing caller path; reference must satisfy its existing FASTA contract:
target/debug/examples/nonref_likelihoods_probe reads.bam ref.fa chr1:301-750
# Independent component input: two comma-separated log10 rows separated by ';':
printf '0,-4;-4,0\n' | target/debug/examples/nonref_likelihoods_probe
python3 scripts/nonref_likelihoods_audit.py --out tests/work/nonref-fresh
```

The probe limits stdin to4 MiB/1024 matrices and accumulates successful diagnostics before emitting stdout. A later malformed matrix produces no partial stdout. No new file publisher is introduced.

## Original comparisons

[Evidence](nonref-likelihoods-results.json) records266 original API comparisons, including exact ties, near-information thresholds, asymmetric evidence, swapped support, deterministic random matrices, the numerical boundary and128-read bound. The Java probe invokes pinned GATK4.7.0.0 `AlleleLikelihoods.addNonReferenceAllele`, `GenotypeLikelihoodCalculator`, genotype assignment and informative-best-allele APIs. Every NON_REF value and PL/GT/GQ/AD/count matches; native Rust computation does not consume these Java results.

The frozen ff03e22 boundary audit A/B BAMs and FASTA also pass the new diagnostic against their unchanged original gVCFs; their hashes/results are recorded separately in the regression evidence.

Eight independent ordinary synthetic BAMs are run through the actual Rust caller path and unmodified original HaplotypeCaller default GVCF. They cover24/20/8 total reads,16:6 and6:16 REF:ALT evidence, MAPQ40/60, mixed strands and two random reference contexts. Candidate POS/REF/ALT and all six PLs, GT/GQ/AD/DP match. Examples:

| Case | Original and Rust six PLs | AD | DP |
| --- | --- | --- | --- |
| Balanced24 |465,0,465,501,501,1002|12,12,0|24|
| Reference-heavy |202,0,650,251,668,919|16,6,0|22|
| Alternate-heavy |650,0,202,668,251,919|6,16,0|22|
| Low-depth8 |155,0,155,167,167,334|4,4,0|8|
| Different context |388,0,388,418,418,835|10,10,0|20|

Per-read NON_REF is compared to the original **API operating on the Rust-extracted concrete matrix**. The full-command original comparison is against the untouched final genotype fields; it does not claim that original HaplotypeCaller intermediate per-read matrices were captured and compared. Keeping these two evidence levels separate prevents component agreement being called complete command equivalence.

## First remaining difference and closed boundary

The normal Rust variant row still has QUAL`.` and INFO`.`. For the balanced24 fixture, the original gVCF has QUAL457.64 and DP/ExcessHet/MLEAC/MLEAF/RAW_MQandDP/RankSum annotations plus FORMAT SB; those fields are not produced by this new component. This is the first unimplemented part of a complete variant row, not a remaining six-PL mismatch in the tested cases.

Adjacent original reference blocks are retained in the evidence but have not been regenerated from these variant-containing reads. The reference-only adapter correctly refuses them. Correct SNP genotype fields do not justify substituting pure-reference blocks across a variant, padding ordinary PL arrays, inventing QUAL/annotations, or claiming the strict native-merger schema is satisfied. The next stages are locus-specific evidence/annotation calculation, variant-site confidence and verified reference/variant stream composition before attempting joint-mixed.

## Regression and attribution

[Regression evidence](nonref-likelihoods-regression.json):8 ordinary-caller cases retain coordinate/allele/GT/PL/GQ/AD behavior; the optional evidence path also returns exactly the same VCF and trace as `call`.24 existing reference-only BAM mode outputs remain byte-identical.28 regression refusals preserve existing output or emit no partial stdout; the primary audit adds4 invalid-matrix refusals. The final compiled probe repeats the266 original component cases (two numerical-boundary cases were added after the first264-case run and are labelled separately).

```sh
python3 scripts/nonref_regression.py --prepared tests/work/nonref-fresh \
  --reference-fixtures tests/work/ref-confidence-native-v2 \
  --reference-baseline tests/work/reference-only-bam --boundary-fixtures tests/work/caller-joint-edge \
  --out tests/work/nonref-regression-new
```

Generate reference fixture/baseline paths using [the prior BAM audit](REFERENCE-ONLY-BAM.md) if needed.472 all-target Rust tests pass, six existing ignored; strict Clippy/fmt pass. No existing production/ordinary/reference-only entry is loosened and no unrelated repository changes.

The bounded Rust logic follows GATK4.7.0.0 [AlleleLikelihoods](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/genotyper/AlleleLikelihoods.java) NON_REF semantics and reuses existing attributed diploid arithmetic. [Source SHA256 and method references](nonref-likelihoods-source.json) retain Apache-2.0 provenance; existing HTSJDK MIT notices remain. The Java probe is original test glue calling the pinned JAR, not redistributed upstream source. No new dependency, real sample or pathogenic sequence is added.
