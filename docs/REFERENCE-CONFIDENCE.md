# Bounded reference-confidence production module

From private main `ff03e22`, `gatk_rust::reference_confidence` implements reusable Rust reference-only per-position likelihoods and default GQ-band aggregation. It addresses part of the measured [caller-to-joint gap](CALLER-JOINT-BOUNDARY.md). **The caller still does not emit gVCF, and the complete BAM→gVCF→joint workflow remains closed.**

The subsequent [native BAM adapter](REFERENCE-ONLY-BAM.md) now feeds this API in a separate strict reference-only entry. Ordinary variant calling and full gVCF composition remain unchanged.

## API and input contract

`reference_sites(reference, reads, start, end)` takes an ACGT reference context, prepared exact-reference `ReferenceRead` values (zero-based start, bases and qualities), and an inclusive one-based request. It returns DP, indel-informative depth (capped40), three diploid PL values and uncapped GQ for every requested base. `reference_blocks(sites)` groups contiguous sites using the default bands, with componentwise minimum PL, recomputed/capped GQ, rounded median DP and minimum DP. Gaps start new blocks. No BAM parsing or output format is hidden inside these APIs.

Inputs are bounded to4096 reference bases,200 prepared reads and BQ20–60; every read must lie inside the reference context and match it exactly. Coordinate overflow, mismatches/N, bad lengths, qualities and resource overflows reject. Request endpoints can lie inside reads because this component consumes already prepared evidence; this does not relax the existing caller's different quiet-interval contract. These are resource limits, not proof of arbitrary upstream input compatibility.

The caller must supply reads after the appropriate filtering, clipping, downsampling and realignment, with the correct reference context. This module does not perform those steps, derive evidence from variants or implement paired reads, CIGAR indels/clips, priors, alternate ploidy, flow models or arbitrary ambiguous reference bases. The published validation uses0–50 reads, BQ20/30/40/60, exact matching single-M reads and default original settings. Other cases remain outside the demonstrated end-to-end input preparation scope.

## Calculation and original behavior

The existing SNP ref-vs-any likelihood implementation is reused at the reference-confidence threshold. Indel informativeness tests both insertion and deletion shifts1–10. For exact matches with positive qualities, the unshifted mismatch cost is zero; suffix mismatch masks determine whether a shifted alignment remains plausible. This is a sequence-dependent calculation, not a fixed assumption that every base except the tail is informative. Homopolymer evidence is tested explicitly.

Indel likelihoods use the original Q45 model and a maximum informative depth40. The less confident SNP/indel likelihood vector supplies PLs; equal confidence selects the SNP vector. GQ derives from the resulting PLs. The last ten read bases can carry DP without informative indel evidence and therefore have PL0,0,0. Depth zero and positive-depth/zero-confidence remain distinct.

Default block bands are1…60,70,80,90,99,100 boundaries, including a separate99–100 band. The DP median uses upward rounding for half integers. PL minima are taken independently by component; DP, MIN_DP and GQ are not copied from a chosen representative row.

## Reproduce actual original comparisons

```sh
./scripts/cargo-local build --locked --example reference_confidence_probe
python3 scripts/reference_confidence_audit.py --out tests/work/ref-confidence-fresh
```

The probe takes reference text, prepared-read TSV and start/end, and emits diagnostic site/block TSV to stdout only after successful calculation. It is not a gVCF writer, BAM caller or registered production command. Rust executes with empty PATH. Python creates ordinary nonpathogenic synthetic BAMs and equivalent independent prepared-read descriptions; no original intermediate values feed Rust. Java GATK4.7.0.0 supplies independent `HaplotypeCaller -ERC BP_RESOLUTION` and `-ERC GVCF` outputs. The existing pysam environment indexes test BAMs only.

[Recorded evidence](reference-confidence-results.json) covers12 scenarios /24 original commands: read-end8 and padded8 depths, depth1/BQ20, depth3/BQ30, depth50/BQ60, staggered mixed depths/qualities, an even median, the GQ99 band boundary, uncovered gaps, contig end, homopolymer and empty evidence. All5100 per-position comparisons match POS/DP/GQ/PL, with original GT0/0 and AD=DP,0 checked; all28 blocks match START/END/DP/MIN_DP/GQ/PL. The evidence preserves original data rows. The Rust output is diagnostic TSV, so no gVCF header/provenance or complete VCF serializer equivalence is claimed.

The previous reference sample's end-of-read case is reproduced: eight Q40 reads produce a reference block301–740 with DP8/MIN_DP8/GQ24/PL0,24,358, then741–750 with DP8/MIN_DP8/GQ0/PL0,0,0. The median case produces DP25 with MIN_DP24, and the band-boundary case separates GQ96 from capped99. Five CLI refusal cases emit no rows; four unit tests include malformed evidence, repeats/zero coverage, median/gap behavior, resource/quality limits and coordinate overflow.

A preliminary60-read same-start case exposed default HaplotypeCaller downsampling to50: the original DP was50 versus prepared-input DP60. No sampling rule was invented in this module. The retained default-command cap case uses50 reads and still exercises the informative-depth40 cap. This distinction must be preserved when a future BAM adapter is built.

470 all-target Rust tests pass, six existing ignored; Clippy with warnings denied and fmt pass. The final compiled probe was rerun over all12 frozen fixtures with identical verified diagnostic output. No existing caller/native merger admission changes; in particular the merger still refuses positive-minimum flat-PL reference blocks. Correctly calculating such a block here is not sufficient evidence to enable it throughout joint calling.

## Source, licensing and next boundary

The independently implemented bounded Rust code follows fixed GATK4.7.0.0 [ReferenceConfidenceModel](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java), [HomRefBlock](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/variant/writers/HomRefBlock.java), GVCFBlock and GVCFBlockCombiner (Apache-2.0). [URLs and SHA256s](reference-confidence-sources.json) pin inspected sources. Existing SNP arithmetic attribution and Apache-2.0/MIT notices remain. No new runtime dependency or upstream JAR/source distribution is added; the fixtures contain no real sample or pathogenic sequence.

Next gates are a verified prepared-evidence adapter for the existing BAM caller, variant-site NON_REF likelihoods, raw annotations and block/variant stream composition. These require independent verification; ordinary variant PL arrays must not be padded to fake missing likelihoods. Only then can a restricted gVCF producer and the downstream joint contract be considered.
