# Checked diploid deletion/interior-SNP trio joint calling

The installed experimental plain path now accepts exactly the already checked pair plus one positively covered reference-only sample. Both ABC/CBA orders were cold-run from independently generated artificial BAMs in Rust and pinned Broad GATK 4.7.0.0. Each engine consumed only its own intermediate files. No Broad merged/final output is an inference input.

## Actual acceptance

- Caller: deletion22, SNP21, reference16 complete data rows match, including block endpoints and sample headers.
- Combine:56 complete data rows and sample header match in each order.
- Independent Genotype:2 complete data rows and sample header match in each order. Exact strings were compared, stronger than unordered INFO equality; runtime/source metadata is not expected to be identical.
- Anchor: AN6, AC1, QUAL405.25; interior SNP/star: AN6, AC1,1, QUAL456.59. Covered reference remains0/0 at both sites. These are measured observations, never runtime constants.
- Reference's final anchor AD16,0 / PL0,48,716; interior AD16,0,0 / PL0,48,716,48,716,716. All samples' GT/AD/DP/GQ/PL, INFO and QUAL match, including MLEAC/MLEAF, QD and ExcessHet.
- Original pair cold regression remains22/21 Caller,41 Combine and2 final rows in both orders, with36 prior rejection checks.
- Ten trio Combine negatives and fifteen independent Genotype negatives reject without new output. The latter cover source, duplicate sample, reference PL/MIN_DP, zero reference, star PL/AD, missing star, wrong span, late block, reference M5 mismatch, wrong mode, unsupported bundle, existing output and sidecar. Existing files are preserved.

The precise report is [diploid-overlap-trio-joint-results.json](diploid-overlap-trio-joint-results.json). `complete` and `full_chain_exact` are both true. The cold invocation took about20 seconds on this machine; this is not a performance benchmark.

## Calculation and validation

The entire persisted merge is independently validated before inference, using the previous Combine milestone's full source/reference/header/coverage/anchor/PL contract. FASTA/FAI/dictionary/M5 audit and post-computation stability checks remain. Trio inference reuses the sample loop while retaining the old two-sample wrappers.

The concrete deletion anchor uses the existing indel AF pseudocount through a bounded three-sample entry. It must not be dispatched into ordinary three-sample SNP AF. At the interior, REF/star-only genotypes are included in the nonvariant probability, while SNP and star allele retention and projected sample likelihoods are calculated from their actual vectors. The covered third sample participates in the likelihood and denominator. Missing AD completion is restricted to the validated covered hom-ref track; it does not invent ALT evidence or strand counts. QD and ExcessHet use the existing three-diploid routines. No thresholds or numerical formulas are tuned to this fixture.

An independent synthetic likelihood unit regression distinguishes star semantics from ordinary multiallelic AF, checks sample permutations, and rejects a missing third sample. The default, pair and ordinary cohort APIs retain their previous contracts.

## Reproduction

Requires Python/pysam, Java, the SHA-locked Broad4.7.0.0 jar, and a newly installed Rust binary. Output must not exist.

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
 ../tools/cargo/bin/cargo install --locked --offline --path . --root ../install-overlap-trio-joint
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_trio.py \
 --binary ../install-overlap-trio-joint/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/trio-joint-new
```

The driver logs exact argv for all three installed commands. Combine and Genotype select the plain contract with `--rust-experimental true --rust-input-mode rust-pair --rust-single-deletion true --rust-three-sample true --create-output-variant-index false`. No `--record-blocker` is used for acceptance. Raw input hashes are verified unchanged at completion.

## Limits

Only this bounded diploid, nonrepeat one-base deletion covering a separate single SNP plus a covered reference track is accepted. The separately verified canonical-zero anchor with covered interior is described in [DIPLOID-OVERLAP-ASYMMETRIC.md](DIPLOID-OVERLAP-ASYMMETRIC.md). No wholly uncovered third track, arbitrary extra contributors, extra events, complex/repeat indels, new ploidy, trio BGZF/CSI transport or default-mode expansion is claimed. This is artificial, nonpathogen, species-independent testing; it is not general GATK compatibility. The existing unrelated compressed SNP cohort regressions are separately rerun, not evidence of compression support for this overlap trio.

## Retained regression evidence

Locked offline Rust tests:460 passed,10 ignored. Strict all-target Clippy and formatting/diff checks pass. New star-AF permutation/unit regression is included. Fresh six/twelve-sample plain SNP chains and their native compressed three-stage chains pass; HTSlib performs1071/1711 independent region queries and each native chain retains27 failure checks. These cohort runs used the same scientific implementation before the final sample-count diagnostic wording clarification; both binary hashes and report digests are recorded. The final installed build was independently cold-run for the full overlap trio after that clarification.

No generated BAM/FASTA, jars, binaries or bulky evidence directories are committed. The code, synthetic regeneration driver and compact reports are sufficient to rerun with the documented tool prerequisites. Main/defaults are unchanged; this is an experiment-branch increment.
