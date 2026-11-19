# Read-oriented PCR indel-quality model

Milestone 87 implements the fixed GATK 4.7.0.0 PCR quality adjustment in a separate `pcr_error` module and connects it through an explicit option:

```
bam_multi_region reads.bam reference.fa 15 --multi-snps \
  --caller-fixed-likelihoods --pcr-model CONSERVATIVE
```

Accepted names are NONE, CONSERVATIVE, AGGRESSIVE and HOSTILE. The Rust example still defaults to NONE to preserve earlier raw/controlled experiments; selecting CONSERVATIVE is required to use the original default PCR model. Unknown or missing values reject instead of falling back. No upstream command is newly classified as complete.

## What changes, and in which direction

The model examines the **stored read bases after the existing aligned clipping**, not the reference sequence. It searches repeat units of lengths 1..8 in ascending order, retaining the first with more than one full repetition in each direction. When forward/backward units differ, the backward suffix is reconsidered using the selected forward unit. The combined count is capped at 20. The implementation preserves the original forward-unit fallback and edge behavior; it is not a longest-repeat heuristic.

Rate factors are HOSTILE=1, AGGRESSIVE=2 and CONSERVATIVE=3. For repeat count n, the quality ceiling is `max(10, round(41 - exp(n / (factor * pi))))`. Both insertion-open and deletion-open qualities become the minimum of their existing value and that ceiling. This ceiling's minimum is 10; **the PCR step does not raise existing qualities below 10**. General quality capping follows separately.

Only offsets 0 through read_length-2 are adjusted. The final base's insertion/deletion qualities remain unchanged; a one-base read is unchanged. Base substitution qualities and gap continuation are not modified. The module does not reverse-complement or shift arrays based on strand flags. Reverse-complement sequence tests compare to the original algorithm rather than assuming mirrored symmetry, and a reverse-flag BAM profile verifies the integrated stored-base convention.

The order is aligned clipping → PCR adjustment → ordinary quality capping → existing PairHMM → optional fixed normalization → allele marginalization/genotyping. This follows the pinned original quality-processing order within the admitted single-M domain. `src/pairhmm.rs` is byte-identical to the preceding milestone: recurrence, transition equations and numerical implementation are unchanged. The verification record stores its hash.

## Bounds and unsupported behavior

The independent module accepts 1..4096 uppercase ACGTN bases and matching insertion/deletion arrays of 0..127; arrays are copied and validated before processing. The caller retains its stricter ACGT/high-quality/unpaired/single-M limits, 512-base read limit and all prior region/manifest/coverage guards. N in the diagnostic is not newly admitted into the caller. General BI/BD tags, paired processing and short indels remain unsupported in this path. DRAGstr is not implemented; the original disables this PCR model when DRAGstr parameters are active, and no such mode is silently approximated here.

The diagnostic `pcr_error` takes TSV model/read/comma insertion qualities/comma deletion qualities and emits the repeat unit/count at every position plus the two adjusted arrays. Diagnostic final-position repeat reporting does not mean that final-position quality is adjusted. Invalid profiles are buffered/rejected without partial stdout.

## Original-method validation

`python3 scripts/pcr_error_differential.py` directly invokes original ReadLikelihoodCalculationEngine.findTandemRepeatUnits and PairHMMLikelihoodCalculationEngine.applyPCRErrorModel. All 7,604 profiles and 196,924 per-position repeat results match exactly across all four models, with exact insertion/deletion arrays and unchanged last-base checks. Cases include exhaustive ACGT sequences of lengths 1..5, repeat units up to length 8, counts on both sides of 20, forward/reverse-complement sequences, mixed-repeat fallback, N, qualities 0/1/9/10/20/33/39/40/45/127 and lengths up to 4096. Six malformed/late-invalid cases produce no stdout.

`python3 scripts/pcr_guard_checks.py` verifies twelve input-preserving refusals across CONSERVATIVE/AGGRESSIVE/HOSTILE for indels, paired reads, partial regional-site coverage and late BAM corruption. The original low-quality and fixed-policy evidence-discard refusals are unchanged.

## Actual full-command validation

`python3 scripts/pcr_caller_e2e.py` generates nine synthetic contexts and executes the full pinned original HaplotypeCaller in three configurations per context:

1. Original defaults, compared against Rust CONSERVATIVE.
2. EXACT PairHMM, JAVA Smith-Waterman, k=15, one requested native thread and explicit CONSERVATIVE, compared against Rust CONSERVATIVE.
3. The same controlled settings with NONE, compared against Rust NONE.

These are actual HaplotypeCaller commands from the same BAM/FASTA, with original-generated indexes. Every VCF field is recorded in `pcr-caller-e2e-results.json`, including missing confidence/annotation fields and rejected contexts. Source metadata/commands and input hashes are retained. PCR component success is not substituted for command agreement.

Eight contexts are admitted: the original trans fixture, mono/di/tri/8-base-unit contexts, a reverse-flag homopolymer case with cross-record BGZF, and left/right contig-boundary contexts. Default PL agrees in 14/16 admitted per-site comparisons. Both controlled models agree in all 32/32 admitted per-site comparisons. The previous trans residual is repaired: NONE produces `388,0,390` at chr1:251, while CONSERVATIVE and the full original default produce `387,0,390`.

A ninth 30-base homopolymer context is still rejected by the bounded assembly. Original HC emits sites for it; those original-only records and Rust's refusal are explicitly recorded and **excluded from the admitted agreement denominator**, not silently treated as a match or a no-variant call.

## Remaining default difference and indel decision

The right-boundary context retains two default PL differences: original `387,0,387`, Rust CONSERVATIVE `387,0,390`. `python3 scripts/pcr_boundary_ablation.py` changes one original command setting at a time. k=15 alone yields `387,0,390` at both sites; EXACT-only and JAVA-SW-only leave the original default value unchanged. PCR-NONE-only produces `388,0,388`, not the Rust CONSERVATIVE result. This demonstrates a k-setting-sensitive residual in this fixture; it does not establish which internal assembly path/trim difference causes it or justify changing the PairHMM recursion.

Consequently, the default PCR quality-model component has converged on the tested domain, but original default assembly behavior has not. Short indels are not enabled in this milestone: allele padding/spanning events, normalization and repeat/assembly acceptance still need their own full-command tests. Missing QUAL/INFO/AD/DP/GQ, caller confidence/emission, phasing, gVCF and other previously documented limitations remain. The sparse Rust VCF is not a complete substitute for HaplotypeCaller.

## Provenance and regression

`pcr-error-source.json` records fixed upstream source hashes and existing Apache-2.0 notices; no runtime dependency or upstream Java implementation is added or linked into Rust. All fixtures are independently generated synthetic nonpathogen data. `pcr-error-verification.json` records source hashes and checks. The preceding complete HC baseline is rerun without the PCR flag and its before/after field comparisons remain identical; the historical stage-86 report is retained, rather than rewritten solely to change runtime log hashes.
