# Independent tetraploid/hexaploid sample subsetting

`src/poly_subset.rs` is a numerical library component only. It does not change ploidy defaults, any CLI or user workflow. It consumes nominal ordinary allele indices, integer PL/AD, optional GQ and original GT, with no depth, sequence, reference or file reader. It reuses the checked Number=G projector and adds bounded inverse rank decoding for GT construction.

The tested assignment strategy is **USE_PLS_TO_ASSIGN**, not allele-frequency or posterior inference. Source contracts are pinned Apache-2.0 GATK 4.7.0.0 [AlleleSubsettingUtils.subsetAlleles](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.java) and [GATKVariantContextUtils.makeGenotypeCall](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java), with the existing GenotypeIndexCalculator ordering. Implementation/probes are independently authored and existing notices are retained.

## Observed and implemented semantics

- Project PL by retained genotype indices, subtract the retained minimum and project AD by allele index. Missing AD remains absent.
- With valid PL and multiple retained alleles, choose the first minimal canonical genotype. GQ is the next-best difference, including zero at a tie, and can exceed 99 in this in-memory API.
- If the first minimal genotype is all-reference, the original strict log10-GQ > -0.1 comparison controls no-call. Ties become no-call there; a tie at a non-reference first winner is not universally rejected.
- Missing PL stays absent. Original GT is mapped by identity, preserving missing entries and replacing removed alleles by REF, as this specific upstream assignment strategy does. Original GQ is retained when present; it is not invented when absent.
- With REF alone retained and valid PL, the normalized one-value PL is zero, GT is all-reference and original GQ presence/value is preserved.

This contract deliberately rejects malformed PL lengths. Original API probes showed that malformed lengths discard PL/GQ and fall back to original GT; the new component instead returns an explicit error. It also rejects malformed AD, duplicate/non-REF-first maps and out-of-budget values. This difference is recorded, not counted as a matching test.

## Bounds and omissions

Only ploidy 4/6, 1–8 ordinary source alleles, unique REF-first subsets, PL/GQ <=10,000 and each AD <=1,000,000. The largest allowed likelihood vector has 1,716 entries. Existing diploid projection/assignment is unchanged. These are library guards, not command acceptance.

Retained NON_REF special handling, star alleles, phase, DP-related clearing, arbitrary annotations, other assignment modes and AF/genotype posteriors are not implemented here. Symbolic probe labels identify nominal ordinary categories; they do not exercise special NON_REF semantics. No higher-ploidy gVCF or whole-file compatibility is claimed.

## Reproducible evidence

```sh
python3 scripts/poly_subset_audit.py --out /absolute/new/scratch
./scripts/cargo-local test --locked --lib poly_
./scripts/cargo-local test --locked --lib number_g
./scripts/cargo-local clippy --locked --lib -- -D warnings
./scripts/cargo-local fmt --check
```

[Recorded results](poly-subset-results.json): **1,234 complete GT/GQ/PL/AD comparisons** against the original in-memory API, covering ploidy 4 and 6, 2–4 nominal source alleles, REF-only, ALT deletion/reordering, non-normalized PL, missing PL/AD/GQ, partial original GT, flat PL, reference/non-reference ties and GQ gaps 1/99/100/145, including 202 tests of the GQ=1 boundary across integer PL offsets 0–100. Two malformed-length observations are reported separately as intentional rejection differences. Seven poly-related unit tests and four existing diploid tests cover validation, budgets, inverse ranks and missing-value distinctions; no full test suite is claimed.

No prior denied script, actual sample, VCF/gVCF file, sequence/reference, BAM or Caller was used. Java is an independent test oracle only. The new kernel does not establish higher-ploidy likelihood generation, AF/posterior models, site thresholds, annotations or full workflow correctness, and provides no reason to alter any user's default ploidy.

## Actual boundary defect found during this implementation

The first integer-only GT decision matched 1,032 probes but failed 110 of 202 added GQ=1 offset cases. For example, tetraploid PL `[2,3,3,...]` projects to `[0,1,1,1,1]` and reports GQ=1 in both implementations, but original GATK calls no-call rather than hom-reference. HTSJDK converts each input integer to log10 by division by -10.0 before GATK scales the array; `-0.3 - (-0.2)` lies strictly above -0.1. Subtracting integer PL first loses this decision boundary. The new kernel now retains the same operation order for that comparison; all 1,234 valid probes match without tolerance. A dedicated unit test separates offsets 0, 2 and 17. This corrected only the new standalone kernel, not a previously exposed production call path. Floating-point platform portability beyond this tested environment is not claimed.
