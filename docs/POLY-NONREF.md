# Bounded in-memory NON_REF mapping

`poly_nonref` is an internal nominal-index adapter over `poly_number_g`, with no
file parser, sequence input, CLI admission or genotype inference. It accepts
ploidy 2/4/6, unique REF-first lists of at most four labels: REF, ordinary ALT1,
ordinary ALT2 and NON_REF. Other symbolic alleles (including star), reference
padding, spanning events and real allele identity/normalization are excluded.

Merge mapping requires a source NON_REF even if all target labels already exist.
A missing ordinary target ALT maps to that source NON_REF index; multiple target
labels can therefore reuse one source index. Example source [REF,ALT1,NON_REF],
target [REF,ALT2,ALT1,NON_REF] gives [0,2,1,2]. Neither source nor target NON_REF needs to be last in this numerical API. PL expansion selects source genotype entries with that map;
it neither normalizes nor fabricates independent likelihood evidence.

Subsetting is different: all requested labels must already exist. Removing
NON_REF selects only genotypes formed from retained labels. The returned PL here
is raw projected PL, not normalized PL, assigned GT/GQ or an AF posterior. The
separate prior poly_subset research describes those later operations. Missing PL
stays missing; malformed cardinalities are rejected. No AD or annotation rule is
inferred from the PL map.

## Original API evidence

`scripts/poly_nonref_audit.py --out NEW_SCRATCH_DIR` compiles in-memory adapters
against the pinned GATK 4.7.0.0 JAR (hash in `poly-nonref-results.json`). Nominal
Java labels stand for identities only. No VariantContext, reference or genomic
input/output is created. APIs exercised:

- `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF` for merge mapping;
- `GenotypeIndexCalculator.newToOldGenotypeMap` for merged PL lookup;
- `AlleleSubsettingUtils.subsettedPLIndices` for true subset PL lookup.

882 comparisons (294 per ploidy) enumerate source and target order, including
NON_REF in each legal position, absent/present ALT, retained/dropped NON_REF and
REF-only subsets. Both maps and every projected positive integer PL entry match
exactly. A nonzero-offset, injective PL sequence detects unintended normalization
or wrong lookup. Eleven targeted Number=G and nominal-mapping unit tests pass, including
expand-then-subset round trips at all three supported ploidies.
No whole-file merge or genotyping equivalence is claimed; existing commands are
unchanged. The original mapping API has a separate duplicate-star branch; this
adapter deliberately cannot represent star rather than treating every symbolic
allele as NON_REF.

## Attribution

Behavior checked against the pinned Apache-2.0 Broad Institute GATK executable;
source reference at commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`:
[AlleleSubsettingUtils](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.java)
and ReferenceConfidenceVariantContextMerger in the same pinned source tree.
The JAR API and executable comparisons are the acceptance authority. Rust code
and adapters are independently authored; prior licenses/notices remain retained.
No new runtime dependency or Java fallback is introduced.
