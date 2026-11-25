# Bounded higher-ploidy AF numerical component

`src/poly_af.rs` is an internal numerical component, not a caller or CLI extension.
It accepts equal ploidy 4 or 6, 1–3 artificial entries, two nominal ordinary
alleles, and complete strictly positive integer PL arrays (1–1000). No genotype
files, reference sequences, real samples, depth, NON_REF, star or multiallelic
semantics are supported. Existing command contracts remain unchanged.

The explicit pseudocounts are REF=10 and ALT=0.01. This tests the iterative cohort
`AlleleFrequencyCalculator.calculate` API, including a one-entry cohort; it does
not implement the separate single-sample beta-prior API or claim all CLI defaults.
For ploidy p there are p+1 genotypes. Their weights include C(p,k), and effective
allele counts sum posterior-weighted copy counts, not genotype counts. The
Dirichlet update uses mean weights, with convergence at maximum count change
<=0.1, and a defensive 1000-iteration rejection budget. Returned MLE is the
rounded expected ALT count at convergence. It is not the direct PL-winning GT.
Final no-variant probability uses posteriors after the last frequency update;
QUAL is -10 log10(P(all REF)), distinct from an AF point estimate.

## Reproduction and evidence

Run `python3 scripts/poly_af_audit.py --out tests/work/poly-af-new` with the pinned
GATK 4.7.0.0 JAR and the local Rust toolchain. The adapter invokes only in-memory
Java numerical APIs through reflection; it creates no VariantContext or genomic
files. The Rust probe calls the actual component. Java is a test dependency only.
The report in `poly-af-results.json` records input/output hashes, groups, limits,
observed errors and counterexamples distinguishing MLE from direct PL calls.
Cases include flat positive likelihoods, dosage bases, deterministic random
arrays, weak evidence, PL upper bounds and reversed entry order. MLE counts must
match exactly. Floating comparisons have fixed absolute limits (QUAL 1e-9,
log10 probability 1e-10, probability 1e-12, initial effective copies 1e-10).
This is numerical agreement, not bit-identical floating arithmetic. It does not
prove general multiallelic AF, mixed ploidy, missing likelihoods, genotype
assignment, annotation or end-to-end polyploid command compatibility.

## Source and attribution

Behavioral source: Broad Institute GATK 4.7.0.0, Apache-2.0, commit
`0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`:

- [AlleleFrequencyCalculator.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java)
- [Dirichlet.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/Dirichlet.java)

The bounded Rust implementation and test adapter are independently authored.
Existing LICENSE/NOTICE and upstream attribution remain; no new runtime dependency.

## Recorded validation

830 original/Rust numerical comparisons passed. Rounded ALT counts matched
exactly; maximum absolute QUAL error was 1.1368683772161603e-13 and nonreference
probability error 1.0547118733938987e-15. Targeted `cargo test --locked --lib poly_`
passed 9 tests; `cargo test --locked --lib number_g::tests` passed 8 (4 overlap,
13 unique tests in total). Library Clippy with warnings denied, rustfmt on the
new module, command inventory regeneration/check and git whitespace checks passed.
No full genomic workflow suite was run; no genomic input/output was used.
