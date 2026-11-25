# Positive-depth QD computation chain

`native-gvcf-oracle/qd_annotation.rs::annotate` now connects the existing post-genotyping GT/AD denominator, unrounded QUAL, owned QD random stream and two-decimal formatter in one reusable operation. The existing optional-stream branch in `joint_workflow.rs` calls it; the no-stream branch and all sample/source/shape/high-QD admission restrictions remain unchanged. It does not infer GT or QUAL from PL, parse merged files, or introduce a new command.

The stream is borrowed from the invocation, never recreated per annotation. A temporary clone commits only after validation, adjustment and formatting succeed, so a local failure leaves caller-owned state unchanged. This error behavior is a Rust transactional contract, not a claim that the original CLI recovers from malformed records. The denominator and RNG algorithms are reused without numerical modifications or expected-value tables.

## Actual evidence

The new harness calls pinned GATK 4.7.0.0 `QualByDepth.annotate` on positive-depth numeric genotype/AD objects, using unrounded QUAL. It compares complete annotation strings with the new Rust finalizer. Java uses only fixed nominal allele/coordinate labels, not sequence data, FASTA, BAM or variant files. Eight annotations run in order twice, each run with a fresh default stream:

* Two heterozygotes with AD 9,1 and 8,2 select depth 10; both 9,1 select depth 20.
* A reference homozygote contributes no denominator despite positive AD.
* Raw 34.99 remains 34.99. Raw 34.995 displays 35.00 without consuming randomness.
* Raw 35 triggers the first draw, 25.36; an ordinary intervening annotation leaves the second high result 28.73. A homozygous-alt/heterozygous combination triggers the third, 30.97.
* Both resets reproduce all strings; draw counts are 0,0,0,0,1,1,2,3.

[Measured numeric results and hashes](qd-annotation-numeric-results.json). Four compiled numeric tests pass, including invalid/nonfinite/out-of-budget values preserving stream state. These do not exercise zero-depth data. No mismatch was found in this numeric subset; the deliverable closes duplicated calculation wiring rather than claiming a newly corrected numerical algorithm.

The historical platform transcendental differences recorded in `native-gvcf-oracle/QD-RNG.md` remain: some prior raw doubles differed by one ULP despite matching formatted output. This round does not fix or re-prove bit-exact Java StrictMath behavior. No high-QD merged-file end-to-end admission is justified solely by these tests.

## Interval regression and executed commands

```sh
python3 scripts/qd_annotation_numeric_audit.py --out tests/work/qd-annotation-numeric
./scripts/cargo-local test --locked --offline --bin gatkrs interval::
./scripts/cargo-local clippy --locked --offline --all-targets -- -D warnings
python3 scripts/coordinate_window_audit.py --out tests/work/qd-interval-regression --require-match
./scripts/cargo-local fmt --all --check
```

The interval target contains 14 passing pure-coordinate/BED tests, including padding, subtraction, intersection, clipping, invalid coordinates and the prior resolve correction. The independent coordinate-only original API matrix also matches all 10 cases. Clippy compiles/checks targets but does not run their tests. No full-suite run, merged-file end-to-end claim, BAM access, Caller invocation, multi-site workflow or previously refused test occurred.

## Sources and remaining scope

Apache-2.0 Broad Institute [QualByDepth.java at the pinned commit](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth.java) defines the depth selection, threshold and annotation formatting. The independently authored Java Random mathematical implementation and its attribution remain in `qd_rng.rs` / `QD-RNG.md`; no new dependency or upstream implementation code is copied.

Default Genotype acceptance is deliberately unchanged. To enable a new high-QD merged-file mode requires a separately approved complete input-to-final-row comparison, including real recalculated QUAL/GT/AD and all other annotations. This turn supplies the reusable numerical chain and checks, not that missing whole-command evidence.
