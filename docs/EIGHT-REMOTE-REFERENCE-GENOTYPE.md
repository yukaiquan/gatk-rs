# Eight-sample remote-reference final calling (experimental plain chain)

Base: `018eee8b8833eec298312cac4993b295b130cb71`.
This increment completes the existing bounded eight-diploid, two-separated-SNP
profile from actual BAM inputs through independent installed Caller, Combine and
Genotype processes. It does not enable general eight-sample variant calling.

## Admission and computation

Use `--rust-experimental true --rust-cohort-size 8 --rust-input-mode rust-pair`
for Combine and Genotype, with ordinary plain files and
`--create-output-variant-index false`. Genotype requires the checked remote-reference
merged schema, full reference and record validation, exactly two separated SNPs
on different contributors, both contributors covered at the other site, six
reference-only samples, and two canonical zero-depth reference samples per site.
The four uncovered reference identities must be distinct across the two sites.
Other source types, mixed ploidy, phases, events, counts and compressed transports
remain rejected by this profile. Original defaults and reference/file budgets remain.

Genotype independently reopens the real Rust merged file and derives sample roles
and coverage per site. It removes NON_REF from the numerical allele space by the
existing Number=G projection. Flat zero-information PL samples stay in the AF
calculation; absent likelihoods remain a different state. Genotypes are then
projected independently, leaving the uncovered samples uncalled and outside AN.
No role, coordinate, sample name, expected QUAL or output row is used as an algorithmic
lookup. Source strings identify validated schemas, not cryptographic authenticity.

A new bounded diploid biallelic SNP AF wrapper accepts 4–8 samples with fixed
existing SNP priors, using the same posterior equations, convergence criterion
and 1000-iteration cap. With eight diploid biallelic samples this evaluates 24
per-sample genotype states per iteration, not a Cartesian product of sample calls.
The general mixed-ploidy API retains its old three-sample limit; the existing
five-sample wrapper retains its exact five-sample guard and budget. PL cardinality,
value, empty-information and ploidy checks remain. No thresholds were adjusted.

The initial installed preflight reached AF but refused QD because the zero-depth
annotation dispatch did not handle six called samples. This was resolved by reusing
existing six-sample QD and ExcessHet components. QD high-value random branches remain
unsupported. No expected annotation constants were introduced.

## Clean differential

In a new output directory, Broad GATK 4.7.0.0 and the final installed Rust binary
each independently ran from the same artificial BAM/FASTA and parameters, orders
A-B-C-D-E-F-G-H and H-C-F-A-G-B-E-D. No prior Caller/merge/final output or cross-tool
intermediate was substituted. Rust processes ran with an empty PATH.

Every data line matches literally (including INFO ordering); run-dependent header
metadata is excluded. HTSlib verifies readability and sample columns. Caller row
counts A–H are 31,31,15,29,15,15,29,15; each order has 33 matching merged rows and
2 matching final rows. Fresh Broad final rows also equal the prior frozen eight-sample
oracle. The clean run took 50.66 seconds, reported as provenance, not a speed benchmark.

At both final sites: AC=1, AN=12, AF=0.083, MLEAC=1, MLEAF=0.083,
QUAL=455.68, DP=144, QD=18.99. E/H are uncalled on the left; C/F on the
right. The heterozygous sample has GT/AD/DP/GQ/PL
`0/1:12,12:24:99:465,0,465`; each covered reference has
`0/0:24,0:24:72:0,72,1074`; each uncovered sample is `./.`.
These are measured results only; the implementation contains none of these outputs.

[Full commands, rows, hashes and errors](eight-remote-reference-genotype-results.json)
are retained. Fifteen negative CLI checks refuse without new output, covering
missing/wrong source, duplicate sample, invalid late END/REF, truncated PL, nonflat
zero-depth PL, phase metadata, repeated contributor, uncovered contributor, a
reference track uncovered at both sites, duplicated coverage, missing explicit
options and existing output. Existing output content is unchanged.

## Reproduce

From the source directory, using the retained artificial fixtures and tools:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  ../tools/cargo/bin/cargo install --locked --offline --path . \
  --root ../install-eight-joint-replay
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --eight-sample --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-eight-joint-replay/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/eight-joint-replay
```

The output directory must be new. The driver checks locked original BAM/reference/jar
hashes and generates added reference-only BAMs deterministically, recording their
hashes. Missing prerequisites fail. No BAM, FASTA or external jar is in the patch.
The historical `--combine-only` path now checks rejection at nine samples rather
than expecting the newly supported eight-sample Genotype to fail.

## Regression and remaining scope

Fresh three- and five-sample two-SNP complete chains retain their exact Broad rows
and 13/15 negative checks. The unrelated two-sample overlapping-read cold chain is
also rerun. `cargo test --locked --offline` passes 422 tests with eight existing
ignored tests; strict all-target Clippy passes. The new AF test checks order
invariance (1e-9 tolerance), conservation of expected allele counts, flat versus
absent likelihoods giving distinct QUAL, and rejected oversized, wrong-ploidy,
wrong-cardinality and all-missing inputs. Whole VCF rows use exact comparison,
not that floating-point tolerance.

This remains the tested plain two-separated-SNP diploid cohort with the specified
coverage shape. Arbitrary sample counts, multi-allelic or mixed events, phase,
mixed ploidy, compressed eight-sample inputs/outputs, and production workloads are
not established. No real samples, push, deployment or upload were used.
