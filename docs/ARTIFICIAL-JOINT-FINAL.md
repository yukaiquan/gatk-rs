# Internal artificial-cohort final-row generation

The internal Rust path now consumes whole artificial merged gVCFs, re-genotypes
from their likelihoods, and generates a complete final VCF data row. It computes
InbreedingCoeff from the newly projected GT/GQ/PL, not from the merged uncalled GT
or a frozen expected result. No public CLI parameter or producer admission changes.

## Evidence and actual scope

[Results](artificial-joint-results.json) record 12 byte-exact complete final-row
comparisons against the independently frozen GATK 4.7.0.0 CLI results: 6, 12 and
32 samples, one or half the samples contributing the same ALT, and both original
input orders. Output sample columns preserve the validated sorted input header.
All INFO, QUAL and sample GT/AD/DP/GQ/PL match; there are no remaining data-row
differences in these cases. Headers intentionally identify the Rust internal
producer and are not claimed identical to the original header.

The input provenance remains `gatkrs-artificial-cohort-diagnostic`, followed by
an original CombineGVCFs record, as documented in
[the scale diagnostic](COHORT-SCALE-DIAGNOSTIC.md). These are artificial numeric
files, not HaplotypeCaller-produced gVCFs or real samples. The harness checks
all input data rows against the saved baseline and records whole-file hashes.
The Rust generator receives only reference and merged text. Frozen expectations
are available only to the Python comparison harness, never to generation code.
Runtime execution uses empty PATH: no Java/Python fallback. This round used the
saved original results; it did not rerun Java, HaplotypeCaller or BAM processing.

IC is absent for all six-sample cases, and equals -0.0435 / -0.3333 for twelve
samples and -0.0159 / -0.3333 for thirty-two (one / half contributors).
The existing IC kernel requires at least ten usable diploid founders, not merely
ten header columns. This narrow profile has positive, informative evidence for
every sample and treats all as founders. Prior
[annotation-stage evidence](GENOTYPE-ANNOTATION-STAGE.md) establishes the matching
stage for these inputs. Missing, zero-depth, pedigree and annotation-exclusion
branches are not newly supported.

The exact INFO set is AC, AF, AN, DP, ExcessHet, MLEAC, MLEAF, QD, plus IC when
eligible. There is no SB, raw MQ or RankSum evidence here, so their absence does
not validate their handling in larger native cohorts. Low confidence, high QD,
multiple ALT, indels, multiple sites and unknown schemas remain rejected.

## Implementation and budgets

`native-gvcf-oracle/artificial_joint.rs` validates the complete reference, exact
artificial schema, original merge provenance and all three records before
rendering anything. It reuses the existing AF, sample projection, QD, ExcessHet
and IC kernels. Dedicated internal 6/12/32-count adapters leave the old four/five
sample wrappers unchanged. The profile requires a single contig of 3–4096 bases,
1 MiB merged-text budget, two positive nonflat reference blocks bracketing one
internal SNP, sorted unique names and consistent depths. It accepts only the
specified ref/het evidence and tested annotation branches. It is an internal
verification path, not an installed command or a general large-cohort contract.

Existing Apache-2.0/NOTICE attribution and kernel source provenance remain in
force; no new dependency, upstream Java runtime or copied Java implementation is
introduced. Publication reuses the existing no-replace VCF publisher.

## Verification and reproduction

```sh
python3 scripts/artificial_joint_audit.py --out tests/work/NEW-artificial-joint
```

Requires approved saved files in `tests/work/cohort-scale-verified`, the frozen
JSON report, and the repository Rust/Cargo toolchain with cached locked project
dependencies. The harness builds an isolated Cargo driver offline and checks it
with Clippy. This is not a claim of empty-cache/network-independent installation.
The output directory must be new. Its driver, manifests and generated files stay
outside tracked source.

- 12 whole-row comparisons plus exact sample-column order.
- 30 rejection/publication checks: late malformed records, unknown source/schema,
  wrong original version, extra INFO/site, discontinuity, REF/depth/FORMAT errors,
  existing output/sidecars, competing publishers and unchanged public limits.
- Existing four/five CLI: 16 merges, 32 final comparisons and 88 guards.
- Rust regression: 586 passed, six ignored; formatting, full-target Clippy and
  the internal driver's Clippy passed.

Next work needs an honest native producer contract and larger-cohort raw
annotations before exposing a new command mode. The current public sample limits
and all previously rejected BAM/multisite work remain unchanged.
