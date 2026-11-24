# Two separated native SNP sites — 2026-11-24

The existing two-sample native developer entries now accept one or two distinct biallelic SNP sites on their single bounded contig. At each site, one sample may contribute with a reference block in the other, or both may contribute the same ALT. The two-site extension conservatively requires separation of at least250 bp. This is an admission bound, not a claim that distance alone guarantees biological independence. The actual producer evidence uses250 bp separation and disjoint variant-supporting read groups. Three or more sites, closer sites, phasing, distinct ALTs at one site, indels, overlapping/unsorted records, unsupported annotations and existing high-QD cases are still refused. No main CLI release.

## Observed blocks before implementation

Two independent synthetic sample BAMs were run through unmodified HaplotypeCaller4.7.0.0. On a1200-base ordinary random synthetic contig, loci451 and701 have disjoint variant-supporting read spans; bridge reads provide intervening reference coverage. A has both SNPs. B contributes either at701 (mixed_sites) or451 (swapped_sites). The second site's B ALT reads use Q30, other reads Q40; strand counts also differ between sites. Source gVCFs are not edited or normalized for acceptance.

Each pair produces43 A records and42 B records. Original CombineGVCFs emits78 records using the union of block boundaries, with per-site FORMAT differing between one and two contributors. Original GenotypeGVCFs emits two SNP rows. These observed original boundaries were inspected before changing the Rust path.

## Implementation and validation

The native merger validates ALT identity per position rather than globally, limits distinct positions to two, and retains existing contiguous-record and schema checks. It reuses the same block-boundary union and per-site annotation merge. Native joint inference invokes the existing single-site implementation with fresh local state for each canonical merged variant row. All rows are calculated in memory before the existing no-clobber writer publishes. There is no per-site file append or partial success output. The legacy minimal-schema workflow remains unchanged.

[Executable verifier](verify_multi_snp.py) checks every intermediate and final data row byte-for-byte, both Rust sample orders, original reversed sample order, original GenotypeGVCFs on Rust merge output, and independent VCF parsing. Headers/provenance remain intentionally different. Hashes confirm both original producer files unchanged; Rust execution uses empty PATH. [Measured evidence](multi-snp-verification.json) includes the complete variant rows.

Mixed sites yield AC1→2 and ExcessHet0.0000→1.7609; swapped sites yield the reverse. QUAL, QD, FS and SOR also differ between sites and match original output, detecting annotation carryover. Output positions are exactly451,701. Reversed or duplicated record input is refused rather than silently sorted or duplicated.

Eight malformed/out-of-scope copied-input variants refuse both entries without output: different ALT, shifted site, phased GT, missing SB, unknown annotation, reversed records, duplicate record and indel. A separate late high-QD diagnostic changes only the second locus PL: first locus inference can succeed but no VCF or temporary file is published when second-locus QD>=35 rejects. Four overwrite attempts preserve existing outputs and directory contents. These copied negatives are distinct from the unmodified native producer evidence.

Existing three two-contributor pairs and five single-contributor pairs are rerun, with original intermediate/final comparisons, input-order checks and output protection. Cargo all-target tests pass295 with six existing ignored; clippy with warnings denied and fmt check pass. Existing resource bounds, pooled SB/raw MQ restrictions, high-QD refusal, source licenses and default/main CLI behavior are retained.

## Reproduction and provenance

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_multi_snp.py --out tests/work/multi-new
python3 native-gvcf-oracle/verify_multi_snp.py --prepared tests/work/multi-new --out tests/work/multi-check
python3 native-gvcf-oracle/verify_two_contributors.py --prepared tests/work/two-contributors --out tests/work/multi-old-two
python3 native-gvcf-oracle/verify_joint.py --prepared tests/work/native-strands --out tests/work/multi-old-one
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --check
```

Pinned original GATK4.7.0.0 JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Existing [merge/annotation source references and Apache-2.0/MIT notices](TWO-CONTRIBUTORS.md) apply. New orchestration and synthetic harnesses are original project work; no new runtime dependency, copied upstream implementation or real biological data is introduced. Earlier single-site reports describe historical scope.
