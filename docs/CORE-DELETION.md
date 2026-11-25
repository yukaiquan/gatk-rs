# Explicit installed single-base deletion chain

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-single-deletion true \
  -R ref.fa -V A.g.vcf -V B.g.vcf -O merged.g.vcf \
  --create-output-variant-index false

gatkrs GenotypeGVCFs --rust-experimental true --rust-single-deletion true \
  -R ref.fa -V merged.g.vcf -O final-bundle --rust-output-bundle CSI
```

Genotype can instead write a new ordinary `.vcf` with `--create-output-variant-index false`. The bundle contains `final.vcf.gz` and `final.vcf.gz.csi`. Each destination must be new. These are two independent processes; the second reads the actual completed merged file, not retained in-memory Combine state.

## Strict contract

This exposes only the already verified [independent deletion reader](MERGED-DELETION.md) and existing native deletion merge/model. Two samples, one heterozygous contributor, one reference sample with positive site depth, one short ACGT contig <=4096 bases, one single-base deletion with two different REF bases and ALT equal to the first. Existing schema/provenance, size, depth and confidence bounds apply. This allele-shape contract is not a general repeat normalization algorithm.

Combine accepts two original-producer plain `.g.vcf`/`.gvcf` files and emits plain merged gVCF only, with explicit indexing disabled. It first runs `native::merge_deletion`, then validates the complete result against the **same independent deletion reader** used by Genotype before publication. Genotype accepts the separately validated original or native merged plain schema, checks every REF base, contiguous coverage, the adjacent star and all sample evidence, and reuses `native_deletion_joint`.

The interior `*` must be immediately after the anchor, identify its second REF base, carry only matching INFO/DP, and have the same FORMAT/sample payloads as the anchor in this narrow frozen profile. Missing or different interior evidence fails; it is never filled from a neighboring record. The next reference record must resume after the interior. The star remains in the combined gVCF but is not emitted as an independent final variant.

Both commands require `--rust-experimental true` and the separate deletion flag. SNP defaults and explicit insertion modes still reject deletion. Insertion and deletion flags are mutually exclusive. No compressed input, longer/repeat-anchor deletion, extra variants, second contributor, region, indexed-reference, CSI-input, rust-pair or cohort combination is enabled. Combine's compressed output/bundle remains closed; Genotype only permits ordinary VCF or its existing CSI directory publisher.

## Installed acceptance

The one original frozen `simple-indel/deletion_single` fixture is checked against its earlier committed hashes and original rows. No source content or producer identity is changed. No BAM, Caller, Java, new multisite/zero-depth experiment or previously restricted workflow is run.

* AB and BA are two installed chains of **one variant fixture**, not separate biological scenarios. Each newly generated merge matches all **41 intermediate records**; each final file matches the complete single original VCF row.
* Separate direct reads of the saved original merged files also match the final row for both orders.
* Eight explicit-path HTSlib CSI queries include the deleted second REF base (which correctly overlaps the final deletion), full range and empty range.
* Fifty-five guards/checks cover old-mode refusal, mutually exclusive/profile/transport flags, known malformed source copies, unknown producer, entire REF, missing/moved star, interior AD/PL/SB/DP/INFO inconsistency, following block gap, late damaged records, overwrite/sidecars, ordinary write failures, concurrent merge and unchanged positive SNP behavior.
* The prior installed insertion chain separately passes two orders, eight CSI queries and 28 guards. Cargo all-targets passes 675 tests with seven fixture-dependent tests ignored. Strict Clippy, formatting and inventory checks pass.

Rust runs outside the checkout with empty PATH. Python/HTSlib only drive independent verification. Full data-row identity is established, not original producer-header byte identity. [Exact records, hashes and queries](core-deletion-cli-results.json).

Publication uses existing no-overwrite code. A final CSI bundle becomes visible as one new Linux directory; ordinary failure cleans its stage. The two commands are not one transaction: a successful merged intermediate remains if later Genotype fails. Abrupt process termination may leave a private stage; crash durability is not promised.

```sh
cargo install --path . --locked --root /your/new/install
upstream/csi-oracle-venv/bin/python scripts/core_deletion_cli_audit.py \
  --bin /your/new/install/bin/gatkrs --out tests/work/new-core-deletion-audit
```

Retained approved fixtures are required; no regeneration fallback. Existing GATK/HTSJDK attribution and licenses remain unchanged. Broader deletion contexts and altered interior evidence remain unsupported despite success on this fixture.
