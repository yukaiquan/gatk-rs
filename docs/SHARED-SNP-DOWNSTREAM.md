# Shared-read two-SNP downstream differential

Starting at d535438d, no Caller or scientific code changed. This test uses the
existing locked artificial cis two-SNP BAM and previously validated FWD exact
reference BAM, with the same short reference and interval 900-1400. No real or
pathogenic data. Broad 4.7.0.0 was actually rerun from both original BAMs, then
CombineGVCFs and GenotypeGVCFs in both input orders. Installed Rust independently
ran both Callers and attempted Combine using only its own actual gVCF products.
Rust ran with empty PATH. The reference path uses its existing explicit
`--rust-reference-only true`; both downstream commands use their existing
experimental `rust-pair` profile. Common scientific arguments match Broad.

Both Caller data outputs equal Broad byte-for-byte: 24 shared-SNP rows and 20
reference rows. Broad produces 24 combined rows and 2 final rows in each input
order, with sorted samples A,FWD. The data and commands are preserved locally
under `../evidence/shared-downstream-v2`; sanitized full data evidence is in
`shared-snp-downstream-results.json`.

## First actual blocker

Rust Combine exits 2 with `experimental contributor count or heterozygous
genotype contract`, before source parsing. The public rust-pair guard requires
one total variant record and unphased 0/1. Both orders leave no merged output or
final file. Rust Genotype was deliberately not run on a nonexistent or substituted
merged file. Existing-target checks retain sentinel contents.

The initially hypothesized source rejection was not the first observed error;
that initial failed test assertion and its actual log are retained in
`../evidence/shared-downstream-v1`. The regression now asserts the real first
error. No header/source edits or alternative input route were used.

Simply removing that guard would not be a valid fix. Source inspection shows
further independent restrictions: `native-gvcf-oracle/rust_schema.rs` recognizes
only the isolated-SNP and reference producer schemas; `merge_rust_pair` expects
exactly one unphased SNP; `decode` accepts exactly GT:AD:DP:GQ:PL:SB; the emission
has no phase-state representation. This increment leaves these protections
intact rather than claiming that source admission alone provides compatibility.

## Actual Broad field behavior

For this cis sample at each SNP, Combine changes GT from 0|1 to .|. while retaining
PGT=0|1, the original shared PID and PS. It keeps the contributor's three-allele
AD and six-entry PL. The reference block supplies a remapped six-entry PL and
MIN_DP, with missing AD and phase fields. The final SNP removes NON_REF, restores
0|1 and retains PGT/PID/PS; AD becomes two entries and PL three. The reference
sample becomes 0/0 with filled reference AD. Both final rows have QUAL=576.91,
AC=1, AN=4 and AF=0.250 in this measured input. None of these values are runtime
constants in Rust. The checker derives compared vector/phase expectations from
independently produced Caller, combined and final rows; it does not feed them
to Rust. All INFO/FORMAT values and reference-block rows remain in the evidence.

This establishes Broad's concrete contract and Rust's pre-parser limitation,
not Rust downstream scientific equivalence. The next minimal implementation
needs validated phase metadata and per-record state in the native decoder and
merger, with malformed/inconsistent phase rejection, before widening admission.
Genotype's independent phase-aware input validation remains a subsequent gate.
No claim is made for trans/unresolved downstream cases, arbitrary multiple SNPs,
mixed events, indices or broad phase compatibility.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_downstream.py \
  --fixture ../same-alt-low \
  --shared-case ../evidence/public-shared-snps-v1 \
  --reference-sample ../evidence/public-forward-reference-v1 \
  --binary ../install-shared-cli-v1/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/shared-downstream-NEW
```

The driver requires a new output directory, validates raw fixture and jar hashes,
saves exact commands/logs, asserts both real rejection outcomes and verifies the
original phase/vector transitions. Missing fixtures are errors, not skips.
Existing installed code and prior regressions are unchanged; no redundant
Clippy/build was needed for this Python-only regression. Local recovery is in
`../recovery/shared-snp-downstream`, with no raw BAM/FASTA packaged. No push,
upload, source forgery, production-default or species-specific change.
