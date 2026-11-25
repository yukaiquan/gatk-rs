# Independently reopened single-base deletion (internal)

The retained `simple-indel/deletion_single` original material is available and traceable. This increment therefore follows the deletion evidence, not insertion extrapolation or the alternative artificial-cohort route. No public CLI admission changes.

```sh
cargo build --locked --example merged_genotype_dev
target/debug/examples/merged_genotype_dev deletion-original \
  ref.fa original.g.vcf new-final.vcf
# Same narrow contract, separately validated native merged schema:
target/debug/examples/merged_genotype_dev deletion-rust \
  ref.fa native-merged.vcf new-final.vcf
```

## Representation and validation

The frozen original merged file has a `TC/T,<NON_REF>` anchor at chr1:451, a `C/*,<NON_REF>` interior record at452, and the next reference block begins at453. The anchor spans two reference bases even though the record stream advances to the interior position. The independent reader now explicitly distinguishes SNP, insertion and deletion shapes and checks **every REF base** against the supplied short reference.

For deletion, it requires one two-base REF with different bases, ALT equal to its first base, one heterozygous contributor and a positive-depth reference sample. It requires exactly one immediately following interior star. Its coordinate and REF must identify the deleted base. For this narrow profile, the entire FORMAT and both sample payloads must equal those in the anchor, and its sole INFO must be DP equal to the anchor's DP. The frozen source establishes this equality; the implementation checks it and never fills missing interior fields from the anchor. Other reference-block boundaries or interior evidence changes are rejected, even when potentially valid in a broader original contract.

The common complete header/provenance, sample, contiguous-record, INFO, AD/DP/SB/raw-MQ and six-entry PL checks remain. The subsequent reference block must resume at the next position. Missing, displaced or inconsistent stars, wrong second REF base and late damaged records fail before publication.

Only after full validation does the existing `native_deletion_joint` implementation interpret the star as belonging to this deletion and infer one final anchor using the established indel model. It does not emit a separate star-only variant. No per-sample producer gVCF is reconstructed, no source file is rewritten, no old expected row is read by Rust inference, and no algorithm is duplicated.

## Exact scope

Two distinct sorted samples, one ACGT reference contig <=4096 bases, small plain files, one non-repeat-anchor single-base deletion, one contributor, one canonical interior star and the existing depth/confidence budgets. No longer/repeat-anchor deletion, overlapping SNP, changing interior evidence, extra variant, zero-depth admission, region/rust-pair schema or public deletion flag. The ordinary SNP and explicit insertion CLI modes both still refuse deletion input. Existing insertion behavior is retained.

## Evidence actually executed

The earlier committed `native-gvcf-oracle/simple-deletion-verification.json` provides the native provenance, source hashes and original complete rows. The audit hashes the saved reference, original A/B gVCFs and original merged/final files, and compares all reopened AB/BA original/native merged records to frozen originals before inference. It does not read BAM files, run Caller or Java, generate new variants, or execute old restricted diagnostics.

Five full-final-row comparisons cover four original/native × AB/BA runs and the directly hash-locked original merged file. They represent **one frozen variant fixture**, not five distinct deletion scenarios. The resulting single row exactly matches original QUAL405.88, REF/ALT `TC/T`, GT/AD/DP/GQ/PL (contributor PL414,0,413), QD16.91 and all remaining INFO. Header provenance differs intentionally; header byte identity is not claimed.

Twenty-five checks cover existing results, wrong producer/mode, complete REF span, missing/moved/malformed star, individual interior AD/PL/SB/DP changes, unknown interior INFO, subsequent block gap, anchor cardinality/strand inconsistency, late truncation, unchanged insertion output and public SNP/insertion refusal. All failures preserve existing files and publish no result. Rust executes outside the checkout with empty PATH. Cargo all-targets passed675 tests with seven fixture-dependent tests ignored; strict Clippy and formatting passed.

[Recorded rows, hashes and exact errors](merged-deletion-results.json).

```sh
./scripts/cargo-local build --locked --offline --bin gatkrs --example merged_genotype_dev
python3 scripts/merged_deletion_audit.py --out tests/work/new-independent-deletion
```

Retained approved artifacts are required; no regeneration fallback. Existing licenses and attribution remain unchanged. The earlier broader internal merge's diagnostic evidence is not used to silently admit changing interior blocks here. Additional evidence and explicit review are needed before considering a public deletion mode.

Later explicit public integration: [CORE-DELETION.md](CORE-DELETION.md). The internal milestone above did not itself open the CLI; default SNP and insertion modes still reject deletion.
