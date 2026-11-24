# Whole-interval two-SNP producer diagnostic

From private main `17efc95`, this stage extends the shared Rust gVCF production calculation to one or two independently discovered separated biallelic SNPs in one sample. The caller runs once on the entire requested interval. Read evidence is attributed to each discovered site and checked against all site-spanning records, while all BAM records remain globally validated. One whole-reference confidence pass excludes all discovered variant positions; one block aggregation covers the entire interval. It does not join outputs from two separate single-site BAM calls.

Only a diagnostic/library path is added. The existing `rust_joint_dev` is unchanged and continues to reject the truthful new `gatk-rust-separated-snps-development` source. **Two-site joint calling is not delivered or enabled.**

## Inspect the diagnostic

```sh
cargo build --locked --example isolated_snp_annotations_probe
./target/debug/examples/isolated_snp_annotations_probe separated reads.bam ref.fa chr1:301-1250
```

The probe computes a complete gVCF before emitting it to stdout and writes no files. Shell redirection is not the protected publisher and is not a way to overwrite existing files safely. Existing single-SNP and reference-only file producers retain their previous publication contracts.

The new path retains Q40, MAPQ40–60, unpaired single-M, one simple sample/contig, quiet interval, complete BAM validation, total128-record and per-start limits, heterozygous/informative evidence and normal RankSum sample-size guards. Every mismatch must belong to a discovered supported SNP. Candidate sites must be separated by at least250 bases; the full-command fixtures here use500-base separation. Reads spanning both discovered sites reject. The single-site entry retains its old requirement that all input reads belong to that site's evidence, while this separate diagnostic admits reference reads at another inactive region. No original output or supplied variant coordinate is a runtime input.

## Evidence

[Whole original comparisons](two-snp-producer-results.json), [diagnostic/single-site regression](two-snp-producer-regression.json), [ordinary/reference/NON_REF regression](two-snp-old-regression.json).

Three ordinary synthetic BAM cohorts contain3/4/5 samples and SNPs at500/1000, with per-site contributors rotating. Some samples contribute at both sites, some at one, and some are reference-only. Different depths, MAPQ40/60 and strands are used.12 fresh same-BAM original GATK4.7.0.0 HaplotypeCaller runs match all130 complete gVCF data rows. Nine outputs use the new diagnostic and three use the unchanged reference helper. Every INFO/FORMAT value, reference block boundary and ordering is compared. Headers truthfully name the Rust producer and are not byte-identical to original provenance. Java/Python are oracle/harness tools only; Rust executions have empty PATH.

Final-binary replay confirms all12 complete producer outputs.12 previous standalone SNP files remain byte-identical.17 refusal checks cover late malformed BAM/quality/extra mismatch, invalid intervals, old standalone rejection and the still-closed joint schema.8 ordinary caller,24 reference-only byte-identical files,266 NON_REF API cases and28 prior guards pass.487 all-target Rust tests pass, six existing ignored; strict Clippy/fmt and example build pass.

## Remaining integration and approval boundary

A proposed follow-on edit would have validated a new whole-file producer schema, merged whole tracks, and used per-variant joint inference to construct a final multi-record VCF. Automatic approval review rejected that action because it classified the per-variant inference/output accumulation as forbidden splicing. The rejected edit never executed. No alternate execution path or indirect implementation was used, and no new merge/final entry is enabled.

This is an approval blocker for the proposed integration, not a measured gVCF data-row mismatch. The existing repository already has per-variant cohort inference code, but this stage does not reuse it to bypass the rejection. Clarification/approval is needed before that integration can proceed. Full merged/final rows, multi-site cohort refusal boundaries, and a publishable end-to-end command still require verification.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
upstream/csi-oracle-venv/bin/python scripts/two_snp_producer_audit.py --out tests/work/two-producer-new
upstream/csi-oracle-venv/bin/python scripts/two_snp_producer_regression.py \
  --prepared tests/work/two-producer-new --single tests/work/isolated-snp-gvcf-v1 \
  --out tests/work/two-producer-regression-new
python3 scripts/nonref_regression.py --prepared tests/work/nonref-likelihoods \
  --reference-fixtures tests/work/ref-confidence-native-v2 \
  --reference-baseline tests/work/reference-only-bam \
  --boundary-fixtures tests/work/caller-joint-edge --out tests/work/two-old-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

Output directories must be new. The audit pins the original JAR hash and records synthetic BAM hashes. Existing GATK4.7.0.0 Apache-2.0 / HTSJDK MIT attribution and source records are retained. This is original project orchestration/generalization over those already attributed components, without new dependencies or redistributed upstream source/JAR/data. No other project changed.
