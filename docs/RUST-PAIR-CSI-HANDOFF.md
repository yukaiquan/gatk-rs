# Installed Rust-pair CSI handoff

The existing `rust-pair` contract and `--rust-index-format CSI` already compose. This milestone adds executable acceptance and documents that combination; it changes no Rust algorithm, CLI, schema, defaults or size limits.

Given the actual two directories emitted by the validated saved-producer publisher:

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-input-mode rust-pair \
  --rust-index-format CSI -R ref.fa \
  -V snp-bundle/sample.g.vcf.gz -V reference-bundle/sample.g.vcf.gz \
  -O merged.g.vcf.gz --create-output-variant-index false
gatkrs IndexFeatureFile -I merged.g.vcf.gz --rust-index-format CSI
gatkrs GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
  --rust-index-format CSI -R ref.fa -V merged.g.vcf.gz \
  -O final.vcf.gz --create-output-variant-index false
gatkrs IndexFeatureFile -I final.vcf.gz --rust-index-format CSI
```

Every destination must be new. Input CSI selection and explicit disabling of automatic output indexing are separate. IndexFeatureFile is a separate command, so these later data/index pairs are **not** jointly atomic: an index failure can leave a successfully published data file. The producer's initial directory bundle uses the validated atomic-directory publisher. `--rust-output-bundle CSI` remains unsupported for rust-pair. No new fallback or implicit mode selection is introduced.

## What actually ran

From a fresh installation directory, the installed binary ran outside the repository with empty PATH. Before those commands, the previous production function was explicitly exercised through its compiled saved-text probe, producing new BGZF/CSI bundles from the hash-locked SNP and reference-only artifacts in `three-stage-cold-results.json`. No pre-existing compressed input was substituted for this step. That producer interface remains an internal API/test probe, not an exposed Caller output option.

For reference depths 1, 3 and 8 and both SR/RS orders:

* Combine consumed the two **new** producer bundles with explicit CSI. Its new merged BGZF was independently indexed by the installed IndexFeatureFile.
* A separately started Genotype read that actual merged file and CSI, generated new final BGZF, then was independently indexed.
* Every merged and final data row equalled the fixed GATK 4.7.0.0 baseline from `original-rust-pair-baseline.json`. Six equivalent plain-input chains also matched; default plain behavior was not altered.
* 48 explicit-path HTSlib downstream queries check all rows, the SNP, terminal coverage and outside coverage. Producer acceptance separately covers 12 saved copies (four distinct contents), byte-for-byte payload preservation, 36 queries and 24 guards.
* 28 downstream guards verify no overwrite and, for both readers, missing/invalid/truncated CSI, conflicting TBI, missing data EOF, bad block CRC, unknown provenance and default-TBI selection refusing CSI-only inputs. Snapshot checks ensure failures produce no new outputs/stages or modify existing files.

Thus this is **six compressed plus six plain chains using three existing reference-depth cases**, not a new biological cohort. Expected baseline records are used only by external assertions, not runtime inference. Source identities remain truthful and payloads are not relabeled as GATK output. Full original header-byte equality is not claimed.

[All argv, hashes, rows, queries and rejection messages](rust-pair-csi-handoff-results.json). Rust has no Java/Python runtime dependency; Python/HTSlib orchestrate and verify tests only.

## Reproduce

```sh
cargo install --path . --locked --root /new/install
cargo test --locked --bin gatkrs --no-run --message-format=json > tests/work/producer-test-build.json
upstream/csi-oracle-venv/bin/python scripts/rust_pair_csi_handoff_audit.py \
  --bin /new/install/bin/gatkrs --out tests/work/new-rust-pair-handoff
```

Retained approved text artifacts and frozen manifests are required; the harness has no Caller/BAM regeneration path. The published decoder fully scans bounded BGZF and structurally validates one selected index, but does not certify arbitrary stale index/data association or perform random access. The existing two-sample/single-SNP/short-reference producer and evidence restrictions remain. This is actual core **file handoff**, not a newly executed BAM-to-VCF chain, long-coordinate Caller support, or general gVCF compatibility. No HaplotypeCaller, BAM read, new biological dataset, multi-site or previously restricted experiment ran. No full test suite was run because the task excludes BAM/Caller tests; this change contains only acceptance code/documentation. License and attribution records remain unchanged.
