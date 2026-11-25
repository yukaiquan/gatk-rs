# Explicit CSI association checking in region GenotypeGVCFs

The installed experimental `GenotypeGVCFs` accepts the opt-in
`--rust-check-csi-association true`. It requires both `--rust-index-format CSI`
and `--rust-indexed-reference true`, standard BGZF `.g.vcf.gz`, and the existing
validated two-sample region producer/schema. Original and native Rust region
merges are accepted only after their usual full schema/reference validation.
Explicit zero-depth evidence is outside this option's tested profile; outer
uncovered sample fields remain missing, not synthesized as zero.

```sh
gatkrs GenotypeGVCFs --rust-experimental true \
  --rust-indexed-reference true --rust-index-format CSI \
  --rust-check-csi-association true \
  -R ref.fa -V merged.g.vcf.gz -O new.vcf \
  --create-output-variant-index false
```

The core reader preserves index selection, conflicting-sidecar, regular-file,
size, CRC and EOF guards before calling the shared association helper. The
same opened data/index handles are used. The helper checks scanned contig,
record boundaries, virtual offsets and bin/chunk coverage before returning text.
The usual independent Genotype parser still validates all records before output.
See [component limits](CSI-ASSOCIATION.md): 1 MiB compressed/decoded inputs and
one million bounded association work units. This is not a random-access path.

**This is not file identity verification.** Replacing content without changing
names, positions or virtual layout can still pass. Loffset/pseudo-bin semantics
and all arbitrary external CSI shapes are not certified. Existing source-change
and publication concurrency limitations remain. No cryptographic binding is
claimed.

Default CSI acceptance is unchanged. Other profiles, plain inputs, absent CSI
selection, absent indexed-reference selection, duplicate flags and unsupported
values do not gain access through this switch. It does not relax cohort,
rust-pair, insertion/deletion or distinct-SNP mode bounds.

CombineGVCFs has no new option in this milestone: its region contract accepts
plain inputs only, so opening compressed region input just to add this check
would be a separate scope change. The shared reader is ready for separately
validated integration; this is not a claim that Combine now checks association.

## Installed evidence

A fresh locked offline Cargo install was run from outside the repository with
empty PATH. Existing approved `core-region-input-v3` and native same-session
region outputs were hash/data checked without alteration. Both input orders,
both original/native producers, both HTSlib/native CSI producers: **8 exact
complete final-row comparisons** against frozen pinned original results.
Two additional comparisons demonstrate the old structural-only default remains
unchanged with a structurally valid wrong index. These are ten executions of one
frozen single-SNP fixture, not ten independent biological scenarios.

**13 guards**: eight existing-output attempts preserve bytes; two wrong-index
inputs fail with no new final file; missing indexed-reference, duplicate flag
and unsupported boolean value fail without output. Wrong indexes come from a
short nominal nonbiological text record on another contig. The positive-depth
region files are unchanged. No BAM, Caller, multi-site, zero-depth or previously
rejected confidence workflow was executed. Plain final VCF output is what this
round exercised; the pre-existing publisher modes are not new evidence here.

Four CSI unit tests, Clippy all-targets and formatting checks pass.
[Actual rows, binary hash and guard outcomes](genotype-csi-association-results.json).

```sh
./scripts/cargo-local install --path . --locked --offline --root tests/work/association-cli-install
upstream/csi-oracle-venv/bin/python scripts/genotype_csi_association_audit.py \
  --bin tests/work/association-cli-install/bin/gatkrs \
  --out tests/work/genotype-association-v1
```

Use fresh output directories. Existing license and source attribution are unchanged.
