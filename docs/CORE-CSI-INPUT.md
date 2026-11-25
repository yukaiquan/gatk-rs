# Explicit experimental core CSI input

CombineGVCFs and GenotypeGVCFs accept `--rust-index-format CSI` for their existing
standard BGZF `.g.vcf.gz` input profiles. Omission retains the TBI-only path;
only `CSI` is an accepted explicit value, with no duplicate or automatic fallback.
The option controls input sidecars, not output creation. Both Combine inputs must
be compressed in CSI mode. Plain input with this option is rejected.

A regular `.csi` is required; `.tbi` or `.idx` alongside it is rejected, including
ambiguous pairs and metadata errors. Default TBI mode still rejects CSI. The
existing VCF CSI structural validator is reused with its existing compressed
index decoder: no new CSI parser or random-query engine is introduced. A valid
index does not prove data association or freshness. Data are scanned completely
with standard framing, CRC/ISIZE and terminal empty-member validation. Ordinary
gzip, truncation, bad CRC/EOF and malformed index structure fail before output.
Compressed data, decoded data and sidecar retain the 1 MiB bounds. Structural
index validation retains its existing decoder policy; it is not a promise of
canonical CSI encoding or independent index-to-data verification.

Reference dictionaries, coordinates, source schemas, sample/variant admission
and output publication are unchanged. In particular, this **does not enable
long-chromosome HaplotypeCaller**: existing small-reference caller and core
model limits remain. No BAM or biological algorithm was changed. Output indexes
are still explicit separate IndexFeatureFile operations.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-index-format CSI \
 -R REF.fa -V A.g.vcf.gz -V B.g.vcf.gz -O NEW.g.vcf \
 --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-index-format CSI \
 -R REF.fa -V MERGED.g.vcf.gz -O NEW.vcf --create-output-variant-index false
```

Add `--rust-input-mode rust-pair` only for that already validated producer schema.
Use `gatkrs IndexFeatureFile -I FILE.g.vcf.gz --rust-index-format CSI` separately
when building a native CSI. Tests use an explicit `.csi` path for HTSlib queries,
never default index discovery.

[Results](core-csi-results.json): 14 existing small synthetic pair cases, both
input orders and both producer modes, match complete frozen original merged and
final data rows. Fifty-six explicit-coordinate HTSlib CSI queries pass; empty
intervals are checked. Fifteen rejection/publication checks cover missing/bad or
wrong-format index, gzip, missing EOF, CRC, truncation, conflicting sidecars,
default-mode isolation, plain-mode rejection, duplicate/unknown option and write
failure. Every positive output is also protected against overwrite. The initial
HTSlib no-region fetch did not support CSI iteration; the final test uses named
contig/start/end queries and the exact CSI path.

Pinned GATK 4.7.0.0 CombineGVCFs and GenotypeGVCFs both reject these CSI-only
inputs (exit2, index required). Thus CSI admission is an explicit Rust extension,
not an original compatibility claim. Expected data rows remain the independently
frozen original results. No original caller was run, and no BAM was created or
modified. HTSlib is isolated test tooling, not a runtime dependency.

```sh
cargo build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/core_csi_audit.py \
 --out tests/work/NEW-core-csi
```

Existing source attribution and licenses are unchanged; no dependency changes.
