# Installed native indexed-reference + CSI/BGZF contract

The existing experimental GenotypeGVCFs options work together on the verified
short-reference, two-sample, single-SNP native contracts. This milestone tests
that composition directly, rather than inferring compatibility from independent
feature tests. No input scope or producer admission is expanded.

```sh
/absolute/install/bin/gatkrs IndexFeatureFile \
  --rust-index-format CSI -I merged.g.vcf.gz
/absolute/install/bin/gatkrs GenotypeGVCFs \
  --rust-experimental true --rust-indexed-reference true \
  --rust-index-format CSI -R reference.fa -V merged.g.vcf.gz \
  -O NEW.vcf.gz --create-output-variant-index false
```

The input must be standard BGZF with its sole `.csi`, and the reference must
have the required FAI/dictionary. The new output has no automatic sidecar; index
it separately if needed. This is not atomic publication of data and index as a
pair. Ordinary output errors retain the existing no-overwrite/cleanup behavior.
Default TBI selection is unchanged.

## Reproduced defect and fix

Before the fix, removing the final 28-byte canonical BGZF EOF marker from the
CSI still produced exit 0 and a final VCF in this actual installed command.
The gVCF transport used the permissive BAM BGZF reader for the CSI container.

Only that CSI transport now uses the existing complete BGZF decoder with a
1 MiB decoded limit. It checks EOF and CRC, bounds decoding, and then validates
CSI structure. The shared BAM reader and all calling/statistical algorithms are
unchanged. The installed fixed command rejects the missing-EOF case without
publishing a final file. This tightens the declared intact-CSI contract; it is
not a claim that every other reader must reject markerless CSI.

## Actual acceptance

[Recorded results](genotype-indexed-csi-results.json) use a new Cargo install
prefix, with warm build/dependency caches. Runs execute from `/tmp`, with empty
PATH. Original gVCFs are physically compressed without any byte changes after
decompression, and the installed `gatkrs` creates each native CSI.

Five frozen original merged annotation cases cover forward, mixed, balanced,
all-strands-flipped and reference-strands-flipped evidence. Two original region
files and their two already-legal Rust region counterparts cover both input
orders and outer missing-sample blocks. No BAM/Caller or new source fixture is
created, and no source header is relabeled.

- 18 full final-row comparisons: nine inputs × plain/BGZF output.
- Nine identical plain-input regressions and nine HTSlib queries specifying the
  exact CSI path.
- 36 guards include existing outputs, missing/empty/truncated payload, data
  CRC/EOF, missing/broken/markerless/ordinary-gzip CSI, TBI/IDX conflicts, late
  malformed records, bad reference/M5/FAI, existing output sidecar and continued
  refusal of non-region Rust input in indexed-reference mode.
- Existing shared core CSI audit passes 14 comparisons, 56 queries and 15 guards;
  the old installed CLI passes 16 comparisons and 30 guards. Rust tests and
  Clippy also pass.

Full rows, including all applicable INFO/FORMAT values, match frozen original
GenotypeGVCFs results. This checks SB-derived FS/SOR, RAW_MQandDP-derived MQ,
RankSum, QD, genotype likelihoods and counts together. Headers remain honest
producer-specific headers, not byte-identical originals.

```sh
cargo install --path . --locked --offline --bin gatkrs --root /absolute/NEW-install
upstream/csi-oracle-venv/bin/python scripts/genotype_indexed_csi_audit.py \
  --bin /absolute/NEW-install/bin/gatkrs --out tests/work/NEW-indexed-csi
```

The audit requires the saved native-strands and approved region fixtures and
fails if they are absent. It does not regenerate them. Existing core regression
also reran its original Combine/Genotype CSI-only transport probes: both still
exit 2, so CSI acceptance is a Rust extension, not original CSI transport parity.

## Remaining limits

CSI validation is structural and the data is fully scanned; there is no proof
that an otherwise valid CSI belongs to this exact file and no native random
query promise. Reference layout/dictionary/M5 are fully audited before absolute
FAI access. Small-reference/sample/site limits and the existing source-specific
region restrictions remain. This does not supply native long-coordinate
annotation evidence, production GATK equivalence, or new BAM/caller capability.
