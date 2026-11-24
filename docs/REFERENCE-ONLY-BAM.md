# Native BAM → reference-only confidence development entry

Based on private main `5462e1f`. The new `reference_confidence_bam::call` API connects the existing native BGZF/BAM and FASTA/FAI readers to the verified reference-confidence module. `reference_only_bam_dev` is an isolated Cargo example. It can produce genuine reference-only per-base or block records from BAM without Java/Python at runtime. It is **not** a general HaplotypeCaller or variant-gVCF producer, and is not connected to joint-mixed.

```sh
./scripts/cargo-local build --locked --example reference_only_bam_dev
# Default original BP_RESOLUTION-like reference-only records:
target/debug/examples/reference_only_bam_dev bp reads.bam ref.fa chr1 301 750 new.vcf
# Default original GVCF-like reference blocks:
target/debug/examples/reference_only_bam_dev blocks reads.bam ref.fa chr1 301 750 new.g.vcf
```

All seven arguments are required. Output is a new uncompressed `.vcf`; `.g.vcf` is allowed only in blocks mode. Existing output files and `.idx`/`.tbi`/`.csi` sidecars are preserved. Computation and validation finish before the existing staged no-clobber publisher writes once. Its prior normal-failure rollback and crash/concurrent-directory limitations still apply. No index is generated.

## Strict input contract

- One matching ACGT contig,1–2000 bases, one declared sample, unique valid read-group IDs; existing indexed plain FASTA sidecars are required.
- Full BAM scan, at most200 records, sorted nonnegative positions, unique names; all records must be forward, mapped, primary, unpaired, unflagged single-M alignments, MAPQ60, length30–512, BQ20–60 and declared read group. Indel-quality tags reject.
- At most50 reads at any alignment start. Filtering, clipping, realignment and downsampling are not implemented in this adapter; unsupported records reject instead of being discarded.
- **Every complete read sequence must match the reference**, including portions and records outside the request. ALT-containing input is rejected even if its mismatching base lies outside the requested interval. Candidate discovery is not bypassed by pretending mismatches are reference.
- One inclusive start/end request within the contig. Reads may cross request endpoints because the complete matching sequences remain available. The entire BAM is validated even for a small request. Empty BAM is supported when its contig/sample metadata is valid.
- BAM/FASTA regular files are capped at64 MiB, with underlying parser/sidecar budgets retained. Input resource bounds do not imply acceptance of arbitrary producer shapes.

This adapter uses full scan explicitly. Existing BAI/CSI paths elsewhere are unchanged; this milestone does not add indexed access to the new entry or claim to validate existing BAM index sidecars. The ordinary `bounded_caller_dev` and its stricter quiet-interval semantics are unchanged.

## Native end-to-end acceptance

```sh
# Generate independent synthetic BAM/FASTA fixtures and original component baselines:
python3 scripts/reference_confidence_audit.py --out tests/work/ref-prepared-new
# Run actual BAM entry and fresh pinned original calls on those same files:
python3 scripts/reference_only_bam_audit.py --prepared tests/work/ref-prepared-new --out tests/work/ref-bam-new
```

The second audit never feeds prepared TSV or Java intermediate output into Rust. Both programs receive the same BAM/FASTA/interval. Rust runs with empty PATH. Original GATK4.7.0.0 is used independently for `BP_RESOLUTION` and `GVCF`; pysam is only a test indexer/independent output reader. JAR/input hashes and complete rows are in [recorded evidence](reference-only-bam-results.json).

Twelve scenarios × two modes give24 exact complete-data-row comparisons, totaling5100 per-base records and28 reference blocks. Coverage includes no reads, uncovered gaps, depths1/3/8/50, staggered depth and quality, even DP-median rounding, GQ99 band boundaries, read end, padded reads, contig end and homopolymer. Every field in each data row is compared, including REF, ALT, GT, PL, GQ, DP, AD or MIN_DP, and block END. Header provenance is intentionally different and is not claimed byte-identical. The `.g.vcf` block suffix is separately exercised with identical rows.

74 refusal/publication checks pass: true SNP, last-record SNP, ALT outside the request, reverse/paired/low-MAPQ evidence, internal indel,51 same-start reads, low BQ, corrupt trailing BGZF, existing output and sidecars, missing parent, compressed/mislabelled suffixes and invalid intervals. Directory/file snapshots confirm ordinary failures do not change old files or leave partial outputs. Existing destination checks can fail before computation; separate absent-output tests exercise the actual evidence refusals.

## First variant boundary remains explicit

The synthetic SNP counterexample is independently called by original HaplotypeCaller at chr1:500 T>A, QUAL147.64. Its untouched original gVCF has `ALT=A,<NON_REF>`, GT0/1, AD4,4,0, DP8, GQ99, PL155,0,155,167,167,334 and SB4,0,4,0, plus raw/derived annotations. This adapter refuses that BAM rather than replacing it with 0/0 or copying original values. Variant NON_REF likelihoods, annotations, mixed variant/reference stream composition and downstream producer-schema acceptance remain missing. A reference-only gVCF file is not proof that the three-sample variant pipeline is available.

470 all-target Rust tests pass, six existing ignored; Clippy warnings denied and fmt pass. The existing ordinary caller was rebuilt and rerun against the three-sample edge fixture: six original field comparisons and24 protections still pass; its gVCF requests and native-merger flat-block restrictions remain unchanged. No ordinary VCF calling algorithm or main CLI was modified.

## Attribution

The adapter and serializer are original project glue around the existing attributed BAM/FASTA, reference-confidence and output-publisher modules. [Reference-confidence sources and licenses](REFERENCE-CONFIDENCE.md) remain applicable (GATK Apache-2.0 and existing HTSJDK MIT notices). NOTICE is retained and extended. No new dependency, redistributed upstream Java/JAR, real biological sample, pathogenic reference or unrelated repository is added.
