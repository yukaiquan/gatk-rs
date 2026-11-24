# Reusable complete-pair identity and site/reference evidence

From private main `d590b33`, `paired_evidence::PairedEvidence` resolves the first record-identity and coverage-view problems in an independent reusable Rust component. **The existing paired BAM→variant gVCF/joint VCF entry remains closed.** No input flags, QNAMEs, sequence, quality or mate coordinates are rewritten; existing caller paths and the blocked two-site integration are untouched.

## Delivered API

`PairedEvidence::load(path, start, end)` reads and validates the complete bounded BAM before exposing evidence. Each immutable identity contains canonical source path, read group, QNAME and first/second segment. Valid mates therefore share a fragment name without colliding as records; the same name in another RG or file remains distinct. The source path is provenance for that loaded snapshot, not a content-addressed persistent identifier.

`reads()` exposes immutable original metadata and aligned sequence/quality slices. `identities()` preserves input record order. `observations(position)` returns only actual aligned coverage, with identity, original base/quality/FLAG and read offset. It does not guess an allele or choose PairHMM columns. `reference_reads()` returns all retained aligned sequences/qualities, irrespective of a site query. `reference_blocks(reference)` reuses the existing exact-reference model and rejects any nonreference sequence; it is not a variant-flanking gVCF producer.

The loader requires one contig <=2000 bases, one sample with declared unique RG IDs, <=128 records, exact primary proper FR flags99/147/163/83, single-M reads30–512, MAPQ40–60 and BQ20–40. Both mates must be inside the requested interval, nonoverlapping, have reciprocal contig/start metadata, opposite segment identity and the exact signed outer-span TLEN. Adjacent mates are allowed. Orphans, duplicate identities, inconsistent pairing, overlap, undeclared RGs, secondary/supplementary/unmapped evidence, broader shapes and out-of-range qualities reject. The existing library reader validates record layout and sort order. Empty paired evidence rejects. These are conservative component bounds, not a claim of full GATK pair validation or downsampling compatibility.

## Actual component evidence

[55 checks and18 guards](paired-evidence-results.json) exercise the prior four untouched paired families from [the original baseline](PAIRED-SINGLE-SNP-BOUNDARY.md): left/right SNP mate, uniform Q20/Q40, mixed20–40 and adjacent request-boundary mates. All record identities, raw FLAG/MAPQ/PNEXT/TLEN and per-site base/quality/segment values agree with independent pysam decoding. Input hashes remain unchanged.

For the eight variant-bearing sample inspections, site observations reproduce original GATK4.7.0.0 DP/AD: Z has60 records/30 fragments but30 covering reads and18 reference/12 ALT; M has52/26 and10/16. This demonstrates correct local membership without dropping nonspanning mates. It does not establish fragment likelihood inference or a new paired variant call.

All four reference-sample block projections match the original START/END/DP/GQ/MIN_DP/PL values. A new original HaplotypeCaller run on two read groups sharing the same QNAME/segment proves the groups remain distinct: eight records/four fragments are accepted and its reference blocks also match, giving five original block comparisons. Two identical BAM copies at different source paths produce disjoint identities. Forty boundary-site inspections check half-open alignment endpoints and empty/gap views; all records remain available after selection.

Unlike the previous initial-FLAG refusals, the new component identifies actual invalid metadata: orphan/split RG, PNEXT mismatch, TLEN mismatch, overlap, duplicate/end collision, undeclared RG, low BQ, non-primary flags, mates beyond the request and a site outside the request. Variant-bearing input passed to the exact-reference operation rejects. Diagnostic output is buffered until completion, so errors leave stdout empty. Four production paired-call checks remain explicitly rejected without files. This is component acceptance, not end-to-end paired gVCF equivalence.

## Run the component probe

```sh
cargo build --locked --example paired_evidence_dev
./target/debug/examples/paired_evidence_dev reads.bam ref.fa 301 750 500 site
./target/debug/examples/paired_evidence_dev reference-only.bam ref.fa 301 750 500 reference
```

The output is diagnostic COUNTS/IDENT/READ/OBS and optional BLOCK rows, not VCF. SITE is an inspection coordinate; no caller consumes it as a proposed variant. The executable publishes no files and computes all output before printing.

Reproduce the actual BAM/original comparisons using the previous paired fixtures and pysam:

```sh
python3 scripts/paired_evidence_audit.py \
  --prepared tests/work/paired-single-snp-v1 \
  --cohort tests/work/rust-cohort-v1 \
  --out tests/work/paired-evidence-new
```

Use a fresh output directory. The four previous original runs are reused after BAM/gVCF hash verification; only the extra two-RG reference case runs Java anew. Rust diagnostic and old entry processes run with empty PATH. Original Java remains an oracle, never runtime fallback.

## Remaining integration and regression

The shared caller still uses its legacy bare-name matrix correspondence and unpaired admission. This component is ready for it to consume, but has not been wired through assembly preparation, likelihood normalization, marginalization, per-site annotations or variant-aware reference confidence. Those stages must use the same record identity, preserve nonspanning evidence where the original needs it, and prove fragment/read semantics before paired admission. Simply substituting the coverage view for all likelihood reads would not be justified by these tests. No main/development paired variant-calling entry was opened.

[Regression evidence](paired-evidence-regressions.json):487 all-target Rust tests pass (six existing ignored), strict Clippy/fmt and examples build pass. Four old uniform-Q30/Q40 five-sample outputs and56 refusal/protection checks pass;8 ordinary caller,24 byte-identical reference-only,266 NON_REF components and28 protection checks pass. No legacy caller source was edited. No two-site integration, other repository, dependency or real biological input was touched. Implementation and synthetic tests are newly authored; existing Apache2.0 and upstream source/third-party notices remain. The reference-block helper inherits the already documented GATK4.7.0.0 reference-model attribution.

## Subsequent assembly integration

The [shared assembly/matrix diagnostic](PAIRED-ASSEMBLY-MATRIX.md) now consumes this validated identity. Its partial success and independently witnessed assembly gap do not open paired gVCF calling.
