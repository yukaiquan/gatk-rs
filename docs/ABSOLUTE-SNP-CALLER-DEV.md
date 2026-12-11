# Absolute-coordinate single-SNP development Caller

This is an opt-in compiled example, not a change to the public HaplotypeCaller
CLI. It accepts one contig, one quiet interval of at most 2000 bases, one
independently assembled biallelic diploid SNP and the existing strict unpaired
single-M evidence/quality contract. Paired reads, indels, multiple events,
multiple contigs, polyploid calling and general interval calling are not admitted.

## Implementation

The original BAM records, assembly events and output POS/END remain absolute.
A single `Bases` mapping checks every reference slice against an audited window.
The context extends the request by 100 bases on each side (clipped at the actual
contig ends), using the existing assembly padding. The same-open Session performs
full FASTA layout, FAI, dictionary and M5 validation before bounded reference
fetches, and checks file identity again after computation. There is no large
contig allocation or surrogate low-coordinate BAM/reference file.

Activity, assembly and PairHMM use the existing pipeline and actual CSI record
visitor. Its independent bounded BAM scan still checks complete indexed record
agreement; this is not a promise of scalable whole-genome BAM access. BAM and CSI
must each fit 64 MiB and are compared byte-for-byte before/after annotation
rereads. These checks detect ordinary changes, not hostile change-and-restore or
cryptographic identity of arbitrary external indexes. Missing/ambiguous indexes
retain the original rejection policy. Default 1 MiB replay and 64 MiB ordinary
reference limits remain unchanged.

Only reference-confidence array metadata uses local offsets; one checked origin
maps read starts/events into the existing bounded numeric function and restores
block start/END before serialization. Inputs are not rewritten. The output has
truthful `gatk-rust-absolute-snp-development-v1` provenance. No downstream
admission for that new producer is claimed.

## Reproduction

The pre-existing `high-snp-port-v1` input manifest binds the artificial reference,
BAM, CSI and independently run Broad 4.7.0.0 oracle. The new Rust code never reads
that oracle. Only the external comparison script reads it.

```sh
cargo build --offline --locked --example check_absolute_snp_dev
# A new target is required. Omit it for a numeric diagnostic only.
target/debug/examples/check_absolute_snp_dev \
 "$BASELINE/ref.fa" "$BASELINE/A.bam" \
 artificialHigh:536871812-536872312 "$NEW_OUTPUT.g.vcf"
python scripts/high_coordinate_mixed/check_absolute_snp.py \
 --baseline "$BASELINE" --binary target/debug/examples/check_absolute_snp_dev \
 --small-reference "$LOW_FIXTURE/ref.fa" --output "$NEW_VALIDATION_DIRECTORY"
```

For this artificial input, POS 536872081 is discovered as T>A. All 22 complete
gVCF data lines match the preserved Broad output byte-for-byte, including six
NON_REF PL values, GT/AD/GQ, QUAL/INFO and flanking blocks. Headers intentionally
identify Rust. HTSlib 1.21 reads all 22 records. The final example asserts exactly
one full reference audit. No high-coordinate downstream three-step claim is made.

The comparison tests reject reads wholly outside the requested domain, a wrong
reference, dictionary M5 mismatch, and an existing target without replacing it.
Negative cases never publish gVCF. A concurrent test creating a hard link also
changed reference inode metadata: Session rejected that run before publication;
the stable rerun is recorded separately. Existing low-coordinate synthetic mixed-ploidy
SNP and diploid deletion chains remain covered by their original replay scripts;
strict all-target Clippy and the seven bounded-caller unit tests pass. No real
sample input, new Broad run or upload is needed for this increment.
