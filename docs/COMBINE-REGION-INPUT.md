# Explicit single-window Combine to Genotype

`CombineGVCFs --rust-region-input true` adds a bounded original-producer region
profile. It requires the normal experimental opt-in and explicit disabled output
indexing. Old defaults and equal-coverage producer modes are unchanged.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-region-input true \
 -R reference.fa -V SNP.gvcf -V REF.gvcf -O NEW.g.vcf \
 --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-indexed-reference true \
 -R reference.fa -V NEW.g.vcf -O FINAL.vcf \
 --create-output-variant-index false
```

## Contract

Two original HaplotypeCaller 4.7.0.0 producer schemas with the pinned standard
bcftools 1.21 single-window metadata described in GENOTYPE-REGION-INPUT.md. Both
sources must name the same one-contig region. Input and output here are plain
`.g.vcf` or `.gvcf`; Rust-pair, compression and CSI option combinations are refused.
The SNP source has exactly three contiguous records: positive nonflat reference
block, one heterozygous SNP, positive nonflat reference block. The other source
has one positive nonflat reference block extending strictly before and after
that three-record track. Both cover the SNP; inner reference blocks overlap the
extraction endpoints. Holes, extra variants, multiple regions and other coverage
shapes remain unsupported. This is not arbitrary overlap merging.

The shared BoundedReference performs the full FASTA/FAI/dictionary/optional M5
validation. This profile further retains the existing 4096-base limit. It fetches
all bounded contig bases at their true one-based coordinates into a small buffer
for the existing decoder/merger. Both input REF validation and newly split block
start REF use those actual bytes. No cropped/rebased reference is fabricated.
This is bounded whole-contig retrieval, not a sparse-I/O or long-reference claim.
FASTA descriptions are accepted through the indexed reader without changing the
on-disk source. Dictionary M5 remains optional, as in that reader.

The merger reuses existing SNP, annotation and reference-block serialization.
A missing outer track emits `./.` only; it is not a DP0 record, never borrows
another sample's depth and is not discarded. The resulting five-record shape is
validated by the Genotype region profile. Native merged provenance remains
`gatk-rust-native-combine-dev` with the original individual caller declarations;
no original Combine command is invented. Genotype's indexed route recognizes
this existing Rust merged schema only when the complete region contract passes;
other native indexed inputs remain refused. Metadata is validated, not executed
or treated as cryptographic producer authentication.

## Actual acceptance

[Results](combine-region-results.json) use only the two unmodified frozen
bcftools outputs from CORE-REGION-INPUT.md (input hashes checked). Both orders
match all five frozen original merged rows byte-for-byte; Genotype consumes the
new Rust merges and matches the complete frozen final VCF data row. Headers
intentionally retain truthful Rust provenance and are not claimed byte-identical.
Generated block starts include 381 and 621, which are not starts in the reference
sample's sole 301–740 input block. Their actual REF bytes agree with the original
oracle. No coordinate edits, new extraction, original oracle run, BAM or caller
is performed by this test.

Nineteen checks cover unchanged default rejection, overwrite, unknown/version or
mismatched/multiple-region metadata, internal coverage loss, extra SNP, trailing
bad data, unsupported depth evidence, existing index sidecars, absent destination
parent, simultaneous publication and the unsupported CSI combination. Failures
leave no newly published output; the race produces exactly one complete winner.
Old Combine: 8 complete merge/final comparisons and 21 guards. Old Genotype:
16 complete-row comparisons and 30 guards. The prior original region Genotype
profile still passes 2 comparisons and 17 guards. All-target Rust tests: 562 pass,
6 ignored; Clippy with warnings denied passes.

```sh
cargo build --locked --bin gatkrs
python3 scripts/combine_region_audit.py --out tests/work/NEW-combine-region
```

No BioTools or other repository changes; no paired/multi-site caller path or
long-reference Combine admission. No dependency/license changes. Existing
source attribution remains intact. Earlier audit reports describe historical
rejections; this opt-in closes only the exact profile above.

[Standalone bcftools follow-up](STANDALONE-REGION-INPUT.md) verifies real 1.21 `view --threads N -r REGION -Ov INPUT -o OUTPUT` input metadata and both original/Rust merged consumption. The biological region contract above is unchanged.

## Explicit directory output

The original plain output contract remains unchanged. See [installed region CSI bundles](COMBINE-REGION-CSI-BUNDLE.md) for the separate opt-in new-directory output and actual independent Genotype handoff.
