# Local indels in overlapping padded regions (milestone 97)

This stage validates a narrow **test-only** path using independently inferred activity and assembly. Two active cores have overlapping padded spans and share reference reads. Each core's alternate evidence is local: one short biallelic insertion/deletion and a SNP in the other core. There are no candidate sites or original intermediate outputs supplied to Rust. It is not a released HaplotypeCaller command.

## Change and admission boundary

The existing test adapter now re-extracts events from every projected candidate and requires exact equality with its retained pre-projection events. Coordinates, REF/ALT, order and anchors must remain identical. A window cutting an event, changing normalization or losing an allele is refused. The existing candidate-set, observed-event completeness and unique-output checks remain in place. Unit tests explicitly exercise a retained deletion, removal of its anchor, cutting its deleted span and shifted normalization.

Three synthetic nonpathogen cases cover insertion plus right-core SNP, deletion plus right-core SNP, and insertion plus left-core SNP. Long shared reads carry reference sequence; alternate reads remain local to their core. This is a deliberate limitation: it does not establish support for a long indel-bearing read clipped into the neighboring core. Two candidates remain two after projection in every region, so these cases need no candidate merge. Core assignment is independently inferred; every event must fit entirely in exactly one active core, and normalization must not change its owner.

The complete fixed GATK 4.7.0.0 default and controlled EXACT/NONE/k15/JAVA commands use exactly the same BAM/FASTA as Rust. Comparisons cover active cores, genotyping windows, per-core candidate sequences and prepared-read multisets, then CHROM/POS/REF/ALT/GT/PL/GQ/AD. Additional original-method probes verify both read-clipping stages, CIGAR, coordinates, bases and ordering, and activity probabilities. These probes are validators, never inputs to Rust.

## Refused cases

The first attempt used long indel-bearing reads spanning both cores. Both insertion and deletion failed because the neighboring core's clip would remove the indel flank. This is preserved as historical `indel-ownership-initial-gap.json`, not a current positive result. The final audit keeps both cases as explicit negative tests and runs the complete original caller for comparison.

Foreign indel/mixed candidates that would require cross-core trimming or merging remain rejected before any partial output. The previous repeated insertion with raw anchor 449 and normalized anchor 399 remains a negative case: normalization changes the owner. Exact contig-end recovery, partial-site evidence, paired reads, and late BGZF CRC/truncation failures also remain refused. All native negative cases must leave neither VCF nor trace. Original output on a refused case does not count as native compatibility.

No positive support is claimed for crossing deletions, removed anchors, overlapping indel candidate merges, transferred normalization ownership, paired calling, annotations, phasing, gVCF or general HaplotypeCaller behavior. Default and public entry points, native BAI/CSI support and runtime dependencies are unchanged.

## Evidence and reproduction

- `indel-ownership-results.json`: complete-command fields, regions, candidates, prepared reads and refusal evidence.
- `indel-ownership-call-matrix.json`: exact calls and two-to-two candidate projection counts.
- `indel-ownership-clipping-results.json`: original-method activity and clipping comparisons.
- `indel-ownership-regression.json`: stage 96 plus its three predecessors; historical reports restored unchanged.
- `indel-ownership-verification.json`: final checks and hashes.

```sh
python scripts/indel_ownership_audit.py
python scripts/indel_ownership_clipping.py
python scripts/indel_ownership_evidence.py
python scripts/indel_ownership_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/indel_ownership_verify.py
```

## Sources and license

The implementation retains Broad Institute attribution and Apache-2.0 provenance in LICENSE/NOTICE. `indel-ownership-source.json` links the pinned event ownership/trimming sources and the existing clipping provenance. No new dependency or external dataset was added; original Java and the validation JAR are not redistributed.
