# Bounded-window reordering for final VCFs

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

This increment replaces the whole-output 100,000-record sorting cap in SelectVariants when unused ALT trimming changes POS. It does not change allele projection, ordinary no-shift output, or BAM/gVCF/joint calling.

## Contract and proof

The admitted source must remain sorted, with contiguous contigs in the declared dictionary order. Existing concrete allele bounds imply rightward movement of 0–20 bases; the projection now checks this explicitly. For an incoming projected start P, its source start is at least P−20. Every future source start, and therefore every future projected start, is at least P−20. Pending starts strictly below that watermark can be emitted safely. A min-heap keyed by (POS, input ordinal) preserves ties without merging records. Flush at contig transitions and EOF.

The heap admits at most **100,000 pending records**, rather than 100,000 records in the entire file. Dense windows still reject above that budget. Dictionary and source-contig-block limits remain 10,000. Source disorder, missing dictionary entries and invalid late records still fail before publication.

This is bounded reorder metadata, **not fully streaming VCF processing**: the existing serialized result and its reordered copy remain in memory. The output and workflow TSV limits remain **64 MiB**; compressed I/O, indexing, sample, allele and FORMAT bounds are unchanged. It does not support arbitrarily large VCFs or external disk sorting. Normal failures do not publish prefixes; existing destinations and directory publication protection remain intact.

## Use

```sh
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf.gz \
  -sn A -sn C --remove-unused-alternates true -OVI false \
  --add-output-vcf-command-line false
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
```

The existing RustVcfWorkflow command uses the same implementation. No Java or Python is needed at runtime.

## Reproduction

Keep a separately built baseline binary from private main `3f3ab6f` (same tree as local baseline `0491786`), build the current binary using `./scripts/cargo-local build --locked`, then run:

```sh
python3 scripts/trim_window_audit.py --before /absolute/path/to/baseline-gatk-rust \
  --out tests/work/trim-window-new
python3 scripts/trim_order_audit.py --out tests/work/trim-window-order-new
```

The first audit generates only abstract synthetic VCF/FASTA, verifies the pinned GATK 4.7.0.0 jar hash, and checks 120,005 records over two contigs in nonlexicographic dictionary order. Repeated maximum 20-base shifts cross neighboring records and tie with subsequent records. Original and Rust complete VCF bytes are compared with provenance output disabled; original Tabix queries compare both indexes, and the complete native workflow VCF/TSV is compared. Late malformed PL, old outputs and simultaneous publishers exercise publication boundaries. Rust commands run with an empty PATH.

The old ordering audit retains exact 100,000/100,001 dense-window acceptance/rejection and old small-case ordering, query and failure regressions. Results and machine-specific measurements are in [acceptance](trim-window-results.json) and [regression](trim-window-regression.json). Wall time and RSS are observations from debug builds, not a throughput promise; the baseline large run fails and is not an equivalent completed-performance comparison.

Implementation and fixtures are independently authored. Pinned original GATK is a test oracle only; existing license and attribution files remain applicable. No new dependency or copied upstream source is introduced.
