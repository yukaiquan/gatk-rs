# Bounded coordinate reordering after VCF allele trimming

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

**Update:** the historical whole-file record cap below is superseded by [bounded-window reordering](TRIM-WINDOW-REORDER.md); the original evidence remains unchanged.

The reproduced crossing-record gap is now supported for the existing short-indel subset contract. SelectVariants reorders emitted records after an actual trimming-induced POS change; RustVcfWorkflow automatically uses it with `--remove-unused-alternates true`. No new command or normalization mode is introduced. The default without trimming is unchanged.

```sh
gatk-rust RustVcfWorkflow -V final.vcf.gz -O new-results \
  --sample A --sample C --reference ref.fa \
  --remove-unused-alternates true --show-filtered
```

## Ordering and bounds

Pinned GATK 4.7.0.0 experiments establish increasing POS within contigs, ordered by the VCF sequence dictionary rather than lexical contig names. Equal-position records preserve input order and remain separate records. This is measured with two, three, four and eight equal starts, a shifted record crossing another record, a distant later record and a dictionary containing `chr2` before `chr1`.

The implementation reuses the existing <=64 MiB serialized output buffer and applies a stable sort to borrowed record descriptors, then publishes only the complete result. It is not an external sorter or an unbounded streaming buffer. It admits at most **100,000 emitted records** when coordinate reordering is needed, with at most **10,000 dictionary contigs**. The trimming/subset input-tracking path additionally caps contig blocks at 10,000 even before deciding whether a coordinate changed. Reference/allele/sample/FORMAT bounds are unchanged.

Reordering requires input coordinates to be nondecreasing within each contig, contigs to be contiguous and in dictionary order, and a complete bounded unquoted contig dictionary with positive lengths. Missing/different dictionary order, reentered contigs, descending input coordinates, unknown output contigs, output POS beyond its contig, and budget excess fail explicitly. This does not turn arbitrary unsorted VCF into supported input. When no selected record moves, existing output order is retained. Intervals continue to apply to input records before allele trimming, as previously verified.

Original ALT selection, GT/AD/PL mapping, suffix/prefix trimming, POS/span updates, REF-only handling and count/depth semantics are unchanged from [two-ALT trimming](TWO-ALT-INDEL-TRIMMING.md). Equal-coordinate records are not merged, deduplicated or sorted by ID/allele text. Genotype filtration of two-ALT records remains unsupported. This is processing of already called final VCF, not BAM/gVCF/joint calling.

## Verification

```sh
cargo build --locked
python3 scripts/trim_order_audit.py --out tests/work/trim-order-new
python3 scripts/trim_order_recheck.py \
  --baseline tests/work/trim-order-new --out tests/work/trim-order-recheck-new
```

[Acceptance](trim-coordinate-order-results.json) contains six complete decompressed original/Rust VCF comparisons, **12 original SelectVariants interval queries against Rust TBI versus original TBI**, and three complete native VCF/TSV workflows with reference validation. Fifteen failure checks cover source/dictionary order, missing metadata, bad late PL and existing outputs; three concurrent native publishers retain exactly one complete winner. The Rust record-budget probe accepts 100,000 and rejects 100,001 records. These resource tests are distinguished from original large-input equivalence claims.

[Final-binary recheck](trim-coordinate-order-recheck.json) independently checks all six frozen actual original VCF outputs and three workflows after the final metadata limits, verifies 10,000 dictionary contigs versus rejection at 10,001, and checks the input-block cap. [Regression](trim-coordinate-order-regression.json) records previous two-ALT trimming/interval/index/TSV tests, old SNP combinations, all Rust tests and static checks. The previous crossing-refusal test is now an exact-output comparison and its failure fixture uses an independently unsupported overlong allele.

All actual Rust executions use empty PATH; original Java/Python are only verification dependencies. Synthetic VCF/FASTA are nonpathogenic and independently generated. No upstream source/data or dependency was added; prior source/license attribution remains. Normal failures preserve existing standalone output and clean workflow staging; no-replace directory publication and Linux/crash-durability limitations remain. Pending BAM/gVCF/joint integrations, other repositories and user computers were not touched.
