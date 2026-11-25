# Independent merged-file single-base insertion genotyping

This internal increment closes an allele-space/dispatch gap in the independent merged-gVCF reader. The public `gatkrs GenotypeGVCFs` contract remains SNP-only in its existing profiles; no public option or sample/coordinate limit changes.

Previously, `native_insertion_dev joint` re-merged two single-sample files before calling the already validated insertion model. The independently reopened `merged_genotype_dev` could validate only SNPs. It now has explicit `insertion-original` and `insertion-rust` developer modes. They read and validate the entire actual merged file before invoking the existing insertion prior and annotation implementation. They never reconstruct source gVCFs, retain Combine state, consume expected output rows, or invoke Java.

```sh
cargo build --locked --example merged_genotype_dev
# Existing approved merged artifact, not a final VCF renamed to gVCF:
target/debug/examples/merged_genotype_dev insertion-original \
  ref.fa original.g.vcf new-final.vcf
# For the separately checked native merge schema:
target/debug/examples/merged_genotype_dev insertion-rust \
  ref.fa native-merged.vcf new-final.vcf
```

## Narrow contract

Two sorted distinct sample columns, one short ACGT reference contig (at most 4096 bases), one isolated insertion with one heterozygous contributor and one positive-depth reference sample. REF is a single verified reference base; the concrete ALT is exactly two ACGT bases, starts with REF, and its inserted base differs from the anchor. `<NON_REF>` remains last. This does not admit deletions, stars, repeat-anchor insertions, longer insertions, multiple ALT contributors, additional sites, region/rust-pair schemas or zero-depth site evidence. Existing complete schema, provenance, contiguous reference-block, REF, INFO, genotype cardinality, raw-MQ and AD/DP/SB checks remain. Per-file input budget is 1 MiB; existing depth and confidence restrictions remain.

The three-allele input (REF, insertion, NON_REF) retains six PL entries; final two-allele projection has three. The developer entry deliberately selects `native_insertion_joint`, hence the established indel pseudocount, rather than passing a longer ALT through the SNP prior. No new statistical algorithm or upstream code is copied.

## Evidence actually executed

The earlier committed `native-gvcf-oracle/simple-indel-verification.json` identifies the untouched original short-reference producer gVCFs and complete original Combine/Genotype rows. The present audit verifies hashes of the saved reference, A/B producer gVCFs and original merged/final files; it does **not** open their BAM files, rerun Caller, generate reads or run any previously restricted probe. The original and native AB/BA merged artifacts are also checked against every frozen intermediate row before use.

Five reopened-file comparisons pass: four original/native × AB/BA combinations plus the directly hash-locked original merged artifact. These are one biological fixture with two input orders and two independently validated merged schemas, **not five distinct variant scenarios**. Each output's complete data row matches the frozen original, including QUAL 368.88, GT/AD/DP/GQ/PL, QD 15.37, SB-derived FS/SOR, MQ/RankSum, AC/AN/AF, MLEAC/MLEAF and ExcessHet. Header descriptions/provenance are intentionally distinct; header byte equality is not claimed.

Twenty-one checks cover existing destinations, wrong producer mode, old SNP-mode refusal, wrong allele shape/REF, missing NON_REF, AD/PL cardinality, inconsistent SB/MQ, unknown INFO, late malformed/truncated input, existing positive SNP regression, and public CLI insertion refusal. No mutation introduces an additional site, zero-depth evidence or the previously restricted flat-tail overlap. Rust runs with empty PATH outside the checkout. All failures leave no new result and preserve prior files.

Cargo all-targets: 675 passed, seven existing fixture-dependent tests ignored. Strict Clippy and formatting pass. [Recorded rows, provenance hashes and errors](merged-insertion-results.json). Existing source attribution and licenses are unchanged.

```sh
./scripts/cargo-local build --locked --offline --bin gatkrs --example merged_genotype_dev
python3 scripts/merged_insertion_audit.py --out tests/work/new-merged-insertion-audit
```

The audit requires the retained approved fixtures and fails if absent or altered; it has no regeneration fallback. Remaining work includes independently validated deletion/star input, additional native insertion evidence and confidence branches before considering public admission. This increment does not expand HaplotypeCaller or CombineGVCFs.

Later explicit CLI integration: [GENOTYPE-INSERTION.md](GENOTYPE-INSERTION.md). The historical internal milestone above did not itself open a public mode; default SNP admission is still unchanged.
