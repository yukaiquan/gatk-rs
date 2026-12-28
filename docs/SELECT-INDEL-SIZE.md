# SelectVariants: indel-size bounds

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Based on private main `569ffce`. Previously the ordinary Rust CLI rejected both GATK parameters as unsupported (exit1), while original4.7.0.0 accepted them. The existing command now performs the selection entirely in Rust, preserving complete selected records and using the established atomic VCF/BGZF publication layer.

```sh
cargo build --release --locked
./target/release/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -select-type INDEL --min-indel-size 2 --max-indel-size 50 \
  -OVI false --add-output-vcf-command-line false
```

Use `selected.vcf.gz` for BGZF output. Input/sample/header limits remain those of the existing SelectVariants slice: local supported VCF, sorted sample columns, mandatory explicit output-index/provenance disabling, bounded resource use. No new sample subsetting, genotype re-encoding, arbitrary JEXL, interval or index-generation support is implied. There is no Java/Python runtime fallback.

## Exact selection rules

Original `containsIndelLargerOrSmallerThan` calls HTSJDK `getIndelLengths`. Only INDEL and MIXED site types enter this test, but **every ALT** then contributes its absolute length difference from REF. A symbolic ALT's HTSJDK length is zero. If any difference is smaller than min or greater than max, the entire site is discarded. These options do not remove individual alleles or remap GT/AD/PL.

Consequences verified against actual original commands:

* A→AT has size1; ACGT→A has size3. Bounds are inclusive.
* A→AT,ATTT fails max1 because one ALT has size3; it also fails min2 because the other has size1.
* A→C,AT is MIXED and has differences0,1. It fails min1, despite carrying an insertion.
* Pure SNP, MNP, SYMBOLIC, spanning-star SNP and NO_VARIATION records bypass this particular filter. Combine `-select-type INDEL` when only indels are wanted.
* Symbolic-containing MIXED records follow the original zero-length symbolic calculation, not the symbolic token's text length or INFO/END span.

Defaults are min0/max2147483647. The original accepts signed32-bit values, including negatives and min>max; Rust matches those observed behaviors. For example negative max rejects INDEL/MIXED while unaffected types remain. Overflow, invalid numbers and duplicate size options explicitly fail. Existing type, ID, filtered-site, allele-count and supported nonvariant predicates remain in force.

## Evidence and practical differences

[Before/after evidence](select-indel-size-results.json) records18 original runs over15 independent artificial records and two header shapes (sites-only and two sorted samples), with nine profiles including defaults, min/max, inclusive range, inverted and negative bounds, and combined INDEL/filter selection. The final Rust binary runs each with plain and BGZF output:36 complete-data-row comparisons match. Input headers are preserved byte-for-line by Rust; original-generated metadata/provenance ordering differs as documented by the existing slice. Full-file byte identity is not claimed.

12 new refusal/protection checks exercise overflow, malformed and duplicate arguments, unsupported expression, late corrupt VCF, absent/pre-existing plain/compressed destinations, input/output alias and index sidecar. Failures preserve the directory snapshot and leave no temporary files. Successful replacement of an existing destination remains the established SelectVariants behavior; this tool is not the caller examples' no-overwrite API.

Existing `select_variants_safety.py` synthetic safety regression passes unchanged.487 Rust tests pass, six ignored; strict Clippy/fmt pass. The evidence records the exact old safety count. No real biological fixtures were used in this increment, and neither blocked caller integration nor another repository was modified.

Reproduce with a new output directory:

```sh
python3 scripts/select_indel_size_audit.py --out tests/work/select-indel-new
```

The harness checks the pinned original JAR hash, runs original CLI and independent Rust CLI (empty runtime PATH), compares actual records, checks preserved headers and exercises publication guards. `--reuse` accepts the saved oracle results for the identical deterministic input set; `--oracle-only` records current comparisons without requiring them to match, which captured the initial unsupported-option difference.

## Provenance

GATK4.7.0.0 pinned commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8 and JAR hash in the results. [select-variants-source.json](select-variants-source.json) retains the SelectVariants source hash/Apache-2.0 provenance. The actual pinned JAR bytecode was inspected for SelectVariants.containsIndelLargerOrSmallerThan and bundled HTSJDK VariantContext.getIndelLengths, then verified by full commands. Existing GATK and MIT HTSJDK notices remain; no Java code was copied and no dependency was introduced.
