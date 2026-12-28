# Selected-sample AD, GQ and PL encoding

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current cohort extension: [2–128 input samples and arbitrary input/request order](SELECT-SUBSET-COHORT.md) supersedes the historical 2–3/sorted-input bounds below; other field/allele limits remain.

Baseline private main `3045655`. The existing formal SelectVariants `-sn` path now accepts GT plus declared AD, DP, GQ and PL, in any unique order after GT, within its unchanged plain-VCF, 2–3 input samples, proper-subset, diploid biallelic SNP contract.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn c -sn a --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

Input samples in this example are sorted `a,b,c`; output is `a,c`. Header definitions must use standard Number/Type: AD=R/Integer, GQ=1/Integer, PL=G/Integer, GT=1/String, DP=1/Integer. All integers must be canonical nonnegative signed-32-bit values. AD has exactly two values and PL exactly three; partially missing arrays such as `4,.` are rejected. Whole-field `.` and omitted trailing fields are supported.

## Original behavior, not column passthrough

* Output FORMAT is GT followed by the present fields in AD, DP, GQ, PL order. A field absent from every selected sample is removed from that row, even if unselected samples have values.
* Missing internal fields use `.`. Missing trailing fields are trimmed per sample. No-call and partially called GT do not cause present AD/GQ/PL to be silently removed.
* GQ is capped at 99 by the original writer: 98 stays 98; 99, 100, 101 and 2147483647 write 99 where applicable. GQ is not recomputed from PL.
* AD values and PL entries retain their original order and values. In particular, PL `10,20,30` remains `10,20,30`; no subtraction of the minimum. No allele remapping occurs because original ALT is retained.
* INFO AC/AN/AF still comes from selected GT; INFO/DP still uses selected DP or retains original DP if no selected depth is present. AD sums are not substituted for DP. Original-count flags retain their previous behavior.

Every sample and every row is validated before filtering, including unselected samples and later filtered records. Invalid vector cardinality, numeric values, declarations, duplicate FORMAT keys or unsupported fields fail before publication. Normal failure leaves old destinations intact and creates no partial output/temp file; success retains the formal command's existing replacement behavior.

## Actual CLI evidence

```sh
python3 scripts/select_subset_format_audit.py --out tests/work/format-fresh
python3 scripts/select_subset_format_audit.py \
  --reuse tests/work/format-fresh --out tests/work/format-repeat
```

[Recorded evidence](select-subset-format-results.json): 26 original GATK 4.7.0.0 CLI comparisons match complete data rows, sample header and sorted complete metadata lines. Seven newly authored synthetic VCFs cover canonical/reordered fields, absent DP, AD/GQ/PL individually, two/three samples, one/two selected samples, reverse request order and original-count options. Each input has nine SNP records, covering no-call/partial/phased GT, zero and absent values, trailing/internal missing fields, non-normalized and flat PL, and signed-integer upper boundaries. Rust execution has empty PATH and cannot fall back to Java/Python.

36 additional failure executions cover invalid AD/PL lengths, partial/negative/overflowing arrays, negative/fractional/overflowing GQ, unknown/wrong declarations, duplicate keys, late multiallelic records and late unselected bad genotypes hidden by site filters. Fresh and existing output states are checked.

Regression results: 43 previous GT/DP CLI row/header comparisons and 37 guards; 13 synthetic sample-edge cases; 20 SelectVariants safety cases; 64 NON_REF comparisons/9 guards; 36 indel-size comparisons/12 guards; 487 Rust tests passed, six ignored; strict Clippy/fmt passed. No default no-subset changes or pending caller integration changes.

## Scope and provenance

The previous [sample-subset contract](SELECT-SAMPLE-SUBSET.md) remains except for the explicitly expanded FORMAT list. More than three samples, selecting all samples, indels, multiallelic/symbolic sites, compressed subset input/output, other FORMAT/INFO annotations, alternate removal and genotype recalculation remain unsupported. Invalid inputs are explicitly refused, not made compatible by discarding fields.

Pinned JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; [original SelectVariants provenance](select-variants-source.json). Existing Apache-2.0 and HTSJDK MIT notices retained. Implementation and fixtures are independently authored; no new dependencies, copied upstream implementation or biological datasets. Full header comparison ignores metadata line order only; complete data rows are exact, without tolerance.
