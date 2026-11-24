# Pinned FILTER enumeration compatibility

The four previously recorded workflow TSV differences are fixed by a general linked-bucket enumeration implementation, not by special-casing label names. All ten current full workflow VCFs **and TSVs** now match pinned GATK 4.7.0.0 exactly. [Workflow evidence](filter-order-workflow-results.json).

## Finding

The original table getter joins the filter collection directly. HTSJDK 5.0.0 decodes the FILTER tokens into a HashSet and the builder preserves its enumeration in a LinkedHashSet. For the measured JDK21 runtime, the collection constructor sizes buckets using ceiling(token_count / 0.75), with minimum 16 and power-of-two rounding. Java's string hash spreading determines bucket order; unique elements within each non-tree bucket retain insertion order. Duplicates do not appear in output but count toward initial capacity. Thus neither lexical sorting nor just preserving the raw FILTER string is correct. Input order can matter for colliding tags. This is a pinned implementation behavior, not a Java Set API order guarantee.

Evidence sources (behavior inspected; no upstream implementation copied):

- [GATK 4.7.0.0 table getter](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable.java)
- [GATK dependency versions](https://github.com/broadinstitute/gatk/blob/4.7.0.0/build.gradle)
- [HTSJDK 5.0.0 decoder](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/vcf/AbstractVCFCodec.java) and [builder](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/variantcontext/VariantContextBuilder.java)
- [OpenJDK21 HashSet behavior](https://github.com/openjdk/jdk21u/blob/master/src/java.base/share/classes/java/util/HashSet.java) (GPLv2 with Classpath Exception source consulted for behavior only; not vendored or translated)

## Actual scope

`VariantsToTable -F FILTER` now follows this rule for ASCII labels, at most 4096 raw tokens, with no more than eight distinct labels in any initial bucket. A ninth distinct colliding label requires collision-triggered expansion or a tree structure, which is not emulated: such FILTER export explicitly fails. Non-ASCII labels and malformed mixed PASS/dot tokens are rejected. This narrows previous permissive lexical output for these unverified cases, rather than emitting a claimed-compatible wrong order. No FILTER field requested means this enumeration guard does not reject otherwise readable records. PASS and unfiltered `.` still render PASS. VCF output itself is unchanged.

This applies to the normal table command and the existing native workflow automatically. It intentionally corrects prior multi-tag table spelling. Existing single-tag workflow outputs remain byte-identical. No new command flag or dependency is needed. The publication mechanism is unchanged: late enumeration errors preserve old output and leave no newly published file.

## Reproducible investigation

[Probe evidence](filter-enumeration-results.json) records 136 cases, eight independent original CLI processes, all raw token lists and exact outputs. Cases include permutations, same-hash labels, duplicate insertion, 1–128 labels and capacity boundaries. The eight processes cross plain/BGZF input, reversed header declarations, C/C.UTF-8 locale, English/Turkish user language, UTC/Asia-Shanghai timezone and different active processor counts. All return identical outputs for each record. This does not certify other Java versions, operating systems or arbitrary JVM implementations.

Of the 136 cases, 130 linked-bin cases match Rust exactly, and six collision cases are explicitly refused. Late-collision no-output and old-output preservation are checked, as is exporting unrelated POS fields. A Unicode experimental fixture failed original indexing; it is not counted as accepted evidence or used to relax the ASCII scope. Initial prediction with floor-plus-one capacity failed ten cases; ceiling capacity fixed them and was checked against the source and a fresh full probe, rather than hiding the counterexamples.

```sh
cargo build --locked
python3 scripts/filter_order_probe.py --out tests/work/filter-order-new
python3 scripts/workflow_filter_audit.py --out tests/work/workflow-order-new
```

Java/Python are validation dependencies only. Rust runs with empty PATH and does not call either. All data is synthetic. [Regression](filter-enumeration-regression.json) records full Rust tests, the complete filtered workflow and the previous unfiltered native/Python/original acceptance. Pending BAM/joint integrations and other repositories remain untouched.
