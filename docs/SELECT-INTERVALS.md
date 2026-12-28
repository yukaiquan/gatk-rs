# SelectVariants literal interval union

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [BED/interval_list and exclusions](SELECT-INTERVAL-FILES.md) are now verified, and the tested interval-mode four-definition header difference below is fixed. Historical results remain for traceability; current literal evidence matches all 40 headers.

From private main `0e37d05`, repeated `-L` / `--intervals` accept a contig or `contig:start-end` with positive, one-based inclusive coordinates. Requests form a union. The formal command applies it to existing site filtering and sample/FT/no-call/ALT-removal paths, with plain or BGZF output.

```sh
./scripts/cargo-local build --locked --bin gatk-rust
# Create only if missing; compressed input needs a valid TBI.
./target/debug/gatk-rust IndexFeatureFile -I cohort.vcf.gz
./target/debug/gatk-rust SelectVariants \
  -V cohort.vcf.gz -O selected.vcf.gz \
  -L chr1:10-20 -L chr1:18-30 -L chr2:50-60 \
  -sn A -sn B --set-filtered-gt-to-nocall --remove-unused-alternates \
  -OVI false --add-output-vcf-command-line false
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
./target/debug/gatk-rust CountVariants -V selected.vcf.gz -O count.txt
```

## Selection and traversal

Intervals are resolved against declared contig lengths. Nonexistent contigs, zero/inverted coordinates and coordinates beyond a contig fail, including an invalid member alongside a valid whole-contig request. Overlapping, adjacent and repeated ranges do not duplicate records. Distinct input records at the same position remain distinct; output keeps input record order, regardless of request order.

Overlap uses `[POS, POS+REF.length-1]`, or declared INFO/END when present. Thus an interval can select a deletion whose POS is before its start, or a symbolic reference block ending exactly on the requested coordinate. Records after the end are excluded. Duplicate END, invalid spans and record contigs absent from the dictionary fail in this interval mode. No-match requests produce a valid header-only VCF, which is also tested through native output indexing and original readback.

This is a **full-file sequential scan**, not indexed random access. It uses the existing interval union/contig parser and VCF I/O. The command validates rows (including sample-subset schema/GT) before selection, so a malformed unselected sample outside the requested interval still fails. It does not silently skip corrupt input. Original indexed traversal can have different failure timing for data outside the query; safety checks are not a claim of error-timing equivalence.

BGZF input requires a structurally valid TBI; plain input requires a supported Tribble `.idx`. The existing shared opener checks structure, size/block bounds, and available plain-index feature counts. It does **not** prove all index offsets correspond to the data, and does not detect every stale index. Native IndexFeatureFile creates TBI for BGZF, not plain Tribble indexes. VCF CSI remains unsupported. Existing sample/schema/resource bounds still apply.

Only the literal union syntax above is opened. Interval files, single-coordinate shorthand, padding, exclusion and intersection options remain outside this SelectVariants contract. Whole-contig and closed coordinate ranges are supported. This does not expand the pending BAM/joint integrations or the sample-subset allele/schema contract.

## Header difference retained explicitly

The 20 sample-subset cases match all comparable metadata lines, exact column header and complete data rows. In the 20 site-only input cases (no sample selection), all data rows and column headers match, but original GATK adds AC/AF/AN/DP INFO definitions absent from the input. Rust kept the original metadata then; it adds them since version 0.1.4. The evidence records both full headers; these cases are **not** counted as complete-header equivalence. No data fields are removed from comparison. This milestone does not change non-interval metadata defaults.

## Evidence

```sh
python3 scripts/select_intervals_audit.py --out tests/work/select-intervals-new
```

Ordinary synthetic VCF only. Fixed original GATK 4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. The actual Rust CLI runs with empty PATH; Java is an independent oracle, never a runtime fallback. Metadata order alone is normalized. Input files are independently indexed by the original; every compressed output is natively indexed and read back by original CountVariants without recompression.

40 comparisons / 82 selected data rows match, with 20 matching metadata sets and 20 explicitly recorded metadata differences described above. Tests cover whole contig, exact endpoints, overlapping/repeated/adjacent ranges, disjoint ranges, reversed contig request order, empty selection, REF span and END span. Two original records at the same coordinate ensure request deduplication does not accidentally deduplicate records. Plain and small-block BGZF both cover site and combined sample selection. All 20 compressed outputs, including empty ones, pass independent indexed readback.

25 failure checks include five original/Rust failing interval requests, missing indexes for both input formats and paths, malformed GT outside the interval, unsupported padding and all output sidecar types. Failures preserve previous output and create no partial output or temporary file. Successful output retains existing atomic replacement semantics.

[Full comparison/guard evidence](select-intervals-results.json); [regression summary](select-intervals-regression.json). Existing subset/filter/combination audits pass; previous compressed pipeline (17 comparisons/21 guards), synthetic edges and output safety pass. 487 Rust tests passed, six ignored; strict Clippy/fmt passed. Earlier unsupported-interval guard assertions now test still-unsupported padding, while this audit supplies the positive interval evidence. No new dependencies, copied test data or license changes.
