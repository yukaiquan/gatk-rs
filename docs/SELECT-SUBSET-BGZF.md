# SelectVariants compressed sample-subset workflow

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [literal interval unions](SELECT-INTERVALS.md) are now verified; they supersede the earlier blanket interval refusal below. Full-scan and index-association limits remain.

From private main `575f49d`, sample selection and its verified FT/no-call/unused-ALT combinations can read indexed standard BGZF `.vcf.gz` and write plain `.vcf` or BGZF `.vcf.gz`. Plain input to compressed output, compressed input to plain output and compressed-to-compressed are covered. This removes the sample-path-only plain-file restriction and reuses existing native VCF I/O, index validation and atomic output publication; genotype algorithms are unchanged.

## Pure Rust workflow

```sh
./scripts/cargo-local build --locked --bin gatk-rust
# Only when the compressed input does not already have a valid TBI:
./target/debug/gatk-rust IndexFeatureFile -I cohort.vcf.gz
./target/debug/gatk-rust SelectVariants \
  -V cohort.vcf.gz -O selected.vcf.gz -sn A -sn B \
  --set-filtered-gt-to-nocall --remove-unused-alternates \
  --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
./target/debug/gatk-rust CountVariants -V selected.vcf.gz -O count.txt
```

The Rust commands do not invoke Java, Python or external compression/index executables. Java is used by the audit script only as the independent GATK 4.7.0.0 oracle. The build and audit harness are not runtime dependencies.

## Scope and limits

The existing [sample-subset contract](SELECT-SUBSET-COMBINATIONS.md) still applies: a proper subset of 2–128 samples, diploid one/two-ALT A/C/G/T SNP input, declared known INFO/FORMAT fields and existing resource limits. This is not arbitrary annotated VCF/gVCF support. Genotype and INFO semantics are unchanged. Interval options (`-L`, padding etc.) remain explicitly unsupported for SelectVariants.

Compressed input requires a readable structurally valid `.tbi` and standard BGZF framing; ordinary gzip, missing/broken index and unsupported input suffixes reject. **Input is fully scanned. TBI offsets are not used or compared with data, and a structurally valid stale index is not detected.** This is structural validation, not proof of index/data identity or indexed seeking. CSI is not supported for this VCF path. Existing native IndexFeatureFile bounds, including coordinates through 2^29, remain.

Output requires `.vcf` or `.vcf.gz`; BGZF output has no index until the separate native indexing command runs. Existing output sidecars `.idx/.tbi/.csi` prevent replacement. Input/output aliases reject. Normal failures leave no new partial file or temporary file and preserve a previous destination. Successful output atomically replaces an existing unindexed destination, following the established command behavior.

## Exact verification

```sh
python3 scripts/select_subset_bgzf_audit.py --out tests/work/subset-bgzf-new
```

The self-contained audit creates only ordinary synthetic VCF: 900 SNP records with two ALT, filtered/phased/partial/missing GT and reference-only outcomes after removal. Four profiles (one/two selected samples, conversion, and combined conversion/removal/original counts) each cover all four plain/BGZF input/output pairings; an additional case reads a Java-produced TBI. Native input uses 1,538 small BGZF blocks, splitting headers and records; generated compressed outputs contain 5–6 BGZF blocks including EOF.

All 17 actual CLI comparisons match complete comparable metadata and every output data line (15,300 row comparisons). Metadata order is normalized, not field values; column header and data row order are exact. Output evidence stores full-data hashes and witness rows to keep the report compact; the executable test compares every line before recording success. No tolerance or omitted data fields. Original command-line provenance/output indexing are explicitly disabled in both commands.

Nine compressed outputs are natively indexed and read by both Rust and original CountVariants, without recompression. The original SelectVariants reads the native input index; Rust reads both native and original indexes. Every Rust invocation has empty PATH, proving no runtime Java/Python fallback. Pinned JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.

21 failure checks cover missing/corrupt TBI, late CRC corruption, late malformed unselected GT (also hidden by type selection), ordinary gzip, all three preexisting output index suffixes, unsupported intervals and input/output identity. Present and absent outputs are tested. These are Rust safety guarantees, not claims of identical Java failure timing.

[Full evidence](select-subset-bgzf-results.json), [regression summary](select-subset-bgzf-regression.json). Existing sample, combination, FT, removal, FORMAT and selection-filter audits pass; synthetic edge/safety and shared BGZF output safety pass. 487 Rust all-target tests passed, six ignored; strict Clippy and fmt passed. No new dependency, copied upstream fixture or license change. Pending BAM/joint integrations and other repositories are untouched.
