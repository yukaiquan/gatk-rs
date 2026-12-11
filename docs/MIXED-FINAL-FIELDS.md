# Hash-locked offline final-field entry

This continues `25684733` without changing public CLI admission. The runner
checks exact SHA-256 identities for the preserved artificial reference, FAI,
dictionary, four merged files, four final comparison files and original audit
record. Rust then audits the reference and parses the actual merged records,
selects alleles from AF and derives fields. Final Broad files never enter Rust.

This is deliberately a fixture-only development report, not a VCF writer or a
general source-admission implementation. The existing internal block parser does
not implement full producer/schema validation. Exact locked fixture identities
provide this runner's narrow source boundary; invoking the example directly
bypasses that boundary and is not an approved arbitrary-file entry. No source
string is treated as proof. Existing public source guards remain untouched.

## Independent denominator evidence

Pinned Apache-2.0 GATK 4.7.0.0
[GenotypingEngine.calculateMLEAlleleFrequencies](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java)
counts called alleles in assigned genotypes and caps each MLEAC/AN ratio at one.
The Java probe invokes this actual private method via reflection in the pinned
jar, rather than copying its equation. Three nominal in-memory cases produce
AN 8, 7 and 12: missing entries excluded, called star included, partial no-call
counted per allele, ratio above one capped. Rust agrees within 1e-9; maximum
observed error 4.285714561014231e-10 comes from nine-decimal report formatting.
Zero AN is explicitly rejected internally, not claimed equivalent to Java's
undefined/NaN edge. Partial-call testing is numerical, not new file admission.

Present flat likelihoods can contribute to AF even when the later no-coverage
call contributes no alleles to this denominator. The earlier AF eligibility
rules are unchanged. MLEAC is not replaced with genotype AC.

## Actual record differences

Eight existing final rows (four distinct locus/role combinations, two order
repeats), 24 sample rows were compared. QUAL at two decimals, REF/ALT, GT/GQ/PL,
sample DP, AC/AN/MLEAC and new AF/MLEAF agree. Frequencies are compared at Broad's
stored three-decimal precision (absolute tolerance 0.0005001), not called
bit-exact floating-point equality.

**Full records remain incomplete.** The eight missing-AD differences recorded
at `a40a8bfa` are now fixed by the source-verified depth cleanup described in
[AD cleanup](AD-DEPTH-CLEANUP.md). All compared fields must now match; the old
failed report is preserved. The value is computed from input depth, never the
frozen final answer. INFO BaseQRankSum, DP, ExcessHet, FS, MQ, MQRankSum, QD, ReadPosRankSum and
SOR are unimplemented in this entry and listed per row. Header/filter writing,
full emission policy and complete CLI compatibility are unverified.

## Repeat locally

`$WORK` is the preserved `low-mixed-acgt` directory, `$JAR` the pinned local
4.7.0.0 jar, `$REPORT` a new directory. No raw fixtures are in the patch. Python
with pysam and Java with compiler support are oracle-only dependencies.

```sh
cargo build --offline --locked --example check_mixed_fields_dev
python scripts/high_coordinate_mixed/check_fields.py --workdir "$WORK" \
  --jar "$JAR" --checker target/debug/examples/check_mixed_fields_dev \
  --output "$REPORT"
cargo test --offline --locked --lib called_frequencies
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo clippy --offline --locked --lib --tests --example check_mixed_fields_dev -- -D warnings
```

Seven focused numeric tests, including the unchanged diploid gold, passed;
format check and strict Clippy passed. The report is TSV, not a partial VCF.
The remaining concrete gaps are the listed INFO annotations and complete VCF
serialization/emission. Neither is established by the compared fields alone.
