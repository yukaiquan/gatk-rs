# Explicit low-coordinate Rust Caller replay chain (development only)

This documents the initial balanced-dose milestone. The subsequent bounded
non-balanced extension and formatting fix are documented in
[UNBALANCED-CALLER-CHAIN.md](UNBALANCED-CALLER-CHAIN.md).

This closes one actual independent Rust Caller -> on-disk merge -> independent
Rust genotype chain for three artificial samples of ploidy 2, 4 and 6. It does
not change gatkrs command defaults or admit arbitrary external Rust-labelled
files. Use the development executables below, not a production workflow.

## Admission and the measured fixes

The product writer adds a v1 contract to the genuine Rust gVCF header: ploidy,
requested interval, full bounded FASTA MD5 and BAM MD5. Source remains the
appropriate real Rust source. The opt-in merger requires matching BAMs and
reference and recomputes each complete Caller product, comparing every byte.
It also checks input snapshots before/after, full Session layout/dictionary/M5
when present, expected VCF serialization version, complete reference/record
coverage, sample uniqueness, per-sample ploidy and Number=G, AD/DP and annotation
schema. All inputs validate before publishing. BAM, FASTA and product each have
an additional 1 MiB replay budget. This intentionally expensive replay is only
an acceptance mechanism, not optimized batch processing.

An initial negative test exposed that replaying only the same window does not
bind reference bases outside that window when a dictionary has no M5. That
attempt is preserved; the new full-reference contract makes the same mutation
fail. MD5 and replay are **not signatures or authenticated authorship**. They
check reproducibility and accidental changes. Matching attacker-controlled BAM
and product are not evidence of a trusted identity; no malicious concurrent
rewrite/restore protection is claimed. Inputs must remain stable during use.

The unchanged default offline merger still accepts only Broad Caller source and
its existing contributor bounds. The new replay-only path handles three samples
contributing the same simple SNP, aggregating real raw MQ and scalar annotations.
Actual Broad comparison also exposed two serialization differences: a one-base
reference record omits END, and a variant record with no MIN_DP in any sample
omits that FORMAT column. New explicit parsing/serialization handles these;
the prior parser/default merger retain their contracts. The independent final
example now has an explicit bounded window option and checks merged source and
full contig dictionary; it still derives calls from the reopened merged file.

## Measured results

All inputs are synthetic, not organism or production data. Three new BAM sample
identities D2, T4 and H6 were written from the existing hash-locked artificial A
read geometry with matching RG/SM before either caller ran. All share the same
balanced SNP evidence; this is deliberately one minimal model, not diverse
contributor geometry or dosage evidence. Broad 4.7.0.0 actually ran Caller three
times, Combine twice and Genotype twice. Rust's runtime does not read any Broad
output or invoke Java.

* Each Caller: 22 byte-identical data rows (66 total). Headers honestly differ.
* Both DTH and HTD input orders: 22 merged rows byte-identical to Broad each.
* Each independently reopened final VCF: one record; every INFO and sample
  GT/AD/DP/GQ/PL value matches HTSlib-parsed Broad values (numeric check 1e-5).
  QUAL 1696.39, AC=6, AN=12, MLEAC=6. Final text is not byte-identical: INFO
  ordering and floating-point formatting differ; no full textual identity claim.
* HTSlib 1.21 parses final files; all Rust processes run with empty PATH.
* Missing contract/product, altered contract ploidy, source, format version,
  sample, late END/truncation, wrong reference, late merged error and existing
  output reject without a new target. Existing outputs are unchanged.
* Prior four Broad-input merge cases remain 6 exact merged rows and 2 final
  records with all fields equal each, including old contributor rejection.
  Prior 2/4/6 Caller fixtures remain 22 exact rows each. Eight focused tests,
  formatting and strict all-target Clippy pass. Public ploidy 4/6 still rejects.

## Reproduce with the saved external artificial fixture

Build offline. Output paths/directories must be new. No fixture bytes are in the
patch; `rust-chain-v1-sha256.json` locks the actual BAMs and Broad oracles.
The original artificial reference/input hashes are checked separately.

```sh
cargo build --offline --locked --example check_rust_caller_product_dev --example check_rust_chain_merge_dev --example check_mixed_fields_dev
# BIN is an absolute directory containing the built examples.
"$BIN/check_rust_caller_product_dev" "$REF" "$D2_BAM" artificialHigh:900-1400 "$D2_GVCF" 2
"$BIN/check_rust_caller_product_dev" "$REF" "$T4_BAM" artificialHigh:900-1400 "$T4_GVCF" 4
"$BIN/check_rust_caller_product_dev" "$REF" "$H6_BAM" artificialHigh:900-1400 "$H6_GVCF" 6
"$BIN/check_rust_chain_merge_dev" --rust-caller-replay-v1 "$REF" artificialHigh 900 1400 2 "$D2_BAM" "$D2_GVCF" 4 "$T4_BAM" "$T4_GVCF" 6 "$H6_BAM" "$H6_GVCF" "$MERGED"
"$BIN/check_mixed_fields_dev" --vcf-window-v1 "$REF" artificialHigh 900 1400 "$MERGED" "$FINAL"
python3 scripts/high_coordinate_mixed/check_rust_chain_v1.py --fixture "$ORIGINAL_FIXTURE" --baseline "$SAVED_CHAIN_BASELINE" --bin-dir "$BIN" --output "$NEW_REPORT"
```

For fresh independent Broad execution: each BAM uses HaplotypeCaller with
`-L artificialHigh:900-1400 --sample-ploidy P -ERC GVCF -OVI false`; combine
all three original Broad gVCFs in each order with CombineGVCFs `-OVI false`,
then independently run GenotypeGVCFs `-OVI false`. Every command uses the same
`-R` and fixed 4.7.0.0 jar. Saved command arrays record exact actual invocations.
Metadata timestamps make fresh whole-file oracle hashes different; do not
replace the locked oracle silently. The new sample BAMs preserve all read bases,
qualities and geometry and change RG/SM identity consistently, not gVCF labels.

## Still unsupported

No production CLI, high coordinates, CSI output, mixed-event/indel, arbitrary
sample count/dosage or general polyploid candidate discovery claim. This new
replay cohort requires exactly one 2/4/6 sample and three actual balanced SNP
products. A single shared source geometry is not general population validation.
No trusted remote receipts or cross-process cache. The next useful work is a
separate dose/reference-contributor case with its own real Broad comparison,
then reducing replay cost without substituting source-string trust. Local only;
no push or upload, and all previous restore materials retained.
