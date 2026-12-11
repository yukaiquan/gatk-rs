# Uncovered diploid sample is not a reference call

One new synthetic low-coordinate cohort retains the previous non-balanced T4/H6
SNP BAMs and replaces D2 with 30 valid exact-reference 50M reads at other positions
inside the same 900-1400 request. None overlaps SNP 1169. The fixture builder
truncates artificial reads/qualities and updates CIGAR before writing BAM; it
never edits a gVCF. Broad 4.7.0.0 independently runs all three stages on these
same BAMs. The saved hashes prove T4/H6 are unchanged from the prior cohort.

## Actual Broad behavior and Rust comparison

The requested window still contains positive read coverage. Physical BAM
inspection confirms 30 reads overall, zero reads at the SNP. Broad Caller emits
a covering reference block with GT=0/0, DP=0, GQ=0, MIN_DP=0 and PL=0,0,0. That
block representation must not be interpreted as two confident reference alleles.
Combine emits a diploid no-call, DP=0 and six zero PL values at the SNP.
Genotype then emits ./., with AD/DP/GQ/PL missing, excludes D2 from AN, and omits
ExcessHet because there is no eligible called diploid sample. The polyploid
samples remain called. Observed final AC=3, AN=10, AF=MLEAF=0.300, MLEAC=3,
DP=60 and QUAL=626.99. These are measured outputs, not implementation constants.

Existing Rust Caller already matched all 20 D2 reference-block rows. Its T4/H6
22 rows each also match. Existing merging matched all 31 records in each input
order. The first failure was at the development final writer: `EH unavailable`.
The annotation kernel correctly returned None, but the writer incorrectly
required a value. The small fix permits omission only in explicit
`--vcf-window-v1` mode; all errors from the annotation kernel still propagate.
Legacy example mode retains its previous requirement. No geometry, AF,
likelihood, sample count, provenance or public CLI gate was relaxed.

After the fix, independent Rust genotype consumes the actual Rust merge file.
Both DTH/HTD runs match all final INFO/sample fields through HTSlib 1.21 with
unchanged 1e-5 numeric tolerance. Caller total: 64 byte-exact rows. Merge total:
2x31 byte-exact rows. Final records are field-equivalent, not byte-identical
(INFO ordering/formatting still differ). No Broad output is a Rust runtime input.

## Reproduce

```sh
python3 scripts/high_coordinate_mixed/build_unbalanced_chain.py --fixture "$ORIGINAL_FIXTURE" --jar "$PINNED_GATK_4_7_JAR" --output "$NEW_BASELINE" --diploid-uncovered
cargo build --offline --locked --example check_rust_caller_product_dev --example check_rust_chain_merge_dev --example check_mixed_fields_dev
python3 scripts/high_coordinate_mixed/check_uncovered_contributor.py --fixture "$ORIGINAL_FIXTURE" --baseline "$SAVED_BASELINE" --bin-dir "$ABSOLUTE_EXAMPLE_BIN_DIR" --output "$NEW_REPORT"
```

The saved manifest is `uncovered-contributor-v1-sha256.json`; fresh Broad metadata
can change whole-file hashes and must not silently replace that baseline. The
shared checker supports an explicit manifest for a separate new run. Every
Rust process runs with empty PATH. The extra checker asserts physical BAM
coverage, merged zero PL, final missing fields, AN and ExcessHet absence.

## Protection and limits

Missing/altered contract, wrong source/version/sample/reference, missing product,
late END/truncation, late merged error and existing target all fail without new
outputs. Prior covered-reference (AN=12), balanced and non-balanced chains pass
with full Caller/merged/final-field checks; original Broad-input four-case
merge/field regressions and their failures pass. Five focused annotation/AF
tests, formatting and strict all-target Clippy pass. Public CLI code was not
changed; no new public mode is added.

This is one validated uncovered diploid contribution, not empty-BAM support or
uncovered 4/6-ploid Calling. It adds no indel, high-coordinate, CSI or production
claim. Original failed output directory retains the correctly merged file and
no final VCF. Existing checkpoints and restore materials remain. Synthetic
non-organism data only; local commits, no push/upload/deploy.
