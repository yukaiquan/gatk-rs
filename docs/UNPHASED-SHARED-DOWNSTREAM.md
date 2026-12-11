# Bounded unphased shared two-SNP downstream

Continues `dcb13220` without changing Caller, numerical formulas, defaults, input
formats or resource budgets. The existing explicit plain `--rust-experimental
true --rust-input-mode rust-pair` now accepts the already validated Rust shared
two-SNP producer when both sites are unphased, plus one covered diploid reference
sample. It is not admission of arbitrary multi-site gVCFs.

## Actual differential

The hash-locked artificial `public-unlinked-control-v1` BAM and reference were
reused. Broad 4.7.0.0 was rerun independently from the original BAMs, in both
input orders. Rust likewise ran the installed Caller and consumed only its own
persisted intermediate files. Before the change, both Caller outputs matched
Broad (24 and 20 rows), while Rust Combine rejected the unphased contributor.
That rejection and all independent Broad outputs are retained.

Broad's two variant Caller rows have GT `0/1`, with no PGT/PID/PS record fields.
Combine clears GT to `./.`; final Genotype independently calls `0/1`. Phase
fields remain absent from the records at both downstream stages. Header FORMAT
declarations may still describe phase fields; declarations alone are not phase
observations. Final fields are not synthesized from Broad output.

After the change, each order has all 24 merged rows and both final rows exactly
equal to fresh Broad, including QUAL, INFO, PL/AD/DP/GQ, sample order and reference
blocks. No INFO normalization was needed. Execution-specific header metadata is
excluded. HTSlib reads every Rust merged/final row. This is plain-file validation;
no shared compressed/CSI mode is added.

## Parsing boundary

One shared track must have exactly two heterozygous SNPs. Both sites must either
use the complete phased FORMAT/GT/PGT/PID/PS contract or the exact ordinary
unphased FORMAT and `0/1` Caller genotype. Combine rejects mixed states. It only
emits phase placeholders in merged records when the entire track is phased.

The independent Genotype reader likewise rejects mixed per-site formats, phased
separators without fields, partial phase fields (including dot-only stray fields),
changed contributor, and inconsistent anchors. For unphased input it applies the
existing per-site numerical model after full validation; it does not decorate
the inferred calls with phase metadata. Existing phased inference is unchanged.

Fifteen new negative cases exercise both commands: partial PGT, dot-only PGT,
phased GT alone, mixed sites, stripping one site's phase, stripping fields while
leaving phased GT, late corrupt REF, and a changed Genotype contributor. They fail with data-validation errors
and no output. Four existing output checks leave bytes unchanged. The first
negative-driver attempt used an invalid Combine output suffix and stopped at
argument validation; that attempt is retained but is not counted as a data test.

This contract detects partial/inconsistent metadata, not malicious coordinated
rewriting of every phase field and genotype in a file. An entirely rewritten
file that is structurally identical to a valid unphased product cannot be
identified from gVCF text alone. The test instead binds actual raw synthetic BAM
hashes and freshly generated products; the source label is not authentication.

## Reproduce

`ROOT` is the existing task directory, `SRC` this repository. Use fresh output
paths. Missing or hash-mismatched artificial fixtures cause failure. No fixtures
are included in the recovery patch.

```sh
cd "$SRC"
export CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup"
"$CARGO_HOME/bin/cargo" install --offline --locked --path . --root "$ROOT/install-unphased-NEW"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_unphased_downstream.py \
 --fixture "$ROOT/same-alt-low" --shared-case "$ROOT/evidence/public-unlinked-control-v1" \
 --reference-sample "$ROOT/evidence/public-forward-reference-v1" \
 --binary "$ROOT/install-unphased-NEW/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" --output "$ROOT/evidence/unphased-NEW"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_unphased_guards.py \
 --unphased "$ROOT/evidence/unphased-NEW" \
 --phased "$ROOT/evidence/trans-downstream-installed-v1" \
 --binary "$ROOT/install-unphased-NEW/bin/gatkrs" --reference "$ROOT/same-alt-low/ref.fa" \
 --output "$ROOT/evidence/unphased-guards-NEW"
"$CARGO_HOME/bin/cargo" clippy --offline --locked --all-targets -- -D warnings
```

Rust subprocesses use empty PATH. Driver logs record exact commands and hashes.
`--record-blocker` can retain the preceding binary's rejection, but marks the
acceptance incomplete. Evidence directories are `unphased-downstream-before-v1`,
`unphased-downstream-installed-v1` and `unphased-guards-v3`; current cis/trans and
low-depth regressions are listed in `unphased-shared-downstream-results.json`.
The low-depth regression reruns the previously locked 2 REF + 2 ALT artificial
BAM rather than relaxing depth checks. Strict all-target Clippy passes.

The existing cis/trans and low-depth paths remain validated. No polyploid,
more-contributor, mixed-event, arbitrary multi-SNP, long-reference or compressed
shared-profile support follows from this single additional artificial case.
