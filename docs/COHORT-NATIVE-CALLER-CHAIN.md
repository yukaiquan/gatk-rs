# Native Caller-to-final CSI chain for the checked cohort

This is transport integration for the existing artificial diploid six/twelve
sample, two-distant-biallelic-SNP, same-ALT multi-contributor experiment. It does
not add Caller evidence shapes, change inference, expand ploidy/sample/variant
limits, or change default opt-in behavior.

## Actual initial boundary and implementation

The prior installed Caller already published covered/zero-coverage reference-only
roles as native `sample.g.vcf.gz` plus CSI. A validated remote-reference SNP role
failed after computation with `Caller CSI bundle supports only separated-SNP or
explicit reference-only output`, leaving no target. The publisher's exact-source
allowlist now additionally recognizes the existing internally computed
`gatk-rust-snp-remote-reference-development-v1` text. Unknown and other untested
producer shapes still fail. This private adapter receives only the already
validated Caller result, not arbitrary saved VCF text. It neither reopens a
reference nor relabels provenance.

Use the existing `--rust-output-bundle CSI -O NEW_DIRECTORY` in place of
`--create-output-variant-index false -O NEW.g.vcf`. The directory contains
`sample.g.vcf.gz` and `sample.g.vcf.gz.csi`. The unchanged writer, native index
builder and atomic directory publisher handle it. No new product CLI option,
scientific function or downstream inference changes were made.

The prior [cohort transport](COHORT-CSI-TRANSPORT.md) now receives each actual
native Caller product directly, producing `merged.g.vcf.gz`/CSI, then
`final.vcf.gz`/CSI. A new directory is the atomic visibility unit, not a new
power-loss durability promise. Existing paths/sidecars are not overwritten.

## Reproduction

Run the existing plain cold baseline using the final installed binary as documented
in [cohort transport](COHORT-CSI-TRANSPORT.md), into a fresh directory. Then:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_cohort_csi_transport.py \
 --native-callers \
 --plain-results ../evidence/cohort-native-cold-6/results.json \
 --binary ../install-cohort-native/bin/gatkrs \
 --output ../evidence/cohort-native-cold-6-chain-new
```

Repeat twelve samples. The completed plain report must bind the same installed
binary and cold permutation-specific commands (`--fast-callers` reports are
rejected for this mode). Native mode independently reruns Broad and Rust Caller
for every BAM in each sample permutation. Input BAM/reference/jar hashes are
checked. Broad Caller emits its own BGZF/TBI; Rust Caller emits its own BGZF/CSI
with empty PATH. Each engine uses its own intermediate files exclusively.
The normal-path `pack`/external indexing preparation is not executed. Artificial
corruption negatives may still encode intentionally broken copies in the harness;
these are not production inputs or replacements for native pipeline products.

Each native Caller file is compared to that engine's fresh plain result, including
exact sample header and all data rows; Rust additionally matches decompressed
whole-file bytes. The same comparisons apply after Combine and Genotype. Broad
4.7.0.0 remains the independent raw-BAM oracle. Runtime metadata, compression bytes
and TBI/CSI bytes need not equal between engines. Scientific fields, missing
values and sample assignments may not differ.

HTSlib is an independent read-only checker of each positive indexed artifact,
including Caller reference-block interior/END and adjacent empty intervals.
No query result is used to construct a Rust call. All three native stages run
concurrent single-winner/no-clobber checks. Caller negatives include missing
experimental mode, corrupt BAM and existing sidecar; the prior compressed
Combine/Genotype negatives remain. Final manifests check retained input hashes
and absence of private staging residue. Shared publisher unit tests retain
injected partial/invalid-index cleanup checks.

See [recorded acceptance](cohort-native-caller-results.json) for exact executed
counts, timings and local evidence paths. Raw fixtures, tool binaries and the
Broad jar are not part of the patch. Only fully artificial nonpathogen data were
used. The old separated native chain and ordinary text cohort chain are separately
regressed; missing fixtures fail instead of silently skipping.

This evidence does not imply general Caller compatibility, arbitrary cohorts,
complex events or indexed interval cohort execution. Standard external CSI
association remains layout validation, not proof of content identity. Main is not
updated in this increment; only the authorized private experimental branch is
synchronized, with no deployment.
