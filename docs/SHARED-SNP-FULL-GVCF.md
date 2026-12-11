# Joint two-SNP diagnostic gVCF

Continues cf2b21a9. This increment connects the verified joint assembly evidence,
per-event max-marginalized likelihoods, existing AF/annotation calculations,
candidate-set phase rule and whole-interval reference confidence blocks into
`shared_snp_gvcf_dev`. This is a separate development example, not a new public
Caller option or downstream producer admission.

Three locked artificial nonpathogenic BAMs (cis, trans, and all four allele
combinations with unresolved phase) independently produce 24 rows each. All 72
data rows equal their frozen independent Broad 4.7.0.0 outputs byte for byte,
including QUAL, all INFO/FORMAT, GT orientation, absent phase fields, END, block
boundaries and ordering. The checker also compares with only INFO key ordering
normalized; that normalization is not needed for these results. Headers retain
truthful Rust provenance and descriptive differences, so whole-file identity
with Broad is not claimed. HTSlib reads all three complete outputs.

Broad was not rerun this increment. Its earlier original-BAM executions and
frozen rows are retained in the three case directories. Rust reads only BAM and
FASTA, never the oracle; the checker opens the oracle after Rust exits. Input
BAM/BAI and original reference fixture hashes are checked before execution.

The initial trial rejected Q39 under the separated-SNP Q40 rule. Only the new
shared development path now uses the existing Q20..40 annotation bound; the old
separated path is unchanged. The next trial matched scientific values but
serialized GT after AD on phased rows. The fix puts GT first (VCF requirement),
then the remaining FORMAT keys in lexical order. Initial evidence is preserved
in `../evidence/shared-full-v1` and `shared-full-v2`; passing output is `shared-full-v3`.
No probability, candidate threshold, reference confidence formula or oracle
value was changed or substituted.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --example shared_snp_gvcf_dev --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_full.py \
  --fixture ../same-alt-low --evidence ../evidence \
  --binary target/debug/examples/shared_snp_gvcf_dev \
  --output ../evidence/shared-full-NEW
../tools/cargo/bin/cargo test --offline --locked --lib isolated_snp_annotations::
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
```

The checker runs Rust with empty PATH and refuses existing result directories.
The example computes and validates every row before atomic no-clobber file
publication. Existing-output checks preserve bytes; corrupt BAM and unsupported
single-SNP inputs exit 2 without publishing. Independent abstract candidate-set
regressions reject proper subsets, unrepresented events and missing windows;
four-combination ambiguity stays unphased. Four targeted tests and strict
all-target Clippy pass. The rebuilt formal Caller still rejects this two-SNP
input with `one isolated SNP required`; its old isolated-SNP result equals the
previous installed binary's whole file. No public guard was removed.

Limits: two diploid heterozygous biallelic substitutions, one equal-length joint
assembly window, supported bounded single-M read geometry and existing resource
checks. This does not establish arbitrary distance, partial evidence, proper
subset phasing, more sites, indels or polyploid phase. The phase diagnostic still
uses the bounded caller's trace representation; moving to typed candidate-event
evidence and broader independent negative cases precedes any public admission.
Combine/Genotype acceptance, BGZF/CSI and broader scientific models are not
part of this increment. No species customization or real biological data.

See `shared-snp-full-results.json` for measured results and
`JOINT-SNP-PROJECTION.md` for the preceding likelihood proof. Recovery material
is local under `../recovery/shared-snp-full`; no raw fixtures are packaged and
nothing is pushed or uploaded.
