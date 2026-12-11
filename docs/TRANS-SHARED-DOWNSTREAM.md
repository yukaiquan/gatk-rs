# Restricted trans shared two-SNP downstream

This extends the existing explicit plain `--rust-experimental true
--rust-input-mode rust-pair` path from cis to one validated trans two-SNP
contributor plus one covered diploid reference sample. No Caller algorithm,
likelihood formula, default mode, sample budget or arbitrary multi-site admission
changes. It uses the same shared producer schema and validates actual data;
a source string alone does not authenticate arbitrary claimed read support.

## Measured difference and fix

The original installed binary at `1d175204` produced Caller data matching fresh
Broad 4.7.0.0 (24 variant-sample rows and 20 reference-sample rows), but Combine
rejected the second site's `1|0` genotype before publishing output. Both input
orders were recorded before editing, and both independent Broad downstream
commands were run.

Combine now requires GT and PGT to agree at each input site, each being a diploid
heterozygous phased pair. The first site must be `0|1`; the second may be `0|1`
(cis) or `1|0` (trans). Both must belong to the same contributor and phase block,
whose PID and PS are derived from the first actual variant. Existing complete
schema, reference, contiguous block, AD/PL/depth and provenance checks remain.
Merged GT becomes `.|.` while PGT/PID/PS survive with the correct sample.

Final GT is **not copied from PGT**. The independent Genotype model computes the
allele call from the merged likelihoods, checks the admitted heterozygote/reference
shape, and retains the merged phased separator. Physical PGT remains separate.
For this trans input Broad's second final site has GT `0|1` but PGT `1|0`;
PID and PS still identify the first site. Rust now reproduces that behavior.
The [fixed Broad genotype assignment source](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java)
uses likelihood-derived allele ordering in PREFER_PLS, rather than assigning GT
from PGT. This change preserves the existing numerical inference and changes only
the admitted orientation and final GT/PGT serialization relationship.

## Installed evidence

Only locked, nonpathogenic artificial BAM/reference inputs were used. Both
implementations started from those raw inputs; Rust never read a Broad gVCF or
final VCF as calculation input. In each of two input orders:

- Caller: 24 and 20 data rows, exactly equal to newly executed Broad.
- Combine: all 24 data rows exactly equal, including reference blocks and phase.
- Independent Genotype: both final rows exactly equal, including all INFO/QUAL,
  GT/AD/DP/GQ/PL and PGT/PID/PS. Header execution metadata is excluded.
- HTSlib independently read the Rust plain outputs. No CSI claim is made.

Eight Combine negative cases reject without a file: conflicting GT/PGT, reversed
first anchor, wrong PID/PS, missing phase, homozygous phase, third site and late
bad reference block. Fifteen independent Genotype negative cases also reject
without output. Existing outputs are not overwritten in either order/stage.
The cis full chain and old single-SNP full chain were rerun against fresh Broad;
strict all-target Clippy passes. Older negative tests for a coherent second-site
trans orientation now test unsupported homozygous phase instead; the original
before-change evidence is retained, not relabeled as a successful old run.

## Reproduce locally

`ROOT` is the existing task directory, `SRC` this checkout. Use fresh output paths;
missing/hash-mismatched fixtures fail. The patch contains no raw fixtures.

```sh
cd "$SRC"
export CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup"
"$CARGO_HOME/bin/cargo" install --offline --locked --path . --root "$ROOT/install-trans-NEW"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_trans_downstream.py \
 --fixture "$ROOT/same-alt-low" --shared-case "$ROOT/evidence/public-trans-control-v1" \
 --reference-sample "$ROOT/evidence/public-forward-reference-v1" \
 --binary "$ROOT/install-trans-NEW/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" --output "$ROOT/evidence/trans-NEW"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_shared_genotype.py \
 --fixture "$ROOT/same-alt-low" --merged-evidence "$ROOT/evidence/trans-NEW" \
 --binary "$ROOT/install-trans-NEW/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" --output "$ROOT/evidence/trans-negative-NEW"
"$CARGO_HOME/bin/cargo" clippy --offline --locked --all-targets -- -D warnings
```

Rust subprocesses run with empty PATH. The driver saves exact CLI commands,
logs, raw-input and binary hashes and the first complete scientific difference.
`--record-blocker` preserves the old rejection when used with the preceding
binary; it does not mark the acceptance complete. Results and runtime summaries
are in `trans-shared-downstream-results.json`. Local raw evidence directories
are `trans-downstream-before-v1`, `trans-downstream-installed-v1`,
`trans-genotype-negative-v1`, `trans-cis-merge-regression-v1`,
`trans-cis-genotype-regression-v1` and `trans-single-regression-v1` under evidence.

Still rejected/unverified: unresolved phase, arbitrary extra SNPs, more
contributors, mixed events, polyploid shared phase, long-reference shared profile,
and compressed shared transport. Two-site trans agreement is not a claim of
complete GATK compatibility or independent proof of the underlying haplotypes.

For the subsequently validated wholly unphased two-site profile, see
[UNPHASED-SHARED-DOWNSTREAM.md](UNPHASED-SHARED-DOWNSTREAM.md). Partial or mixed
phase metadata remains rejected; earlier scope statements describe their increment.
