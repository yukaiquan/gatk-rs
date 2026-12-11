# Restricted shared phased two-SNP Genotype

The installed `GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair`
now accepts the plain merged output described in [COMBINE-SHARED-SNP.md](COMBINE-SHARED-SNP.md).
This is one diploid contributor with two cis/trans heterozygous biallelic SNPs and one
covered diploid reference sample, on the existing bounded short reference.
It is not general phased or multi-site GATK compatibility. Defaults, Caller and
Combine are unchanged. Shared input/output compression and CSI are not enabled.

The independent reader checks the complete merged schema, reference bases,
contiguous reference blocks, sample fields, AD/DP/SB and PL, as well as the
phase fields. Both sites must have the same contributor, phased heterozygous PGT, a common
PS anchored to the first variant, and PID derived from that first POS/REF/ALT.
The first PGT is `0|1`; the second is `0|1` or `1|0`. Missing, contradictory or unresolved phase is rejected. Source metadata
selects a contract; it is not cryptographic proof of origin or read support.

The numerical model independently computes each final genotype and all existing
annotations from the merged input. Only after the contributor computes to `0/1`
and the reference sample to `0/0` is the phased separator restored on the inferred allele order.
The merged contributor's `.|.` is not itself a genotype call. Final GT is `0|1`; PGT retains the validated physical orientation, including
`1|0` at the second trans site. PID and PS remain attached to that sample. Reference phase fields remain
missing; no phase is inferred for it. Unsupported inferred genotypes fail before
publication. Broad final records are used only in the test comparator.

## Reproduction

Use a fresh output directory for each script. `ROOT` is the local task directory;
`SRC` is this checkout. Fixtures are artificial and are not included in patches.
The merge driver checks the frozen input hashes, runs both Callers and both
Combine implementations, and saves actual independent intermediates. The new
driver reopens each producer's own merge and runs fresh Broad 4.7.0.0 Genotype.

```sh
cd "$SRC"
export CARGO_HOME="$ROOT/tools/cargo"
export RUSTUP_HOME="$ROOT/tools/rustup"
"$CARGO_HOME/bin/cargo" install --offline --locked --path . --root "$ROOT/install-shared-genotype"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_shared_merge.py \
  --fixture "$ROOT/same-alt-low" \
  --shared-case "$ROOT/evidence/public-shared-snps-v1" \
  --reference-sample "$ROOT/evidence/public-forward-reference-v1" \
  --binary "$ROOT/install-shared-genotype/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/new-shared-merge"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_shared_genotype.py \
  --fixture "$ROOT/same-alt-low" \
  --merged-evidence "$ROOT/evidence/new-shared-merge" \
  --binary "$ROOT/install-shared-genotype/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/new-shared-genotype"
```

Direct installed invocation (repeat for the opposite merge order):

```sh
PATH= "$ROOT/install-shared-genotype/bin/gatkrs" GenotypeGVCFs \
  -R "$ROOT/same-alt-low/ref.fa" \
  -V "$ROOT/evidence/new-shared-merge/A-R.Rust.g.vcf" -O "$ROOT/new-final.vcf" \
  --create-output-variant-index false --rust-experimental true --rust-input-mode rust-pair
```

The current run reused the already verified 24-row Rust/Broad merge artifacts
from the preceding increment, and reran both independent Genotype commands.
For each input order the two complete final data lines were byte-equal to fresh
Broad output, including QUAL, INFO order, GT/AD/DP/GQ/PL and PGT/PID/PS. Run-specific
header metadata is not compared. HTSlib successfully read both Rust VCFs and
confirmed sample order. The driver records actual commands and input/binary hashes.
Fourteen malformed or unselected-profile cases fail without output; two existing
output cases fail without changing bytes. These include phase omissions/conflicts,
wrong anchor or contributor, extra/missing site, truncated PL, late REF corruption
and unknown/duplicate source. The old single-SNP installed chain is separately
rerun against Broad. No general unresolved, multi-contributor, indel,
polyploid, long-reference or compressed shared-profile claim follows from this test.

The subsequent trans acceptance and GT/PGT distinction are documented in
[TRANS-SHARED-DOWNSTREAM.md](TRANS-SHARED-DOWNSTREAM.md).

For the subsequently validated wholly unphased two-site profile, see
[UNPHASED-SHARED-DOWNSTREAM.md](UNPHASED-SHARED-DOWNSTREAM.md). Partial or mixed
phase metadata remains rejected; earlier scope statements describe their increment.
