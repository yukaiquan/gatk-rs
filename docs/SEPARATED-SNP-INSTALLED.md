# Bounded separated-window Caller admission

The existing `HaplotypeCaller --rust-experimental true` now admits exactly two
independent diploid SNPs when the actual assembly trace proves two active windows
with disjoint padded intervals and exact, nonshared read membership. Existing
single-M, bounded interval, quality and allele-evidence checks remain. The
separated annotation adapter accepts per-read uniform Q39 or Q40; it does not
force the observed quality or identify fixtures by their positions or names.

One request computes evidence and aggregates continuous reference confidence.
This is not concatenation of two separately called intervals. Output honestly
uses `gatk-rust-separated-snps-development`; downstream source admission has
**not** been extended. Default behavior, arbitrary multiple regions, mixed
SNP/indel events and wider quality profiles are not opened by this change.

## Actual installed verification

All inputs were artificial. Both tools used the same BAM, reference, interval,
ERC GVCF and disabled output-index option; Rust alone needed its experimental
flag. Broad 4.7.0.0 was rerun, not merely read from frozen VCFs. Comparison ignores
header execution metadata but compares every complete data line byte for byte,
including QUAL, INFO, FORMAT, reference blocks and ordering.

* Original Q39 fixture: 41/41 lines identical for interval 400–1600.
* Independent seed/contig/position and evidence-strength perturbation: 33/33
  lines identical for interval 400–1750; 24 Q40 reads per site. HTSlib reads all
  33 output records. Two sites have no shared reads.
* Overlapping padded assembly windows: explicit rejection, no output.
* Unsupported insertion CIGAR in this two-window shape: rejection, no output.
* Existing output remains byte-identical after refusal; omitted experimental
  flag refuses without output.
* Shared cis/trans/unphased Caller regression: each 24/24 lines equals fresh
  Broad, with existing geometry, quality, corruption and no-clobber negatives.
* Original single-SNP three-stage chain: Caller 22/20 lines, both input orders
  Combine 22 and Genotype 1 line scientifically identical to fresh Broad;
  existing-output and late-invalid-record controls reject without publication.
* Strict all-target Clippy and separated quality-boundary test pass.

The independent seed is fixed in the generator solely for reproducibility;
Caller code neither reads the seed nor consults Broad output.

## Reproduction

Set `ROOT` to the local task directory containing source, tools and audited
artificial fixtures. The script rejects a missing fixture or mismatching locked
input digest. Output must be a new directory.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
  --root "$ROOT/install-separated-admission-v1"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" build --offline --locked \
  --example isolated_snp_annotations_probe
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_admission.py \
  --fixture "$ROOT/same-alt-low" \
  --binary "$ROOT/install-separated-admission-v1/bin/gatkrs" \
  --probe target/debug/examples/isolated_snp_annotations_probe \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/separated-admission-replay"
```

The result records exact commands, input hashes, elapsed time, full data lines,
refusals and no-clobber status. Rust runs with empty PATH. Broad and HTSlib are
independent oracle/reader tools, not dependencies of the Rust call.
See [prior kernel evidence](SEPARATED-KERNEL-EVIDENCE.md) for whole-request
versus separately requested block-boundary semantics. No downstream or general
GATK compatibility claim follows from these two admitted examples.
