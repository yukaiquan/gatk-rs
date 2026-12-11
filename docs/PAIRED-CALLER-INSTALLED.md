# Installed experimental nonoverlapping paired single-SNP Caller

Follow-up: the separately guarded overlapping profile is now available under the existing experimental switch; see [installed overlap Caller](OVERLAP-CALLER-INSTALLED.md). Historical admission/rejection statements below describe the recorded stage.


The existing `HaplotypeCaller --rust-experimental true` now routes an original
paired first record to the previously validated paired-aware kernel. This is
metadata dispatch, not an error fallback: all records must subsequently pass
`PairedEvidence` validation, and a mixed/orphan/invalid pair does not fall back
to unpaired calling. The old unpaired guard remains in place for its own path.
A regular-file 64 MiB bound applies before inspecting the first record.

No likelihood, assembly, annotation or reference-confidence formula changed.
The complete paired relationships remain checked through the existing kernel.
Only after all data rows compute successfully does the existing serializer emit
`##source=gatk-rust-nonoverlapping-paired-snp-development-v1`, the real sample
name and contig. Existing atomic no-replace plain-file publication is reused.
This is a distinct Rust producer, not a Broad header or an unpaired source.
No Combine/Genotype validator was changed to admit it.

## Narrow contract

One diploid sample/read group, one contig of at most 2000 bases, complete proper
FR pairs entirely inside one explicit bounded interval; at most 128 records,
reciprocal mate positions, correct signed TLEN, flags 99/147 or 163/83,
nonoverlapping single-M ends of length 30–512, existing MAPQ/BQ and evidence
budgets. The existing kernel must independently assemble exactly one supported
heterozygous biallelic SNP with informative site evidence. Other mismatches,
indels, ambiguous/disqualified evidence and unsupported geometry still reject.
No repeated/partial/overlapping mates or general paired calling is promised.
The experimental switch remains required; the reference-only route is separate.

Only plain `.g.vcf` with `--create-output-variant-index false` is enabled for
this producer. Paired BGZF/CSI output explicitly rejects. Paired downstream
merging and genotyping are not part of this change.

## Actual installed validation

Fresh Broad 4.7.0.0 and the separately installed Rust binary consumed the same
artificial BAM/reference/interval, ERC GVCF and disabled output-index option.
Rust ran with empty PATH. The original 30-pair example produced 40 data rows;
an independent reference/allele/coordinate/end-identity example produced 30.
Every data line matched exactly, including QUAL, INFO, GT/AD/DP/GQ/PL, SB and
all reference-confidence blocks. No field was normalized away. HTSlib reopened
the complete files, checked PL cardinalities, sample names, contig order and
lengths. Headers legitimately differ in source, descriptions and runtime
metadata; whole files are not claimed byte-identical to Broad.

Both preexisting targets were preserved unchanged. Ten negative runs covered
missing opt-in and paired bundle attempts for both positives, nonreciprocal mate
position, overlap, abnormal flag, missing mate, truncated BAM and existing
sidecar. All failed without a new gVCF or staging residue. The original native
separated three-step bundle chain also passed unchanged (two orders, 54 CSI
queries, plain full-file equality, fresh Broad rows, 15 negatives and concurrent
single winner). Strict all-target Clippy passes.

[Installed paired results](paired-installed-results.json).
[Old native chain regression](paired-installed-native-regression-results.json).
[Earlier kernel/source analysis](PAIRED-KERNEL-COMPARISON.md).

## Reproduce

Use the existing local recovery workspace as `ROOT`; raw fixtures are not in the
patch. The driver verifies the recorded positive input/reference hashes and
jar hash. The independent reference and negative BAMs are produced by the
previous `check_paired_kernel.py` driver; its older formal-rejection check should
use the older binary documented there. New installation tests use this driver:

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
  --root "$ROOT/install-paired-replay"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_paired_installed.py \
  --fixture "$ROOT/same-alt-low" \
  --first-case "$ROOT/evidence/public-paired-boundary-v1" \
  --kernel-case "$ROOT/evidence/paired-kernel-v3" \
  --binary "$ROOT/install-paired-replay/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/paired-installed-replay"
```

The results record every actual command and exit status. The installed invocation
is the same as before: `gatkrs HaplotypeCaller --rust-experimental true -R REF
-I PAIRED.bam -L CONTIG:START-END -ERC GVCF --create-output-variant-index false
-O NEW.g.vcf`. No extra scenario flag is introduced. All artifacts remain local;
no push, upload, deployment or species-specific customization.
