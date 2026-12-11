# Bounded nonoverlapping paired Caller kernel

Continuation of `35018855`. No scientific code, official CLI guard or producer
contract is changed. The existing paired-aware development kernel already
matches both tested cases, so this increment adds reproducible differential
coverage instead of weakening admission or altering formulas without a failure.

## Fixed upstream rules and Rust evidence flow

Read at tag 4.7.0.0:

- [FragmentUtils](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/fragments/FragmentUtils.java), blob `bd4b57abe0acf52651f85287390237ede5d4bb31`: overlapping-fragment adjustment returns without modifying qualities for nonoverlapping alignments.
- [AssemblyBasedCallerUtils](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java), blob `b1c226939373f63bb671f99a2becbe93dca5080d`: region finalization clips/prepares reads, groups by sample and identifies fragment overlap before adjusting overlapping pairs. These source rules alone do not establish final output equivalence.

Rust `PairedEvidence::load` retains complete original records with an identity
including source, RG, QNAME and first/second end. It validates reciprocal mate
coordinates, FR orientation, signed TLEN, complete mates within the request,
single-M geometry and budgets, rejecting overlap. `diagnose_paired_assembly`
passes these records into assembly and PairHMM; its allele matrices retain the
per-end identities and actual site-coverage flags. The annotation map keys
paired records by that full identity, not QNAME alone. Site DP/AD use actual
covering evidence, not total reads or twice the fragment count. Reference
confidence uses the aligned bases/qualities of both ends. No pairing bits,
mate positions or read names are altered to make the inputs look unpaired.

## Fresh independent executions

| Case | Artificial input | Broad / Rust development rows | Result |
|---|---|---:|---|
| Original | 30 proper FR pairs, SNP 1169, 99/147 flags, 110-base ends, 60-base gap | 40 / 40 | Every data byte equal |
| Independent | seed 812771, different 1800-base reference/contig, SNP 650, 24 FR pairs, 163/83 flags, 100-base ends, 80-base gap | 30 / 30 | Every data byte equal |

Broad 4.7.0.0 was rerun on the same BAM/reference/interval for each comparison.
All variant QUAL/INFO/FORMAT and all reference-block rows (including END,
DP/MIN_DP/GQ/PL) compare exactly, not just a site subset or INFO normalization.
The independent case changes reference, allele, position, sample and fragment
names, read length/count, gap and which end is first in pair. Rust computations
consume only BAM/reference; expected rows are loaded afterward by the Python
comparison script. These are data-row diagnostics, not complete published
producer gVCFs or a paired Combine/Genotype chain.

Four independent mutations reject with empty diagnostic stdout:

- One reciprocal mate coordinate changed: nonreciprocal paired metadata.
- Mates moved into a 30-base overlap, with consistent reciprocal coordinates and TLEN: overlapping mates unsupported.
- Duplicate flag added to a record: unsupported paired record.
- One mate removed: orphan or ambiguous mates.

The installed formal Caller still rejects both positives before publication.
No file is created. Keeping that boundary is intentional: this round proves
kernel data rows, not formal output provenance, atomic publication or downstream
admission for paired gVCFs. It does not support overlap adjustment, orphaned or
partial pairs, soft clipping, indels, arbitrary multisite or general paired
calling. The next integration boundary is a truthful, narrow paired producer
and installed full-file publication validation, without relabeling it as an
already accepted unpaired source.

The old separated native three-stage regression and its plain equality,
54 CSI queries, 15 negatives and concurrent single winner remain passing.
Strict all-target Clippy passes. Existing recovery materials are untouched.

## Replay

`ROOT` is the existing local recovery workspace. The original artificial input
must satisfy its stored hash; the independent fixture is regenerated from the
seed above. Missing originals fail explicitly. The patch includes no raw BAM,
reference, jar or upstream source copy. Use a new output directory.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" build --offline --locked --example paired_annotation_dev
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_paired_kernel.py \
  --fixture "$ROOT/same-alt-low" \
  --first-case "$ROOT/evidence/public-paired-boundary-v1" \
  --probe target/debug/examples/paired_annotation_dev \
  --binary "$ROOT/install-caller-bundle-v1/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/paired-kernel-replay"
```

[Exact commands, hashes, complete rows and first-difference checks](paired-kernel-results.json).
[Unchanged native-chain regression](paired-kernel-native-regression-results.json).
Everything is local; nothing pushed, uploaded or deployed.
