# Restricted absolute two-SNP pair: persisted merge and finalization

This extends the separate development examples from edd8ed5f, not the default
HaplotypeCaller/CombineGVCFs/GenotypeGVCFs CLI. The only newly verified model is
one balanced six-ploid sample with two independent SNPs, plus one covered
six-ploid reference sample, in one bounded continuous absolute-coordinate window.
The caller rejects shared-read SNPs, nonunique assembly contexts, indels and
unsupported geometry. No coordinate shifting, per-site process concatenation,
or oracle-derived Rust values are used.

## Reproduce

With the locked artificial fixture and Rust Caller products from
[the Caller proof](HIGH-UNIQUE-TWO-SNP-CALLER.md):

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/check_unique_two_downstream.py \
  --fixture "$ORACLE_DIR" --caller "$RUST_CALLER_DIR" \
  --jar "$GATK_JAR" --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

The fixture manifests and pinned Broad 4.7.0.0 JAR are checked. Broad Caller
products originate from the previous locked raw-BAM run; this script newly runs
Broad Combine and Genotype in both input orders. It does not rerun Java Caller.
Rust never receives those Broad products as input. Each Rust command runs with
empty PATH and asserts exactly one full streaming reference audit.

Direct example commands (new output targets required):

```sh
PATH='' target/debug/examples/check_absolute_two_snp_merge_dev \
  "$REF" artificialHigh 536871312 536872312 \
  snp "$SNP_BAM" "$SNP_GVCF" reference "$REF_BAM" "$REF_GVCF" "$NEW_MERGE"
PATH='' target/debug/examples/check_absolute_two_snp_genotype_dev \
  "$REF" artificialHigh 536871312 536872312 "$NEW_MERGE" \
  snp "$SNP_BAM" "$SNP_GVCF" reference "$REF_BAM" "$REF_GVCF" "$NEW_FINAL"
```

The finalizer also accepts explicit `--csi` with a `.g.vcf.gz` merged input and
its CSI. Outputs are plain VCF/gVCF; the test uses HTSlib to compress/index and
query them. No native CSI output publisher was added. CSI association verifies
layout, not cryptographic file identity; same-layout replacements are not
claimed detectable by an external CSI alone.

## Contracts and evidence

Both original BAM/CSI pairs and actual saved Caller texts are snapshotted and
replayed against the same audited reference Session. Only exact products pass;
the merger consumes those saved bytes. Each event requires a covered reference
contributor, six-ploid FORMAT cardinality and actual REF/ALT validation. Existing
single-event profiles retain their old bounds. The finalizer independently
reopens the persisted merge, checks full BGZF EOF/CRC and CSI when requested,
checks it against input-bound replay, then parses that file to calculate both
sites through the existing AF/call/annotation kernels. It does not use replay
objects as final genotype evidence. This is consistency replay, not authenticated
producer attribution.

Two orders produce 41 exact merged data rows and two final records with all
fields equal to Broad (INFO key ordering differs). At both sites AC=MLEAC=3,
AN=12, AF=MLEAF=0.250 and QUAL=570.41. Variant GT is 0/0/0/1/1/1, GQ8;
reference GT is six zeroes, GQ24; each final PL has seven entries. Full comparisons
include every sample AD/DP/PL and all INFO, not only these summary values.
Each order queries 11 coordinates in both merged and final outputs: endpoints,
both SNPs and adjacent bases, the intervening reference block, and outside the
request. A reference block in the gap is valid for this continuous request;
final VCF has no gap record.

Negative checks retain existing targets and reject late changed PL, missing
BGZF EOF and mismatched CSI without publishing final output. Old low-coordinate
SNP/deletion and high-coordinate single-SNP checks remain separate regressions.
See the accompanying JSON for actual completed results. This does not establish
nearby/shared-read events, two variant contributors, general cohorts, default CLI
admission, arbitrary six-ploid workflows or real oat production compatibility.
