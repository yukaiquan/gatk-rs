# Independent native dosage-trio finalization

Base `32947e3cddc09512036395581330d936a2dae4ec`. Isolated development entry;
public CLI and existing scientific calculations are unchanged. Scope is the
same fully artificial nonpathogenic high-coordinate continuous two-SNP interval,
with six-ploid 3/6 and 2/6 contributors plus a covered six-ploid reference.

## Real data flow

`genotype_dosage_csi` opens the persisted Rust merged BGZF and CSI, validates the
complete compressed stream and finite index layout, and keeps immutable bytes.
Using one audited reference Session, it independently replays the three Caller
products against their original BAM/CSI, recomputes the validated merge and
requires exact agreement with the persisted text. Final inference parses the
original persisted text, not the replay string or any Broad file. All source
snapshots and reference identity are rechecked before publication.

The existing shared AF, automatic allele selection, per-sample PL projection,
GT assignment, allele counts and annotations are reused without formula,
threshold or constant changes. This entry has its own truthful source marker;
old empty-trio APIs reject the dosage cohort before file access and conversely.
The native publisher produces `final.vcf.gz` and CSI in a new directory using
Linux exclusive atomic rename. It promises atomic visibility, not crash durability.

## Actual comparison

For TWO/REF/DOSE2, DOSE2/TWO/REF and REF/DOSE2/TWO, independent Broad 4.7.0.0
GenotypeGVCFs reads the prior independent Broad Caller/Combine outputs. Rust
reads only its own native products. All fields of both final records match;
only INFO key order is normalized for comparison. There is no tolerance-based
acceptance of rounded field differences.

At both absolute positions 536871612 and 536872081:

| Sample | GT | AD | DP | GQ | Projected PL |
|---|---|---|---|---|---|
| DOSE2 | 0/0/0/0/1/1 | 20,10 | 30 | 7 | 365,11,0,7,30,81,812 |
| REF | 0/0/0/0/0/0 | 30,0 | 30 | 24 | 0,24,53,90,143,233,1343 |
| TWO | 0/0/0/1/1/1 | 15,15 | 30 | 8 | 581,38,8,0,8,38,581 |

AC=5, AN=18, AF=0.278, MLEAC=5, MLEAF=0.278, QUAL=938.27,
DP=90, QD=15.64, MQ=60.00, FS=0.000, SOR=0.721. All RankSum fields
also match. These are reported observations, not inputs to Rust computation.
The covered reference neither overwrites another sample nor supplies ALT copies.

## Reproduce

```sh
cargo build --offline --locked --examples --bin gatkrs
PATH='' target/debug/examples/check_absolute_dosage_trio_genotype_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" --csi \
  "$REF_FASTA" artificialHigh 536871312 536872312 "$MERGED_NATIVE/sample.g.vcf.gz" \
  snps "$TWO_BAM" "$TWO_NATIVE/sample.g.vcf.gz" \
  covered "$REF_BAM" "$REF_NATIVE/sample.g.vcf.gz" \
  dosage "$DOSE2_BAM" "$DOSE2_NATIVE/sample.g.vcf.gz" "$NEW_DIRECTORY"
python scripts/high_coordinate_mixed/check_dosage_trio_final.py \
  --merge-evidence "$DOSAGE_TRIO_MERGE_ACCEPTANCE" \
  --jar "$PINNED_GATK_JAR" --wrong-reference "$OLD_SMALL_ARTIFICIAL_REF" \
  --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib absolute_empty_trio
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

The merge-evidence directory comes from `check_dosage_trio_merge.py` and contains
real commands and hash-locked native products. It must remain at its recorded
location, or be regenerated with explicit current paths; do not edit receipts.
The final acceptance generates a new Broad final for each order. The Rust
commands run with empty PATH; HTSlib only reads final files and queries both
anchors, their neighbors, outside boundaries, the full window and the empty gap.
Native EOF, no-clobber and no staging remnants are checked. Damaged CRC, missing
EOF, wrong CSI, wrong persisted receipt/window/reference, duplicate roles and index failure
must fail without publishing a target.

Existing low-coordinate mixed-ploidy SNP/negative tests, old native empty-trio
final byte identity, AF tests and publisher fault tests remain covered. Results
and artifact hashes are in `high-dosage-trio-final-results.json`. No raw fixture
bytes or private absolute paths are included in the recovery patch.

## Remaining limits

This closes this particular native Caller -> merge -> final synthetic chain,
not general six-ploid cohorts, calling on real samples, additional dosages, linked SNPs,
indels or arbitrary windows. Full sequential CSI layout association is not
random-access genotyping or proof that an external same-layout CSI belongs to
specific contents. Independent input-bound replay checks the Caller and merged
content separately. No public command, remote branch or deployment is changed.
