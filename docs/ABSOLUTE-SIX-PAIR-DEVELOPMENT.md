# Bounded six-ploid SNP/reference pair

The new developer-only pure-reference producer computes six-ploid reference
confidence from actual exact-reference BAM reads. It shares the established
per-ploidy likelihood formulas, but obtains reference-only coverage/informativeness
from `reference_sites`, not from a fabricated SNP event. Its gVCF source is
`gatk-rust-absolute-six-reference-development-v1`.

The pair replay/finalization now distinguishes only three explicitly admitted
ploidy pairs: 2/2, 6/2, and 6/6 (SNP contributor first, reference contributor
second). Existing wrappers retain their original choices. The new wrappers do
not enlarge the public CLI or the tested single-contig, single-balanced-SNP,
small-window/read/file budgets. The reference sample must have coverage at the
SNP. No arbitrary cohort or general six-ploid workflow is claimed.

Build with `cargo build --offline --locked --examples`. New example commands:

```sh
check_absolute_six_reference_dev "$REF" "$REFERENCE_BAM" "$REGION" "$NEW_REFERENCE_GVCF"
check_absolute_six_pair_merge_dev "$REF" "$CONTIG" "$START" "$END" \
  snp "$SNP_BAM" "$SNP_GVCF" reference "$REFERENCE_BAM" "$REFERENCE_GVCF" "$NEW_MERGE"
check_absolute_six_pair_genotype_dev --csi "$REF" "$CONTIG" "$START" "$END" "$MERGE_GZ" \
  snp "$SNP_BAM" "$SNP_GVCF" reference "$REFERENCE_BAM" "$REFERENCE_GVCF" "$NEW_FINAL"
```

Use the built examples by absolute path; Rust runs with empty PATH in the audit.
Each command uses one full streaming FASTA/FAI/dictionary/M5 audit. The small
reference working array remains bounded; BAM/CSI and gVCF snapshots and final
stability checks remain. Input-bound replay validates actual saved products, and
finalization parses the independently reopened merge, never frozen oracle values.
All native outputs here are plain text with existing atomic no-clobber publication.
BGZF/CSI generation and queries in the audit are external HTSlib operations.

## Reproduction with the existing artificial fixtures

`check_high_six_pair_merge.py` takes the same arguments as
`check_high_six_reference_merge.py`, with `--reference-product` pointing to the
new six-ploid reference gVCF. It runs pinned Broad 4.7.0.0 Caller at ploidy 6 for
both raw artificial BAMs and Combine in both orders. Rust SNP gVCF is the prior
hash-locked actual Caller product and is recomputed during replay; it is not a
Broad-derived input. The new reference Caller is independently compared to the
fresh Broad reference output.

Then run `check_high_six_final.py` with the new merge result directory, new
reference product and `--reference-ploidy 6`, and `--binary` pointing to
`check_absolute_six_pair_genotype_dev`. This test option labels the audit scope;
it does not alter any Rust computation. Broad Genotype runs on its own saved
merged files. Compare every final field; INFO key ordering is reported separately.

The tested absolute region is artificialHigh:536871812-536872312, SNP 536872081.
Two input orders, SNP/reference block PL widths, request-edge and empty CSI
queries, changed END/source/PL, damaged or unrelated CSI, missing BGZF EOF,
wrong coordinates and existing-output failures are covered by these drivers.
Standard external CSI association is a limited layout check, not content identity.
No source label substitutes for input-bound replay. Old 6/2, 2/2 and low-coordinate
SNP/deletion regressions remain separate checks. This stage does not admit new
indels, multiple sites, unbalanced dosage, extra samples, or real species data.
