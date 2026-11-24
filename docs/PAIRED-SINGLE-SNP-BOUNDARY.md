# Proper nonoverlapping paired reads: first single-SNP blocker

Follow-up: [the paired evidence component](PAIRED-EVIDENCE.md) now resolves identity, coverage views and exact-reference block projection independently. The variant caller integration described below remains pending.

Based on private main `3fc2f67`. This milestone supplies executable ordinary synthetic paired-BAM original baselines and exact fail-closed observations. **Paired BAM to Rust gVCF/joint VCF remains unsupported.** No runtime source, FLAG, quality, mate field, caller admission or two-site joint integration was changed. The existing [single-end Q20–40 workflow](SINGLE-SNP-QUALITY-RANGE.md) remains available.

## Actual input and original results

[Complete original rows, hashes and Rust refusals](paired-single-snp-results.json) pin GATK4.7.0.0 and preserve each sample's unchanged original gVCF. Four three-sample families are independently synthesized from the existing artificial reference. Z has30 fragments/60 records (12 ALT fragments), M26/52 (16 ALT fragments), and H3/6 (reference only). QNAME is shared by both real mates. Physical orientation is FR; first/second identities alternate by fragment, exercising FLAGS99/147 and163/83. Reciprocal RNEXT/PNEXT, signed TLEN, MC, NM, read group, sort order, exact reference matches apart from the intended SNP and absence of mate overlap are checked by fixture construction. Input BAMs are passed directly to both original and Rust commands; there is no unpaired derivative or renamed record workaround.

| Family | Mate alignments, zero-based half-open | BQ | SNP-bearing mate |
| --- | --- | --- | --- |
| left-q20 | [360,510), [550,700) |20 | left |
| right-q40 | [310,460), [480,630) |40 | right |
| left-mixed | [360,510), [550,700) |20–40 cyclic | left |
| adjacent-boundary | [300,520), [520,750) |20–40 cyclic | left |

Every original command requests chr1:301-750. The last case touches both request endpoints and has adjacent, nonoverlapping mates. Each layout covers the SNP once per fragment. This does not test every orientation, insert length, read shape or partial-mate query.

Fresh original HaplotypeCaller produces12 gVCFs/69 complete data rows. Both file orders run through original CombineGVCFs and GenotypeGVCFs: eight merges/50 rows and eight final SNP rows are preserved, and forward/reverse orders agree. Z site DP=30, AD=18,12,0; M DP=26, AD=10,16,0. Those are covering-read counts, not total BAM record counts. In left-mate cases Z SB=18,0,12,0; with right-mate evidence it becomes0,18,0,12. The corresponding M values are10,0,16,0 and0,10,0,16. These assertions are in the harness. Since exactly one mate overlaps each site, these observations alone cannot establish general overlapping-fragment likelihood/counting semantics.

## First Rust divergence and concrete remaining work

The actual single-SNP command rejects paired evidence before producing gVCF, at `bounded_caller`'s primary FLAG gate. The reference helper rejects paired flags as well. Therefore no Rust paired gVCF exists to merge: this milestone **does not claim Rust/original merge or final-field equivalence**. Complete original downstream rows are acceptance targets for future implementation, not a fabricated Rust result.

Source inspection shows additional independent blockers behind that first gate:

1. `bounded_caller` requires unique bare read names; valid mates intentionally share QNAME. `AlleleEvidence.read_names` and the annotation metadata map also use only that name. Simply admitting paired flags would collide or identify the wrong record.
2. The single-SNP adapter requires its allele-evidence count to equal all input records and subsequently requires each selected read to span the SNP. These fixtures contain valid mates that do not cover the SNP. Dropping those mates globally would damage reference blocks and cannot substitute for per-stage evidence selection.
3. The joint-reference helper requires forward unpaired records and unique names. Valid reverse mates must remain real records, with correct reference confidence coverage, rather than transformed to forward single-end input.
4. The existing explicit overlap-quality utility does not discover BAM mates or establish fragment likelihood/annotation semantics. Its no-overlap case is not proof that the paired caller path is implemented.

The smallest safe next implementation requires a shared record identity retaining read-group/QNAME/first-or-second provenance; consistent matrix-to-record mapping; explicit complete-pair validation; and original-verified site/read/fragment statistics and reference-block attachment. Pair likelihood grouping needs its own evidence. These changes were not approximated by rewriting FLAGs, QNAMEs, omitting mates or weakening all-record checks. The two-site integration approval remains unrelated and untouched.

## Failure protection and old entry regression

All12 paired producer calls and eight direct calls (new/existing destinations) reject without changed files. Seven additional shape cases—overlapping mates, orphan, wrong PNEXT, inconsistent TLEN, both records marked first, missing proper-pair flag, and a mate crossing the request endpoint—are tested with absent/existing outputs, adding14 refusals. All paired direct cases currently stop at the same initial FLAG gate. **This is34 fail-closed observations, not semantic validation of malformed pairs or original equivalence for the negative shapes.** Original negative-shape commands were not run; no claim about their original handling is made. Snapshots confirm no partial output, temporary debris or overwritten old content.

[Existing-entry regression](paired-single-snp-regressions.json): four original-matching uniform Q30/Q40 five-sample runs and three Q20/mixed-range three-sample runs pass.56 existing quality/annotation/output guards pass. Rust runtime PATH is empty. Full algorithm tests were not repeated because no Rust runtime or dependency changed; the prior487-test result is historical, not a new run claimed here.

## Reproduce

Prepare the ordinary deterministic reference as described in [RUST-COHORT.md](RUST-COHORT.md), build the existing examples, and provide pysam and pinned original GATK:

```sh
python3 scripts/paired_single_snp_audit.py \
  --prepared tests/work/rust-cohort-v1 \
  --out tests/work/paired-single-snp-new
```

Use a new directory. The script creates authentic paired BAMs and indexes, validates reciprocal pairing, runs untouched original producer/merge/joint commands, asserts site DP/AD and order invariance, and records current Rust refusals. It intentionally fails if future Rust behavior starts accepting these inputs: acceptance then requires a replacement full-row paired comparison, not deleting the assertion. Java/Python remain oracle/orchestration tools only.

All fixtures and audit code are independently authored ordinary nonpathogenic synthetic data. Existing Apache2.0/source/third-party notices remain; no dependency or upstream dataset/source was added. Only gatk-rs changed. This delivers a reproducible structural blocker and downstream baseline, not a newly usable paired calling feature.
