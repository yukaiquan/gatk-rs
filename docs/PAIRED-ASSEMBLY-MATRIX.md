# Paired identity through assembly and likelihood columns

Follow-up: [restricted dangling-tail recovery](DANGLING-TAIL-RECOVERY.md) resolves the four short-tail graph failures documented below. These prior observations remain historical; paired full gVCF calling stays closed.

This increment starts from private main `cbe0a27`. It delivers a diagnostic API and executable using the existing shared activity/assembly/trim/PairHMM implementation. It does **not** deliver paired BAM→gVCF, merged gVCF or final joint VCF. The ordinary entry still rejects pairs, and the pending two-site joint integration is untouched.

## Implementation and bounded contract

`bounded_caller::diagnose_paired_assembly` consumes `PairedEvidence` records without rewriting FLAG or QNAME. Source path/RG/QNAME/segment remains associated with original records through selection, attachment, clipping, sorting and allele-likelihood matrix columns. Diagnostic trace names include RG/QNAME/segment; each matrix column also carries source identity and actual site coverage. Exact-reference evidence remains available for both mates through the previously validated reference component.

The fixed scan/quiet/conservative profile inherits the component's complete, proper, nonoverlapping FR single-M pair bounds, BQ20–40, MAPQ40–60 and resource limits. Exactly one independently assembled SNP is required. No variant position is supplied. Nonspanning prepared columns are labeled rather than silently confused with covered depth; the probe exposes both all-column and covered-column six-PL diagnostics. The current successful fixtures have no noncovering columns after final trimming, so they do not establish general partial-overlap likelihood semantics. Trace/diagnostic stdout is buffered until success; no VCF writer or output path is exposed. Existing caller evidence and default admissions are unchanged.

## Observed comparison, not complete-call equivalence

[Raw results](paired-assembly-results.json) use all eight variant-bearing samples from the four `d590b33` ordinary synthetic families, preserving and checking input hashes. Rust runs with an empty PATH, without runtime Java/Python fallback. Java is only the pinned GATK4.7.0.0 oracle.

* `right-q40` and `adjacent-boundary`, samples Z/M: four successes. Every column maps uniquely to an independently decoded original record; clipped bases/qualities match its slice. All six NON_REF PLs, AD, capped GQ, heterozygous GT and actual covered DP match the original gVCF variant FORMAT. Read attachment/outside lists distinguish reference-only mates from prepared SNP evidence.
* `left-q20` and `left-mixed`, Z/M: four explicit failures before matrix computation. Core463–537 attaches60/52 records but extracts one reference candidate and zero events. The SNP has only10 downstream aligned reference bases. This is the first newly observed computational divergence after admission/identity repair.
* A fresh original HaplotypeCaller run on unchanged `left-q20/Z.bam` reproduces the previous complete gVCF rows and writes `chr1:500 T>A` in `--debug-assembly-variants-out`. Thus the missing Rust event is genuinely assembled by the oracle, not inferred solely from its final call.
* Two separately labeled synthetic controls extend that mate's reference tail by4 or5 bases; FLAG, QNAME and outer pair coordinates/TLEN remain unchanged. +4 still gives one candidate/zero events; +5 restores the SNP and exact six PLs/AD/capped GQ/covered DP against a fresh original run. These are new test inputs, never automatic edits to caller inputs.

This boundary is consistent with the bounded k=15 graph lacking GATK dangling-tail recovery: a full downstream matching k-mer enables reconnection. It is evidence for the next assembly repair, not proof that a general recovery algorithm is implemented. Original upstream `AbstractReadThreadingGraph` dangling-tail/head methods are the next comparison target. No k-mer threshold, window, quality or genotype was hardcoded to make fixtures pass.

Full paired sample gVCF QUAL/INFO, variant-flanking reference blocks, merge and final joint data rows have **not** been generated or compared by Rust in this increment. Do not promote FORMAT agreement to whole-row or end-to-end agreement. Overlap/orphan/malformed pairs remain errors; paired BAI/CSI and broader pairing are not validated by this scan diagnostic.

## Reproduce

```sh
cargo build --locked --examples
./target/debug/examples/paired_assembly_dev reads.bam ref.fa chr1:301-750
upstream/csi-oracle-venv/bin/python scripts/paired_assembly_audit.py \
  --prepared tests/work/paired-single-snp-v1 \
  --cohort tests/work/rust-cohort-v1 --out tests/work/paired-assembly-new
```

Generate the prerequisite ordinary synthetic fixtures using [the previous audit](PAIRED-SINGLE-SNP-BOUNDARY.md). Each output directory must be new. The harness verifies the pinned JAR hash, original BAM/gVCF hashes, matrix identities, new oracle assembly witness and tail controls. It also checks seven malformed pair cases and eight default-entry absent/existing-output failures (15 guards). It preserves existing output bytes and produces no stdout on diagnostic failure.

[Regression evidence](paired-assembly-regression.json): 487 Rust tests passed, six ignored; strict Clippy and fmt passed. Four uniform old joint comparisons and56 quality/publication guards; eight ordinary caller comparisons,24 byte-identical reference outputs,266 NON_REF component comparisons and28 guards; previous paired foundation55 checks/18 guards all pass. No new dependencies or third-party source copying; existing Apache-2.0/NOTICE and component attribution records remain in force. All fixture sequences are abstract synthetic, not real biological samples.
