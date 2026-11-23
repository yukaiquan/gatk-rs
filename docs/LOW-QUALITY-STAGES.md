# Milestone 116: low-quality stage boundaries, admission unchanged

This round delivers diagnostic evidence, not broader low-quality support or a claimed Q10 fix. Production Rust source, quality admission, resources, output protection and CLI/gVCF release gates are unchanged. All inputs are deterministic abstract synthetic reads; no real sample or pathogen reference is used.

## First delivered evidence

[Original stage observations](low-quality-stages.json) separate four boundaries at fixed MAPQ60:

| Stage | Measured boundary |
| --- | --- |
| Ordinary activity evidence | The original argument collection defaults to minimum BQ10. At that setting Q10 is excluded and Q11 contributes. Current Rust orchestration uses minimum 18, excluding Q11/17/18 too; the reusable Rust model matches original depths when given the same threshold. |
| Tail clipping | Original hard clipping at threshold 9 removes five terminal Q9 bases, with start/CIGAR changes. Q10 remains. Internal Q9 is not tail-clipped. |
| Assembly input | With assembly minimum 10, Q9 or N splits usable runs; Q10 does not. Length k-1 is not queued, length k is queued but has no start, length k+1 can start. A k-mer present only at the final possible offset cannot start; a final new k-mer can extend an existing chain. |
| PairHMM capping | After MAPQ capping, Q9/10/11/17 become 6; Q18/19 remain. All tested quality arrays and exact-log likelihoods match the existing Rust component. |

The graph tests use an explicit minimum 10 and start-at-existing-vertex policy; they do not stand in for every assembler setting. The tail test invokes the original method with 9; the original caller path supplies minBaseQualityScore minus one. The default minBaseQualityScore is measured by constructing its original argument collection. `javap` inspection of the pinned caller confirms that activity uses that argument rather than the PairHMM threshold.

Crucially, Q10 is excluded under **both** activity thresholds. The 18-versus-10 discrepancy therefore cannot alone explain the previously observed Q10 failures.

## Complete pipeline experiment

`python scripts/low_quality_pipeline.py` reconstructs temporary diagnostic builds from the milestone-115 source tree. Both deliberately bypass production quality admission only inside isolated source copies. One uses activity threshold 18 and one uses 10. Both log activity, regions, extracted candidate events and ownership failure; they otherwise retain the current candidate pipeline. No diagnostic build is registered or published as a supported caller.

[Full pipeline observations](low-quality-pipeline.json) cover SNP-only and SNP-plus-insertion fixtures, internal/left/right five-base patches, Q9/10/11/17/18/19 and MAPQ60: 36 stock GATK commands, 72 isolated candidate runs, and 36 production refusal checks. Original complete calls provide VCF and assembly regions. This version does not expose an `activity-profile-out` option; original per-locus probabilities are separately evaluated through its CIGAR-aware reference-versus-any model and activity engine with minimum BQ10. That adapter is component evidence, not a hidden CLI export.

The two Q10 witnesses must be interpreted separately:

- SNP-only: activity excludes the low-quality SNP, then Rust's bounded no-active-region/reference-only policy refuses. Original variant-only output can be empty. An empty original VCF is not proof that Rust's stricter reference-output conditions are met.
- SNP plus insertion: the diagnostic Rust candidate can contain the SNP while the active core is driven by the insertion; strict candidate ownership rejects the SNP event. Original emits the insertion. This localizes the observed failure to candidate/event ownership after activity. It does not prove that every original candidate/haplotype was identical or that discarding the event would be a correct general fix.

The threshold-10 counterfactual is retained alongside threshold 18, so the effect of activity configuration is distinguishable from tail processing, quality-aware sequence segmentation, assembly and output policy. Existing Rust assembly consumes attached base sequences without the original quality-aware run extraction. The original queue tests expose that gap independently; it is not automatically the Q10 cause because Q10 remains usable for original assembly.

## Reproduce and review

- `python scripts/low_quality_stages.py` compiles the independent Java adapters and compares original stages with existing Rust activity and PairHMM components.
- `python scripts/low_quality_pipeline.py` runs the fixed-source isolated counterfactuals and ordinary-production refusal checks.
- `python scripts/low_quality_verify.py` checks the evidence, preserved Q10 witnesses and unchanged production source/dependencies.

The adapters call the pinned original JAR, whose hash is checked against the upstream lock. New adapters/scripts are independently authored test code; existing Apache-2.0 source/license notices apply. No external Rust-project code or dependency was added.

A short next investigation can align the activity configuration under unchanged admission, then compare original versus Rust event trimming/ownership on the mixed Q10 witness. Neither step is executed or treated as solved by this diagnostic round. Broader low-quality acceptance and complete original-candidate equivalence remain unverified.
