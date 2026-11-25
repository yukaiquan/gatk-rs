# Three-stage native gVCF acceptance and a bounded merge fix

Update: the independent file-mode DP=0 joint gap recorded below is now addressed in the [zero-depth milestone](JOINT-ZERO-DEPTH.md). The earlier report and its unexecuted supplemental test remain historical evidence, not rerun claims.

This increment prioritizes HaplotypeCaller / CombineGVCFs / GenotypeGVCFs, but does not register those public CLI names. It changes only an existing, independent original-gVCF merge profile. No paired BAM write, blocked multi-site BAM integration, input rewriting, Java/Python runtime fallback or other repository is involved. No license or attribution change: the existing project and upstream provenance still apply.

## First reproducible defect and repair

An untouched GATK 4.7.0.0 reference producer can emit a terminal positive-depth block with GQ=0 and PL=0,0,0 while median DP differs from MIN_DP. The synthetic gap case produced chr1:552–560 with DP=6, MIN_DP=2; a doubled-depth case independently produced different depth evidence. The prior native merger rejected the first case as `unverified positive-minimum evidence` even though it could already merge zero-depth blocks. [Before evidence](core-gvcf-before.json).

The existing two-sample, SNP-shaped original-producer profile now allows such a block only in a reference-only track, as the last record, length 1–10, DP <=200, with 0 < MIN_DP <= DP, GQ=0 and all three PLs zero. Median and minimum depth stay distinct through cuts. Existing original schema, contiguous equal intervals and other record checks still apply. A concrete SNP covered by that flat block explicitly rejects; interior/long/ill-formed blocks remain unsupported. The separate Rust-producer profile is unchanged and still has its own stricter DP=MIN_DP contract. No multi-sample or indel admission is expanded.

## Actual three-stage results

Fresh unmodified original files were generated from deterministic abstract synthetic BAM/FASTA, with the pinned JAR hash checked. Four two-sample cases cover ordinary covered reference, empty/zero-depth reference, and two depths with an internal coverage gap. Rust commands run with empty PATH. Every row and INFO/FORMAT field is compared, not only GT or selected annotations; hashes preserve file identity. Original files remain unchanged.

| Stage | Observed result | Still not supported |
|---|---|---|
| Per-sample gVCF | Existing isolated-SNP and reference-only components match all 195 data rows across 8 file comparisons (the same A baseline is intentionally repeated). | Not a general HaplotypeCaller; unrestricted assembly, short/complex reads, indel calling, polyploidy, arbitrary pairing, multiple sites and genome-scale inputs are not established by this acceptance. |
| CombineGVCFs-like file mode | All 8 sample-order runs match the original complete merged data: 366 rows. The 4 gap-case runs were blocked before the fix. The original GenotypeGVCFs reads every Rust merged file and reproduces all 8 original final data rows. | Outside the explicit two-sample SNP reference-tail contract, old limits remain. No public CombineGVCFs dispatch. |
| Rust joint file mode | Both orders of the covered-reference baseline match the complete final VCF row. | The other 6 calls still reject `native joint requires DP 1..200` at the SNP, although original GenotypeGVCFs emits a row. Do not collapse DP0, missing or positive-depth flat evidence to bypass this boundary. No public GenotypeGVCFs dispatch. |

[Full acceptance](core-gvcf-acceptance.json) includes source rows, whole merged/final rows, input/output hashes, first differences, commands, header-difference summaries and 40 actual-entry guards. All files remain available in the generated output directories; repeated differing header lines are summarized by count/hash in the report. **Headers are not byte-identical**: Rust uses truthful producer metadata rather than claiming to be GATK. Data-row equality is not whole-file byte equality.

The gap/zero-depth final outputs are independently compared by running original GenotypeGVCFs on Rust merge output; that is an interoperability test, not a claim that Rust performed the unsupported joint step. The Rust joint invocation separately starts from untouched per-sample original gVCFs, without consuming original merged records. There is no new general `GenotypeGVCFs -V combined.g.vcf` CLI.

## Regression, protections and remaining approval boundary

- 24 existing independent file-mode comparisons (SNP, simple insertion/deletion, deletion-over-SNP; both sample orders) match hash-verified stored original complete rows, with 24 no-overwrite checks. These historical original commands were not rerun in this regression. [Report](core-gvcf-regression.json).
- The original native merge suite was rerun: 40 complete intermediate records, original downstream final VCF, GQ writer-cap probe, 12 malformed-input refusals and 10 publication protections. That older suite permits numeric INFO spelling differences; the new four-case acceptance requires exact rows. [Report](core-gvcf-original-merge.json).
- All-target Rust tests: 515 passed, 6 ignored; Clippy with warnings denied and formatting passed. The added block-boundary unit test is compiled in multiple example targets, so the increased test count is not that many distinct features. It checks unchanged original/Rust profiles, depth preservation, length 10/11, DP201, MIN_DP>DP and nonflat/GQ-inconsistent refusals.
- New command guards cover existing destinations, late malformed last-source records, positive-flat malformed depth/likelihoods and interior rather than terminal blocks; normal failures leave no new output and preserve old files.

A supplemental **natural SNP-inside-flat-tail oracle test was rejected by automatic approval review before execution**. Its command would regenerate an original HaplotypeCaller gVCF and run the three original commands; review classified it as touching the pending caller scope. The planned script was not created or executed, and no alternate route was attempted. The code retains an explicit overlap rejection, but a natural end-to-end witness for that rejection is **not part of this acceptance**. Further work on that requested test requires approval; this report does not count it as passing. Existing paired-write and multi-site BAM integration restrictions remain in force.

The next independent joint-model gap is concrete: zero-depth evidence at the variant is accepted by the merger but refused before Rust posterior/projection processing. Missing evidence must remain distinct. That gap is reported, not silently fixed or marked complete in this increment.

## Reproduce the completed acceptance (within granted scope)

```sh
./scripts/cargo-local build --locked --example native_combine_gvcfs_dev \
  --example native_joint_profiles_dev --example isolated_snp_gvcf_dev \
  --example reference_only_bam_dev
# Fresh original synthetic baseline; Java is the independent oracle only.
python3 native-gvcf-oracle/run.py --out tests/work/core-original-new
upstream/csi-oracle-venv/bin/python scripts/core_gvcf_acceptance.py \
  --fixture tests/work/core-original-new --out tests/work/core-acceptance-new
# Independent Rust file-mode use of accepted original gVCFs:
./target/debug/examples/native_combine_gvcfs_dev ref.fa A.g.vcf B.g.vcf new.g.vcf
./target/debug/examples/native_joint_profiles_dev snp ref.fa A.g.vcf B.g.vcf new.vcf
```

These are bounded developer commands. A merged file succeeding does not establish that the Rust joint command accepts the same evidence. The blocked supplemental test is not included in these scripts.
