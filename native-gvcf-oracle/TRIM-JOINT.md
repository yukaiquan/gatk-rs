# Native different-ALT joint calling with one ALT removed

2026-11-24, based on private main9060737. `native_distinct_joint_dev` now accepts the independently verified one-real-ALT-retained branch in addition to the previous full-retention branch. Rust performs native merge, automatic AF-based allele retention, likelihood/depth projection and final annotations; Java remains only the oracle. Existing main CLI and the older native joint command are unchanged.

## First observed boundary, before implementation

The fixed original GATK4.7.0.0 n37/n38 diagnostic was rerun with only its SB values changed to A=12,0,12,0 and B=0,12,12,0. The weak sample's six source likelihoods were the established [n,0,80,90,100,120], remapped into the original merged allele order. These are explicitly edited diagnostic likelihoods, not HaplotypeCaller producer evidence.

| Original result | n37: one ALT retained | n38: both retained |
|---|---:|---:|
| QUAL | 486.52 | 487.52 |
| FS | 41.100 | 41.100 |
| SOR | 6.439 | 6.439 |
| QD | 20.27 | 10.16 |
| ExcessHet | 0.0000 | 1.7609 |

The sample projected to 0/0 **continues contributing its qualifying original SB counts**. Dropping it would change FS/SOR and fail this test. QD instead uses projected genotype eligibility and retained AD: only the remaining variant sample contributes in n37. These rules are separate; there is no single post-projection sample filter shared by all annotations.

## Implemented change and limits

The existing AF core selects retained indices; no threshold, coordinate, n37/n38 value or expected annotation is hardcoded. A single retained ALT produces two AD and three normalized PL values. GT/GQ, hard AC/AF, model MLEAC/MLEAF, ExcessHet and QD are calculated in that retained allele space. The source DP is preserved even when retained AD sums to less than DP. MQ and RankSum use the already validated merged annotations. FS/SOR continue pooling all qualifying original SB contributors before genotype projection.

The narrow trimmed branch permits exactly one reference/ALT heterozygote and one reference homozygote. Other projected genotype shapes, no retained confident ALT, high QD>=35, ties, unsupported source annotations, additional samples/sites, indels, missing evidence and existing resource violations still refuse. The original full-retention guards remain. All calculation completes before no-clobber publication, so unsupported inputs cannot publish partial VCFs. This is a synthetic-data development entry, not general GenotypeGVCFs support.

## Unmodified producer evidence, separate from diagnostics

[prepare_trim_native.py](prepare_trim_native.py) reuses the strong sample A's untouched original producer gVCF and generates sample B from four ordinary synthetic BAM reads: two reference reverse-strand and two alternate forward-strand reads. It invokes original HaplotypeCaller with default gVCF behavior; neither resulting gVCF is edited. The initial Q24/Q25 exploration retained both ALTs, so the final reproducible boundary uses Q20/Q21, not an assumption about their likelihoods.

- Q20 produces B PL=37,0,78,43,84,127 and AD=2,2,0. Original joint calling removes B's ALT, producing B GT0/0, AD2,0, DP4, GQ6 and PL0,6,90. Final QUAL486.52, FS8.916, SOR1.649 and QD20.27.
- Q21 produces B PL=39,0,78,45,84,129 and retains both ALTs. Final QUAL488.52, FS8.916, SOR1.649 and QD17.45.

Both original unmodified input pairs pass the strict existing Rust merge schema. Both input orders match **every intermediate and final data row**, not only predicted fields. This supplies a true native-input trimming result in addition to the edited n37/n38 diagnostics. Reference-block boundaries and sample order are included in the comparison.

## Verification

[verify_trim_joint.py](verify_trim_joint.py) and [evidence](trim-joint-verification.json) contain14 complete original/Rust merge-and-final comparisons:

- Two untouched producer pairs, AB and BA.
- Four diagnostic pairs: weak sample A or B at n37/n38, each AB and BA, with the asymmetric SB anti-regression above. Thus either original real ALT can be removed.
- One separately modified identical-block-partition diagnostic, AB and BA, exercising the queue-driven ALT permutation before trimming.

Rust runs with an empty PATH; no Java/Python dependency in the actual command. Source hashes are checked, final VCFs are independently parsed with pysam for allele-dependent AD/PL cardinalities, and attempts to overwrite successful outputs leave bytes unchanged. The original full-retention verifier remains active with12 complete comparisons, low-confidence/high-QD refusals and output/suffix/sidecar protection; the former trim-refusal is replaced by this complete compatibility suite.

Cargo306 tests pass, six existing ignored; fmt and all-target Clippy with warnings denied pass. Existing multi-SNP, same-ALT dual-contributor and single-contributor native workflows are also rerun, with their full-row and refusal/no-output checks. The new comparison count is separate from Cargo unit-test totals.

## Reproduce

The generator uses the already frozen `tests/work/distinct-alt/distinct_alt` producer fixture from [DISTINCT-ALT.md](DISTINCT-ALT.md). Inputs are ordinary nonpathogenic synthetic sequences, without real samples.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_trim_native.py --out tests/work/trim-native-new
python3 native-gvcf-oracle/verify_trim_joint.py --prepared tests/work/trim-native-new --out tests/work/trim-new
python3 native-gvcf-oracle/verify_distinct_joint.py --out tests/work/trim-full-regression-new
target/debug/examples/native_distinct_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
```

The pinned GATK4.7.0.0 JAR SHA256 is882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. No JAR/BAM/generated producer files are committed; compact evidence contains hashes and observed rows. Provenance and Apache-2.0/MIT notices from [DISTINCT-JOINT.md](DISTINCT-JOINT.md), [RETAINED-CALL.md](RETAINED-CALL.md) and the earlier annotation documents remain applicable. New orchestration and synthetic fixtures are independently authored, with no new dependency or copied upstream implementation.
