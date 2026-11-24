# Bounded three-to-five-sample single-ALT retention

Based on private main `dc21541`. The separate `native_cohort_trim_joint_dev` developer entry admits the already validated one-SNP, three/four/five-sample producer profile with exactly two different-ALT heterozygous contributors, but requires exactly one real ALT to survive default confidence30. The earlier full-retention cohort entry continues to reject these inputs. Conversely the new entry refuses full retention, no retained ALT or insufficient site confidence. No fallback, production CLI or arbitrary cohort support is added.

```sh
cargo build --locked --example native_cohort_trim_joint_dev
target/debug/examples/native_cohort_trim_joint_dev joint REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf
# Optional fourth/fifth sources; all earlier native source/schema/resource restrictions apply.
```

The shared cohort workflow runs the already validated real-allele posterior (NON_REF removed before AF), selects retained allele indexes, and applies existing generic allele projection. AC/AF and MLEAC/MLEAF use the selected index and actual called AN, not the first array element or copied GT counts. AD and PL are subset in allele/genotype order; projected PLs are normalized and GQ recomputed. Reference-only samples keep their validated MIN_DP behavior. The sample whose ALT is removed remains a called reference sample, with its original effective DP even when retained AD sums to less than DP. Both contributors' SB, raw MQ and merged RankSum evidence remain available before projection; QD uses the projected variant genotype/depth, and ExcessHet uses projected likelihoods.

For an actual native weak contributor, projection yields `0/0:2,0:4:6:0,6,90`: two ALT-supporting reads no longer appear in retained AD, but DP remains4, GQ is6 rather than the source heterozygous GQ, and PL is newly normalized. Dropping that contributor, replacing DP by AD sum or discarding its strand evidence is incorrect. Entire original final rows test these interactions.

## Untouched native producer evidence

`prepare_cohort_trim.py` independently generates ordinary nonpathogenic synthetic BAM/FASTA and runs pinned unmodified GATK4.7.0.0 HaplotypeCaller, CombineGVCFs and GenotypeGVCFs. Weak contributors have two reference and two alternate reads; alternate BQ20/21 changes the likelihoods naturally. Positive gVCFs are not edited. Strand counts differ between the donors. Additional late-start weak reads reverse the merged ALT order while preserving the retained biological ALT.

| Family | Native merged ALT | Final ALT | Original QUAL | Interpretation |
| --- | --- | --- | --- | --- |
| three_trim_q20 | A,G,NON_REF | A |485.18|trim |
| three_trim_q21 | A,G,NON_REF | A,G |487.18|full-retention counterexample |
| four_trim_q20 | A,G,NON_REF | A |406.02|trim |
| four_trim_q21 | A,G,NON_REF | A |408.02|trim |
| five_trim_q20 | A,G,NON_REF | A |483|trim |
| five_trim_q21 | A,G,NON_REF | A |485|trim |
| four_late_q20 | G,A,NON_REF | A |406.02|retain source index2 |
| five_late_q20 | G,A,NON_REF | A |483|retain source index2 |

These observations are finite acceptance evidence, not hardcoded runtime thresholds tied to a BQ, sample count or locus. The general posterior controls retention. The new entry does not generate full-retention output for the counterexample: the verifier runs the existing full-retention command and separately requires the trim entry to fail without output.

```sh
python3 native-gvcf-oracle/prepare_cohort_trim.py --out tests/work/cohort-trim-all
python3 native-gvcf-oracle/verify_cohort_trim.py --prepared tests/work/cohort-trim-all --out tests/work/cohort-trim-verification
```

For incremental preparation, `--late-only` generates the two index2 families; the verifier's `--extra-prepared` accepts their separate manifest. The checked evidence used the six earlier families plus the two late families without regenerating or editing source gVCFs.

The verifier runs original merge and final genotyping in natural/reversed sample order, compares all intermediate and final data rows, verifies sorted sample headers and cardinalities, and confirms original GenotypeGVCFs accepts the Rust intermediate identically. Rust runs with empty PATH; hashes of reference, BAM and producer inputs remain unchanged. Explicit assertions check the trimmed donor's GT, AD/PL lengths and DP greater than retained AD sum. Header provenance text is not claimed byte-identical. [Complete rows, source hashes and rejection evidence](cohort-trim-verification.json).

## Unsupported scope and output protection

Exactly three/four/five diploid samples, one site, two distinct source ALTs, one retained ALT with one heterozygous contributor and remaining reference genotypes are admitted. Multiple sites, more contributors, indels, homozygous ALT, unsupported evidence, flat/missing/zero coverage, no-call, full retention in this entry and QD>=35 remain unsupported. Strict source schemas/reference caps and final depth1..200 remain. No real biological samples or pathogenic references are used.

Computation and validation precede the existing single-output publisher. Existing destinations and sidecars are never overwritten, and refusal or publication failure leaves no new partial VCF or temporary file. Negative copies for low/high confidence, malformed PL, phase, indels, late corruption and gaps are clearly distinct from untouched positive evidence.

## Sources and licenses

Shared semantics derive from the already attributed pinned GATK4.7.0.0 GenotypeGVCFsEngine, GenotypingEngine, AlleleFrequencyCalculator, AlleleSubsettingUtils and annotation implementations (Apache-2.0), with existing HTSJDK behavior/notices (MIT). The posterior and projection algorithms are reused, not duplicated or replaced by fixture-specific logic. No new dependency, copied upstream implementation or license change is introduced. See [cohort full-retention sources](COHORT-DISTINCT-JOINT.md) and [earlier two-sample trim evidence](TRIM-JOINT.md).

## Recorded acceptance results

All16 native order comparisons pass:14 trimmed final outputs and two full-retention counterexamples handled only by the old entry. Source ALT indices1 and2 both occur.85 refusal/output checks pass.466 all-target Rust tests pass, six existing ignored (includes tests compiled into multiple example targets); Clippy warnings denied, fmt and affected example builds pass. Old full-retention14 comparisons/76 protections and six reference diagnostics/six refusals pass.
