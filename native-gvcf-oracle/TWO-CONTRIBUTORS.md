# Two native SNP contributors — 2026-11-24

The native developer merge/joint entries now admit two heterozygous diploid samples contributing the same real ALT at the same single SNP. The older one-SNP-plus-reference-block profile remains supported. Distinct real ALTs, different SNP sites, phased genotypes, additional variants, indels and arbitrary producer schemas remain unsupported. This is not a general cohort caller or main CLI release.

## Implementation

Both producer genotype vectors and four SB counts are retained in their own sample columns. A SNP shared by both samples has GT:AD:DP:GQ:PL:SB (no invented MIN_DP field). Raw mapping-quality sum and count are added; DP is summed. Non-reducible numeric INFO uses the pinned upper median: two values select the larger, **not their arithmetic mean**. Numeric validation precedes merging; formatting occurs after aggregation, avoiding premature rounding. Missing/dot optional RankSum retains the measured parser behavior.

Joint annotations pool SB only after requiring each contributor's total>2; the existing pooled total<=200 restriction remains. Existing AF inference, projection, QD, MQ and PL-derived ExcessHet are reused. Each sample still has positive DP<=200, unique heterozygous input likelihood winner, consistent AD/SB, and the existing schema/budget checks. Aggregate raw MQ count<=200 and raw sum<=1,000,000 remain; raw QD>=35 still refuses. Output validation and staged no-clobber publication are unchanged.

## End-to-end evidence

[Generation script](prepare_two_contributors.py) creates independent sample A and B BAMs from ordinary deterministic synthetic sequence, then runs pinned HaplotypeCaller4.7.0.0 separately. Neither native gVCF is edited. [Verifier](verify_two_contributors.py) checks input hashes, all intermediate and final data rows, both Rust input orders, original reverse-order merging, original GenotypeGVCFs on Rust merge output, and independent VCF parsing. Rust runs with empty PATH; Java is the producer/oracle only.

Three pairs passed byte-exact data-row comparison (headers/provenance intentionally differ):

* Both forward: QUAL920.50, ExcessHet1.7609, FS0.000, SOR0.693.
* Opposed strand mixtures: A SB9,3,2,10 and B SB3,9,10,2 pool to symmetric evidence. Final FS0.000/SOR0.693; selecting either sample would be wrong.
* Unequal base quality: B alternate-read BQ30 versus reference-read BQ40 produces negative BaseQRankSum, while A contributes zero. Original merged/final BaseQRankSum is0.00. The first implementation averaged them and failed; pinned upper-median selection corrected this measured difference. Pooled FS39.549, SOR2.878 and QUAL800.50 also match.

Five separate malformed/out-of-profile copied-input cases (different ALT/site, phasing, missing SB, unknown annotation) refuse both entries with no output. Six attempted overwrites preserve existing output and directory contents. Native evidence is [recorded here](two-contributors-verification.json).

## Component boundary, not native-input evidence

The independent original ExcessHet annotator receives two hard heterozygous genotypes with A PL80,0,80. B PL3,0,3 yields0.0000, while B PL4,0,4 yields1.7609. Rust matches both because it uses likelihood-derived counts rather than hard-GT counting. These two deliberately constructed PL cases are **component tests**, not claims about newly generated HaplotypeCaller files. The full component run matches4,311 formatting cases and9,411 ExcessHet cases; [evidence](two-contributors-components.json).

Old-path regression: five native single-contributor pairs, 23 refusal cases, 2,205 FS/SOR component tables; fourteen RankSum command cases and five malformed-annotation refusals; native merger publication/input guards. Cargo all-target tests pass295, with six existing ignored. Clippy and fmt pass. Historical evidence files retain their original support claims.

## Reproduce

Use fresh directories; pinned JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_two_contributors.py --out tests/work/two-native-new
python3 native-gvcf-oracle/verify_two_contributors.py --prepared tests/work/two-native-new --out tests/work/two-native-check
python3 native-gvcf-oracle/verify_info_components.py --out tests/work/two-component-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --check
```

## Sources and license

New glue and synthetic harnesses are independently authored. Existing GATK Apache-2.0 and HTSJDK MIT notices remain; no new dependency or upstream implementation is redistributed. Pinned GATK commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8: [merger](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java), [Utils.getMedianValue](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/Utils.java); existing [strand](JOINT.md), [depth](DEPTH-ANNOTATIONS.md) and [ExcessHet](FINAL-INFO.md) source references apply.
