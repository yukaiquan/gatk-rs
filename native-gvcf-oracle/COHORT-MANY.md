# Bounded three-to-five-sample, three-SNP native workflow

Based on private main `24214d9`. The separate `native_cohort_many_dev` example reuses the existing merge, AF/MLE, projection and annotation implementations. It admits exactly three separated biallelic SNP positions, three/four/five diploid samples, and one or two same-ALT heterozygous contributors **per site**. A sample need not be reference-only across the entire file. The earlier single-site cohort entries and four two-sample profiles keep their limits.

```sh
cargo build --locked --example native_cohort_many_dev
target/debug/examples/native_cohort_many_dev joint REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf
# Optional fourth/fifth inputs; `merge` emits the intermediate records instead.
```

Sites must be at least250 bases apart. The existing strict native GATK4.7.0.0 schema, common contiguous producer interval,4096-base reference/1MiB-per-file caps and final per-sample depth1..200 remain. More than two contributors at one site, different ALT, indels, other site/sample counts, unsupported native genotypes/evidence, low-confidence sites and QD>=35 refuse. This is a deliberately bounded development example, not the production CLI or arbitrary multisample GenotypeGVCFs.

The command has no Java/Python runtime dependency. It validates and merges all input tracks, applies the existing count-specific joint interface independently to each complete canonical variant row, and assembles the complete output before calling the existing non-overwriting publisher once. It does not admit high QD or introduce/reset a Gaussian stream. One low-confidence or unsupported later site fails the entire request; it is not silently omitted. Output is a new ordinary `.vcf`, with existing destinations and conflicting index sidecars protected. Merge mode emits intermediate gVCF records despite the `.vcf` output suffix, as in the prior developer examples.

## Reproducible native evidence

`prepare_cohort_many.py` creates ordinary nonpathogenic synthetic BAM/FASTA inputs and runs pinned GATK4.7.0.0 HaplotypeCaller directly. Its gVCF outputs are never edited for positive comparisons. The pinned JAR SHA256 is882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Source/sample read spans and24/20/14/10/6 depths differ, creating distinct reference-block boundaries. Three sites at451,701,951 rotate contributors:

| Samples | Site451 | Site701 | Site951 |
| --- | --- | --- | --- |
| A–C | A,B | B,C | A |
| A–D | A | B,D | C |
| A–E | E | A,D | B,C |

Every sample contributes somewhere in each family. This distinguishes a correct per-site constraint from the obsolete global requirement for an entirely reference-only track. It also changes per-site AC/AF, MLE, depth, QD and genotype columns; checking only the first or last site is insufficient.

```sh
python3 native-gvcf-oracle/prepare_cohort_many.py --out tests/work/cohort-many-native
python3 native-gvcf-oracle/verify_cohort_many.py --prepared tests/work/cohort-many-native --out tests/work/cohort-many-verification
```

All six native comparisons pass:155,183 and204 intermediate records respectively, plus three complete final records in each order. All65 refusal/output checks pass. The verifier runs fresh original CombineGVCFs and GenotypeGVCFs for natural/reversed input orders for each sample count, compares every intermediate and final data row exactly, checks sorted sample headers, and runs original GenotypeGVCFs on the Rust intermediate. Rust executes with empty PATH. Pysam independently validates all three final records, AN and AD/PL cardinality. An independent expected-contributor check verifies every sample's GT at each site. Producer/reference/BAM hashes are checked before and after. These are two selected orders, not exhaustive permutations.

[Recorded complete rows and rejection evidence](cohort-many-verification.json) distinguish unchanged producer cases from deliberately modified negative copies. Negative cases include a third contributor at one site, weak/high-QD final-site evidence, different ALT, bad PL, phase, a corrupt last record, a coverage gap, duplicate names, unsupported sample/site counts, unknown mode, suffix/sidecar conflicts and missing directories. A snapshot comparison verifies no new partial output or temporary files and no change to pre-existing files, including failures after earlier sites have been computed.

Whole VCF headers/provenance are not claimed byte-identical. Three-sample QUAL retains its previously verified formatter; general untested numeric spelling boundaries are not newly claimed. No new inference algorithm, dependency, copied upstream implementation, real sample or pathogenic reference is added. Existing GATK Apache-2.0 and HTSJDK MIT attribution/notices apply. The recorded native families establish this finite tested scope, not complete GATK equivalence.

## Regression validation

The shared-layer change also passes24 original four-profile comparisons/110 protections,12 original three-sample comparisons/40 protections, and16 original four/five-sample single-site comparisons/69 protections. `cargo test --locked --all-targets` reports433 passed and six existing ignored (includes tests compiled into multiple example targets); Clippy with warnings denied, fmt check and all-example build pass.

The same executable now has explicit [mixed-site modes](COHORT-MIXED.md): `joint-mixed` and `merge-mixed`. The original `joint` and `merge` modes retain the same-ALT scope described above.
