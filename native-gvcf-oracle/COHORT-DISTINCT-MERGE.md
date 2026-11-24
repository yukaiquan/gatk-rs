# Three-to-five-sample, two-real-ALT native merge

Based on private main `a97a09f`. `native_cohort_distinct_merge_dev` is a **merge-only** development example. It accepts three/four/five single-sample native producer files, one shared SNP position, exactly two heterozygous contributors with different concrete ALT bases and at least one entirely reference-only sample. It does not enable Rust final joint genotyping for these cohorts or alter older profiles.

```sh
cargo build --locked --example native_cohort_distinct_merge_dev
target/debug/examples/native_cohort_distinct_merge_dev merge REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf
# Optional fourth/fifth source files. `joint` is explicitly rejected.
```

All prior strict producer schema, diploid heterozygote, reference/individual-file resource budgets, contiguous identical interval, annotation and genotype validation remain. One contributor, same ALT, three contributors, indels, additional variant positions and unsupported evidence refuse. The output is an intermediate gVCF stored with the existing developer `.vcf` output convention. Computation finishes before a single publication; old destination/sidecar conflicts and unsupported suffixes refuse without overwriting or leaving partial output. There is no Java/Python runtime dependency. Final low-confidence retention and high-QD processing are not implemented or claimed by this merger.

## Changes and source ordering

The two-source ordering code remains unchanged. A separate independently implemented start-key queue models the original multi-source traversal for the new profile, including equal-key insertion, left-child tie selection on removal and reinsertion of advanced sources. Source records are compared by contig/start; this profile has one contig. The source iterator order is preserved independently of the lexically sorted final sample columns. Pending variant contexts supply real ALTs in reverse arrival order, with NON_REF last. ALT is neither sorted lexically nor forced to follow sample columns.

Existing concrete contributor `allele_remap` expands AD3→4 and PL6→10 using the source NON_REF likelihood for the other real ALT. A reference-block sample has no observed concrete AD or SB: these remain missing. Its PL3 expands to ten entries for REF/ALT1/ALT2/NON_REF, with map `[0,1,1,1]`; Number=G indexes are recomputed in diploid triangular order. The existing INFO combination and source SB preservation are reused, with exactly two concrete contributors retaining the previously validated annotation domain. Source MLE fields are not copied into final annotations.

## Exact original comparisons

`prepare_cohort_distinct.py` independently creates ordinary nonpathogenic synthetic BAM/FASTA and executes unmodified GATK4.7.0.0 HaplotypeCaller. No positive source gVCF is rewritten. All sources use the pinned JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365, distinct read spans and24/20/14/10/6 read depths. At chr1:451 T, contributor pairs are A/B for three samples, B/D for four and A/E for five; one carries A and the other G. Remaining samples are reference homozygotes.

```sh
python3 native-gvcf-oracle/prepare_cohort_distinct.py --out tests/work/cohort-distinct-native
python3 native-gvcf-oracle/verify_cohort_distinct.py --prepared tests/work/cohort-distinct-native --out tests/work/cohort-distinct-verification
python3 native-gvcf-oracle/verify_cohort_arrival.py --prepared tests/work/cohort-distinct-native --out tests/work/cohort-arrival-verification
```

All14 full merge comparisons pass: all six permutations of three samples, plus four selected permutations each for four/five samples. Every49/58/64 intermediate data row matches original CombineGVCFs exactly, including every INFO and FORMAT value, sample order and ALT-dependent array. Original GenotypeGVCFs reads each Rust intermediate and produces exactly the same complete final data row as the all-original route. This downstream step is **Java**, not Rust final inference. In these families the three-sample ALT order is A,G and the four/five-sample order is G,A; selected permutations preserve that order, not necessarily reverse it. Header descriptions/provenance are not claimed byte-identical.

Rust runs with empty PATH; source/reference/BAM hashes are checked before/after. Independent cardinality checks require PL10 for every sample, AD4 and SB4 only for concrete contributors, and missing AD/SB for reference-only sources.70 protection checks include same-ALT/third-contributor rejection, unsupported final mode, invalid PL/SB/phase/indels, last-record corruption, interval gap, duplicate samples, unsupported counts and output/sidecar conflicts. Deliberate negative copies are labeled separately from unchanged native positive evidence. [Complete rows and refusals](cohort-distinct-verification.json).

The ordering component additionally matches1350 complete `(source,record)` sequences against actual pinned HTSJDK `MergingIterator`:900 deterministic random cases with ties/unequal exhaustion,300 all-tied small-stream permutations and150 permutations of the actual native tracks. This is component-level coverage; it is not a claim of1350 complete native merge runs. [Component evidence and trace hash](cohort-arrival-verification.json).

## Remaining final-inference gap

`distinct_joint.rs` still requires exactly two samples, concrete AD and SB for both, `GT:AD:DP:GQ:PL:SB`, and two-sample likelihood/annotation arrays. New reference-only contributors instead carry MIN_DP with absent AD/SB; their four-allele evidence must be admitted to a verified cohort AF model before retention, projection, called AN/MLE and annotation depth logic can be connected. Copying columns or ignoring reference likelihoods would change QUAL and allele retention. This milestone leaves final inference closed and delivers the fully compared merger, not a partial or misleading Rust final VCF.

## Attribution

Semantics are independently implemented against pinned [GATK4.7.0.0 MultiVariantDataSource](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/engine/MultiVariantDataSource.java) and CombineGVCFs (Apache-2.0), [HTSJDK5.0.0 MergingIterator](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/samtools/util/MergingIterator.java) and [VariantContextComparator](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/variantcontext/VariantContextComparator.java) (MIT), plus direct runtime differential tests. No upstream implementation, new dependency, real sample or pathogenic reference is copied into the project. Existing license and third-party notices remain.

## Regression checks

444 all-target Rust tests pass (six existing ignored; shared tests are compiled into multiple examples). All-example builds, fmt check and Clippy with warnings denied pass. Existing four-mode workflow retains24 native comparisons/110 protection checks; single-site four/five-sample workflow retains16/69; three-site three-to-five-sample workflow retains6/65. No old profile is widened.

The later [bounded pure Rust cohort joint entry](COHORT-DISTINCT-JOINT.md) validates confident retention of both real ALTs. This merge-only entry and its historical acceptance evidence remain unchanged.
