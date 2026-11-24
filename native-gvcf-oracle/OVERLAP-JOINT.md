# Bounded native deletion/SNP overlap: pure Rust joint output — 2026-11-24

Based on private main `dab2bfe`. The separate `native_overlap_joint_dev` example connects the already validated strict overlap merger to shared Rust inference and annotation code. Runtime takes the two untouched native gVCFs plus reference and writes one ordinary VCF, without Java or Python. The merge-only entry and all existing isolated/SNP entries retain their contracts.

## Input and output boundary

Exactly two diploid samples, one single-base deletion in one sample and one SNP at the deleted base in the other. Both source events must satisfy the prior native heterozygous producer schema, contiguous reference-block coverage and all reference/file/depth/quality bounds. The deletion is left-anchored, REF length2, ALT length1, with unequal anchor/deleted bases. No source star, longer deletion, extra event, arbitrary symbolic allele, phasing or broader overlap is admitted.

The orchestrator verifies that there are exactly two concrete merged events, on the same contig, at consecutive coordinates with matching deleted reference base. It computes the concrete anchor using the existing indel-prior path and the interior SNP/star using the new explicit star mode. Both must be confidently retained; the interior requires both real SNP and associated star. Low confidence, partial retention and QD>=35 in either event refuse. This is deliberately narrower than the component model and original GATK. Both complete rows are computed before the no-overwrite publisher is called, so an error at the second event cannot publish the first row alone.

The output has exactly the anchored deletion and the real SNP with its associated star. A star is never emitted as an independent new variation. The isolated-deletion entry still handles its pure-star intermediate by association with the anchor and produces one final row. It still rejects this two-event overlap; only the new explicit example accepts the verified pair.

## Star-aware inference

The four-allele model has an explicit mode for [REF,SNP,*,NON_REF]. Expected allele counts and allele-absence probabilities retain the established calculation. For site nonvariant probability it sums the posterior masses of REF/REF, REF/* and */*, capped at log probability0, instead of taking only REF/REF. The one-character star retains the pinned original length-based prior; NON_REF retains its existing prior. No result or fixture coordinate is hardcoded.

The retention core uses that site confidence and per-allele absence confidence, then the entry requires full retention. Existing Number=R AD and Number=G PL projection, unique genotype selection, GQ cap, hard AC/AF versus posterior MLEAC/MLEAF, strand counts, QD depth, MQ, RankSum and ExcessHet code is reused. No base-specific annotation is inferred from the star character. Source SB and existing merger-selected raw annotations carry the evidence; the native asymmetric-strand fixture tests the resulting FS/SOR explicitly through complete row equality.

## Independent evidence

`verify_star_af.py` compiles an original API probe against the pinned GATK4.7.0.0 JAR and a Rust probe importing the actual shared model. It compares224 AF cases: three native likelihood pairs, nine star-strong/SNP-varying diagnostics,100 deterministic random pairs and all of those with samples exchanged. QUAL and both absence confidences match at nine printed decimals; MLE counts match exactly. Six native star-containing genotype projections match GT, raw GQ, PL and AD exactly. Diagnostic cases do not enlarge native admission, and nine-decimal comparison is not a bit-exact numerical claim. [Component evidence](star-af-verification.json) includes a reproducible trace hash.

`verify_overlap_joint.py` uses the three existing untouched original HaplotypeCaller fixture families: deletion carrier A, deletion carrier B and asymmetric mixed strands. Both input orders run fresh original CombineGVCFs and GenotypeGVCFs. All41 intermediate rows and both complete final rows match in all six comparisons. Original GenotypeGVCFs also reads the Rust intermediate with identical final rows. Rust runs with empty PATH; source files are hash-checked before/after. No original intermediate is used as an input to Rust. [Complete rows and refusal evidence](overlap-joint-verification.json).

For the native family the deletion is at451 and SNP/star at452. The final interior QUAL is457.26, with GT0/1 for the SNP carrier and0/2 for the deletion carrier, AC and MLEAC both1,1, QD9.53. The mixed-strand final interior has FS39.549 and SOR2.878. These are observed oracle results, not constants in the implementation. They are a single deterministic locus family, not evidence for arbitrary references or overlapping alleles. Header descriptions/provenance differ intentionally; complete data-row equality is the claim.

33 protection checks cover old-joint rejection, malformed/unsupported sources, existing files and sidecars, invalid suffixes, early low-confidence/high-QD and two deliberate late failures at the SNP. Those late cases first allow a valid anchor computation, then reach the explicit star-retention or QD rejection; result-directory snapshots must remain byte-identical. No partial output or temporary residue may remain.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
# Reuse the previous untouched producer directory, or generate into a fresh directory:
python3 native-gvcf-oracle/prepare_overlap_native.py --out tests/work/overlap-native
python3 native-gvcf-oracle/verify_star_af.py --out tests/work/star-af
python3 native-gvcf-oracle/verify_overlap_joint.py \
  --prepared tests/work/overlap-native --out tests/work/overlap-joint-final
# Output directories must be fresh; Java/pysam are validation dependencies only.
target/debug/examples/native_overlap_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
```

## Source and licensing

Behavioral reference: pinned [GATK AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java), especially the reference/spanning-deletion nonvariant genotype indices, plus the existing documented allele-subsetting and annotation APIs. GATK is Apache-2.0; existing HTSJDK MIT and all third-party notices remain. The Rust extension and synthetic tests are independently authored; no dependency or upstream implementation source is added. No real samples, biological datasets, formal CLI changes or other repository changes.
