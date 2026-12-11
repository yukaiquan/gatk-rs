# Mixed-ploidy AF: API and final-field evidence

Starting commit: `64b0ced6e0efe02b0527298af74d647ba9333062`.
This internal numeric implementation does not modify command admission or produce
VCF files. It uses only the previously generated artificial small-reference data.

## Independent computation and observed difference

`mixed_af::calculate` accepts 1–3 entries with actual ploidies 2/4/6, 2–4 alleles,
explicit positive finite pseudocounts and optional PL arrays. It reuses Number=G
indexing, includes multinomial genotype weights, iterates expected allele counts
to the upstream 0.1 convergence threshold (maximum 1000 iterations), and computes
nonvariant probability plus rounded expected ALT counts. Missing PL entries are
omitted; present all-zero likelihood vectors are included. The module has no DP,
GT or final-file input. Missing-likelihood hom-ref/GQ approximation is NOT supplied.

Two independent programs consume the actual combined records: a Java source
probe calls the pinned Broad API; a Rust example parses the merged file and runs
the new model. Neither reads the Broad final VCF. A separate Python comparator
reads final rows after both calculations finish.

The first deletion gives a discriminating counterexample:

| AF input | QUAL |
| --- | ---: |
| Original merged alleles including NON_REF | 579.974692448428 |
| Same, but omit DP=0 sample | 577.246121826899 |
| Project NON_REF out first, retaining flat PL sample | 580.114097242489 |
| Actual Broad final text | 580.11 |

Removing PL from the DP=0 no-call in the Java API equals omitting that sample;
present flat PL does not. No QUAL was used to infer parameters. Java reports
its default heterozygosities 0.001 / 0.000125 and standard deviation 0.01, giving
pseudocounts 10 / 0.01 / 0.00125. The Rust probe uses those explicit defaults.

## Source rules and limits

The pinned Apache-2.0 sources are the attribution and rule references:

- [AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java): per-genotype ploidy weights, expected-count iteration, and REF-plus-star genotypes counted as nonvariant for site QUAL. Star still participates in allele counts.
- [GenotypeUtils](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/GenotypeUtils.java): PL presence qualifies a genotype for AF independently of DP; the distinct diploid called-hom-ref/GQ fallback is not implemented here.
- [GenotypeGVCFsEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java) and [reference-confidence merger](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java): callRegion requests removal of NON_REF during remerge before genotyping. We reproduce the relevant PL subset numerically for the validated records, not the full merger or engine.

## Actual checks

24 API comparisons (two role sets, ABC/CBA orders, two real variant loci, three
input strategies) have exact MLE integer equality. Maximum absolute QUAL error
is 4.547473508864641e-13 against a predeclared 1e-9 tolerance. Projecting out NON_REF
then running AF reproduces MLEAC exactly and QUAL at the stored two-decimal
precision for all eight final rows (order repeats included). No MLEAF comparison
or automatic significance-based allele retention has been implemented.

The existing diploid AF model remains unchanged; a direct numerical regression
checks it against the new implementation. Absence versus flat PL, invalid shape,
star interpretation and count conservation are covered by focused tests.
A Rust star-only record emission decision, all INFO, final genotype assignment
and full mixed-ploidy CLI behavior remain unverified. Defaults and resource
limits of the three commands are unchanged.

## Reproduce

Use `$WORK` for the existing `low-mixed-acgt` directory, `$JAR` for the pinned
GATK 4.7.0.0 local jar, and a new `$REPORT` directory. The script verifies the jar
SHA-256 before execution. Java source launching requires its compiler module.

```sh
cargo build --offline --locked --example check_mixed_af_dev
python scripts/high_coordinate_mixed/check_af.py --workdir "$WORK" \
  --jar "$JAR" --checker target/debug/examples/check_mixed_af_dev --output "$REPORT"
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --lib --tests --example check_mixed_af_dev -- -D warnings
```

The Java dependency is solely an offline oracle, not a Rust runtime dependency.
Next: independently verify allele-specific absence probabilities and retention
thresholds before combining AF with the prior conditional final-field stage.
