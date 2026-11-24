Current extension: `calculate_indel()` selects the fixed-default indel pseudocount for the isolated single-base insertion entry. See [native insertion evidence and restrictions](../../native-gvcf-oracle/SIMPLE-INDEL.md). The original SNP component contract below remains unchanged; this is not general indel/cohort admission.

# Site QUAL diagnostic: two diploid samples and one real SNP

This independent developer component computes AF-based site and SNP confidence from explicit likelihoods. It is not GenotypeGVCFs, a genotype projector, a VCF parser/writer, or a main-CLI command. It does not modify the CombineGVCFs example or existing caller. Input has exactly two sample slots and allele order `[REF, SNP, <NON_REF>]`; likelihood order is `00,01,11,02,12,22`. Fixed original defaults are used. Missing is explicit; present evidence carries depth and six normalized nonnegative PLs. DP<=1,000,000 and PL<=10,000; all-missing, malformed and unnormalized inputs fail before diagnostic output. Computation stops with an error after 1,000 iterations if necessary.

```sh
./scripts/cargo-local build --locked --example site_qual_dev
target/debug/examples/site_qual_dev 12:38,0,80,90,100,120 12:0,30,300,30,300,300
python3 joint-oracle/site-qual/verify.py --out tests/work/site-qual-new-run
```

Use a fresh output directory. The Rust executable has no Java runtime dependency (verification runs it with empty PATH). Java and the pinned local JAR are needed only for the oracle. Diagnostic columns are site QUAL, SNP-specific QUAL, iteration count. This component does **not** promise joint-caller emission for arbitrary accepted numeric combinations.

## Verified on 2026-11-23

[Recorded observations](verification.json) come from 12 wholly synthetic sites: ALT-support PL0=37/38/39 crossed with missing, explicit DP0 flat PL, positive-depth flat PL, and positive-depth reference evidence. The original `AlleleFrequencyCalculator` adapter retains NON_REF and separately reports premature two-allele projection. Both Rust posteriors match the original at the recorded 12 decimal places. Full GenotypeGVCFs is run at default confidence and at confidence zero; all 12 printed QUAL/FILTER values and all 9 default emissions agree exactly. Threshold comparisons use unrounded values, without a tolerance. Four malformed/boundary calls fail with exit 2 and empty stdout. Standard regression: 201 passed, 6 ignored; examples: 66 passed; fmt and strict all-target Clippy passed. Generated BAM/VCF/JAR/class/log artifacts are not committed; only the compact verification record is retained.

For PL0=38, site QUAL is 30.64 with missing second sample, 31.41 with explicit flat PL (DP0 or DP12), and 29.92 with reference evidence. Thus the same alternate sample can cross the default threshold. Explicit DP0 and positive-depth flat PL participate identically in this AF calculation, but the original final sample fields differ. Missing does not participate. Keeping these states distinct is necessary for downstream processing. Emitted FILTER is `.` here; below-threshold sites are absent, not fabricated LowQual records. Removing NON_REF before AF changes numeric results, even when rounded QUAL happens to agree.

No claim is made for arbitrary likelihood combinations, absent-PL/GQ inference, non-diploid/cohort inputs, indels, multiple real alternate alleles, spanning deletions, configurable priors, annotation reconstruction, or full VCF output. The next integration gate is connecting this independently verified site model to the separately reviewed sample projection while preserving original intermediate allele order and input state; that work is not included here.

## Source and license

Algorithm semantics were adapted into new, narrowed Rust code from Broad Institute GATK, Apache-2.0, release 4.7.0.0, pinned commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`. Author attribution in the upstream AF implementation: David Benjamin, Broad Institute. Existing repository LICENSE, NOTICE and retained upstream notices apply. No upstream source files, binaries, new dependency or genomic dataset are redistributed in this directory. Java adapter and synthetic fixtures are newly authored test code.

Pinned sources:
- [AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java): iterative expected counts, convergence and posterior confidence.
- [Dirichlet](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/Dirichlet.java): normalized mean weights.
- [GenotypeUtils](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/GenotypeUtils.java): AF evidence usability.
- [GenotypeCalculationArgumentCollection](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeCalculationArgumentCollection.java): default parameters.
- [GenotypingEngine](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java): caller confidence context. The full original command, not inferred component behavior alone, supplies the emission oracle.
