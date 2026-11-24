# Mixed SNP multi-site workflow in the existing cohort command

Based on private main `f9b33e2`. The existing `native_cohort_many_dev` now provides explicit `joint-mixed` and `merge-mixed` modes. No additional single-site executable is introduced. One invocation accepts the same three/four/five sample gVCFs across one to five separated SNP positions and automatically uses the established single-real-ALT, two-real-ALT full-retention or one-retained-ALT path at each site.

## Run the verified entry

```sh
cargo build --locked --example native_cohort_many_dev
target/debug/examples/native_cohort_many_dev joint-mixed REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf
# Optionally append D.g.vcf and E.g.vcf.
# merge-mixed instead writes the complete intermediate reference-block/variant records.
```

The output must be a new ordinary uncompressed `.vcf` in an existing directory. The old `joint` / `merge` modes retain the earlier same-ALT three-site contract and continue rejecting mixed-ALT inputs. Existing single-site full-retention and trim commands also keep their admission rules.

This is a bounded developer workflow: one to five SNP positions separated by at least250 bases, three to five diploid native producer tracks, one or two heterozygous source contributors per site, at most two concrete ALTs, and remaining reference-only evidence at that site. The reference is one ACGT contig capped at4096 bases; each input file is capped at1MiB and must satisfy the existing strict GATK4.7.0.0 producer schema and common contiguous interval. Final per-sample depth remains1..200. Indels, zero or more than five sites, extra samples/contributors, unsupported genotype shapes, missing/zero/flat evidence, no retained ALT, insufficient site confidence and QD>=35 remain unsupported. This does not register a production GATK command or enable general cohort analysis.

## Routing and output integrity

The merger computes source arrival/ALT order from all input streams, sorts sample columns once and validates each site's source contributors separately. At a one-real-ALT site, the existing count-specific biallelic workflow runs. At a two-real-ALT site, the shared real-allele posterior selects one or both retained ALTs using default confidence30. Projection and annotations use those indexes. There is no attempt-then-catch fallback and no change to confidence thresholds.

Each site's arrays, likelihoods, MLE and annotations are newly computed; high QD remains rejected rather than introducing a cross-site random stream. The workflow retains original sorted site order and the same sample columns. It builds the whole output in memory, then calls the existing non-overwriting publisher once. A later failed site does not publish earlier successful sites. Existing output/sidecar conflicts and unsupported suffixes remain protected. Rust execution requires neither Java nor Python.

## Original three-site evidence (retained regression)

`prepare_cohort_mixed.py` generates ordinary nonpathogenic synthetic reads for the same samples across all three loci and runs unmodified pinned GATK4.7.0.0 HaplotypeCaller. Source gVCFs are not rewritten or stitched from separate single-site files. Original CombineGVCFs/GenotypeGVCFs provide the entire multi-site oracle. JAR SHA256:882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365.

| Samples | Site451 | Site701 | Site951 |
| --- | --- | --- | --- |
| A–C | single ALT, A | two ALTs retained, B/C | one ALT retained, A/B |
| A–D | single ALT, A | two ALTs retained, B/D | one ALT retained, A/D |
| A–E | one ALT retained, A/E | single ALT, B/C | two ALTs retained, D/E |

Thus the five-sample path begins with trimming and ends with full retention; the others finish with trimming. Different contributors and unequal24/20/14/10/6 depths plus low-depth weak evidence exercise state isolation, reference blocks, and genotype/annotation changes. Final ALT order differs across cases/sites and is compared to original output, not lexically sorted.

```sh
python3 native-gvcf-oracle/prepare_cohort_mixed.py --out tests/work/cohort-mixed-native
python3 native-gvcf-oracle/verify_cohort_mixed.py --prepared tests/work/cohort-mixed-native --out tests/work/cohort-mixed-verification
```

All14 native comparisons pass: all six three-sample permutations and four selected permutations each for four/five samples. Every intermediate reference/variant record and every complete final data row matches exactly. Original GenotypeGVCFs also reads the Rust intermediate identically. Sorted sample headers, three positions, route shapes, per-sample GT, AD/PL cardinalities, AC and AN are independently asserted. Source/reference/BAM hashes are checked before/after and Rust runs with empty PATH. Full header provenance text and exhaustive four/five-sample permutations are not claimed.

81 refusal/publication checks pass. Deliberately edited negative copies separately test high QD and low confidence at the **third** site, phased or corrupt final data, gaps, a third contributor, old-mode rejection, duplicate names, unsupported sample counts, format/suffix/sidecar conflicts and missing destinations. Full directory/file snapshots show no new partial or temporary files and no changes to pre-existing files. [Complete native rows and negative evidence](cohort-mixed-verification.json).

## One-to-five-site extension

The extension from private main `7306029` removes only the mixed profile's exact-three-site condition. The existing upper bound of five source SNP positions, minimum spacing and producer/resource validators remain. Old `merge` / `joint` still require exactly three same-ALT positions. No new executable, dependency or posterior implementation is introduced.

`prepare_cohort_mixed_counts.py` generates twelve independent whole-input families: each of three, four and five samples with one, two, four and five separated sites. Contributors rotate through the sample columns. Two-site families repeat full retention, trimming or single-ALT routing; four/five-site families mix and repeat routes, including single-ALT sites with one or two contributors. The original three-site families remain a regression, so every admitted count is exercised. Each source is untouched HaplotypeCaller output, not a splice or rewrite of source records.

```sh
python3 native-gvcf-oracle/prepare_cohort_mixed_counts.py --out tests/work/cohort-mixed-counts-native
python3 native-gvcf-oracle/verify_cohort_mixed_counts.py --prepared tests/work/cohort-mixed-counts-native --out tests/work/cohort-mixed-counts-verification
```

The verifier uses natural and reversed input orders, compares every intermediate and final data row to pinned CombineGVCFs/GenotypeGVCFs, and runs original GenotypeGVCFs on the Rust intermediate. It independently asserts site order/count, selected routes, sample order, GT, AD/PL cardinalities and AC/AN; source hashes are checked before and after. Rust runs with empty PATH. Header provenance is not byte-identical and exhaustive sample permutations are not claimed.

Native zero-site and six-site families test rejection. Separately labelled edited copies test high QD, low confidence and malformed input at the fourth/fifth site, both with absent output and a pre-existing sentinel. Directory snapshots check that neither partial output nor temporary files survive and prior files remain unchanged. Additional checks exercise duplicate samples, suffixes, sidecars, missing directories, two/six sample counts, a 1 MiB + 1 byte source and a 4097-base reference. These are rejection tests, not native positive evidence.

All 24 native comparisons (4136 intermediate rows and 72 final rows) and 156 refusal/publication checks pass. Existing three-site mixed regression passes 14 comparisons/81 protections, and legacy same-ALT regression passes 6/65. [Count-extension evidence](cohort-mixed-counts-verification.json) records exact native rows, routes, source hashes and refusal messages. This remains a bounded developer workflow; it does not imply arbitrary cohort size, unrestricted gVCFs, or general production GenotypeGVCFs compatibility.

## Reuse and licenses

The new modes compose the previously attributed [same-ALT cohort](COHORT-MANY.md), [full-retention cohort](COHORT-DISTINCT-JOINT.md) and [trimmed cohort](COHORT-TRIM-JOINT.md) implementations. No genotype, posterior or annotation algorithm is copied into a new implementation. Existing GATK Apache-2.0 and HTSJDK MIT source/license notices remain. No new dependency, real sample or pathogenic reference is added; only this repository is changed.

## Regression validation

466 all-target Rust tests pass, six existing ignored (includes shared tests compiled into multiple examples). All-example build, Clippy with warnings denied and fmt pass. Existing same-ALT multi-site6 comparisons/65 protections, full-retention14/76 and trimmed16/85 pass. Three mixed-mode low-confidence failures were rerun after clarifying their error text, with identical no-output guarantees.
