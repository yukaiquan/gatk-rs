# Isolated single-base insertion workflow and deletion blocker — 2026-11-24

**Subsequent verified extension:** [SIMPLE-DELETION.md](SIMPLE-DELETION.md) adds a separate isolated single-base deletion entry and validates its canonical interior star. The earlier insertion entry and its refusal checks are unchanged; this historical milestone below records the original blocker.

Based on private main `e453836`. A new, separate `native_insertion_dev` example runs strict native merge followed by Rust joint genotyping for **one isolated single-base insertion**. It is not a general indel caller. The existing SNP entries keep their old scopes. Deletions remain explicitly unsupported because their original combined gVCFs introduce spanning-deletion `*` records even in the isolated examples tested here; this milestone does not silently drop or reinterpret those records.

## Original producer observations

`prepare_simple_indel.py` builds ordinary nonpathogenic synthetic BAMs with one insertion or deletion and invokes pinned original HaplotypeCaller 4.7.0.0 independently for two samples. Each variant has either one contributor plus a reference-only sample, or two contributors of the same ALT. CIGAR encodes the actual event; producer gVCFs are never edited. Both samples have balanced allele support when contributing, BQ/MAPQ 40. Reference-only records cross the variant anchor in the single-contributor case.

Original observations at chr1:451:

| Input | Source event | Final original QUAL | Final original QD |
|---|---|---:|---:|
| insertion_single | T → TC | 368.88 | 15.37 |
| insertion_dual | T → TC | 744.46 | 15.51 |
| deletion_single | TC → T | 405.88 | 16.91 |

The insertion source GT is 0/1 with AD 12,12,0, DP24, GQ99 and PL377,0,377,413,414,826. The merge preserves the inserted allele string, fills the reference-sample NON_REF projections and splits its covering reference block at the anchor. There are 40 intermediate data records and one final record in both insertion cases.

For the deletion, HaplotypeCaller emits `TC/T` spanning 451–452 and resumes reference blocks at 453. Original CombineGVCFs emits the deletion at451 **and an additional `*,<NON_REF>` record at452**, even though no other real variant was supplied. GenotypeGVCFs emits the final deletion at451. Both single- and dual-contributor examples show this intermediate representation. A merge implementation that emits only the final deletion is therefore not an equivalent combined gVCF. The full original intermediate/final rows are retained as reproducible diagnostic evidence, and Rust rejects both deletion inputs without output.

## Implementation and precise admission

`merge_insertion` is an explicit mode of the existing strict native merge. It accepts one concrete two-base ALT starting with the one-base reference anchor, with the inserted base different from the anchor. This avoids admitting forms requiring an unverified left-shift rule. The two samples must contribute the identical ALT when both have variants. Every real source record must pass this insertion shape check, and exactly one real variant position is permitted. Reference-block coverage and old strict producer validation are reused. Old merge modes still require SNPs.

`native_insertion_joint` reuses native projection and annotations with an explicit indel AF prior. The existing SNP `calculate()` keeps its previous prior. New `calculate_indel()` uses the fixed-default indel pseudocount0.00125 for the concrete ALT, while retaining reference10 and NON_REF0.00125. The [pinned original AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java) selects SNP versus indel pseudocount by allele length relative to reference; it derives the pseudocounts from genotype arguments. This is required for exact QUAL, not a string-only widening of the SNP parser. The implementation shares the existing iteration and projection code rather than copying another algorithm.

Existing depth, SB, RankSum, MQ, MLEAC/MLEAF, ExcessHet and QD routines are reused and checked in complete final rows. This new entry does not opt into high-QD random adjustment: raw QD>=35 remains an error. It also keeps native low-confidence refusal. No zero-depth, different-ALT, multi-position, deletion, star, longer insertion or arbitrary producer schema is admitted.

Two samples, one ACGT contig up to4096 bases, local source files up to1MiB, equal contiguous producer coverage, strict unphased heterozygous variant schema and joint DP1..200 remain. `merge` emits intermediate gVCF records as plain VCF; `joint` emits the ordinary final VCF. Both modes accept a new plain `.vcf` destination and reuse staged no-overwrite publication. No main CLI registration or compressed writer is added.

## Verification

`verify_simple_indel.py` uses both original input orders for all four native pairs. The supported insertion cases compare **all intermediate and final data rows** exactly against original CombineGVCFs and GenotypeGVCFs. Original GenotypeGVCFs independently reads each Rust intermediate with matching final rows. Rust runs with empty PATH. Pysam verifies the final reference/ALT, samples and AD/PL cardinalities; input hashes are unchanged. Header provenance and descriptions intentionally differ, so header byte identity is not claimed.

The deletion cases are original-command diagnostics plus Rust refusal checks, not claimed Rust support. Tests explicitly assert presence of the original star rows. Old SNP commands must continue refusing insertion inputs.

Negative copies are separately labeled: SNP passed to insertion mode, longer insertion, same-as-anchor inserted base, phased genotype, missing SB, unknown annotation, high QD, reversed/duplicate/malformed records, two distant otherwise valid insertion positions, different source insertions, unsupported output suffixes and pre-existing output/index sidecars. Byte snapshots enforce no new output, no partial result and no temporary residue on failure. The two-insertion probe is separated by450 bases so it reaches the one-position restriction rather than merely failing proximity validation.

## Completed checks

Four supported insertion full-command comparisons and four deletion/star diagnostic comparisons pass, with46 refusal/output-protection checks. Clippy with warnings denied and345 Cargo tests pass (six existing ignored). Old many-site, state-isolation, high-QD-trimming and random-stream command suites pass; the existing long-stream13,778 formatted matches and29 one-ULP raw differences are unchanged.

## Reproduction and provenance

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_simple_indel.py --out tests/work/new-simple-indel
python3 native-gvcf-oracle/verify_simple_indel.py --prepared tests/work/new-simple-indel --out tests/work/check-simple-indel
target/debug/examples/native_insertion_dev merge REF.fa A.g.vcf B.g.vcf NEW-MERGED.vcf
target/debug/examples/native_insertion_dev joint REF.fa A.g.vcf B.g.vcf NEW-FINAL.vcf
```

Use fresh destinations. [Recorded evidence](simple-indel-verification.json) contains original rows, supported comparisons and refusals. GATK is fixed at4.7.0.0/source `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. BAM/gVCF/JAR/build artifacts are not committed. Java and pysam are validation dependencies only. Existing Apache-2.0 GATK and MIT HTSJDK notices remain; no new dependency, copied upstream implementation or biological dataset is added.

Remaining work includes correct spanning-deletion/reference-block merge semantics before any deletion admission, broader insertion contexts and confidence branches, and independently validated multi-event behavior. The general SNP/high-QD entry's existing raw one-ULP caveat remains unchanged; no full-GATK compatibility claim is made.
