# Filtering and splitting a joint VCF

**English** | [中文](JOINT-VCF-FILTERING.zh-CN.md) | [README](../README.md)

`SelectVariants` and `VariantFiltration` work on the output of GenotypeGVCFs as it is: any number of alternate alleles and `*`, any ploidy, phased genotypes, and files of any size. Up to version 0.1.4 both had narrower limits; where the older pages about these two tools list a limit on alleles, ploidy, fields, samples or file size, this page replaces them.

## What can be used

```sh
# Mark sites and genotypes; genotypes that fail become ./.
gatkrs VariantFiltration -V cohort.vcf.gz -O marked.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name QD2 \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name GQ20 \
  --set-filtered-genotype-to-no-call

# Some samples, without the sites and alleles that none of them has
gatkrs SelectVariants -V marked.vcf.gz -O subset.vcf.gz -sn samples.list \
  --exclude-filtered --exclude-non-variants --remove-unused-alternates
```

- **SelectVariants:** `-sn` with a name or a `.list` file, `--exclude-non-variants`, `--remove-unused-alternates`, `--set-filtered-gt-to-nocall`, `--keep-original-ac`, `--keep-original-dp`, `--sites-only-vcf-output`, `-select-type`, `--restrict-alleles-to`, `--exclude-filtered`, `--min-indel-size`, `--max-indel-size`, `-ids`, `-xl-ids`, `-L`, `-XL` and `-R`, in any combination.
- **VariantFiltration:** up to 128 site and 128 genotype filters, `--invert-filter-expression`, `--invert-genotype-filter-expression`, `--invalidate-previous-filters`, `--missing-values-evaluate-as-failing`, `--set-filtered-genotype-to-no-call` and `-R`.
- **Index and header:** as in GATK, a `.vcf.gz` gets its index and the header names the command. `-OVI false` and `--add-output-vcf-command-line false` turn that off. The index is a `.tbi`, or a `.csi` if a chromosome is over 512 Mb, which GATK itself cannot read.

Records are written while the input is read, to a temporary file beside the output that takes its name at the end. A run that fails leaves an earlier output as it was.

## What still differs from GATK

- **Site expressions** compare one of QUAL, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum and DP with a number that has a decimal point. `QD < 2`, `||`, `&&` and other JEXL stop with an error (see [below](#combined-conditions)).
- **Genotype expressions** compare DP or GQ with a number, or are `isHet == 1`.
- **Not there:** masks, SNP clusters and allele-specific filters in VariantFiltration; `-select` with JEXL, `--max-nocall-number`, `--concordance`, `--discordance`, `-se`, `-xl-sn` and `--preserve-alleles` in SelectVariants. An option that is not supported stops with an error.
- **Refused fields:** FORMAT/GL when genotypes are written anew, and FORMAT/SAC when alleles are removed.
- **A plain `.vcf` gets no `.idx`.**
- `-L` reads the whole file instead of using the index.

## Combined conditions

`A || B` and `A && B` in one expression are not supported, for sites or genotypes. Several filters are several separate marks, so:

- **`A || B`** can be split into two filters. The FILTER column then names the part that matched. The marked sites are those of the combined expression as long as the fields are there. If a field is missing (`MQRankSum` and `ReadPosRankSum` often are), GATK gives up on the whole combined expression when it reaches that field and marks nothing, while of two separate filters the other one still counts.
- **`A && B`** must not be split. Two filters mark every site where only one of the conditions holds, which are far more sites than GATK marks.

## How it was compared

`scripts/general/compare_vcf_tools.py` runs both programs with 38 sets of options on each VCF and compares the whole output, header included, but for the lines that name the command. GATK also counts records of some regions through the index that gatkrs wrote.

The 13 VCFs were 8 synthetic ones from `scripts/general/simulate_joint_vcf.py` (ploidy 1, 2, 4 and 6, up to six alternate alleles, some with mixed ploidy, half-missing genotypes, FT and missing fields) and 5 written by GenotypeGVCFs or like other programs write them, from the test files of this repository. **494 runs, 421,205 lines, 0 different.**

A larger file (38 samples, 50,000 records, 80 MB uncompressed, 25 MB as `.vcf.gz`) gave the same bytes after decompression in all four cases below. Compressed input and output, one thread, 4-core Xeon VM; each time is one run:

| Case | gatkrs | GATK 4.7.0.0 |
|---|---|---|
| Two site filters | 0.9 s, 11 MB | 2.8 s, 371 MB |
| `-select-type SNP` | 0.6 s, 11 MB | 2.3 s, 400 MB |
| 4 of 38 samples, unused alleles and sites dropped | 0.8 s, 11 MB | 3.8 s, 627 MB |
| Genotype filter `DP < 5` | 1.3 s, 11 MB | 5.2 s, 470 MB |

About 2 seconds of GATK's time is the start of Java, so the ratio on a whole genome is smaller than here.

To repeat it:

```sh
python3 scripts/general/simulate_joint_vcf.py joint.vcf.gz --records 2000 --samples 6 --seed 1
path/to/gatk-4.7.0.0/gatk IndexFeatureFile -I joint.vcf.gz
python3 scripts/general/compare_vcf_tools.py --gatk path/to/gatk-4.7.0.0/gatk joint.vcf.gz
```

`scripts/general/release_check.py` runs two of the cases with stored GATK output, without GATK.
