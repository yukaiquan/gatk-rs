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

- **Expressions** compare fields with numbers and texts, or ask the record something, and join these with `&&`, `||`, `!` and parentheses. The rest of JEXL stops with an error (see [below](#filter-expressions)).
- **Not there:** masks, SNP clusters and allele-specific filters in VariantFiltration; `--concordance`, `--discordance`, `-se` and `-xl-se` in SelectVariants. An option that is not supported stops with an error.
- **Refused fields:** FORMAT/GL when genotypes are written anew, and FORMAT/SAC when alleles are removed.
- **A plain `.vcf` gets no `.idx`.**
- `-L` reads the whole file instead of using the index.

## Filter expressions

```sh
gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \
  --filter-expression 'QD < 2.0 || FS > 60.0 || MQ < 40.0' --filter-name hard \
  --filter-expression 'ExcessHet > 54.69 && !(QUAL > 1000.0)' --filter-name het \
  --genotype-filter-expression 'DP < 5 || isHet == 1 && GQ < 20' --genotype-filter-name shallow
```

- **Comparisons:** a field and a number, either one first, with `<`, `<=`, `>`, `>=`, `==` or `!=`. A field and a text in `'...'` or `"..."` with `==` or `!=`.
- **Joining them:** `&&`, `||`, `!( )` and parentheses. `&&` binds more than `||`. The words `and`, `or`, `not`, `lt`, `le`, `gt`, `ge`, `eq` and `ne` work too, in lower case; spaces around symbols are optional.
- **Fields of a site:** QUAL and every INFO field, a flag counting as 1, and CHROM, POS, FILTER, TYPE (`SNP`, `INDEL`, `MIXED`, `MNP`, `SYMBOLIC` or `NO_VARIATION`) and N_ALLELES.
- **Questions to a site:** `vc.isSNP()`, `vc.isIndel()`, `vc.isMixed()`, `vc.isBiallelic()`, `vc.isVariant()`, `vc.isFiltered()`, `vc.isNotFiltered()`, `vc.hasAttribute('DP')` and others, and `vc.getStart()`, `vc.getType()`, `vc.getNAlleles()`, `vc.getPhredScaledQual()` or `vc.getAttribute('DP')` in a comparison.
- **Fields of a genotype:** DP, GQ, `isHet`, `isHom`, `isHomRef`, `isHomVar` (1 or 0), other FORMAT fields with one value, then the fields of the site. As in GATK, a missing sample DP is replaced by INFO/DP, and a missing GQ is -1.

Some of GATK's own rules are easy to trip over, and gatkrs follows them:

- **A missing field ends the whole expression.** It then counts as not matching, or as matching with `--missing-values-evaluate-as-failing`. The parts are read from left to right and only as far as needed: `QD < 2.0 || MQRankSum < -12.5` marks a site without MQRankSum if QD is below 2, but `MQRankSum < -12.5 || QD < 2.0` never does. Separate filters do not have this effect.
- **A field with several values counts as missing**, such as AF at a site with two alternate alleles.
- **A number without a decimal point needs integer values.** `DP < 10` is fine, but `QD < 2` stops at the first QD of 6.5. Write `QD < 2.0`.
- **`A && B` is not two filters.** Two filters also mark the sites where only one of the conditions holds.

These stop with an error before anything is read: a field compared with another field, arithmetic, other functions, `<` and `>` with texts, a field on its own (write `isHet == 1` or `DB == 1`), and AD, PL and GT in genotype expressions. GATK can use some of them.

### Selecting with expressions

```sh
gatkrs SelectVariants -V cohort.vcf.gz -O good.vcf.gz \
  -select "QD > 10.0 && vc.isSNP()" -select "QUAL > 1000.0"
gatkrs SelectVariants -V cohort.vcf.gz -O het.vcf.gz \
  -select "vc.getGenotype('S1').isHet() && vc.getGenotype('S2').isHomVar()"
```

- **`-select`** keeps a site when one of the expressions holds, and `--invertSelect` when none does. `--select-genotype-expressions` takes conditions on a genotype as above and keeps a site when one sample fulfils one of them.
- **More questions than in VariantFiltration**, about the samples: `vc.getGenotype('S1')` followed by `.isHet()`, `.isHom()`, `.isHomRef()`, `.isHomVar()`, `.isCalled()`, `.isNoCall()`, `.getDP()`, `.getGQ()` or `.getAD().1` (the depth of the first alternate allele), and `homRefCount`, `hetCount`, `homVarCount`, `vc.getNoCallCount()` or `vc.isPolymorphicInSamples()`. VariantFiltration refuses these.
- **With `-sn`,** the expressions see the site as it is in the output: AC, AF, AN and DP count the chosen samples. With `--apply-jexl-filters-first` they see it as it is in the input.
- **A field with several values stops the run** when it is compared with a number, as in GATK, such as AF at a site with two alternate alleles. Keep those sites out with `--restrict-alleles-to BIALLELIC`, or with `vc.isBiallelic() && AF > 0.05`. So does a sample that the VCF does not have. VariantFiltration counts such a field as missing.

## How it was compared

`scripts/general/compare_vcf_tools.py` runs both programs with 44 sets of options on each VCF and compares the whole output, header included, but for the lines that name the command. GATK also counts records of some regions through the index that gatkrs wrote.

The 13 VCFs were 8 synthetic ones from `scripts/general/simulate_joint_vcf.py` (ploidy 1, 2, 4 and 6, up to six alternate alleles, some with mixed ploidy, half-missing genotypes, FT and missing fields) and 5 written by GenotypeGVCFs or like other programs write them, from the test files of this repository. **572 runs, 501,579 lines, 0 different.**

The filter expressions were also compared on 26,165 random ones: site and genotype expressions joined with `&&`, `||`, `!` and parentheses, on small random VCFs in which fields are often missing or have several values, with and without `--missing-values-evaluate-as-failing` and the two inversions. Every output was the same. Where a value makes GATK stop, such as 6.5 compared with `2`, gatkrs stops too.

`-select` and the other words that came with version 0.1.9 were compared on 316 more runs of SelectVariants and 246 of VariantFiltration with random expressions, where neither program stopped, and on 66 written by hand. Every output was the same, and where one program stopped on a value, so did the other.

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
