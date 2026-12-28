# Notes on the VCF and BAM tools

One page per feature, with its options, its limits and how it was checked against GATK 4.7.0.0. `gatkrs <Tool> --help` has the options in short, and [COMPATIBILITY.md](COMPATIBILITY.md) the overview. HaplotypeCaller, CombineGVCFs and GenotypeGVCFs have [a page of their own](GENERAL-PIPELINE.md), and so has [MarkDuplicates](MARK-DUPLICATES.md).

[JOINT-VCF-FILTERING](JOINT-VCF-FILTERING.md) is the current page for SelectVariants and VariantFiltration: what they do on the output of GenotypeGVCFs, what still differs and how it was checked.

Most of the pages below were written while the feature was built, and their limits are those of that time. Their `*-results.json` files hold what the scripts in `scripts/` measured then.

## SelectVariants

| Page | About |
|---|---|
| [SELECT-INTERVALS](SELECT-INTERVALS.md), [SELECT-INTERVAL-FILES](SELECT-INTERVAL-FILES.md) | `-L` and `-XL` with regions, `.bed` and `.interval_list` files |
| [SELECT-INDEL-SIZE](SELECT-INDEL-SIZE.md), [SELECT-NONREF-TYPES](SELECT-NONREF-TYPES.md) | Limits on indel length; ignoring `<NON_REF>` when telling the type |
| [SELECT-SAMPLE-SUBSET](SELECT-SAMPLE-SUBSET.md), [SELECT-SUBSET-COHORT](SELECT-SUBSET-COHORT.md), [SELECT-SUBSET-FORMAT](SELECT-SUBSET-FORMAT.md) | `-sn`: which samples, how many, and how AD, GQ and PL are rewritten |
| [SELECT-SUBSET-FT](SELECT-SUBSET-FT.md), [SELECT-SUBSET-NOCALL](SELECT-SUBSET-NOCALL.md), [SELECT-SUBSET-REMOVE-ALT](SELECT-SUBSET-REMOVE-ALT.md), [SELECT-SUBSET-COMBINATIONS](SELECT-SUBSET-COMBINATIONS.md) | Filtered genotypes, no-calls and unused alternate alleles |
| [SELECT-SUBSET-MULTIALLELIC](SELECT-SUBSET-MULTIALLELIC.md), [SHORT-INDEL-WORKFLOW](SHORT-INDEL-WORKFLOW.md), [SHORT-INDEL-GENOTYPES](SHORT-INDEL-GENOTYPES.md), [SHORT-INDEL-ALT-REMOVAL](SHORT-INDEL-ALT-REMOVAL.md), [TWO-ALT-INDEL-SUBSETS](TWO-ALT-INDEL-SUBSETS.md), [TWO-ALT-INDEL-TRIMMING](TWO-ALT-INDEL-TRIMMING.md) | Sites with two alternate alleles, and short indels |
| [TRIM-COORDINATE-ORDER](TRIM-COORDINATE-ORDER.md), [TRIM-WINDOW-REORDER](TRIM-WINDOW-REORDER.md) | Order of the records after alleles are trimmed |
| [SELECT-SUBSET-BGZF](SELECT-SUBSET-BGZF.md), [SELECT-STREAM](SELECT-STREAM.md), [SELECT-STREAM-BGZF](SELECT-STREAM-BGZF.md) | Compressed files, and output above 64 MiB before both had no limit |
| [SELECT-PAIR](SELECT-PAIR.md), [CSI-DOWNSTREAM-SELECT](CSI-DOWNSTREAM-SELECT.md) | `--rust-split-types`: SNPs and indels to two files in one run |

## VariantFiltration and VariantsToTable

| Page | About |
|---|---|
| [FILTRATION-POLICIES](FILTRATION-POLICIES.md), [GENOTYPE-FILTRATION](GENOTYPE-FILTRATION.md) | Site filters, genotype filters, missing values |
| [TABLE-ALLELE-DEPTH](TABLE-ALLELE-DEPTH.md), [TABLE-STREAM](TABLE-STREAM.md), [FILTER-ENUMERATION](FILTER-ENUMERATION.md) | Depth per allele, large tables, order of the FILTER values |

## Indexes, checks and intervals

| Page | About |
|---|---|
| [INDEX-STREAM](INDEX-STREAM.md), [VCF-CSI](VCF-CSI.md), [CSI-CAPACITY](CSI-CAPACITY.md) | IndexFeatureFile: TBI, and CSI for chromosomes over 512 Mb |
| [VALIDATE-VARIANTS](VALIDATE-VARIANTS.md), [VALIDATE-STREAM](VALIDATE-STREAM.md) | ValidateVariants |
| [COORDINATE-WINDOWS](COORDINATE-WINDOWS.md) | How intervals are padded, clipped and merged |

## RustVcfWorkflow

| Page | About |
|---|---|
| [NATIVE-VCF-WORKFLOW](NATIVE-VCF-WORKFLOW.md), [WORKFLOW-INSTALL](WORKFLOW-INSTALL.md) | The command, and a small example to run |
| [WORKFLOW-FILTERING](WORKFLOW-FILTERING.md), [GENOTYPE-ARRAYS-WORKFLOW](GENOTYPE-ARRAYS-WORKFLOW.md) | Filters inside the workflow |
| [WORKFLOW-STREAM](WORKFLOW-STREAM.md), [CSI-WORKFLOW](CSI-WORKFLOW.md), [BGZF-STREAM-INPUT](BGZF-STREAM-INPUT.md), [STREAM-INTERVALS](STREAM-INTERVALS.md), [STREAM-SAMPLE-WIDTH](STREAM-SAMPLE-WIDTH.md), [STREAM-GENOTYPE-FILTRATION](STREAM-GENOTYPE-FILTRATION.md), [STREAM-TRIMMING](STREAM-TRIMMING.md) | Large files |
| [VCF-WORKFLOW](VCF-WORKFLOW.md) | The same steps as separate commands |

## Records

[LICENSES](LICENSES.md) says where the code comes from. [SOURCE-RESEARCH](SOURCE-RESEARCH.md) and [DEPENDENCIES-AND-LICENSES](DEPENDENCIES-AND-LICENSES.md) are older working records, and [GATKRS-RENAME](GATKRS-RENAME.md) notes when the program got its name.
