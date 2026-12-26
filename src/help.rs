//! Command-line help. Plain ASCII and at most 80 columns, so that it reads the
//! same in every terminal, whatever its width and encoding.

pub const MAIN: &str = concat!(
    "gatkrs ",
    env!("CARGO_PKG_VERSION"),
    " - a Rust program that follows GATK 4.7.0.0 (a subset of its tools)

Usage: gatkrs <Tool> [options]
       gatkrs <Tool> --help     options and an example of one tool
       gatkrs --version

From reads to a multi-sample VCF:
  HaplotypeCaller       BAM or CRAM of one sample to GVCF
  CombineGVCFs          GVCFs of several samples to one GVCF
  GenotypeGVCFs         GVCF to VCF with the genotypes of all samples

VCF files:
  SelectVariants        Keep SNPs, indels, samples, regions or passing sites
  VariantFiltration     Mark sites or genotypes that fail a threshold
  VariantsToTable       Write chosen fields as a tab-separated table
  CountVariants         Count the records
  ValidateVariants      Check a VCF against its reference
  GatherVcfs            Join the parts of one VCF, in order
  IndexFeatureFile      Write the .tbi or .csi index of a .vcf.gz
  MakeVcfSampleNameMap  List sample names with their files

Reads and reference:
  CountReads            Count the reads of a BAM
  Pileup                Bases and qualities at each position of a BAM
  GetSampleName         Sample name of a BAM or SAM
  FastaReferenceMaker   Copy a reference, or regions of it

Only in gatkrs, not in GATK (Linux only):
  RustVcfWorkflow       Select, index, validate and tabulate a VCF in one go
  RustRegionBatch       Experimental: many small regions with one reference

Example:
  gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I S1.bam \\
    -O S1.g.vcf.gz -ERC GVCF --threads 4
  gatkrs CombineGVCFs --rust-mode general -R ref.fa \\
    -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz
  gatkrs GenotypeGVCFs --rust-mode general -R ref.fa \\
    -V cohort.g.vcf.gz -O cohort.vcf.gz

These three tools need --rust-mode general. An option that is not supported
stops the program with an error; it is never ignored.
More examples, and what was compared with GATK (English and Chinese):
  https://github.com/yukaiquan/gatk-rs"
);

/// Help of one tool, or `None` when there is no such tool.
pub fn tool(name: &str) -> Option<&'static str> {
    TOOLS.iter().find(|t| t.0 == name).map(|t| t.1)
}

const TOOLS: &[(&str, &str)] = &[
    (
        "HaplotypeCaller",
        "\
HaplotypeCaller - call the variants of one sample into a GVCF

Usage: gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I sample.bam \\
         -O sample.g.vcf.gz -ERC GVCF [options]

Required:
  --rust-mode general   The mode for ordinary data
  -R, --reference FILE  Reference FASTA with its .fai
  -I, --input FILE      BAM (.bai or .csi index) or CRAM 3.0/3.1 (.crai), one
                        sample; a CRAM needs the reference it was written with
  -O, --output FILE     .g.vcf.gz (its index is written too) or .g.vcf
  -ERC MODE             GVCF, or BP_RESOLUTION for one record per position

Options:
  -L, --intervals REGION
                        chr1 or chr1:1-10000000; can be repeated
  -ploidy, --sample-ploidy N
                        Ploidy of the sample, 1 to 20 (default 2). Keep 2 for
                        an allopolyploid such as oat or wheat, whose subgenomes
                        are separate chromosomes in the reference
  --threads N           Threads (default 1); the output stays the same
  --minimum-mapping-quality N
                        Ignore reads below this mapping quality (default 20)
  --max-reads-per-alignment-start N
                        Reads kept per start position, 0 for all (default 50)
  --max-alternate-alleles N
                        Alternate alleles kept per site (default 6)
  --heterozygosity X    Prior for SNPs (default 0.001)
  --indel-heterozygosity X
                        Prior for indels (default 0.000125)

Example:
  gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I S1.bam \\
    -O S1.g.vcf.gz -ERC GVCF --threads 4

Older experimental modes for tiny test cases (--rust-experimental true):
  docs/HAPLOTYPE-EXPERIMENTAL.md",
    ),
    (
        "CombineGVCFs",
        "\
CombineGVCFs - merge the GVCFs of several samples into one GVCF

Usage: gatkrs CombineGVCFs --rust-mode general -R ref.fa \\
         -V S1.g.vcf.gz -V S2.g.vcf.gz ... -O cohort.g.vcf.gz [options]

Required:
  --rust-mode general   The mode for ordinary data
  -R, --reference FILE  Reference FASTA with its .fai
  -V, --variant FILE    A GVCF of HaplotypeCaller or CombineGVCFs, repeated for
                        each file; or a .list or .args file with one path per
                        line
  -O, --output FILE     .g.vcf.gz (its index is written too) or .g.vcf

Options:
  -L, --intervals REGION
                        chr1 or chr1:1-10000000; can be repeated
  --threads N           Threads (default 1); the output stays the same

Samples are written in the order of their names.

Example:
  gatkrs CombineGVCFs --rust-mode general -R ref.fa -V gvcfs.list \\
    -O cohort.g.vcf.gz --threads 4

Older experimental modes for tiny test cases (--rust-experimental true):
  docs/COMBINE-EXPERIMENTAL.md",
    ),
    (
        "GenotypeGVCFs",
        "\
GenotypeGVCFs - genotype all samples of a GVCF together into a VCF

Usage: gatkrs GenotypeGVCFs --rust-mode general -R ref.fa \\
         -V cohort.g.vcf.gz -O cohort.vcf.gz [options]

Required:
  --rust-mode general   The mode for ordinary data
  -R, --reference FILE  Reference FASTA with its .fai
  -V, --variant FILE    One GVCF, of CombineGVCFs or of a single sample
  -O, --output FILE     .vcf.gz (its index is written too) or .vcf

Options:
  -L, --intervals REGION
                        chr1 or chr1:1-10000000; can be repeated
  -stand-call-conf X    Lowest QUAL to report a site (default 30)
  --max-alternate-alleles N
                        Alternate alleles kept per site (default 6)
  --heterozygosity X    Prior for SNPs (default 0.001)
  --indel-heterozygosity X
                        Prior for indels (default 0.000125)
  --heterozygosity-stdev X
                        Standard deviation of the priors (default 0.01)
  --threads N           Threads (default 1); the output stays the same

The ploidy is read from the GVCF.

Example:
  gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz \\
    -O cohort.vcf.gz --threads 4

Older experimental modes for tiny test cases (--rust-experimental true):
  docs/GENOTYPE-EXPERIMENTAL.md",
    ),
    (
        "SelectVariants",
        "\
SelectVariants - write the chosen records of a VCF to a new VCF

Usage: gatkrs SelectVariants -V in.vcf.gz -O out.vcf.gz [options] \\
         -OVI false --add-output-vcf-command-line false

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -O, --output FILE     .vcf or .vcf.gz
  -OVI false            No index is written; run IndexFeatureFile afterwards
  --add-output-vcf-command-line false

Which sites:
  -select-type TYPE     Keep SNP, INDEL, MIXED, MNP, SYMBOLIC or NO_VARIATION;
                        can be repeated
  -xl-select-type TYPE  Drop this type; can be repeated
  --exclude-filtered    Drop sites that failed a filter
  --restrict-alleles-to BIALLELIC|MULTIALLELIC|ALL
  --min-indel-size N, --max-indel-size N
                        Limits on the length of indels
  -ids, --keep-ids ID   Keep only these IDs (or a .list file)
  -xl-ids, --exclude-ids ID
                        Drop these IDs (or a .list file)
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file
  -XL, --exclude-intervals REGION
  --ignore-non-ref-in-types
                        Ignore <NON_REF> when telling the type
  --sites-only-vcf-output
                        Leave out the genotypes
  --exclude-non-variants
                        Drop sites without a called variant; needs
                        --sites-only-vcf-output

Which samples (GenotypeGVCFs output is not accepted for these yet):
  -sn, --sample-name NAME
                        Keep this sample; can be repeated
  --remove-unused-alternates
  --set-filtered-gt-to-nocall
  --keep-original-ac, --keep-original-dp

Other:
  -R, --reference FILE  Check REF against this FASTA; whole files only
  --rust-stream-output true
                        Linux: allow more than 64 MiB of output

Example:
  gatkrs SelectVariants -V cohort.vcf.gz -O snps.vcf.gz -select-type SNP \\
    -OVI false --add-output-vcf-command-line false

SNPs and indels to two files in one run (--rust-split-types):
  docs/SELECT-PAIR.md",
    ),
    (
        "VariantFiltration",
        "\
VariantFiltration - mark sites or genotypes that fail a threshold

Usage: gatkrs VariantFiltration -V in.vcf.gz -O out.vcf.gz \\
         --filter-expression 'QD < 2.0' --filter-name QD2 [more pairs] \\
         -OVI false --add-output-vcf-command-line false

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -O, --output FILE     .vcf or .vcf.gz
  -OVI false            No index is written; run IndexFeatureFile afterwards
  --add-output-vcf-command-line false
  One or more pairs of an expression and a name

Site filters:
  --filter-expression EXPR, --filter-name NAME
                        EXPR is FIELD OP NUMBER, with spaces. FIELD: QUAL, QD,
                        FS, SOR, MQ, MQRankSum, ReadPosRankSum or DP.
                        OP: <, <=, > or >=
  --invert-filter-expression
  --invalidate-previous-filters
  --missing-values-evaluate-as-failing

Genotype filters, written to FT:
  --genotype-filter-expression EXPR, --genotype-filter-name NAME
                        EXPR compares DP or GQ, or is 'isHet == 1'
  --invert-genotype-filter-expression true|false

The output can be at most 64 MiB uncompressed. For more, run GenotypeGVCFs by
region with -L and filter each part.

Example:
  gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \\
    --filter-expression 'QD < 2.0' --filter-name QD2 \\
    --filter-expression 'FS > 60.0' --filter-name FS60 \\
    -OVI false --add-output-vcf-command-line false",
    ),
    (
        "VariantsToTable",
        "\
VariantsToTable - write fields of a VCF as a tab-separated table

Usage: gatkrs VariantsToTable -V in.vcf.gz -O out.tsv -F CHROM -F POS [options]

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -O, --output FILE     The table

Options:
  -F, --fields NAME     A column per site; can be repeated. CHROM, POS, ID, REF,
                        ALT, QUAL, FILTER, any INFO name, a prefix such as AC*,
                        or TYPE, TRANSITION, HET, HOM-REF, HOM-VAR, NO-CALL,
                        VAR, NSAMPLES, NCALLED, MULTI-ALLELIC, EVENTLENGTH
  -GF, --genotype-fields NAME
                        A column per sample; can be repeated. GT, AD, DP, GQ, PL
                        or another FORMAT name
  Without -F and -GF, every field in the header is written.
  -raw, --show-filtered Include sites that failed a filter
  -SMA, --split-multi-allelic
                        One row per alternate allele
  -ASGF AD              With -SMA: depths of the reference and that allele
  --moltenize           Long format, one value per row
  -EMD, --error-if-missing-data
                        Stop when a field is missing
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file
  -XL, --exclude-intervals REGION
  -ip N, -ixp N         Padding around the regions of -L and of -XL
  -isr UNION|INTERSECTION
                        How several -L combine (default UNION)
  --rust-stream-output true
                        Linux: allow more than 64 MiB; -O must end in .tsv

Example:
  gatkrs VariantsToTable -V snps.vcf.gz -O snps.tsv \\
    -F CHROM -F POS -F REF -F ALT -F QD -GF GT -GF DP",
    ),
    (
        "CountVariants",
        "\
CountVariants - count the records of a VCF

Usage: gatkrs CountVariants -V in.vcf.gz [-O count.txt] [options]

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index

Options:
  -O, --output FILE     Also write the number to this file
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file;
                        can be repeated
  -XL, --exclude-intervals REGION
  -ip, --interval-padding N
                        Padding around the regions of -L
  -ixp, --interval-exclusion-padding N
                        Padding around the regions of -XL
  -isr, --interval-set-rule UNION|INTERSECTION
                        How several -L combine (default UNION)
  --rust-allow-unindexed-compressed
                        Accept a .vcf.gz without an index

Example:
  gatkrs CountVariants -V cohort.vcf.gz -L chr1:1-20000",
    ),
    (
        "ValidateVariants",
        "\
ValidateVariants - check a VCF, and its REF alleles against the reference

Usage: gatkrs ValidateVariants -V in.vcf.gz -R ref.fa [options]

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -R, --reference FILE  Reference FASTA with its .fai and .dict. Without it, add
                        -Xtype REF -Xtype IDS

Options:
  --dbsnp FILE          Check the IDs against this VCF of known sites
  -Xtype, --validation-type-to-exclude TYPE
                        Skip REF, IDS, ALLELES or CHR_COUNTS; can be repeated
  --do-not-validate-filtered-records
  --rust-stream-output true
                        Linux: for large files

GenotypeGVCFs output is not accepted yet. See docs/VALIDATE-VARIANTS.md

Example:
  gatkrs ValidateVariants -V in.vcf.gz -R ref.fa",
    ),
    (
        "GatherVcfs",
        "\
GatherVcfs - join the parts of one VCF

Usage: gatkrs GatherVcfs -I part1.vcf.gz -I part2.vcf.gz ... -O whole.vcf.gz \\
         --CREATE_INDEX false

Required:
  -I, --INPUT FILE      A part, .vcf or .vcf.gz; repeated in genome order. All
                        parts need the same header; nothing is sorted
  -O, --OUTPUT FILE     .vcf or .vcf.gz
  --CREATE_INDEX false  No index is written; run IndexFeatureFile afterwards

Example:
  gatkrs GatherVcfs -I chr1.vcf.gz -I chr2.vcf.gz -O all.vcf.gz \\
    --CREATE_INDEX false",
    ),
    (
        "IndexFeatureFile",
        "\
IndexFeatureFile - write the index of a compressed VCF

Usage: gatkrs IndexFeatureFile -I in.vcf.gz [options]

Required:
  -I, --input FILE      A .vcf.gz or .g.vcf.gz compressed with bgzip

Options:
  -O, --output FILE     The index (default: the input name plus .tbi or .csi)
                        It must not exist yet. A .tbi name asks for TBI
  --rust-index-format TBI|CSI
                        Default: TBI, or CSI when TBI cannot hold the file
                        (positions over 512 Mb, over a million records)

Example:
  gatkrs IndexFeatureFile -I snps.vcf.gz",
    ),
    (
        "MakeVcfSampleNameMap",
        "\
MakeVcfSampleNameMap - list sample names with their files

Usage: gatkrs MakeVcfSampleNameMap -I S1.vcf.gz -I S2.vcf.gz ... -O map.tsv

Required:
  -I, --INPUT FILE      A VCF or GVCF with one sample; can be repeated
  -O, --OUTPUT FILE     The map: sample name, tab, file

Example:
  gatkrs MakeVcfSampleNameMap -I S1.g.vcf.gz -I S2.g.vcf.gz -O map.tsv",
    ),
    (
        "CountReads",
        "\
CountReads - count the reads of a BAM

Usage: gatkrs CountReads -I in.bam [-O count.txt] [options]

Required:
  -I, --input FILE      BAM; -L also needs its .bai or .csi

Options:
  -O, --output FILE     Also write the number to this file
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file;
                        can be repeated
  -RF, --read-filter NAME
                        MappingQualityReadFilter, with
                          --minimum-mapping-quality N
                          --maximum-mapping-quality N
                        MappingQualityAvailableReadFilter
                        ReadLengthReadFilter, with
                          --min-read-length N
                          --max-read-length N (required)

Example:
  gatkrs CountReads -I S1.bam -L chr1:1-20000",
    ),
    (
        "Pileup",
        "\
Pileup - bases and qualities at each position of a BAM

Usage: gatkrs Pileup -I in.bam -O pileup.txt [-R ref.fa] [options]

Required:
  -I, --input FILE      BAM of one sample; -L also needs its .bai or .csi
  -O, --output FILE     The pileup, at most 64 MiB

Options:
  -R, --reference FILE  Reference FASTA with its .fai and .dict, to show the
                        reference base
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file;
                        can be repeated
  -RF, --read-filter NAME
                        As in CountReads; see gatkrs CountReads --help

Example:
  gatkrs Pileup -I S1.bam -R ref.fa -O pileup.txt -L chr1:1000-2000",
    ),
    (
        "GetSampleName",
        "\
GetSampleName - write the sample name of a BAM or SAM

Usage: gatkrs GetSampleName -I in.bam -O sample.txt [options]

Required:
  -I, --input FILE      BAM or SAM
  -O, --output FILE     The file for the name

Options:
  -encode, --use-url-encoding
                        Write special characters as in a web address

Example:
  gatkrs GetSampleName -I S1.bam -O sample.txt",
    ),
    (
        "FastaReferenceMaker",
        "\
FastaReferenceMaker - copy a reference, or regions of it

Usage: gatkrs FastaReferenceMaker -R ref.fa -O part.fa [options]

Required:
  -R, --reference FILE  Reference FASTA with its .fai and .dict
  -O, --output FILE     The new FASTA. Its .fai and .dict are written too; none
                        of the three may exist yet

Options:
  -L, --intervals REGION
                        chr1, chr1:1-1000, or a .bed or .interval_list file;
                        can be repeated
  --line-width N        Bases per line (default 60)

Example:
  gatkrs FastaReferenceMaker -R ref.fa -O part.fa -L chr1:1001-3000",
    ),
    (
        "RustVcfWorkflow",
        "\
RustVcfWorkflow - select, index, validate and tabulate a VCF in one go
(only in gatkrs, not in GATK; Linux only)

Usage: gatkrs RustVcfWorkflow -V in.vcf.gz -O new-directory --sample NAME \\
         [options]

Required:
  -V, --variant FILE    .vcf.gz with its index
  -O, --output-directory DIR
                        A directory that does not exist yet
  --sample NAME         Keep this sample; can be repeated

Options:
  --interval REGION, --exclude-interval REGION
                        Can be repeated
  --reference FILE      Check REF against this FASTA
  --known-sites FILE    Check the IDs against this VCF
  --filter-expression EXPR, --filter-name NAME
  --genotype-filter-expression EXPR, --genotype-filter-name NAME
                        As in VariantFiltration
  --set-filtered-gt-to-nocall true|false
  --remove-unused-alternates true|false
  --show-filtered       Keep filtered sites in the table
  --include-id          Add the ID column to the table
  --rust-stream-output true|false
                        For large files
  --rust-index-format TBI|CSI

See docs/NATIVE-VCF-WORKFLOW.md",
    ),
    (
        "RustRegionBatch",
        "\
RustRegionBatch - merge and genotype many small regions with one reference
(experimental; only in gatkrs, not in GATK; Linux only)

Usage: gatkrs RustRegionBatch --rust-experimental true -R ref.fa \\
         --manifest requests.tsv

Required:
  --rust-experimental true
  -R FILE               Reference FASTA
  --manifest FILE       Tab-separated, with the header: first, second, output.
                        1 to 32 rows of absolute paths: two region GVCFs and a
                        new directory

Each directory gets merged.g.vcf and final.vcf. Exit status: 0 when all rows
succeed, 2 when a row fails (the others stay), 1 for wrong options.

See docs/REGION-BATCH-CLI.md",
    ),
];

#[cfg(test)]
mod tests {
    use super::*;
    const DISPATCH: &str = include_str!("main.rs");

    #[test]
    fn plain_and_narrow() {
        for (name, text) in TOOLS.iter().copied().chain([("gatkrs", MAIN)]) {
            assert!(text.is_ascii(), "{name}");
            assert!(!text.contains('\t'), "{name}");
            for line in text.lines() {
                assert!(line.len() <= 80, "{name}: {line}");
            }
        }
    }

    /// Every tool that main.rs dispatches has a help text and is listed.
    #[test]
    fn every_tool() {
        let mut found = 0;
        for part in DISPATCH.split("if args[0] ").skip(1) {
            let name = part.split('"').nth(1).unwrap();
            let text = tool(name).unwrap_or_else(|| panic!("no help for {name}"));
            assert!(text.starts_with(&format!("{name} - ")));
            assert!(text.contains(&format!("Usage: gatkrs {name} ")));
            assert!(MAIN.contains(&format!("\n  {name} ")), "{name} not listed");
            found += 1;
        }
        assert_eq!(found, TOOLS.len());
        assert!(tool("Mutect2").is_none());
    }
}
