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
  HaplotypeCaller       BAM or CRAM of one sample to GVCF or VCF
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
  MarkDuplicates        Mark PCR and optical duplicates in a BAM or CRAM
  CountReads            Count the reads of a BAM
  Pileup                Bases and qualities at each position of a BAM
  GetSampleName         Sample name of a BAM or SAM
  FastaReferenceMaker   Copy a reference, or regions of it

Only in gatkrs, not in GATK (Linux only):
  RustVcfWorkflow       Select, index, validate and tabulate a VCF in one go

Example:
  gatkrs HaplotypeCaller -R ref.fa -I S1.bam \\
    -O S1.g.vcf.gz -ERC GVCF --threads 4
  gatkrs CombineGVCFs -R ref.fa \\
    -V S1.g.vcf.gz -V S2.g.vcf.gz -O cohort.g.vcf.gz
  gatkrs GenotypeGVCFs -R ref.fa \\
    -V cohort.g.vcf.gz -O cohort.vcf.gz

Options can also come from a file, as in GATK: --arguments_file options.txt.
An option that is not supported stops the program with an error; it is never
ignored.

In a publication, please cite the official GATK4, not this program:
  Van der Auwera GA & O'Connor BD (2020), Genomics in the Cloud, O'Reilly
  Poplin R et al. (2017), bioRxiv 201178, https://doi.org/10.1101/201178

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
HaplotypeCaller - call the variants of one sample into a GVCF or a VCF

Usage: gatkrs HaplotypeCaller -R ref.fa -I sample.bam \\
         -O sample.g.vcf.gz -ERC GVCF [options]

Required:
  -R, --reference FILE  Reference FASTA with its .fai
  -I, --input FILE      BAM (.bai or .csi index) or CRAM 3.0/3.1 (.crai), one
                        sample; a CRAM needs the reference it was written with.
                        Repeat it, or name a .list file, for a sample whose
                        reads are in several files
  -O, --output FILE     .g.vcf.gz (its index is written too) or .g.vcf

Options (GATK's names and defaults):
  -ERC, --emit-ref-confidence MODE
                        GVCF for CombineGVCFs and GenotypeGVCFs, BP_RESOLUTION
                        for one record per position, or NONE (default): a VCF
                        of this sample's variants alone
  -stand-call-conf X    Without -ERC GVCF: lowest QUAL to report (default 30)
  -L, --intervals REGION
                        chr1, chr1:1-10000000, or a .bed, .interval_list or
                        .list file; can be repeated. Also -XL, -ip, -ixp, -isr
  -D, --dbsnp FILE      Known variants: a VCF whose IDs are written, with DB
  --alleles FILE        A VCF with alleles to call in any case
  --output-mode MODE    Without -ERC GVCF: EMIT_ALL_CONFIDENT_SITES or
                        EMIT_ALL_ACTIVE_SITES also write assembled sites
                        that are like the reference
  -DF, --disable-read-filter NAME
                        Do without one of GATK's default read filters, such as
                        NotDuplicateReadFilter for GBS or amplicon reads
  -RF, --read-filter NAME
                        Use another read filter of GATK too; -XRF inverts it
  -ploidy, --sample-ploidy N
                        Ploidy of the sample, 1 to 20 (default 2). Keep 2 for
                        an allopolyploid such as bread wheat, whose subgenomes
                        are separate chromosomes in the reference
  --threads N           Threads (default 1); the output stays the same
  -OVI false            Do not write the index
  --seconds-between-progress-updates N
                        How often to tell how far the run is (default 10);
                        --QUIET for never
  -mmq, --minimum-mapping-quality N
                        Ignore reads below this mapping quality (default 20)
  -mbq, --min-base-quality-score N
                        Lowest base quality used (default 10)
  --max-reads-per-alignment-start N
                        Reads kept per start position, 0 for all (default 50)
  --kmer-size N         Assembly k-mer sizes, repeated (default 10 and 25)
  --min-pruning N       Lowest k-mer count kept in the graph (default 2)
  --pcr-indel-model M   NONE, HOSTILE, AGGRESSIVE or CONSERVATIVE (default)
  -GQB, --gvcf-gq-bands N
                        Upper bounds of the GQ bands, repeated (default 1 to
                        60, 70, 80, 90, 99)
  --max-alternate-alleles N
                        Alternate alleles kept per site (default 6)
  --heterozygosity X    Prior for SNPs (default 0.001)
  --indel-heterozygosity X
                        Prior for indels (default 0.000125)

About 50 more of GATK's options, from --active-probability-threshold to the
--smith-waterman-* scores, are listed in docs/ARGUMENTS.md with what each
does here. Options that change nothing in GATK's output (--tmp-dir,
--java-options and others) are taken and left alone. Options gatkrs
does not have yet are taken only at GATK's default value.

Example:
  gatkrs HaplotypeCaller -R ref.fa -I S1.bam \\
    -O S1.g.vcf.gz -ERC GVCF --threads 4",
    ),
    (
        "CombineGVCFs",
        "\
CombineGVCFs - merge the GVCFs of several samples into one GVCF

Usage: gatkrs CombineGVCFs -R ref.fa \\
         -V S1.g.vcf.gz -V S2.g.vcf.gz ... -O cohort.g.vcf.gz [options]

Required:
  -R, --reference FILE  Reference FASTA with its .fai
  -V, --variant FILE    A GVCF of HaplotypeCaller or CombineGVCFs, repeated for
                        each file; or a .list or .args file with one path per
                        line
  -O, --output FILE     .g.vcf.gz (its index is written too) or .g.vcf

Options (GATK's names and defaults):
  -L, --intervals REGION
                        chr1, chr1:1-10000000, or a .bed, .interval_list or
                        .list file; can be repeated. Also -XL, -ip, -ixp, -isr
  --threads N           Threads (default 1); the output stays the same
  -OVI false            Do not write the index
  --seconds-between-progress-updates N
                        How often to tell how far the run is (default 10);
                        --QUIET for never
  --break-bands-at-multiples-of N
                        Cut the reference blocks at every multiple of N, so
                        that parts of the genome can be genotyped alone
  --convert-to-base-pair-resolution
                        A record for every position
  --variant-output-filtering MODE
                        STARTS_IN, ENDS_IN, OVERLAPS or CONTAINED: only the
                        records that lie so to -L
  -OVM true             Also write out.g.vcf.gz.md5
  --add-output-vcf-command-line false
                        Leave the command line out of the header

A sample can be in several files, one for each chromosome for example.
Samples are written in the order of their names. docs/ARGUMENTS.md lists
all of GATK's options and what each does here.

Example:
  gatkrs CombineGVCFs -R ref.fa -V gvcfs.list \\
    -O cohort.g.vcf.gz --threads 4",
    ),
    (
        "GenotypeGVCFs",
        "\
GenotypeGVCFs - genotype all samples of a GVCF together into a VCF

Usage: gatkrs GenotypeGVCFs -R ref.fa \\
         -V cohort.g.vcf.gz -O cohort.vcf.gz [options]

Required:
  -R, --reference FILE  Reference FASTA with its .fai
  -V, --variant FILE    One GVCF, of CombineGVCFs or of a single sample. Or
                        several (repeat -V, or a .list file with one path per
                        line): merged on the way, with the same result as
                        CombineGVCFs first, in less time and without its file.
                        Only in gatkrs; GATK takes one
  -O, --output FILE     .vcf.gz (its index is written too) or .vcf

Options (GATK's names and defaults):
  -L, --intervals REGION
                        chr1, chr1:1-10000000, or a .bed, .interval_list or
                        .list file; can be repeated. Also -XL, -ip, -ixp, -isr
  -all-sites, --include-non-variant-sites
                        Also write the sites without a variant, as pi and dxy
                        need them; the file is much larger
  -stand-call-conf X    Lowest QUAL to report a site (default 30)
  --max-alternate-alleles N
                        Alternate alleles kept per site (default 6)
  --heterozygosity X    Prior for SNPs (default 0.001)
  --indel-heterozygosity X
                        Prior for indels (default 0.000125)
  --heterozygosity-stdev X
                        Standard deviation of the priors (default 0.01)
  -D, --dbsnp FILE      Known variants: a VCF whose IDs are written, with DB
  --only-output-calls-starting-in-intervals
                        Only records that start within -L
  --sites-only-vcf-output
                        Leave out the genotypes
  --threads N           Threads (default 1); the output stays the same
  -OVI false            Do not write the index
  --seconds-between-progress-updates N
                        How often to tell how far the run is (default 10);
                        --QUIET for never
  -OVM true             Also write out.vcf.gz.md5
  --add-output-vcf-command-line false
                        Leave the command line out of the header

The ploidy is read from the GVCF. docs/ARGUMENTS.md lists all of GATK's
options and what each does here.

Example:
  gatkrs GenotypeGVCFs -R ref.fa -V cohort.g.vcf.gz \\
    -O cohort.vcf.gz --threads 4",
    ),
    (
        "SelectVariants",
        "\
SelectVariants - write the chosen records of a VCF to a new VCF

Usage: gatkrs SelectVariants -V in.vcf.gz -O out.vcf.gz [options]

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -O, --output FILE     .vcf or .vcf.gz; a .vcf.gz gets a .tbi index, or a .csi
                        if a chromosome is over 512 Mb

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
  -ip N, -ixp N         Padding around the regions of -L and of -XL
  -isr UNION|INTERSECTION
                        How several -L combine (default UNION)
  -fraction, --select-random-fraction F
                        Keep about this share of the sites, the same ones as
                        GATK picks
  --max-nocall-number N, --max-nocall-fraction F
                        Drop sites with more ./. among the chosen samples
  --max-filtered-genotypes N, --min-filtered-genotypes N,
  --max-fraction-filtered-genotypes F, --min-fraction-filtered-genotypes F
                        Bounds on the genotypes with a filter in FT
  --ignore-non-ref-in-types
                        Ignore <NON_REF> when telling the type
  --exclude-non-variants
                        Drop sites where none of the samples has a variant
  -select, --select EXPR
                        Keep sites where EXPR holds, as in \"QD > 10.0\",
                        \"vc.isSNP() && QUAL > 100.0\" or
                        \"vc.getGenotype('S1').isHet()\"; with several, one
                        is enough. docs/JOINT-VCF-FILTERING.md has the words
  -select-genotype, --select-genotype-expressions EXPR
                        Keep sites where a sample fulfils EXPR: \"GQ > 50\"
  --invertSelect        Keep the sites that -select would drop
  -jexl-first, --apply-jexl-filters-first
                        Try the expressions before -sn and the allele options

Which samples and alleles:
  -sn, --sample-name NAME
                        Keep this sample (or those of a .list file); can be
                        repeated. AC, AF, AN and DP are counted anew
  -xl-sn, --exclude-sample-name NAME
                        Leave this sample out (or those of a .list file)
  --allow-nonoverlapping-command-line-samples
                        Skip names of -sn that the VCF does not have
  --remove-unused-alternates
                        Drop alternate alleles that none of the samples has
  --set-filtered-gt-to-nocall
                        Genotypes with a filter in FT become ./.
  --keep-original-ac, --keep-original-dp
                        Keep the old counts as AC_Orig, AF_Orig, AN_Orig and
                        DP_Orig
  --preserve-alleles    Keep the bases that the alleles share after subsetting
  -DA, --drop-info-annotation KEY, -DGA, --drop-genotype-annotation KEY
                        Leave out an INFO field or a FORMAT field
  --sites-only-vcf-output
                        Leave out the genotypes

Other:
  -R, --reference FILE  Take the contigs of the header from its .fai and .dict
  --suppress-reference-path
                        Write only the name of the reference in the header
  --fail-on-unsorted-genotype
                        Stop if the samples are not in alphabetical order
  -OVM, --create-output-variant-md5
                        Also write the .md5 of the output
  -OVI, --create-output-variant-index false
                        Write no index
  --add-output-vcf-command-line false
                        Leave this command out of the header
  --rust-stream-output true
                        Linux: fail if the output exists already

Example:
  gatkrs SelectVariants -V cohort.vcf.gz -O subset.vcf.gz -sn S1 -sn S2 \\
    --exclude-non-variants --remove-unused-alternates

SNPs and indels to two files in one run (--rust-split-types):
  docs/SELECT-PAIR.md",
    ),
    (
        "VariantFiltration",
        "\
VariantFiltration - mark sites or genotypes that fail a threshold

Usage: gatkrs VariantFiltration -V in.vcf.gz -O out.vcf.gz \\
         --filter-expression 'QD < 2.0' --filter-name QD2 [more pairs]

Required:
  -V, --variant FILE    .vcf, or .vcf.gz with its index
  -O, --output FILE     .vcf or .vcf.gz; a .vcf.gz gets a .tbi index, or a .csi
                        if a chromosome is over 512 Mb

Site filters:
  -filter, --filter-expression EXPR, --filter-name NAME
                        EXPR compares QUAL or INFO fields with numbers or texts,
                        or asks vc.isSNP() and the like, joined by &&, ||, !
                        and parentheses:
                        'QD < 2.0 || FS > 60.0 && !(MQ > 40.0)'
                        Write 2.0, not 2, for fields that are not integers.
                        As in GATK, a missing field ends the whole expression
  -invfilter, --invert-filter-expression
  --invalidate-previous-filters
  --missing-values-evaluate-as-failing

Genotype filters, written to FT:
  -G-filter, --genotype-filter-expression EXPR
  -G-filter-name, --genotype-filter-name NAME
                        The same with DP, GQ, isHet, isHom, isHomRef, isHomVar
                        and fields of FORMAT: 'DP < 5 || isHet == 1 && GQ < 20'
  -invG-filter, --invert-genotype-filter-expression true|false
  --set-filtered-genotype-to-no-call
                        Genotypes with a filter become ./.; AC, AF and AN are
                        counted anew

SNP clusters:
  -window, --cluster-window-size N
                        Mark SnpCluster where -cluster SNPs lie within N bases
  -cluster, --cluster-size N
                        At least 2; default 3

Other:
  -L, -XL, -ip, -ixp, -isr
                        Write only the records in these regions, as in
                        SelectVariants
  --sites-only-vcf-output
                        Leave out the genotypes
  -OVM, --create-output-variant-md5
                        Also write the .md5 of the output
  -R, --reference FILE  Only checked against the contigs of the VCF
  -OVI, --create-output-variant-index false
                        Write no index
  --add-output-vcf-command-line false
                        Leave this command out of the header
  --rust-stream-output true
                        Linux: fail if the output exists already

Example:
  gatkrs VariantFiltration -V snps.vcf.gz -O snps.marked.vcf.gz \\
    --filter-expression 'QD < 2.0' --filter-name QD2 \\
    --filter-expression 'FS > 60.0' --filter-name FS60",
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
  -R, -OVI, -OVM, --add-output-vcf-command-line, --sites-only-vcf-output
                        Taken as in GATK; they do not change the table
  --rust-stream-output true
                        Linux: never replace a file; -O must end in .tsv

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

Usage: gatkrs GatherVcfs -I part1.vcf.gz -I part2.vcf.gz ... -O whole.vcf.gz

Required:
  -I, --INPUT FILE      A part, .vcf or .vcf.gz; repeated in genome order. All
                        parts need the same header
  -O, --OUTPUT FILE     .vcf or .vcf.gz. As in GATK, .vcf.gz parts joined into
                        a .vcf.gz get no index; run IndexFeatureFile afterwards

Options:
  --CREATE_INDEX false  Needed if a part or the output is a plain .vcf, for
                        which GATK would write an index
  -RI, --REORDER_INPUT_BY_FIRST_VARIANT true
                        Put the parts in the order of their first record
  --COMPRESSION_LEVEL N 0 to 9 (default 2)

Example:
  gatkrs GatherVcfs -I chr1.vcf.gz -I chr2.vcf.gz -O all.vcf.gz",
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
        "MarkDuplicates",
        "\
MarkDuplicates - mark PCR and optical duplicate reads (Picard 3.5.0)

Usage: gatkrs MarkDuplicates -I in.bam -O marked.bam -M metrics.txt [options]

Writes the records and metrics file as GATK 4.7.0.0 does. The input is sorted
by coordinate or by read name (queryname); the output is always BAM.

Required:
  -I, --INPUT FILE      BAM, or CRAM with -R. Repeat it, or name a .list file,
                        for a sample whose reads are in several files: they
                        are merged on the way
  -O, --OUTPUT FILE     BAM with the duplicates marked
  -M, --METRICS_FILE FILE
                        Duplication metrics and histograms

Options (GATK's names; a boolean takes true or false, or nothing for true):
  -R, --REFERENCE_SEQUENCE FILE
                        FASTA with .fai, needed for CRAM
  --REMOVE_DUPLICATES   Leave the duplicates out             (false)
  --REMOVE_SEQUENCING_DUPLICATES
                        Leave the optical duplicates out     (false)
  --TAGGING_POLICY P    DontTag, OpticalOnly or All: the DT tag  (DontTag)
  --CLEAR_DT            Remove DT tags already in the input  (true)
  --TAG_DUPLICATE_SET_MEMBERS
                        Add DS and DI tags to duplicate sets (false)
  --ADD_PG_TAG_TO_READS Set PG on each read to the new @PG    (true)
  -DS, --DUPLICATE_SCORING_STRATEGY S
                        SUM_OF_BASE_QUALITIES, TOTAL_MAPPED_REFERENCE_LENGTH
                        or RANDOM                (SUM_OF_BASE_QUALITIES)
  --READ_NAME_REGEX R   The default, or null to find no optical duplicates
  --OPTICAL_DUPLICATE_PIXEL_DISTANCE N                       (100)
  --MAX_OPTICAL_DUPLICATE_SET_SIZE N                         (300000)
  -ASO, --ASSUME_SORT_ORDER O
                        coordinate or queryname, whatever the header says
  -AS, --ASSUME_SORTED  Same as -ASO coordinate              (false)
  -PG, --PROGRAM_RECORD_ID ID                                (MarkDuplicates)
  -PG_VERSION, -PG_COMMAND, -PG_NAME TEXT
                        Fields of the new @PG line
  -CO, --COMMENT TEXT   Add a @CO line; can be repeated
  --COMPRESSION_LEVEL N 0 to 9                               (2)
  --CREATE_INDEX        Also write out.bai (out.bam.csi for a reference
                        longer than 512 Mb)                  (false)
  --CREATE_MD5_FILE     Also write out.bam.md5               (false)
  --VALIDATION_STRINGENCY V
                        STRICT stops at a malformed read, LENIENT prints it
                        and goes on, SILENT does not check   (STRICT)

Accepted and without effect here: --TMP_DIR, --MAX_RECORDS_IN_RAM and the
other memory and temporary-file settings, --VERBOSITY, --QUIET,
--USE_JDK_DEFLATER, --USE_JDK_INFLATER.
Not supported (stop with an error unless off): barcodes and UMIs
(--BARCODE_TAG, --MOLECULAR_IDENTIFIER_TAG, --DUPLEX_UMI), --FLOW_MODE, a
custom --READ_NAME_REGEX, SAM input, SAM or CRAM output, and
read groups with a DT (date) field.

Example:
  gatkrs MarkDuplicates -I S1.sorted.bam -O S1.markdup.bam \\
    -M S1.markdup.metrics.txt --CREATE_INDEX true",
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
];

#[cfg(test)]
mod tests {
    use super::*;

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

    /// Every tool has a help text and is listed, and no help is left without its tool.
    #[test]
    fn every_tool() {
        for (name, _) in crate::tools::TOOLS {
            let text = tool(name).unwrap_or_else(|| panic!("no help for {name}"));
            assert!(text.starts_with(&format!("{name} - ")));
            assert!(text.contains(&format!("Usage: gatkrs {name} ")));
            assert!(MAIN.contains(&format!("\n  {name} ")), "{name} not listed");
        }
        assert_eq!(crate::tools::TOOLS.len(), TOOLS.len());
        assert!(tool("Mutect2").is_none());
    }
}
