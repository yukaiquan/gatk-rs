# Options of GATK and gatkrs, command by command

Every option that GATK 4.7.0.0 lists in `--help` (and, for HaplotypeCaller and SelectVariants, `--help --showHidden`), with its default, and what gatkrs does with it. Generated from GATK's own help and from running gatkrs with each option; the commands to do it again are under [How this was checked](#how-this-was-checked).

For HaplotypeCaller, CombineGVCFs and GenotypeGVCFs:

- **Yes:** the option works with any value GATK takes. **Yes, compared** means that a run with a value other than the default gave the same records as GATK 4.7.0.0 on simulated reads.
- **No effect:** logging, memory, temporary files, cloud access, the Java runtime and BAM output settings. GATK's output does not change with them, and gatkrs takes them with any value.
- **Default only:** not in gatkrs yet. Given with GATK's default it is taken, so that a command line that spells out the defaults runs; any other value stops with an error. The reason says what the option is for.
- **Not yet:** gatkrs stops with an error.

For the other commands the table says whether gatkrs takes the option at GATK's default. Their own pages, listed in [TOOLS.md](TOOLS.md), say which values they support.

## HaplotypeCaller

| GATK option | Default | gatkrs |
|---|---|---|
| `--active-probability-threshold` | 0.002 | Yes, compared |
| `--activeregion-alt-multiplier` | 1.0 | Not yet |
| `--adaptive-pruning` | false | Default only |
| `--adaptive-pruning-initial-error-rate` | 0.001 | No effect: used only with --adaptive-pruning |
| `--add-output-sam-program-record` | true | No effect |
| `--add-output-vcf-command-line` | true | Yes |
| `--all-site-pls` | false | Default only |
| `--allele-informative-reads-overlap-margin` | 2 | Not yet |
| `--alleles` | - | Not yet: Force-calling given alleles |
| `--allow-non-unique-kmers-in-ref` | false | Yes, compared |
| `--allow-old-rms-mapping-quality-annotation-data` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--ambig-filter-bases` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--ambig-filter-frac` | 0.05 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--annotate-with-num-discovered-alleles` | false | Default only |
| `--annotation` `-A` | - | Not yet: Annotations other than the standard ones |
| `--annotation-group` `-G` | - | Yes: StandardAnnotation and StandardHCAnnotation, which are written anyway; others not yet |
| `--annotations-to-exclude` `-AX` | - | Not yet: Annotations other than the standard ones |
| `--apply-bqd` | false | Default only |
| `--apply-frd` | false | Default only |
| `--assembly-complexity-reference-mode` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--assembly-region-out` | - | Not yet: Debugging output |
| `--assembly-region-padding` | 100 | Yes, compared |
| `--bam-output` `-bamout` | - | Not yet: Debugging output |
| `--bam-writer-type` | CALLED_HAPLOTYPES | Default only: Debugging output |
| `--base-quality-score-threshold` | 18 | Yes, compared |
| `--black-listed-lanes` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | No effect |
| `--cloud-prefetch-buffer` `-CPB` | 40 | No effect |
| `--comparison` `-comp` | - | Not yet: dbSNP IDs and comparison tracks |
| `--contamination-fraction-per-sample-file` `-contamination-file` | - | Not yet: Contamination downsampling |
| `--contamination-fraction-to-filter` `-contamination` | 0.0 | Default only: Contamination downsampling |
| `--create-output-bam-index` `-OBI` | true | No effect |
| `--create-output-bam-md5` `-OBM` | false | No effect |
| `--create-output-variant-index` `-OVI` | true | Yes |
| `--create-output-variant-md5` `-OVM` | false | Yes |
| `--dbsnp` `-D` | - | Not yet: dbSNP IDs and comparison tracks |
| `--debug-assembly` `-debug` | false | Default only: Debugging output |
| `--denovo-depth-threshold` | 0 | Not yet: Option of an annotation that gatkrs does not write |
| `--denovo-parent-gq-threshold` | 20 | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-keep-prior-in-count` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-prior-pseudo-count` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--disable-bam-index-caching` `-DBIC` | false | No effect |
| `--disable-cap-base-qualities-to-map-quality` | false | Yes, compared |
| `--disable-optimizations` | false | Default only |
| `--disable-read-filter` `-DF` | - | Not yet: Read filters other than the default ones |
| `--disable-sequence-dictionary-validation` | false | Default only: Other inputs |
| `--disable-spanning-event-genotyping` | false | Default only |
| `--disable-symmetric-hmm-normalizing` | false | Yes, compared |
| `--disable-tool-default-annotations` | false | Default only: Annotations other than the standard ones |
| `--disable-tool-default-read-filters` | false | Default only: Read filters other than the default ones |
| `--do-not-correct-overlapping-quality` | false | Yes, compared |
| `--do-not-run-physical-phasing` | false | Yes, compared |
| `--dont-increase-kmer-sizes-for-cycles` | false | Yes, compared |
| `--dont-require-soft-clips-both-ends` | false | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--dont-use-dragstr-pair-hmm-scores` | false | No effect: without --dragstr-params-path there are no DRAGstr scores |
| `--dont-use-dragstr-priors` | false | No effect: without --dragstr-params-path there are no DRAGstr priors |
| `--dont-use-soft-clipped-bases` | false | Yes, compared |
| `--dragen-378-concordance-mode` | false | Default only: DRAGEN mode |
| `--dragen-mode` | false | Default only: DRAGEN mode |
| `--dragen-pd-pair-hmm-implementation` `-pdPpairHMM` | FASTEST_AVAILABLE | Not yet: DRAGEN mode |
| `--dragstr-het-hom-ratio` | 2 | Not yet: DRAGEN mode |
| `--dragstr-params-path` | - | Not yet: DRAGEN mode |
| `--emit-ref-confidence` `-ERC` | NONE | Yes: GVCF or BP_RESOLUTION; a VCF (NONE) not yet |
| `--enable-all-annotations` | false | Default only: Annotations other than the standard ones |
| `--enable-dynamic-read-disqualification-for-genotyping` | false | Default only |
| `--exclude-intervals` `-XL` | - | Yes, compared |
| `--expected-mismatch-rate-for-read-disqualification` | 0.02 | Yes, compared |
| `--filter-too-short` | 30 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--floor-blocks` | false | Yes, compared |
| `--flow-assembly-collapse-partial-mode` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-disallow-probs-larger-than-call` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-fill-empty-bins-value` | 0.001 | Not yet: Flow-based (Ultima) reads |
| `--flow-filter-alleles` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-filter-alleles-qual-threshold` | 30.0 | Not yet: Flow-based (Ultima) reads |
| `--flow-filter-alleles-sor-threshold` | 3.0 | Not yet: Flow-based (Ultima) reads |
| `--flow-filter-lone-alleles` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-lump-probs` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-matrix-mods` | - | Not yet: Flow-based (Ultima) reads |
| `--flow-mode` | NONE | Default only: Flow-based (Ultima) reads |
| `--flow-order-for-annotations` | - | Not yet: Flow-based (Ultima) reads |
| `--flow-probability-scaling-factor` | 10 | Not yet: Flow-based (Ultima) reads |
| `--flow-quantization-bins` | 121 | Not yet: Flow-based (Ultima) reads |
| `--flow-remove-non-single-base-pair-indels` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-remove-one-zero-probs` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-report-insertion-or-deletion` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-retain-max-n-probs-base-format` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-symmetric-indel-probs` | false | Not yet: Flow-based (Ultima) reads |
| `--flow-use-t0-tag` | false | Not yet: Flow-based (Ultima) reads |
| `--force-active` | false | Default only |
| `--force-call-filtered-alleles` `-genotype-filtered-alleles` | false | Default only: Force-calling given alleles |
| `--founder-id` | - | Not yet: Pedigree |
| `--gatk-config-file` | - | Not yet: Other inputs |
| `--gcs-max-retries` `-gcs-retries` | 20 | No effect |
| `--gcs-project-for-requester-pays` | - | No effect |
| `--genotype-assignment-method` `-gam` | USE_PLS_TO_ASSIGN | Default only |
| `--graph-output` `-graph` | - | Not yet: Debugging output |
| `--gvcf-gq-bands` `-GQB` | [1, 2, 3, 4, 5, 6, 7, 8, 9,... | Yes, compared |
| `--heterozygosity` | 0.001 | Yes, compared |
| `--heterozygosity-stdev` | 0.01 | Yes |
| `--indel-heterozygosity` | 1.25E-4 | Yes, compared |
| `--indel-size-to-eliminate-in-ref-model` | 10 | Yes, compared |
| `--interval-exclusion-padding` `-ixp` | 0 | Yes, compared |
| `--interval-merging-rule` `-imr` | ALL | Default only |
| `--interval-padding` `-ip` | 0 | Yes, compared |
| `--interval-set-rule` `-isr` | UNION | Yes, compared |
| `--intervals` `-L` | - | Yes, compared |
| `--inverted-read-filter` `-XRF` | - | Not yet: Read filters other than the default ones |
| `--keep-boundary-flows` | false | Default only: Flow-based (Ultima) reads |
| `--keep-intervals` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-read-group` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-reverse-strand-only` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--kmer-size` | [10, 25] | Yes, compared |
| `--lenient` `-LE` | false | Default only |
| `--library` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--likelihood-calculation-engine` | PairHMM | Default only |
| `--linked-de-bruijn-graph` | false | Default only |
| `--mapping-quality-threshold-for-genotyping` | 20 | Yes, compared |
| `--mate-too-distant-length` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-alternate-alleles` | 6 | Yes |
| `--max-assembly-region-size` | 300 | Yes, compared |
| `--max-clipped-bases` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-effective-depth-adjustment-for-frd` | 0 | Not yet |
| `--max-fragment-length` | 1000000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-genotype-count` | 1024 | Yes, compared |
| `--max-mnp-distance` `-mnp-dist` | 0 | Default only |
| `--max-num-haplotypes-in-population` | 128 | Yes, compared |
| `--max-prob-propagation-distance` | 50 | Yes, compared |
| `--max-read-length` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-reads-per-alignment-start` | 50 | Yes, compared |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-soft-clipped-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-unpruned-variants` | 100 | No effect: used only with --adaptive-pruning |
| `--max-variants-per-shard` | 0 | Default only |
| `--maximum-mapping-quality` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--min-assembly-region-size` | 50 | Yes, compared |
| `--min-base-quality-score` `-mbq` | 10 | Yes, compared |
| `--min-dangling-branch-length` | 4 | Yes, compared |
| `--min-fragment-length` | 0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--min-pruning` | 2 | Yes, compared |
| `--min-read-length` | 1 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--minimum-mapping-quality` | 20 | Yes, compared |
| `--native-dragen-pd-pair-avx-level` | FASTEST_AVAILABLE | Not yet: DRAGEN mode |
| `--native-dragen-pd-pair-hmm-threads` | 8 | Not yet: DRAGEN mode |
| `--native-dragen-pd-pair-memory-limit` | 1024 | Not yet: DRAGEN mode |
| `--native-dragen-pd-pair-open-mp-settings` | FASTEST_AVAILABLE | Not yet: DRAGEN mode |
| `--native-pair-hmm-threads` | 4 | Yes: all of gatkrs's threads, as --threads |
| `--native-pair-hmm-use-double-precision` | false | Default only |
| `--num-pruning-samples` | 1 | Yes, compared |
| `--num-reference-samples-if-no-call` | 0 | Default only: A population callset as prior |
| `--output-cram-version` | 3.1 | Default only |
| `--output-mode` | EMIT_VARIANTS_ONLY | Default only |
| `--pair-hmm-gap-continuation-penalty` | 10 | Yes, compared |
| `--pair-hmm-implementation` `-pairHMM` | FASTEST_AVAILABLE | Yes: FASTEST_AVAILABLE, AVX_LOGLESS_CACHING and AVX_LOGLESS_CACHING_OMP, which give the same results; the Java ones not yet |
| `--pair-hmm-results-file` | - | Not yet: Debugging output |
| `--pcr-indel-model` | CONSERVATIVE | Yes, compared |
| `--pedigree` `-ped` | - | Not yet: Pedigree |
| `--phred-scaled-global-read-mismapping-rate` | 45 | Yes, compared |
| `--pileup-detection` | false | Default only: Pileup calling (experimental in GATK) |
| `--platform-filter-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--ploidy-regions` | - | Not yet: Ploidy by region |
| `--population-callset` `-population` | - | Not yet: A population callset as prior |
| `--pruning-lod-threshold` | 2.302585092994046 | No effect: used only with --adaptive-pruning |
| `--pruning-seeding-lod-threshold` | 9.210340371976184 | No effect: used only with --adaptive-pruning |
| `--pseudo-count-weight-decay-rate` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--QUIET` | false | No effect |
| `--read-filter` `-RF` | - | Not yet: Read filters other than the default ones |
| `--read-filter-expression` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-max-hmer` | 12 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-comp` | 0.0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-op` | EQUAL | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-group-black-list` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-index` | - | Not yet: Other inputs |
| `--read-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-validation-stringency` `-VS` | SILENT | Default only |
| `--recover-all-dangling-branches` | false | Default only |
| `--recover-dangling-heads` | false | No effect: GATK 4 always recovers dangling heads |
| `--reference-model-deletion-quality` | 30 | Yes, compared |
| `--sample` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--sample-name` `-ALIAS` | - | Yes: the sample of the input, otherwise an error as in GATK; gatkrs reads one sample |
| `--sample-ploidy` `-ploidy` | 2 | Yes, compared |
| `--seconds-between-progress-updates` | 10.0 | No effect |
| `--sequence-dictionary` | - | Not yet: Other inputs |
| `--sites-only-vcf-output` | false | Default only |
| `--smith-waterman` | FASTEST_AVAILABLE | Yes: any; GATK gives the same results with each |
| `--smith-waterman-dangling-end-gap-extend-penalty` | -6 | Yes, compared |
| `--smith-waterman-dangling-end-gap-open-penalty` | -110 | Yes |
| `--smith-waterman-dangling-end-match-value` | 25 | Yes, compared |
| `--smith-waterman-dangling-end-mismatch-penalty` | -50 | Yes |
| `--smith-waterman-haplotype-to-reference-gap-extend-penalty` | -11 | Yes |
| `--smith-waterman-haplotype-to-reference-gap-open-penalty` | -260 | Yes, compared |
| `--smith-waterman-haplotype-to-reference-match-value` | 200 | Yes, compared |
| `--smith-waterman-haplotype-to-reference-mismatch-penalty` | -150 | Yes |
| `--smith-waterman-read-to-haplotype-gap-extend-penalty` | -5 | Yes |
| `--smith-waterman-read-to-haplotype-gap-open-penalty` | -30 | Yes, compared |
| `--smith-waterman-read-to-haplotype-match-value` | 10 | Yes |
| `--smith-waterman-read-to-haplotype-mismatch-penalty` | -15 | Yes, compared |
| `--soft-clip-low-quality-ends` | false | Default only |
| `--standard-min-confidence-threshold-for-calling` `-stand-call-conf` | 30.0 | No effect: GATK sets it to 0 for a GVCF |
| `--tmp-dir` | - | No effect |
| `--transform-dragen-mapping-quality` | false | Default only: DRAGEN mode |
| `--use-filtered-reads-for-annotations` | false | Default only |
| `--use-jdk-deflater` `-jdk-deflater` | false | No effect |
| `--use-jdk-inflater` `-jdk-inflater` | false | No effect |
| `--use-new-qual-calculator` `-new-qual` | true | Default only: the old QUAL calculation |
| `--use-pdhmm` | false | Default only: DRAGEN mode |
| `--use-pdhmm-overlap-optimization` | false | Default only: DRAGEN mode |
| `--use-posteriors-to-calculate-qual` `-gp-qual` | false | Default only |
| `--verbosity` | INFO | No effect |
| `--alm-interval` | - | Not yet: Debugging output (hidden in GATK) |
| `--alm-path` | - | Not yet: Debugging output (hidden in GATK) |
| `--artifical-haplotype-filtering-kmer-size` | 10 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--capture-assembly-failure-bam` | false | Not yet: Debugging output (hidden in GATK) |
| `--debug-assembly-region-state` | - | Not yet: Debugging output (hidden in GATK) |
| `--debug-assembly-variants-out` | - | Not yet: Debugging output (hidden in GATK) |
| `--debug-genotyper-output` | - | Not yet: Debugging output (hidden in GATK) |
| `--debug-graph-transformations` | false | Not yet: Debugging output (hidden in GATK) |
| `--disable-artificial-haplotype-recovery` | false | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--do-not-recover-dangling-branches` | false | No effect: GATK 4.7.0.0 does not pass it to its assembler (hidden in GATK) |
| `--dont-genotype` | false | Not yet (hidden in GATK) |
| `--dynamic-read-disqualification-threshold` | 1.0 | Not yet (hidden in GATK) |
| `--enable-legacy-assembly-region-trimming` | false | Not yet (hidden in GATK) |
| `--enable-legacy-graph-cycle-detection` | false | Not yet (hidden in GATK) |
| `--error-correct-reads` | false | Not yet (hidden in GATK) |
| `--error-correction-log-odds` | -Infinity | Not yet (hidden in GATK) |
| `--exact-matching` | false | Not yet (hidden in GATK) |
| `--fallback-gga-if-pdhmm-fails` | true | Not yet: DRAGEN mode (hidden in GATK) |
| `--flow-assembly-collapse-hmer-size` | 0 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-filter-alleles-debug-graphs` | false | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-hmm-engine-flat-deletion-penatly` | 45 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-hmm-engine-flat-insertion-penatly` | 45 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-hmm-engine-min-indel-adjust` | 6 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-likelihood-optimized-comp` | false | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-likelihood-parallel-threads` | 0 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--flow-order-cycle-length` | 4 | Not yet: Flow-based (Ultima) reads (hidden in GATK) |
| `--haplotype-debug-histogram-output` | - | Not yet: Debugging output (hidden in GATK) |
| `--just-determine-active-regions` | false | Not yet (hidden in GATK) |
| `--keep-rg` | - | Not yet (hidden in GATK) |
| `--kmer-length-for-read-error-correction` | 25 | Not yet (hidden in GATK) |
| `--make-determined-haps-from-pd-code` | false | Not yet (hidden in GATK) |
| `--max-extension-into-assembly-region-padding-legacy` | 25 | Not yet (hidden in GATK) |
| `--min-observations-for-kmer-to-be-solid` | 20 | Not yet (hidden in GATK) |
| `--num-artificial-haplotypes-to-add-per-allele` | 5 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--num-matching-bases-in-dangling-end-to-recover` | -1 | Not yet (hidden in GATK) |
| `--override-fragment-softclip-check` | false | Yes, compared (hidden in GATK) |
| `--padding-around-indels` | 75 | Yes, compared (hidden in GATK) |
| `--padding-around-snps` | 20 | Yes, compared (hidden in GATK) |
| `--padding-around-strs` | 75 | Yes, compared (hidden in GATK) |
| `--pdhmm-results-file` | - | Not yet: DRAGEN mode (hidden in GATK) |
| `--pileup-detection-absolute-alt-depth` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-active-region-phred-threshold` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-bad-read-tolerance` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-chimeric-read-badness` | true | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-edit-distance-read-badness-for-assembly-filtering-threshold` | 0.12 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-edit-distance-read-badness-threshold` | 0.08 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-enable-indel-pileup-calling` | false | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-filter-assembly-alt-bad-read-tolerance` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-indel-alt-threshold` | 0.1 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-proper-pair-read-badness` | true | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-snp-adjacent-to-assembled-indel-range` | 5 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-snp-alt-threshold` | 0.1 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-snp-basequality-filter` | 12 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-template-mean-badness-threshold` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--pileup-detection-template-std-badness-threshold` | 0.0 | Not yet: Pileup calling (experimental in GATK) (hidden in GATK) |
| `--print-pileupcalling-status` | false | Not yet: Debugging output (hidden in GATK) |
| `--trim-to-haplotype` | true | Not yet (hidden in GATK) |
| `--use-flow-aligner-for-stepwise-hc-filtering` | false | Not yet: Flow-based (Ultima) reads (hidden in GATK) |

In all: 135 not yet, 49 yes, compared, 43 default only, 23 no effect, 17 yes.

## CombineGVCFs

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | No effect |
| `--add-output-vcf-command-line` | true | Yes |
| `--allow-old-rms-mapping-quality-annotation-data` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--ambig-filter-bases` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--ambig-filter-frac` | 0.05 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--annotation` `-A` | - | Not yet: Annotations other than the standard ones |
| `--annotation-group` `-G` | - | Yes: StandardAnnotation and StandardHCAnnotation, which are written anyway; others not yet |
| `--annotations-to-exclude` `-AX` | - | Not yet: Annotations other than the standard ones |
| `--assembly-complexity-reference-mode` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--black-listed-lanes` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--break-bands-at-multiples-of` | 0 | Yes, compared |
| `--call-genotypes` | false | Default only |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | No effect |
| `--cloud-prefetch-buffer` `-CPB` | 40 | No effect |
| `--combine-variants-distance` | 0 | Yes |
| `--convert-to-base-pair-resolution` | false | Default only |
| `--create-output-bam-index` `-OBI` | true | No effect |
| `--create-output-bam-md5` `-OBM` | false | No effect |
| `--create-output-variant-index` `-OVI` | true | Yes, compared |
| `--create-output-variant-md5` `-OVM` | false | Yes |
| `--dbsnp` `-D` | - | Not yet: dbSNP IDs and comparison tracks |
| `--denovo-depth-threshold` | 0 | Not yet: Option of an annotation that gatkrs does not write |
| `--denovo-parent-gq-threshold` | 20 | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-keep-prior-in-count` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-prior-pseudo-count` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--disable-bam-index-caching` `-DBIC` | false | No effect |
| `--disable-read-filter` `-DF` | - | Not yet: Read filters other than the default ones |
| `--disable-sequence-dictionary-validation` | false | Default only: Other inputs |
| `--disable-tool-default-annotations` | false | Default only: Annotations other than the standard ones |
| `--disable-tool-default-read-filters` | false | Default only: Read filters other than the default ones |
| `--dont-require-soft-clips-both-ends` | false | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--drop-somatic-filtering-annotations` | false | Default only: Somatic genotyping |
| `--enable-all-annotations` | false | Default only: Annotations other than the standard ones |
| `--exclude-intervals` `-XL` | - | Yes, compared |
| `--filter-too-short` | 30 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--flow-order-for-annotations` | - | Not yet: Flow-based (Ultima) reads |
| `--founder-id` | - | Not yet: Pedigree |
| `--gatk-config-file` | - | Not yet: Other inputs |
| `--gcs-max-retries` `-gcs-retries` | 20 | No effect |
| `--gcs-project-for-requester-pays` | - | No effect |
| `--ignore-variants-starting-outside-interval` | false | Default only |
| `--input` `-I` | - | Yes: one BAM or CRAM of one sample |
| `--input-is-somatic` | false | Default only: Somatic genotyping |
| `--interval-exclusion-padding` `-ixp` | 0 | Yes |
| `--interval-merging-rule` `-imr` | ALL | Default only |
| `--interval-padding` `-ip` | 0 | Yes, compared |
| `--interval-set-rule` `-isr` | UNION | Yes, compared |
| `--intervals` `-L` | - | Yes, compared |
| `--inverted-read-filter` `-XRF` | - | Not yet: Read filters other than the default ones |
| `--keep-intervals` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-read-group` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-reverse-strand-only` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--lenient` `-LE` | false | Default only |
| `--library` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--mate-too-distant-length` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-clipped-bases` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-distance` | 2147483647 | Not yet |
| `--max-fragment-length` | 1000000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-read-length` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-soft-clipped-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-variants-per-shard` | 0 | Default only |
| `--maximum-mapping-quality` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--min-fragment-length` | 0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--min-read-length` | 1 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--minimum-mapping-quality` | 10 | Yes, compared |
| `--output-cram-version` | 3.1 | Default only |
| `--pedigree` `-ped` | - | Not yet: Pedigree |
| `--platform-filter-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--pseudo-count-weight-decay-rate` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--QUIET` | false | No effect |
| `--read-filter` `-RF` | - | Not yet: Read filters other than the default ones |
| `--read-filter-expression` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-max-hmer` | 12 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-comp` | 0.0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-op` | EQUAL | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-group-black-list` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-index` | - | Not yet: Other inputs |
| `--read-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-validation-stringency` `-VS` | SILENT | Default only |
| `--ref-padding` | 1 | Not yet |
| `--sample` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--seconds-between-progress-updates` | 10.0 | No effect |
| `--sequence-dictionary` | - | Not yet: Other inputs |
| `--sites-only-vcf-output` | false | Default only |
| `--tmp-dir` | - | Yes, compared |
| `--use-jdk-deflater` `-jdk-deflater` | false | No effect |
| `--use-jdk-inflater` `-jdk-inflater` | false | No effect |
| `--variant-output-filtering` | - | Not yet |
| `--verbosity` | INFO | No effect |

In all: 49 not yet, 15 default only, 13 no effect, 8 yes, compared, 6 yes.

## GenotypeGVCFs

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | No effect |
| `--add-output-vcf-command-line` | true | Yes |
| `--allele-fraction-error` | 0.001 | No effect: used only with --input-is-somatic |
| `--allow-old-rms-mapping-quality-annotation-data` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--ambig-filter-bases` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--ambig-filter-frac` | 0.05 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--annotate-with-num-discovered-alleles` | false | Default only |
| `--annotation` `-A` | - | Not yet: Annotations other than the standard ones |
| `--annotation-group` `-G` | - | Yes: StandardAnnotation and StandardHCAnnotation, which are written anyway; others not yet |
| `--annotations-to-exclude` `-AX` | - | Not yet: Annotations other than the standard ones |
| `--assembly-complexity-reference-mode` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--black-listed-lanes` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--call-genotypes` | false | Default only |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | No effect |
| `--cloud-prefetch-buffer` `-CPB` | 40 | No effect |
| `--create-output-bam-index` `-OBI` | true | No effect |
| `--create-output-bam-md5` `-OBM` | false | No effect |
| `--create-output-variant-index` `-OVI` | true | Yes |
| `--create-output-variant-md5` `-OVM` | false | Yes |
| `--dbsnp` `-D` | - | Not yet: dbSNP IDs and comparison tracks |
| `--denovo-depth-threshold` | 0 | Not yet: Option of an annotation that gatkrs does not write |
| `--denovo-parent-gq-threshold` | 20 | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-keep-prior-in-count` | false | Not yet: Option of an annotation that gatkrs does not write |
| `--dirichlet-prior-pseudo-count` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--disable-bam-index-caching` `-DBIC` | false | No effect |
| `--disable-read-filter` `-DF` | - | Not yet: Read filters other than the default ones |
| `--disable-sequence-dictionary-validation` | false | Default only: Other inputs |
| `--disable-tool-default-annotations` | false | Default only: Annotations other than the standard ones |
| `--disable-tool-default-read-filters` | false | Default only: Read filters other than the default ones |
| `--dont-require-soft-clips-both-ends` | false | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--dont-use-dragstr-priors` | false | No effect: without --dragstr-params-path there are no DRAGstr priors |
| `--enable-all-annotations` | false | Default only: Annotations other than the standard ones |
| `--exclude-intervals` `-XL` | - | Yes, compared |
| `--filter-too-short` | 30 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--flow-order-for-annotations` | - | Not yet: Flow-based (Ultima) reads |
| `--force-output-intervals` | - | Not yet |
| `--founder-id` | - | Not yet: Pedigree |
| `--gatk-config-file` | - | Not yet: Other inputs |
| `--gcs-max-retries` `-gcs-retries` | 20 | No effect |
| `--gcs-project-for-requester-pays` | - | No effect |
| `--genomicsdb-max-alternate-alleles` | 50 | No effect: GenomicsDB input only |
| `--genomicsdb-shared-posixfs-optimizations` | false | No effect: GenomicsDB input only |
| `--genomicsdb-use-bcf-codec` | false | No effect: GenomicsDB input only |
| `--genomicsdb-use-gcs-hdfs-connector` | false | No effect: GenomicsDB input only |
| `--genotype-assignment-method` `-gam` | USE_PLS_TO_ASSIGN | Default only |
| `--heterozygosity` | 0.001 | Yes, compared |
| `--heterozygosity-stdev` | 0.01 | Yes, compared |
| `--include-non-variant-sites` `-all-sites` | false | Default only |
| `--indel-heterozygosity` | 1.25E-4 | Yes, compared |
| `--input` `-I` | - | Yes: one BAM or CRAM of one sample |
| `--input-is-somatic` | false | Default only: Somatic genotyping |
| `--interval-exclusion-padding` `-ixp` | 0 | Yes |
| `--interval-merging-rule` `-imr` | ALL | Yes |
| `--interval-padding` `-ip` | 0 | Yes, compared |
| `--interval-set-rule` `-isr` | UNION | Yes |
| `--intervals` `-L` | - | Yes, compared |
| `--inverted-read-filter` `-XRF` | - | Not yet: Read filters other than the default ones |
| `--keep-combined-raw-annotations` `-keep-combined` | false | Default only: Annotations other than the standard ones |
| `--keep-intervals` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-read-group` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-reverse-strand-only` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--keep-specific-combined-raw-annotation` `-keep-specific-combined` | - | Not yet: Annotations other than the standard ones |
| `--lenient` `-LE` | false | Default only |
| `--library` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--mate-too-distant-length` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-alternate-alleles` | 6 | Yes, compared |
| `--max-clipped-bases` | 1000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-fragment-length` | 1000000 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-genotype-count` | 1024 | No effect: GATK 4.7.0.0 uses it only in HaplotypeCaller |
| `--max-read-length` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-soft-clipped-ratio` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--max-variants-per-shard` | 0 | Yes |
| `--maximum-mapping-quality` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--merge-input-intervals` | false | No effect: GATK uses it only for a GenomicsDB input |
| `--min-fragment-length` | 0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--min-read-length` | 1 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--minimum-mapping-quality` | 10 | Yes, compared |
| `--num-reference-samples-if-no-call` | 0 | Default only: A population callset as prior |
| `--only-output-calls-starting-in-intervals` | false | Default only |
| `--output-cram-version` | 3.1 | Default only |
| `--pedigree` `-ped` | - | Not yet: Pedigree |
| `--platform-filter-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--population-callset` `-population` | - | Not yet: A population callset as prior |
| `--pseudo-count-weight-decay-rate` | 1.0 | Not yet: Option of an annotation that gatkrs does not write |
| `--QUIET` | false | No effect |
| `--read-filter` `-RF` | - | Not yet: Read filters other than the default ones |
| `--read-filter-expression` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-max-hmer` | 12 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-comp` | 0.0 | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-filter-tag-op` | EQUAL | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-group-black-list` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-index` | - | Not yet: Other inputs |
| `--read-name` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--read-validation-stringency` `-VS` | SILENT | Default only |
| `--sample` | - | Not yet: Option of a read filter; gatkrs has the default read filters only |
| `--sample-ploidy` `-ploidy` | 2 | Default only: other ploidies are read from the GVCF |
| `--seconds-between-progress-updates` | 10.0 | No effect |
| `--sequence-dictionary` | - | Not yet: Other inputs |
| `--sites-only-vcf-output` | false | Yes |
| `--somatic-quality-threshold` | 3.0 | No effect: used only with --input-is-somatic |
| `--standard-min-confidence-threshold-for-calling` `-stand-call-conf` | 30.0 | Yes, compared |
| `--tmp-dir` | - | No effect |
| `--tumor-lod-to-emit` `-emit-lod` | 3.5 | No effect: used only with --input-is-somatic |
| `--use-jdk-deflater` `-jdk-deflater` | false | No effect |
| `--use-jdk-inflater` `-jdk-inflater` | false | No effect |
| `--use-new-qual-calculator` `-new-qual` | true | Default only: the old QUAL calculation |
| `--use-posteriors-to-calculate-qual` `-gp-qual` | false | Default only |
| `--variant-output-filtering` | - | Not yet |
| `--verbosity` | INFO | Yes, compared |

In all: 50 not yet, 23 no effect, 18 default only, 10 yes, 10 yes, compared.

## SelectVariants

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--apply-jexl-filters-first` `-jexl-first` | false | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--call-genotypes` | false | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--concordance` `-conc` | - | Not taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--discordance` `-disc` | - | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--drop-genotype-annotation` `-DGA` | - | Not taken |
| `--drop-info-annotation` `-DA` | - | Not taken |
| `--exclude-filtered` | false | Taken |
| `--exclude-ids` `-xl-ids` | - | Taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--exclude-non-variants` | false | Taken |
| `--exclude-sample-expressions` `-xl-se` | - | Not taken |
| `--exclude-sample-name` `-xl-sn` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--genomicsdb-max-alternate-alleles` | 50 | Not taken |
| `--genomicsdb-shared-posixfs-optimizations` | false | Not taken |
| `--genomicsdb-use-bcf-codec` | false | Not taken |
| `--genomicsdb-use-gcs-hdfs-connector` | false | Not taken |
| `--ignore-non-ref-in-types` | false | Taken |
| `--input` `-I` | - | Not taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--invert-mendelian-violation` | false | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--invertSelect` `-invert-select` | false | Not taken |
| `--keep-ids` `-ids` | - | Taken |
| `--keep-intervals` | - | Not taken |
| `--keep-original-ac` | false | Taken |
| `--keep-original-dp` | false | Taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-filtered-genotypes` | 2147483647 | Not taken |
| `--max-fraction-filtered-genotypes` | 1.0 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-indel-size` | 2147483647 | Taken |
| `--max-nocall-fraction` | 1.0 | Not taken |
| `--max-nocall-number` | 2147483647 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--mendelian-violation` | false | Not taken |
| `--mendelian-violation-qual-threshold` | 0.0 | Not taken |
| `--min-filtered-genotypes` | 0 | Not taken |
| `--min-fraction-filtered-genotypes` | 0.0 | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-indel-size` | 0 | Taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--pedigree` `-ped` | - | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--preserve-alleles` | false | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--remove-fraction-genotypes` | 0.0 | Not taken |
| `--remove-unused-alternates` | false | Taken |
| `--restrict-alleles-to` | ALL | Taken |
| `--sample` | - | Not taken |
| `--sample-expressions` `-se` | - | Not taken |
| `--sample-name` `-sn` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--select` | - | Not taken |
| `--select-genotype-expressions` `-select-genotype` | - | Not taken |
| `--select-random-fraction` `-fraction` | 1.0 | Not taken |
| `--select-type-to-exclude` `-xl-select-type` | - | Not taken |
| `--select-type-to-include` `-select-type` | - | Not taken |
| `--sequence-dictionary` | - | Not taken |
| `--set-filtered-gt-to-nocall` | false | Taken |
| `--sites-only-vcf-output` | false | Taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--variant-output-filtering` | - | Not taken |
| `--verbosity` | INFO | Taken |
| `--allow-nonoverlapping-command-line-samples` | false | Not taken (hidden in GATK) |
| `--fail-on-unsorted-genotype` | false | Not taken (hidden in GATK) |
| `--fully-decode` | false | Not taken (hidden in GATK) |
| `--suppress-reference-path` | false | Not taken (hidden in GATK) |

In all: 86 not taken, 29 taken.

## VariantFiltration

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--apply-allele-specific-filters` | false | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--cluster-size` `-cluster` | 3 | Not taken |
| `--cluster-window-size` `-window` | 0 | Not taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-expression` `-filter` | - | Not taken |
| `--filter-name` | - | Not taken |
| `--filter-not-in-mask` | false | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--genotype-filter-expression` `-G-filter` | - | Not taken |
| `--genotype-filter-name` `-G-filter-name` | - | Not taken |
| `--input` `-I` | - | Not taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--invalidate-previous-filters` | false | Taken |
| `--invert-filter-expression` `-invfilter` | false | Taken |
| `--invert-genotype-filter-expression` `-invG-filter` | false | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mask` | - | Not taken |
| `--mask-description` | - | Not taken |
| `--mask-extension` | 0 | Not taken |
| `--mask-name` | Mask | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--missing-values-evaluate-as-failing` | false | Taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--set-filtered-genotype-to-no-call` | false | Taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--variant-output-filtering` | - | Not taken |
| `--verbosity` | INFO | Taken |

In all: 64 not taken, 20 taken.

## VariantsToTable

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--asFieldsToTake` `-ASF` | - | Not taken |
| `--asGenotypeFieldsToTake` `-ASGF` | - | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--error-if-missing-data` `-EMD` | false | Taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--fields` `-F` | - | Taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--genotype-fields` `-GF` | - | Taken |
| `--input` `-I` | - | Not taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Taken |
| `--interval-set-rule` `-isr` | UNION | Taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--moltenize` | false | Taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--show-filtered` `-raw` | false | Taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--split-multi-allelic` `-SMA` | false | Taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--variant-output-filtering` | - | Not taken |
| `--verbosity` | INFO | Taken |

In all: 52 not taken, 23 taken.

## GatherVcfs

| GATK option | Default | gatkrs |
|---|---|---|
| `--COMMENT` `-CO` | - | Not taken |
| `--COMPRESSION_LEVEL` | 2 | Not taken |
| `--CREATE_INDEX` | true | Not taken |
| `--CREATE_MD5_FILE` | false | Not taken |
| `--MAX_RECORDS_IN_RAM` | 500000 | Not taken |
| `--QUIET` | false | Not taken |
| `--REFERENCE_SEQUENCE` `-R` | - | Not taken |
| `--REORDER_INPUT_BY_FIRST_VARIANT` `-RI` | false | Not taken |
| `--TMP_DIR` | - | Not taken |
| `--USE_JDK_DEFLATER` `-use_jdk_deflater` | false | Not taken |
| `--USE_JDK_INFLATER` `-use_jdk_inflater` | false | Not taken |
| `--VALIDATION_STRINGENCY` | STRICT | Not taken |
| `--VERBOSITY` | INFO | Not taken |

In all: 13 not taken.

## MarkDuplicates

| GATK option | Default | gatkrs |
|---|---|---|
| `--ADD_PG_TAG_TO_READS` | true | Taken |
| `--ASSUME_SORT_ORDER` `-ASO` | - | Not taken |
| `--ASSUME_SORTED` `-AS` | false | Taken |
| `--BARCODE_TAG` | - | Not taken |
| `--CLEAR_DT` | true | Taken |
| `--COMMENT` `-CO` | - | Taken |
| `--COMPRESSION_LEVEL` | 2 | Taken |
| `--CREATE_INDEX` | false | Taken |
| `--CREATE_MD5_FILE` | false | Taken |
| `--DUPLEX_UMI` | false | Taken |
| `--DUPLICATE_SCORING_STRATEGY` `-DS` | SUM_OF_BASE_QUALITIES | Taken |
| `--FLOW_DUP_STRATEGY` | FLOW_QUALITY_SUM_STRATEGY | Not taken |
| `--FLOW_EFFECTIVE_QUALITY_THRESHOLD` | 15 | Not taken |
| `--FLOW_MODE` | false | Taken |
| `--FLOW_Q_IS_KNOWN_END` | false | Taken |
| `--FLOW_SKIP_FIRST_N_FLOWS` | 0 | Not taken |
| `--FLOW_UNPAIRED_END_UNCERTAINTY` | 0 | Not taken |
| `--FLOW_UNPAIRED_START_UNCERTAINTY` | 0 | Not taken |
| `--FLOW_USE_END_IN_UNPAIRED_READS` | false | Taken |
| `--FLOW_USE_UNPAIRED_CLIPPED_END` | false | Taken |
| `--MAX_FILE_HANDLES_FOR_READ_ENDS_MAP` `-MAX_FILE_HANDLES` | 8000 | Taken |
| `--MAX_OPTICAL_DUPLICATE_SET_SIZE` | 300000 | Taken |
| `--MAX_RECORDS_IN_RAM` | 500000 | Taken |
| `--MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP` `-MAX_SEQS` | 50000 | Taken |
| `--MOLECULAR_IDENTIFIER_TAG` | - | Not taken |
| `--OPTICAL_DUPLICATE_PIXEL_DISTANCE` | 100 | Taken |
| `--PROGRAM_GROUP_COMMAND_LINE` `-PG_COMMAND` | - | Taken |
| `--PROGRAM_GROUP_NAME` `-PG_NAME` | MarkDuplicates | Taken |
| `--PROGRAM_GROUP_VERSION` `-PG_VERSION` | - | Taken |
| `--PROGRAM_RECORD_ID` `-PG` | MarkDuplicates | Taken |
| `--QUIET` | false | Taken |
| `--READ_NAME_REGEX` | <optimized capture of last ... | Taken |
| `--READ_ONE_BARCODE_TAG` | - | Not taken |
| `--READ_TWO_BARCODE_TAG` | - | Not taken |
| `--REFERENCE_SEQUENCE` `-R` | - | Taken |
| `--REMOVE_DUPLICATES` | false | Taken |
| `--REMOVE_SEQUENCING_DUPLICATES` | false | Taken |
| `--SORTING_COLLECTION_SIZE_RATIO` | 0.25 | Taken |
| `--TAG_DUPLICATE_SET_MEMBERS` | false | Taken |
| `--TAGGING_POLICY` | DontTag | Taken |
| `--TMP_DIR` | - | Taken |
| `--USE_JDK_DEFLATER` `-use_jdk_deflater` | false | Taken |
| `--USE_JDK_INFLATER` `-use_jdk_inflater` | false | Taken |
| `--VALIDATION_STRINGENCY` | STRICT | Taken |
| `--VERBOSITY` | INFO | Taken |

In all: 35 taken, 10 not taken.

## CountVariants

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--input` `-I` | - | Not taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Taken |
| `--interval-set-rule` `-isr` | UNION | Taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output` `-O` | - | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--variant-output-filtering` | - | Not taken |
| `--verbosity` | INFO | Taken |

In all: 51 not taken, 17 taken.

## CountReads

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output` `-O` | - | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--verbosity` | INFO | Taken |

In all: 52 not taken, 14 taken.

## Pileup

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-depth-per-sample` | 0 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--metadata` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--output-insert-length` | false | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--show-verbose` `-verbose` | false | Not taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--verbosity` | INFO | Taken |

In all: 55 not taken, 14 taken.

## GetSampleName

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--reference` `-R` | - | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--use-url-encoding` `-encode` | false | Taken |
| `--verbosity` | INFO | Taken |

In all: 51 not taken, 15 taken.

## FastaReferenceMaker

| GATK option | Default | gatkrs |
|---|---|---|
| `--add-output-sam-program-record` | true | Taken |
| `--add-output-vcf-command-line` | true | Not taken |
| `--ambig-filter-bases` | - | Not taken |
| `--ambig-filter-frac` | 0.05 | Not taken |
| `--black-listed-lanes` | - | Not taken |
| `--cloud-index-prefetch-buffer` `-CIPB` | -1 | Taken |
| `--cloud-prefetch-buffer` `-CPB` | 40 | Taken |
| `--create-output-bam-index` `-OBI` | true | Taken |
| `--create-output-bam-md5` `-OBM` | false | Taken |
| `--create-output-variant-index` `-OVI` | true | Not taken |
| `--create-output-variant-md5` `-OVM` | false | Not taken |
| `--disable-bam-index-caching` `-DBIC` | false | Taken |
| `--disable-read-filter` `-DF` | - | Not taken |
| `--disable-sequence-dictionary-validation` | false | Not taken |
| `--disable-tool-default-read-filters` | false | Not taken |
| `--dont-require-soft-clips-both-ends` | false | Not taken |
| `--exclude-intervals` `-XL` | - | Not taken |
| `--filter-too-short` | 30 | Not taken |
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--input` `-I` | - | Not taken |
| `--interval-exclusion-padding` `-ixp` | 0 | Not taken |
| `--interval-merging-rule` `-imr` | ALL | Not taken |
| `--interval-padding` `-ip` | 0 | Not taken |
| `--interval-set-rule` `-isr` | UNION | Not taken |
| `--intervals` `-L` | - | Not taken |
| `--inverted-read-filter` `-XRF` | - | Not taken |
| `--keep-intervals` | - | Not taken |
| `--keep-read-group` | - | Not taken |
| `--keep-reverse-strand-only` | - | Not taken |
| `--lenient` `-LE` | false | Not taken |
| `--library` | - | Not taken |
| `--line-width` | 60 | Taken |
| `--mate-too-distant-length` | 1000 | Not taken |
| `--max-clipped-bases` | 1000 | Not taken |
| `--max-fragment-length` | 1000000 | Not taken |
| `--max-read-length` | - | Not taken |
| `--max-soft-clipped-leading-trailing-ratio` | - | Not taken |
| `--max-soft-clipped-ratio` | - | Not taken |
| `--max-variants-per-shard` | 0 | Not taken |
| `--maximum-mapping-quality` | - | Not taken |
| `--min-fragment-length` | 0 | Not taken |
| `--min-read-length` | 1 | Not taken |
| `--minimum-mapping-quality` | 10 | Not taken |
| `--output-cram-version` | 3.1 | Not taken |
| `--platform-filter-name` | - | Not taken |
| `--QUIET` | false | Taken |
| `--read-filter` `-RF` | - | Not taken |
| `--read-filter-expression` | - | Not taken |
| `--read-filter-max-hmer` | 12 | Not taken |
| `--read-filter-tag` | - | Not taken |
| `--read-filter-tag-comp` | 0.0 | Not taken |
| `--read-filter-tag-op` | EQUAL | Not taken |
| `--read-group-black-list` | - | Not taken |
| `--read-index` | - | Not taken |
| `--read-name` | - | Not taken |
| `--read-validation-stringency` `-VS` | SILENT | Not taken |
| `--sample` | - | Not taken |
| `--seconds-between-progress-updates` | 10.0 | Taken |
| `--sequence-dictionary` | - | Not taken |
| `--sites-only-vcf-output` | false | Not taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--verbosity` | INFO | Taken |

In all: 51 not taken, 15 taken.

## IndexFeatureFile

| GATK option | Default | gatkrs |
|---|---|---|
| `--gatk-config-file` | - | Not taken |
| `--gcs-max-retries` `-gcs-retries` | 20 | Taken |
| `--gcs-project-for-requester-pays` | - | Taken |
| `--output` `-O` | - | Not taken |
| `--QUIET` | false | Taken |
| `--tmp-dir` | - | Taken |
| `--use-jdk-deflater` `-jdk-deflater` | false | Taken |
| `--use-jdk-inflater` `-jdk-inflater` | false | Taken |
| `--verbosity` | INFO | Taken |

In all: 7 taken, 2 not taken.

## ValidateVariants

Not checked here: the joint VCF used for the other commands is not one that gatkrs ValidateVariants takes yet. [VALIDATE-VARIANTS.md](VALIDATE-VARIANTS.md) lists its options.

## How this was checked

GATK's lists come from `gatk <Tool> --help` and, for the hidden options, `gatk <Tool> --help --showHidden` of GATK 4.7.0.0. Whether gatkrs takes an option comes from running it with that option at GATK's default, or with a sample value where the default is empty.

The options marked **Yes, compared** were run with GATK 4.7.0.0 and gatkrs on the same simulated reads, at a value other than the default, and every record was the same: 64 runs of HaplotypeCaller (three samples of a 90 kb genome at 24x, with SNPs, insertions and deletions, low-quality ends, soft clips, duplicates and low mapping qualities), and 14 runs of CombineGVCFs and GenotypeGVCFs on their GVCFs. Each run changed one option or a few related ones, for example `--min-pruning 1`, `--kmer-size 21 --kmer-size 11 --kmer-size 31`, `--pcr-indel-model HOSTILE`, `-GQB 5 -GQB 30 -GQB 100`, `--assembly-region-padding 250`, `-L chr1 -XL chr1:12000-13000 -ixp 10` or `-ploidy 4 --max-genotype-count 5`. Real reads were not part of this check, and options were not combined beyond these runs.

`--max-genotype-count` decides how many alleles stay through a formula with logarithms in GATK; for ploidy 1 to 20 and every count up to 200,000 it gives the same number as the exact count that gatkrs uses.
