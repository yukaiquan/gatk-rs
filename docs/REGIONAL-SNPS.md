# Opt-in multiple SNPs within one active region

Milestone 85 extends `bam_multi_region BAM FASTA K --multi-snps` with 1..16 distinct biallelic SNPs per active core. Without the flag, the milestone 84 one-SNP-per-region contract remains unchanged. The option does not enable indel, paired, noisy-data, multisample or complete HaplotypeCaller support.

## Haplotype evidence and original definitions

The fixed GATK 4.7.0.0 HaplotypeCallerGenotypingEngine builds EventMaps, visits sorted event starts, obtains and merges events at each location, calls AssemblyBasedCallerUtils.createAlleleMapper, and max-marginalizes its existing read-by-haplotype likelihood matrix to read-by-allele likelihoods. In the admitted SNP-only domain, a haplotype carrying that SNP belongs to its alternate allele; a haplotype with no event at that location belongs to reference **even when it carries another SNP elsewhere**. Multiple haplotypes supporting an identical event map to the same allele. The reference allele is first.

Rust now follows that bounded mapping. It computes the complete regional candidate-haplotype × read PairHMM matrix once, then uses a separate disjoint mapping of those same rows at each site. It does not score isolated single-base synthetic haplotypes or infer genotypes from independent pileup counts. The existing original-verified max marginalization, diploid GL, PL rounding and explicit USE_PLS_TO_ASSIGN component produce unphased GT/PL.

`multi_site::genotype_snps` exposes the events, complete haplotype-to-allele maps and likelihood results for inspection. `multi_site_genotype` is a bounded TSV diagnostic for explicitly supplied full haplotypes/matrices. Its six fields are contig, one-based reference start, k, reference bases, comma-separated haplotypes and semicolon-separated matrix rows (comma-separated log10 values). Output retains input haplotype row order in each map and sorts sites by position. It does not assemble supplied haplotypes or claim they are biologically correct.

Event extraction uses the existing original-checked alignment and EventMap maxMnpDistance=0 semantics: adjacent substitutions remain separate SNPs. Indels, MNP policy changes, overlapping or duplicate events, multi-allelic sites, partially determined haplotypes and duplicate candidate sequences are rejected. Equal-length candidate sequences alone are insufficient: any alignment-derived non-SNP event also rejects. No deletion-spanning star allele, padding of indel alleles or phasing is implemented. In particular, cis/trans evidence tests verify haplotype grouping and likelihoods; emitted `/` genotypes do not assert phase.

## Region and read contract

All prior small-contig, single-sample, high-quality unpaired single-M BAM, ACGT, resource, DAG/unique-k-mer and input validation limits remain. Every attached read must cover every candidate SNP in its region. This conservative new guard ensures the admitted reads overlap every site; general original site-specific evidence selection/soft-clip overlap margins remain absent. A partial read that misses another regional candidate rejects the entire result rather than being silently reused or dropped.

The shared merge layer accepts multiple records only in this explicit mode. Each site must belong to its unpadded region core, match the admitted-read mismatch manifest, and occur exactly once. All active regions must return results, and the whole-contig manifest must be completely covered. Cross-core padding candidates, missing or duplicate positions and inconsistent headers/contigs reject. Results are buffered until all checks pass and sorted under a single VCF header. Core endpoint, reversed output order, duplicate and missing-position tests cover the merge contract.

The pipeline retains the previous full-scan policy; it does not change existing native BAI/CSI support or enable indexed querying in this example. Missing QUAL, FILTER, INFO, GQ, DP, AD and reference confidence remain explicitly unavailable. Full original likelihood postprocessing/filtering, assembly finalization, genotype priors/emission, physical phasing and annotations are not reproduced.

## What is compared

`python3 scripts/regional_snps_differential.py` runs an independent Java adapter that invokes original EventMap, actual event merging and allele-mapper methods, AlleleLikelihoods.marginalize, GenotypeLikelihoodCalculator and makeGenotypeCall. Synthetic explicit matrices test cis, trans and all four two-SNP haplotypes, adjacent/separated SNPs and reversed row order. Allele maps and marginalized values must match exactly; genotype GL tolerates 1e-9 while PL/GT must match exactly.

Synthetic BAM tests connect activity, regions, assembly, full PairHMM matrices and multi-site VCF. Their comparison independently invokes the corresponding original components and original VariantsToTable reads each merged file. **This is a runnable restricted Rust BAM-to-VCF composition with original component-level differential validation, not an end-to-end comparison with the full original HaplotypeCaller command.** No equivalence is claimed for QUAL, confidence, annotations, filtering/emission, phase, caller sensitivity or missing workflow steps.

See `regional-snps-results.json` and `regional-snps-verification.json` for measured results. Source hashes and retained Apache-2.0/MIT attribution are in `regional-snps-source.json`; no runtime dependency, copied upstream implementation or external dataset is added.


Milestone 86 adds a separate full-command baseline and optional `--caller-fixed-likelihoods`; see [HAPLOTYPECALLER-E2E.md](HAPLOTYPECALLER-E2E.md). The earlier component results remain component-only; raw behavior is unchanged without the new flag.
