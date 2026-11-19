# User workflow references and future acceptance

Static review on 2026-11-18 pinned both public scripts to biotools commit `755bf32484b1065f355f25653d2dfd99ec37e40c`. Exact URLs, hashes and command line locations are recorded in [workflow-reference.json](workflow-reference.json). These scripts were not executed; their current use, correctness and compatibility with GATK 4.7.0.0 are not established.

[BSR/bsrSeq.py](https://github.com/yukaiquan/biotools/blob/755bf32484b1065f355f25653d2dfd99ec37e40c/BSR/bsrSeq.py) invokes MarkDuplicates, AddOrReplaceReadGroups, chromosome-scoped HaplotypeCaller producing GVCF, GatherVcfs, CombineGVCFs and GenotypeGVCFs. It also uses samtools CSI indexing. GatherVcfs now has a bounded ordered-shard slice; the other five commands remain unimplemented. Existing native BAM BAI/CSI queries provide useful foundations but do not establish compatibility with this pipeline, index generation or gVCF calling.

[gatk/gatk_vcf_filter.py](https://github.com/yukaiquan/biotools/blob/755bf32484b1065f355f25653d2dfd99ec37e40c/gatk/gatk_vcf_filter.py) selects SNP/INDEL records, applies named quality expressions, and exports variant fields to tables. SelectVariants now has a bounded type-selection slice for sites-only or already-sorted ASCII sample headers; VariantFiltration now supports the documented scalar numeric hard-filter slice; VariantsToTable has a documented partial implementation. All-sample preservation is supported in this limited scope; sample subsetting and unsorted-header re-encoding remain outstanding. The script also relies on bcftools CSI indexing. Its end-to-end behavior, VCF CSI handling and all invoked command options are not validated by current table tests.

## Proposed acceptance sequence

This is a prioritization inference from source inspection, not a reduced replication scope:

1. Build a bounded SelectVariants/VariantFiltration slice with correct VCF writing, type selection, missing annotation behavior, named expressions and filter propagation; compare full records, headers, table results and failures with pinned GATK. Verify the actual `-OVI False` usage and external indexing requirements separately.
2. Extend BAM writing/read-group handling and duplicate marking with ordering, metrics, mate and BAI/CSI interoperability checks before claiming the preprocessing stage.
3. Implement and validate caller/assembly/reference-confidence foundations, then chromosome gathering, gVCF combination and genotyping. Test real and synthetic multi-sample data, boundary records and malformed inputs before end-to-end claims.

The broader full-replication objective remains unchanged. These two examples are acceptance candidates, not an exhaustive command list. Native BAI and CSI support remains a shared requirement across applicable BAM tools; VCF CSI and index generation are separate outstanding capabilities.

## Licensing and evidence limits

The GitHub license endpoint did not establish a license for these reference scripts (HTTP error); this is not evidence that no license exists. Only links, hashes and behavioral summaries are retained in tracked documentation. Downloaded scripts remain ignored, were not executed, copied into implementation or redistributed. No other user Rust project was used. Any future code reuse requires an independent license and pinned-GATK behavior review. Existing GATK source notices and dependency licensing records are unchanged.

## Additional Rust reference requested by the user — 2026-11-18

User-supplied reference: https://github.com/SynapticFour/gatk-rs . The public README, LICENSE and NOTICE.md were reviewed on this date (main branch, not yet pinned for implementation reuse). Root license is Apache-2.0; NOTICE identifies independent authorship and separate terms for dependencies, oracle binaries and test datasets. This review imported no implementation or fixtures.

Its documented baseline is GATK 4.4.0.0, whereas this project targets 4.7.0.0. Its scoped germline-calling claims are not evidence of full compatibility with either version. If a difficult implementation issue benefits from this reference, first pin a commit, inspect the relevant file and dependency licenses, retain applicable copyright/LICENSE/NOTICE text and modification notices for any reused code, and independently test the resulting behavior against this project's fixed oracle. Native BAI/CSI requirements remain unchanged.

The user has now explicitly requested pushing validated code to their private remote, superseding earlier local-only instructions. No remote is configured in this checkout and the destination remains unresolved; the repository URL has been requested. Do not infer the reference repository is the push destination. Existing LICENSE, NOTICE and dependency notices are tracked; ignored oracle binaries, downloaded source, external genomic data and build outputs are absent from tracked history under upstream/, target/ and tests/work/.

## Private repository destination update — 2026-11-18

The user explicitly requested creation of a new `gatk-rs` repository after the destination question; private visibility remains required from the earlier instruction. This supersedes the unresolved-name restriction. Creation/upload is pending GitHub authentication, not a missing authorization. Do not claim the remote exists until creation and private visibility are verified. Preserve local history, source licensing and notices; do not include ignored original binaries/data.

## Current verified progress — 2026-11-19 (Asia/Singapore)

Private publishing is established at https://github.com/yukaiquan/gatk-rs; the earlier authentication/destination notes are historical. Updates preserve remote snapshot ancestry with a checked expected head and no force push.

GatherVcfs joins ordered same-sample VCF/gVCF shards, including unindexed standard BGZF input, into bounded plain output with index creation explicitly disabled. Synthetic reference blocks and multi-allelic `<NON_REF>` likelihoods, plus split original tetraploid VCF data, are checked against the fixed oracle. A gather -> scalar hard filter -> table pipeline also passes. Header/schema reconciliation, compressed/indexed gathered output and the user's complete BSR pipeline remain unverified or unsupported. Caller, assembly, CombineGVCFs, GenotypeGVCFs, duplicate marking and read-group rewriting are still major outstanding work; gathering existing gVCFs does not implement any of those algorithms.

## Native compressed output — milestone 58

Selection, scalar filtering and gathering now produce BGZF `.vcf.gz`/`.g.vcf.gz`. Real and synthetic data are accepted by external HTSlib TBI/CSI indexers and original GATK IndexFeatureFile, and indexed retrieval is checked. Native index creation remains a separate outstanding stage; commands still require index creation explicitly disabled, and subsequent Rust VCF tools generally require an external TBI. This does not add HaplotypeCaller or joint genotyping, nor validate the full user workflow.

## Native indexing checkpoint

Milestone 59 adds a separate native `IndexFeatureFile` step for bounded sorted BGZF VCF/gVCF. Selection/filtering/gathering can now produce BGZF and then native TBI without runtime Java/Python. Automatic paired output/index publication remains disabled. Native writer -> native index -> original GATK/HTSlib region queries is tested alongside real data. VCF CSI, large-genome indexing beyond the documented budgets, caller/assembly and joint genotyping remain outstanding; the complete user pipelines are not yet validated.

## PairHMM foundation checkpoint

Milestone 60 adds raw read/haplotype log10 likelihood evaluation with direct original EXACT-engine comparisons. Real BAM sequences/qualities are tested against synthetic candidate haplotypes; this is not a validated HaplotypeCaller workflow. A future integration must correctly perform caller-specific clipping and quality adjustments, candidate assembly, normalization and genotyping before exposing variant calls. Existing BAI/CSI pileup and native VCF TBI workflows remain independent.

## Quality-capping checkpoint

Milestone 61 integrates the pinned post-PCR MAPQ/minimum-quality stage with the raw PairHMM core and verifies exact adjusted arrays and downstream likelihoods, including real BAM base qualities/MAPQ with synthetic candidate/indel inputs. It assumes clipping and PCR adjustment have already been handled externally or explicitly disabled; neither step is implemented. Active regions, local assembly and complete calling remain future stages.

## Terminal soft-clipping checkpoint (milestone 62)

Milestone 62 connects supported mapped terminal soft-clip removal to quality capping and exact-log PairHMM in a developer probe. Original-read and synthetic-flank comparisons validate this bounded sequence of operations, not full caller preprocessing. PCR/DRAGstr, record/tag handling, active regions, assembly and genotyping remain incomplete.

## Activity smoothing checkpoint (milestone 63)

Milestone 63 adds an independently verified ordinary activity-probability smoothing stage. Inputs are already computed probabilities; no BAM-to-activity inference or region extraction is exposed. Synthetic original-runtime comparisons establish numeric filtering semantics only. HQ-soft-clip propagation, assembly-region partitioning, local assembly and genotyping remain missing.

## Forced region checkpoint (milestone 64)

Milestone 64 connects ordinary-state smoothing to forced final region partitioning and padding. Synthetic direct-JAR tests establish exact region geometry and flags, including long active runs and contig edges. Input activity inference, streaming readiness, HQ-soft-clip propagation, region/read/reference attachment and complete assembly/calling remain missing.

## HQ activity checkpoint (milestone 65)

Milestone 65 supplies HQ-soft-clip metadata propagation through smoothing and forced region geometry, using synthetic numeric states and original-runtime comparisons. It does not derive activity or HQ extents from reads and therefore does not yet establish BAM-to-activity end-to-end compatibility. Streaming readiness, read/reference attachment, assembly and genotyping remain missing.


## Milestone 66: read-derived likelihood substage

Synthetic BAM + FASTA -> native Pileup -> SNP-only genotype likelihoods is differentially verified against original GATK 4.7.0.0. These are likelihoods, not activity probabilities. PL conversion and original genotyping priors/posterior remain necessary before connecting this evidence to existing smoothing and forced regions. Full user variant-calling workflows are still incomplete. See ACTIVITY-EVIDENCE.md.


## Milestone 67: SNP evidence to activity regions

The restricted single-sample SNP evidence path now includes PL conversion, default-prior activity posterior, ordinary smoothing and forced regions, tested through original component composition on synthetic data including BAM/FASTA. This supersedes the milestone-66 posterior gap within that domain. Full caller read filtering, multi-sample/indel/HQ handling, streaming, assembly and genotyping remain missing. Results are activity evidence, not called variants; see ACTIVITY-POSTERIOR.md.


## Milestone 68: independent assembly graph foundation

Already-usable sequence strings can be threaded into a bounded, unpruned unique-kmer graph with original-compatible support and reference recovery. This is not yet connected to active-region read/reference selection and does not produce candidate haplotypes or variants. Synthetic graph tests pass; full user calling workflows remain incomplete. See READ-THREADING.md.


## Milestone 69: pruned graph candidates

The independent sequence graph foundation now produces fixed-threshold-pruned graphs and bounded complete candidate sequences/scores. Reference sequences survive pruning, and multi-candidate/rejection boundaries are tested. This is not yet a region-to-read-to-haplotype calling workflow; near-tie candidate order differs in two tested cases. See ASSEMBLY-PATHS.md.


## Milestone 70: candidate strings to raw read likelihoods

An independently verified synthetic sequence graph -> candidate -> prepared-read likelihood matrix path is now available. It is not yet an active-region/BAM-to-variant workflow: read attachment/preparation, reference alignment, caller normalization/filtering and genotyping remain missing. Graph score and likelihood are separate; see CANDIDATE-LIKELIHOODS.md.


## Milestone 71: postprocessed candidate likelihoods

The synthetic sequence candidate -> raw PairHMM -> likelihood flooring -> fixed-error filtering path is independently compared with original components. Read identities remain available through original indices. Dynamic qualification, reference alignment/event extraction, general read attachment and genotyping remain missing. HaplotypeCaller is still not an implemented command; see LIKELIHOOD-POSTPROCESS.md and TOOL-INVENTORY.md.


## Milestone 72: aligned candidate strings

The synthetic graph -> candidate -> reference CIGAR path is compared with the original graph classes and CigarUtils, within the explicitly restricted substitution/single-pure-indel domain. This supersedes the reference-alignment gap only within that domain. Event extraction and full BAM-to-variant calling remain incomplete; no HaplotypeCaller command is exposed. See HAPLOTYPE-ALIGNMENT.md.


## Milestone 73: candidate event representation

The bounded synthetic graph -> candidate -> CIGAR -> candidate-event path is now compared with original components. This supersedes the event-extraction gap only for SNPs and a single pure anchored short indel; unresolved boundaries are explicit errors. These events lack genotypes, likelihood marginalization, confidence and full BAM-to-call orchestration. See CANDIDATE-EVENTS.md; HaplotypeCaller remains unimplemented.


## Milestone 74: bounded genotype likelihoods and assignment

The synthetic candidate-event/EXACT-PairHMM path now reaches an independently verified isolated-site diploid result, with optional explicit fixed postprocessing. This supersedes the genotyping gap only for the documented biallelic fresh-genotype assignment domain. Full read qualification, overlapping/multiallelic sites, priors/confidence, annotations, formal VCF/gVCF and complete user calling workflows remain missing. See DIPLOID-GENOTYPING.md.


## Milestone 75: experimental prepared-input VCF artifact

Supported synthetic reference/assembly segments and prepared reads now reach a standalone single-record VCF example. Candidate records can retain 0/0 or ./.; this is not original caller emission policy. No full BAM-to-VCF pipeline, annotations, calibrated confidence, multi-site or reference-confidence output is provided. See EXPERIMENTAL-VCF.md for reproducible sample artifacts and independent original reader checks.


## Milestone 76: actual BAM/FASTA input to experimental VCF

Synthetic BAM/FASTA files now reach independent-reader-validated experimental VCF without a user-prepared TSV. The initial domain requires full-span unpaired reads in an explicit small region, and uses a bounded full scan rather than index traversal. Typical paired/partially overlapping workflows, full region discovery, confidence and formal emission remain missing. See BAM-EXPERIMENTAL-VCF.md for the accepted input and original-component comparison.


## Audited BAI/CSI experimental VCF (milestone 77)

The BAM/FASTA example now offers `--indexed-audit`: actual native BAI/CSI interval queries are checked against all decoded overlapping full-scan records before output. Missing/ambiguous/stale or corrupt indexes reject; no fallback or speedup claim. Exact-span unpaired/single-site restrictions remain. See [BAM-INDEXED-VCF.md](BAM-INDEXED-VCF.md) for bounded audit semantics and verification; no additional upstream command is counted.


Milestone 78 adds opt-in [single-M partial-read clipping](BAM-PARTIAL-VCF.md) to the experimental BAM bridge, combinable with audited BAI/CSI. Default exact-span behavior and all general-caller limitations remain; partial indels/pairing and short retained evidence reject explicitly. No new upstream command is counted.


Milestone 79 adds a separate `--partial-indel` opt-in for [retained internal short indels](BAM-INDEL-VCF.md), preserving at least one aligned base on both sides. Cuts touching/removing gap flanks reject; prior single-M mode and all complete-caller limitations remain.


Milestone 80 adds an independent [known-pair overlap quality component](FRAGMENT-QUALITY.md) for single-M alignments. Original base/indel quality behavior is verified on explicit mate pairs; no BAM pairing or caller integration is enabled, and existing paired-read rejection remains.


Milestone 81 provides a separate [strict BAM fragment diagnostic](BAM-FRAGMENTS.md): per-RG name grouping, reciprocal metadata guards and interval/index audits. It does not enable paired reads in the caller or invoke overlap-quality adjustment.


Milestone 82 connects the bounded components through an [explicit exact-span paired VCF option](BAM-PAIRED-VCF.md). It requires complete single-M pairs, rejects other paired scenarios and leaves default calling unchanged; this is not complete paired HaplotypeCaller behavior.


Milestone 83 adds a separate [partial-region paired option](BAM-PARTIAL-PAIRED-VCF.md) for adapter-free single-M mates that both remain valid and overlap after clipping. It follows the verified clip-sort-adjust sequence, rejects outside/incomplete mates and leaves earlier modes unchanged.


Milestone 84 adds a synthetic small-contig BAM → activity → multiple isolated active cores → assembly/genotype → merged VCF acceptance path. Original components verify geometry and per-site fields, and original VariantsToTable reads the merged file. This does not establish full HaplotypeCaller, gVCF or the complete user workflow. See BAM-MULTI-REGION.md for the strict mismatch coverage/ownership contract.


Milestone 85 extends the synthetic BAM activity/assembly/genotype composition to cis/trans and adjacent SNPs within a core, using original event merging/allele mapping and complete regional haplotype likelihood matrices. This is not full-original-command end-to-end validation; gVCF, complete emission/confidence, paired/indel calling and general inputs remain unsupported. See REGIONAL-SNPS.md.


Milestone 86 compares actual original HaplotypeCaller default/controlled commands on six identical synthetic BAM/FASTA profiles. Full field-level reports retain missing QUAL/annotations and residual default-PCR differences; an explicit fixed-likelihood mode repairs a demonstrated PL gap. This is bounded command-level evidence, not completion of HaplotypeCaller, gVCF or the full user workflow. See HAPLOTYPECALLER-E2E.md.


Milestone 87 validates default CONSERVATIVE PCR adjustment in the synthetic full-command matrix and separates a remaining default-assembly/k boundary difference. Controlled CONSERVATIVE/NONE comparisons agree on admitted records; the long-repeat original-only calls remain explicitly rejected by Rust. No short-indel, confidence or gVCF workflow is enabled. See PCR-ERROR-MODEL.md.

Milestone 88: mixed SNP/short-indel calling remains blocked; joint assembly evidence and actual original command comparisons are documented in MIXED-EVENT-ACCEPTANCE.md. No production option or default changed; normalized overlapping-event acceptance is unverified.

Milestone 89 adds experimental disjoint mixed-event diagnostic components (`--mixed-events`), not a mixed BAM caller. See MIXED-EVENT-MAPPING.md for per-field full-command differences, normalized overlap refusal and the multiallelic boundary blocker. Existing defaults remain unchanged.

Milestone 90: actual full-command traces locate mixed PL preparation/normalization differences; bounded GQ/AD diagnostics are opt-in with `--mixed-events --annotations`. See MIXED-PL-TRACE.md. Mixed BAM-to-VCF remains refused, with no default changes.

Milestone 91 provides an independent **test-only** BAM mixed-candidate audit. The release gate fails on two controlled repeat-insertion PL differences; no public mixed-calling opt-in is enabled. See INDEPENDENT-MIXED-AUDIT.md for scope, negative cases and reproduction.

Milestone 92 traces the two residual PL failures to differing candidate-window lengths and PairHMM initialization, not a rounding implementation bug. No tolerance or public mixed opt-in is added. See MIXED-ROUNDING-ROOT.md for exact-stage and rounding-boundary evidence.
