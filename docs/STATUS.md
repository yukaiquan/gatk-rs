## Calling confidence boundary correction

The two-sample retained-call core now distinguishes strict log10 ALT plausibility (including upstream epsilon) from inclusive site emission. 140 pure numeric pinned-original API comparisons match; the old gate differs in 88 boundary combinations. Two unit tests and static checks pass. Default threshold remains 30; custom CLI thresholds are not enabled. Full-file regression remains unverified: available distinct-ALT files contain excluded zero-depth blocks, and automatic approval rejected the old file-reading regression. See [evidence and precise scope](CALL-CONFIDENCE.md).

## Native per-sample strand audit

Native shared and distinct-SNP paths already refused each SB contributor at total <=2; the artificial low-count FS bug was not silently accepted there. Both now retain per-sample counts through the shared threshold helper, preserving refusal and replacing unchecked validation sums. Nine pure-count original FS/SOR comparisons pass; two installed positive-depth region finals match full frozen rows. 31 frozen candidates contain zero-depth reference blocks and were deliberately not executed under this task. See [exact coverage and remaining branch](NATIVE-STRAND-AUDIT.md).

## Artificial single-SNP high-QD file chain

Internal annotated 6/12-sample merge → independent reopened-file genotype now uses the QD stream. Four positive-depth numeric scenarios (low/high × 6/12), both orders: 8 complete merges and 16 independent final rows match GATK 4.7.0.0. The full-row test also found and fixed per-sample FS thresholding (SOR retains positive counts). Existing annotated regression: 8 merges/16 finals. No native CLI/sample admission change. See [scope and commands](ARTIFICIAL-HIGH-QD.md).

## Positive-depth QD computation chain

Extracted the shared two-sample QD finalizer, reusing GT/AD denominator, Java-compatible stream and decimal formatter. Eight numeric cases repeated in two fresh streams exactly match pinned original annotations; four numeric tests and 14 interval/BED regressions pass. Existing optional stream branch reuses this module; all input admission remains unchanged. No new merged-file or Caller execution evidence. See [QD computation scope](QD-ANNOTATION-CHAIN.md).

## Coordinate-only resolved window correction

`IntervalSet::resolve` now materializes padding, contig clipping and post-padding union even without exclusions. Fixed GATK 4.7.0.0 integer API comparison improved from 3/10 to 10/10; all 12 targeted coordinate tests pass. No Caller/read/sequence/variant execution or new mode. See [scope, reproduction and source](COORDINATE-WINDOWS.md).

# Installed Rust-pair CSI file handoff

Existing compressed input already supports explicit CSI with rust-pair. Verified saved producer text -> newly published BGZF/CSI -> installed Combine -> newly written/indexed merged BGZF -> independent Genotype. Six compressed and six equivalent plain chains match complete frozen original rows; 48 downstream CSI queries and 28 guards pass. No algorithm/CLI changes or Caller/BAM execution. See [commands and exact boundaries](RUST-PAIR-CSI-HANDOFF.md).

# Validated Caller producer file interface (CLI unchanged)

Added a saved-text SNP/reference producer validator and reusable atomic BGZF/CSI publisher, preserving every original byte under `sample.g.vcf.gz`. Twelve saved artifacts (four distinct producer contents) pass 36 CSI queries and 24 guards; existing final/merged bundle regression passes. No Caller, BAM or new biological data; this is file-interface acceptance only. See [contract and limits](PRODUCER-OUTPUT.md).

# Installed different-ALT SNP retention milestone

One explicit `--rust-distinct-snp true` profile now connects Combine to independently reopened Genotype for full ALT retention, single-ALT trimming and valid empty final VCF. Seven frozen native cases × two orders pass complete intermediate/final row comparisons, plus 28 saved merged-source reads, 36 regional CSI queries, two empty-index checks and 39 guards. Default modes remain unchanged. See [contract and evidence](CORE-DISTINCT-SNP.md).

# Installed one/two-contributor insertion contract

The existing explicit insertion flag now selects strict disjoint merged FORMAT contracts without fallback. Two installed dual-contributor order chains match complete original intermediate/final rows, eight CSI queries and 45 checks; old single insertion/deletion/SNP regressions pass. See [installed acceptance](DUAL-INSERTION-CLI.md). Default SNP and all other profiles remain unchanged.

# Independent dual-contributor insertion evidence

The saved, hash-verified native two-contributor insertion now passes a separate internal merged-reader contract without MIN_DP at the variant. Five complete final-row comparisons (one fixture, two orders, original/native merged sources plus hash-locked original) and 27 guards pass; installed single-contributor modes remain unchanged. See [contract and evidence](DUAL-INSERTION-MERGED.md). No BAM, Caller or new original runs.

# Installed explicit deletion Combine → Genotype — 2026-11-25

Separate `--rust-single-deletion true` options reuse the verified native merge, complete independent reader and model. Two installed orders of one frozen fixture match all 41 merged records and the final row; eight CSI queries and 55 guards/checks pass. Whole REF and interior-star evidence stay strict; old SNP/insertion modes remain unchanged. [Commands and bounds](CORE-DELETION.md), [evidence](core-deletion-cli-results.json).

# Independent merged-file deletion reader — 2026-11-25

The internal reader now validates the complete two-base REF and the canonical interior star before existing deletion inference. Five full-row comparisons from one frozen fixture and 25 guards pass; default/public insertion modes still refuse deletion. No BAM, Caller, Java or new variant generation. [Representation and limits](MERGED-DELETION.md), [evidence](merged-deletion-results.json).

# Installed single insertion Combine → Genotype — 2026-11-25

Combine now offers explicit `--rust-single-insertion true`, reusing native merge and independent downstream validation before plain-file publication. Two installed process chains from the same frozen fixture match all 40 merged rows and the final row per order; eight CSI queries and 28 guards pass. Compressed Combine input/output and other profiles remain closed. [Commands and scope](COMBINE-INSERTION.md), [evidence](combine-insertion-cli-results.json).

# Installed explicit insertion GenotypeGVCFs — 2026-11-25

`--rust-single-insertion true` now selects the existing independently validated reader and indel model. Eight installed complete-row combinations from one frozen fixture, 20 explicit CSI queries and 40 guards pass. Plain input only; optional existing CSI directory publisher; SNP defaults and other profiles unchanged. [Commands and boundaries](GENOTYPE-INSERTION.md), [evidence](genotype-insertion-cli-results.json).

# Independent merged-file insertion reader — 2026-11-25

An internal developer mode now validates and independently genotypes an existing native single-base insertion merged gVCF using the indel prior. Five full-row comparisons (one frozen fixture, two orders/two schemas) and 21 guards pass; public SNP-only CLI admission stays unchanged. No BAM/Caller or new original run. [Contract and limits](MERGED-INSERTION.md), [evidence](merged-insertion-results.json).

# Single-pass installed SNP / INDEL split — 2026-11-25

SelectVariants now offers an explicit Linux paired split with one measured reference audit and one source VCF visit (previous two invocations: two each). Ten complete-byte original comparisons and 19 guards pass, including optional CSI for header-only INDEL and failure after staged outputs. Existing mode and metadata limits remain. [Command and limits](SELECT-PAIR.md), [evidence](select-pair-results.json).

# Installed four/five-sample Combine CSI chains — 2026-11-25

Existing native four/five single-SNP modes now select the same Combine CSI directory publisher as the region mode. Ten installed independent merge→genotype chains match frozen complete rows; 147 explicit HTSlib queries and 40 guards pass. Input index selection remains independent and three-sample compression stays closed. [Commands and bounds](COMBINE-COHORT-CSI-BUNDLE.md), [evidence](combine-cohort-bundle-results.json).

# Installed CSI final VCF type selection — 2026-11-25

Actual region bundle outputs now have installed downstream SNP/INDEL evidence. SelectVariants gained a validated limited `-R` path and original-equivalent reference metadata, including valid header-only INDEL output. CSI-only input is a Rust extension; the pinned original is compared on exact lossless decompression. No-reference defaults and core calling limits remain unchanged. [Commands and distinctions](CSI-DOWNSTREAM-SELECT.md), [evidence](csi-downstream-select-results.json).

# Installed region Combine → Genotype CSI bundles — 2026-11-25

Combine now reuses the existing atomic directory publisher under explicit `--rust-region-input true --rust-output-bundle CSI`. Installed Genotype independently reads the newly created gVCF/CSI and emits its own bundle. Both frozen input orders match complete original rows; 48 HTSlib queries and 27 guards pass. Default single-file/index-disabled behavior is unchanged. [Commands and bounds](COMBINE-REGION-CSI-BUNDLE.md), [evidence](combine-region-bundle-results.json).

# Unaligned six/twelve-sample reference blocks — 2026-11-25

Internal positive-depth artificial merge/final kernels now share bounded interval validation instead of assuming three aligned rows. Eight original comparisons cover 162 complete merged records; sixteen independently reopened final rows and 25 guards pass, including varied per-block GQ/PL. Public CLI boundaries remain unchanged. [Implementation, reproduction and limitations](COHORT-BLOCK-PARTITIONS.md), [evidence](cohort-block-results.json).

# Six/twelve-sample artificial annotation inference — 2026-11-25

Fixed the shared merge upper-median shortcut for more than two contributors. Eight independently generated original merge/final pairs now match eight Rust merged and sixteen independently re-opened final data-row sets, including SB-derived FS/SOR, raw MQ, RankSum and InbreedingCoeff. Nineteen guards pass. This is an internal positive-depth artificial single-SNP contract; public 3–5-sample limits and default behavior are unchanged. [Scope, reproduction and remaining gaps](COHORT-ANNOTATIONS.md), [Rust evidence](cohort-annotation-results.json).

# Three/four/five-sample native CSI bundles — 2026-11-25

The existing cohort modes now reuse the same atomic directory publisher, without changing genotype/annotation code or input limits. Installed tests pass 120 bundles plus three race winners, 246 CSI queries and 154 guards. Three-sample compressed input remains closed. [Commands and six-plus evidence gaps](COHORT-CSI-BUNDLE.md), [results](cohort-csi-bundle-results.json).

# Native Genotype CSI directory output — 2026-11-25

Explicit `--rust-output-bundle CSI` writes BGZF+CSI in a private stage and publishes one new directory. Installed tests pass 27 complete bundles plus a race winner, 56 HTSlib queries and 43 guards; old single-file behavior remains unchanged. [Command and limits](GENOTYPE-CSI-BUNDLE.md), [evidence](genotype-csi-bundle-results.json). Native short-reference two-sample single-SNP profiles only.

# Native indexed-reference + CSI combination — 2026-11-25

Installed GenotypeGVCFs now has direct combined-option evidence: 18 complete rows, nine plain regressions/CSI queries and 36 guards. Fixed a reproduced missing-EOF CSI acceptance bug using the existing complete bounded decoder, without changing BAM or input scope. [Command, fix and limits](GENOTYPE-INDEXED-CSI.md), [evidence](genotype-indexed-csi-results.json).

# Native annotations through reference sessions — 2026-11-25

The native merged-file parser now connects audited absolute reference access directly to the existing joint/annotation kernel without rewriting merged evidence. Fifteen frozen session whole-row comparisons and 20 CLI comparisons pass, plus existing region/core regressions. [Changes and missing long-coordinate evidence](NATIVE-SESSION-ANNOTATIONS.md), [results](native-session-annotations-results.json). Public input limits remain unchanged; no new example or mode.

# Installed artificial high-coordinate acceptance — 2026-11-25

A separately installable Rust example reuses the existing artificial merge and independent genotype kernels, invokes installed gatkrs for CSI, and publishes one new directory. Empty-PATH installed tests cover both input orders, failure cleanup and same-target concurrency. [Commands and exact scope](ARTIFICIAL-HIGH-ACCEPTANCE.md), [evidence](artificial-high-installed-results.json). No public production-mode expansion.

# Actual high-coordinate artificial CSI chain — 2026-11-25

At SNP 536871169 on a fully written 536871424-base reference, both Rust merges and four independent final rows match fresh original GATK runs. Eight explicit HTSlib CSI queries and four rejection/publication guards pass. [Scope, resources and reproduction](ARTIFICIAL-HIGH-COORDINATE.md), [evidence](artificial-high-coordinate-results.json). Separate internal artificial contract only; public CLI limits unchanged.

# Independent artificial merged-file genotyping — 2026-11-25

Actual original and Rust merged files now feed independent Rust inference, with no retained Combine state. Sixteen complete final-row comparisons, 16 explicit CSI queries and 23 guards pass. [Scope and reproduction](ARTIFICIAL-MERGED-LONG.md), [evidence](artificial-merged-long-results.json). Internal artificial single-SNP contract only; default CLI and production limits unchanged.

# Fresh artificial long-reference shard evidence — 2026-11-25

New 24/36 kb two-contig artificial references and direct original Combine/Genotype runs establish eight full merge/final row matches plus eight original reads of Rust merged files. An internal session-based single-SNP adapter reuses inference kernels; public CLI limits remain unchanged. [Scope and unresolved native contracts](ARTIFICIAL-LONG-SHARD.md), [evidence](artificial-long-shard-results.json). No BAM/Caller or translated frozen coordinates.

# Internal same-process reference session — 2026-11-25

A reusable session retains one audited FASTA handle and parsed sidecars across checked requests. Frozen region inputs pass five reordered/repeated computations in one Rust process; component scan instrumentation observes one audit. Source changes invalidate reuse. [Contract and limitations](REFERENCE-SESSION.md), [results](reference-session-results.json). No batch CLI, larger core reference limit or multi-site admission.

# Region Combine uses reference callbacks — 2026-11-25

The existing single-window mode no longer reconstructs the whole sequence. Input REF and emitted block starts use audited absolute FAI access; full M5/dictionary and ACGT checks remain. Both frozen input orders and existing core regressions pass. [Contract and limits](REGION-REFERENCE-ACCESS.md), [evidence](region-reference-access-results.json). The 4096-base region limit is unchanged.

# Shared checked 64-bit FAI access — 2026-11-25

`Reference::fetch` now delegates to a reusable bounded u64 transport component. Seven distinct tests cover wrapping, overflow, truncation, one-seek windows and an actual sparse-file read beyond 4 GiB. Complete reference/M5 validation and core 4096/16384 limits stay intact; frozen Combine/Genotype regressions pass. [Scope and remaining bottlenecks](FAI64-ACCESS.md), [evidence](fai64-access-results.json). No long-chromosome core CLI admission.

# Internal artificial-cohort Genotype final rows — 2026-11-25

The new internal 6/12/32-sample single-SNP path re-genotypes merged evidence and computes IC from projected genotypes. Twelve complete rows match frozen original CLI output; 30 guards and existing four/five-sample regressions pass. [Scope and reproduction](ARTIFICIAL-JOINT-FINAL.md), [results](artificial-joint-results.json). No public count/schema expansion or BAM work.

# Isolated-SNP experimental HaplotypeCaller — 2026-11-25

The explicit public experiment wraps only the existing unpaired single-sample single-SNP producer. Twelve frozen full-gVCF comparisons and14 refusal checks pass. [Contract](HAPLOTYPE-EXPERIMENTAL.md), [results](haplotype-cli-results.json). Paired writes, multi-site integration and flat-terminal-block supplemental tests were not retried. This does not establish general HaplotypeCaller compatibility.

# Explicit experimental GenotypeGVCFs — 2026-11-25

The installed `gatkrs` now accepts a bounded merged gVCF through opt-in GenotypeGVCFs, preserving original/Rust producer schema distinction and zero-depth evidence. Sixteen installed full-row comparisons and 30 contract/publication checks pass. [Command and scope](GENOTYPE-EXPERIMENTAL.md), [evidence](genotype-cli-results.json). No general compatibility, BAM integration or new biological fixtures are claimed.

# Explicit experimental CombineGVCFs — 2026-11-25

An opt-in public command now wraps the existing bounded original-gVCF merger. Eight frozen full merged/final data-row comparisons and 21 contract/publication checks pass with empty runtime PATH. The scope is two samples and one heterozygous SNP contributor, not general CombineGVCFs. [Usage and limits](COMBINE-EXPERIMENTAL.md), [results](combine-cli-results.json). No BAM or multi-site integration changed.

# Independent merged-gVCF input — 2026-11-25

The new bounded `merged_genotype_dev` reads either the original or Rust merged producer directly, validates all records, and reuses the existing inference model without splitting samples. Sixteen frozen complete final-row comparisons and 32 guard cases pass, with empty runtime PATH; missing fields remain distinct from explicit zero-depth evidence. [Contract and command](MERGED-GENOTYPE.md), [results](merged-genotype-results.json). This is not a public GenotypeGVCFs replacement or a new BAM integration.

# Current whole-project audit — 2026-11-25

[Current matrix](TOOL-INVENTORY.md): 312 visible pinned commands, 12 partial public matches, three explicitly experimental core-command entries and one Rust workflow; the isolated HaplotypeCaller experiment is not a general replacement. CSI capacity and quality fixes have separate [evidence](QUALITY-REVIEW.md). Historical milestones below describe their then-current state and may be superseded; use the current matrix links for scope.

# Bounded wide TSV output — 2026-11-25

From private main `7fb1397`, VariantsToTable `--rust-stream-output true` stages the existing renderer's header/record groups to a new plain TSV with Linux no-replace publication. The 69777880-byte wide table now exactly matches a fresh GATK 4.7.0.0 export: measured debug 8.80 s / 9344 KiB RSS. Twenty frozen small original cases and four fresh automatic/molten/split/interval cases pass; late GT/CRC/index, write failure, existing/arriving targets and competing publishers preserve outputs. [Contract](TABLE-STREAM.md), [acceptance](table-stream-results.json), [regression](table-stream-regression.json). 489 Rust tests pass, six ignored; Clippy/fmt, 20 default table cases/10 guards, native pipeline and shared VCF staging safety pass.

BGZF decoding was already incremental. Stream mode adds 1 MiB input-line, 8 MiB metadata, 128-sample and 1024-field limits, plus pre-allocation 64 MiB expanded-header and per-record-group budgets. Total TSV bytes are no longer buffered; default mode's old limit remains. RustVcfWorkflow has not been switched to these options and no unrestricted one-command workflow claim is made. No BAM/gVCF/joint entrance, dependency or other-project changes. Historical milestones follow.

# Streaming driving-VCF validation — 2026-11-25

From private main `a62e9af`, ValidateVariants consumes bounded lines/metadata instead of buffering the whole driving VCF. The 250000-record / 77278621-byte decoded input passes original and Rust REF/ALLELES/CHR_COUNTS validation at measured debug 3.95 s / 9344 KiB RSS. Late REF/AC errors and bad indexes reject; Rust intentionally also rejects tail CRC damage accepted by the original. Concurrent validation is read-only and unsupported output targets are untouched. [Scope](VALIDATE-STREAM.md), [acceptance and probe](validate-stream-results.json), [regression](validate-stream-regression.json). 489 Rust tests pass, six ignored; Clippy/fmt and prior core/reference/IDS contracts and native pipelines pass.

The next actual blocker remains VariantsToTable: three columns produce an exact original-matching 52527803-byte TSV, while the 69777880-byte wide original export exceeds Rust's unchanged 64 MiB table-output budget. No full large one-command workflow claim. Driving lines/metadata are now bounded at 1/8 MiB; known-site/reference budgets and unsupported schemas remain. No writing mechanism, BAM/gVCF/joint entrance, dependency or other-project changes. Historical milestones follow.

# Bounded native TBI input — 2026-11-25

From private main `efac1cd`, IndexFeatureFile decodes BGZF and carries virtual record offsets incrementally, using a private disk snapshot for the existing exact source-byte recheck. 250000 records / 77278621 decoded bytes index at measured debug 1.54 s / 9344 KiB RSS; six original indexed queries pass, including a 100000-byte ID, full 65536-byte block, ties and final non-newline record. Prior small TBI is byte-identical. Six damage/order/line guards, snapshot write failure and existing/arriving/concurrent targets leave no partial output. [Contract](INDEX-STREAM.md), [acceptance](index-stream-results.json), [regression](index-stream-regression.json), [original CRLF limitation](index-stream-crlf.json). 489 Rust tests pass, six ignored; Clippy/fmt, six old VCF/three workflow checks and 72 subset comparisons/34 guards pass.

Source 64 MiB caps are removed, but index structures retain one million records, 100000 contigs, 8 MiB names, two million linear windows and 64 MiB serialized TBI limits. The million/million-plus-one boundary passes/rejects. Linux-only no-replace publication now refuses existing indexes. VCF and index remain independent operations; other workflow limits persist. No BAM/gVCF/joint entrance, dependency or other-project changes. Historical milestones follow.

# Streaming BGZF output — 2026-11-25

From private main `0cc6d41`, the explicit SelectVariants streaming option writes standard BGZF `.vcf.gz` with bounded 32 KiB block state and existing no-replace staging. All 77278621 decoded bytes of 250000 synthetic records match a newly run original GATK 4.7.0.0 output. 2360 blocks include exactly one terminal EOF; three original Tabix queries, small/header-only byte parity, late invalid PL, write-failure injection and destination races pass. Debug run: 12.66 s / 9344 KiB peak RSS. [Contract](SELECT-STREAM-BGZF.md), [acceptance](select-stream-bgzf-results.json), [regression](select-stream-bgzf-regression.json). 489 Rust tests pass, six ignored; Clippy/fmt and old/default paths pass.

Indexing remains independent: native IndexFeatureFile still rejects this >64 MiB decoded input without leaving an index; original indexing and retrieval are verified. No paired publication, input compression, interval/ALT-trimming expansion, workflow streaming, BAM/gVCF/joint integration, dependency or other-project change. Historical milestones follow.

# Plain SelectVariants streaming — 2026-11-25

From private main `1591ab9`, explicit `--rust-stream-output true` stages ordinary VCF on disk with bounded buffers and no-replace Linux publication. 250000 synthetic records / 77278621 output bytes match complete original GATK 4.7.0.0 VCF; three Tabix queries, late invalid PL, injected write failure, old/arriving destinations and competing producers pass. Measured debug RSS 9344 KiB, 11.97 s. [Contract](SELECT-STREAM.md), [acceptance](select-stream-results.json), [safety](select-stream-safety-results.json), [regression](select-stream-regression.json). 489 Rust tests pass, six ignored; Clippy/fmt and old ordering/default combinations pass.

Scope is new plain `.vcf` output, plain input, no intervals or ALT trimming. Existing default, compressed/index/table/workflow limits remain. No BAM/gVCF/joint or other-project changes, no new dependencies; normal-failure cleanup does not promise crash cleanup or power-loss durability. Historical milestones follow.

# Window-bounded final-VCF ordering — 2026-11-25

From private main `3f3ab6f`, trimming-induced coordinate sorting now bounds the pending 20-base-shift window rather than total record count. **120,005** synthetic records match the complete original GATK 4.7.0.0 VCF, four original Tabix queries and complete native VCF/TSV workflow; late errors preserve old outputs, and concurrent publishers produce one complete winner. Dense 100000/100001 records still accept/reject; dictionary and contig-block budgets remain. Six old complete VCFs, twelve queries, three workflows, fifteen guards and three races pass. Existing SNP/default combinations: 72 complete comparisons and 34 guards pass. Rust: 488 passed, six ignored; Clippy/fmt pass. [Contract](TRIM-WINDOW-REORDER.md), [acceptance/measurements](trim-window-results.json), [regression](trim-window-regression.json).

The pipeline still buffers serialized output with a 64 MiB limit; this is not arbitrary-scale streaming or an external sorter. Debug-build measurements for 50,000 rows are 3.28 s / 18,284 KiB before and 3.98 s / 15,224 KiB after; the completed 120,005-row new run is 8.21 s / 32,104 KiB. These are single-run observations, not a speedup claim. No BAM/gVCF/joint integration, dependency or other-project changes. Historical milestones follow.

# Stable coordinate ordering after trimming — 2026-11-25

From private main `219fac1`, actual POS changes now use bounded dictionary/POS stable sorting, preserving equal-position input order and closing the crossing-record refusal. Six complete VCFs, twelve original Tabix queries and three native VCF/TSV workflows match; fifteen guards and three races pass. Record/dictionary limits are accepted at 100000/10000 and rejected above them. [Contract](TRIM-COORDINATE-ORDER.md), [evidence](trim-coordinate-order-results.json), [final binary](trim-coordinate-order-recheck.json), [regression](trim-coordinate-order-regression.json). Old trimming and 72 SNP combinations regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. Source disorder, incomplete dictionaries and budgets remain explicit rejection boundaries. No BAM/gVCF/joint integration or other-project changes. Historical milestones follow.

# Bounded two-ALT indel trimming — 2026-11-24

From private main `003a996`, used-ALT projection is followed by pinned suffix-then-prefix trimming and POS updates, including both ALT retained. Ten complete VCFs, six native VCF/TSV workflows and a same-position neighbor/index case match GATK 4.7.0.0. Eight guards and three races pass. The original reorders a crossing example; Rust explicitly rejects it as a documented boundary. [Contract](TWO-ALT-INDEL-TRIMMING.md), [evidence](two-alt-trim-results.json), [regression](two-alt-trim-regression.json). Default mixed, biallelic trimming and 72 SNP combinations regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. No BAM/gVCF/joint integration or other-project changes. Historical milestones follow.

# Two-ALT short-indel default subsets — 2026-11-24

From private main `5086607`, bounded two-ALT records with a prefix-anchored short indel and optional padded SNP support ALT-retaining subsets and native validation/table workflows. Sixteen complete VCF and eight complete workflow VCF/TSV comparisons match pinned GATK 4.7.0.0; twenty-one guards and three publication races pass. Original trimming witness moves AC/AT at 51 to C/T at 52: that branch and multi-ALT genotype filtration remain rejected. [Contract](TWO-ALT-INDEL-SUBSETS.md), [evidence](two-alt-indel-results.json), [regression](two-alt-indel-regression.json). Old short-indel trimming and 72 SNP combinations/34 guards regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. No BAM/gVCF/joint integration or other-project changes. Historical milestones follow.

# Short-indel unused ALT removal — 2026-11-24

From private main `b965a47`, bounded biallelic short indels support unused-ALT projection and explicit native workflow removal, default unchanged. Ten complete VCF comparisons and six full workflow VCF/TSV comparisons match pinned GATK 4.7.0.0; fifteen guards and three publisher races pass. Verified original-GT-before-no-call order, REF-only AD/PL/GQ/counts and unchanged deletion REF span. [Contract](SHORT-INDEL-ALT-REMOVAL.md), [evidence](short-indel-trim-results.json), [regression](short-indel-trim-regression.json). Old 72 SNP combinations/34 guards and short-indel FT/compressed workflows regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. Multi-ALT/complex indels remain unsupported; no pending BAM/joint or other-project changes. Historical milestones follow.

# Short-indel FT/no-call workflow — 2026-11-24

From private main `303b918`, genotype filtration accepts the existing anchored biallelic 1–20-base final-VCF indel contract, shared with sample selection. Sixteen complete original VCFs, two FT/no-call/table chains and four native workflows match GATK 4.7.0.0. Thirty-eight guards and four publication races pass; all-ALT-filtered validation fails without publication. [Contract](SHORT-INDEL-GENOTYPES.md), [evidence](short-indel-genotype-results.json), [regression](short-indel-genotype-regression.json). Old SNP/array and short-indel compressed workflows regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. Indel unused-ALT removal remains rejected; no BAM/joint integration or other-project changes. Historical milestones follow.

# Final VCF short-indel workflow — 2026-11-24

From private main `f56e442`, sample subsets now accept anchored biallelic 1–20-base insertions/deletions alongside SNPs. Six complete original VCF/TSV workflow comparisons and two standalone subset comparisons match pinned GATK 4.7.0.0; nineteen guards and three publication races pass. REF validation and deletion/interval overlap are exercised. [Contract](SHORT-INDEL-WORKFLOW.md), [evidence](short-indel-workflow-results.json), [regression](short-indel-regression.json). Existing 72 SNP combinations/34 guards and genotype-array chains regress; 488 Rust tests pass, six ignored, Clippy/fmt pass. No indel genotype filtration or unused-ALT removal; no BAM indel discovery, pending integration or other-project changes. Historical milestones follow.

# Genotype AD/PL payloads and native workflow — 2026-11-24

From private main `f6ba2af`, bounded biallelic SNP genotype filtration preserves standard AD/PL and composes with subset/no-call in RustVcfWorkflow. [Contract and command](GENOTYPE-ARRAYS-WORKFLOW.md), [original evidence](genotype-arrays-results.json), [regressions](genotype-arrays-regression.json). Twelve complete VCF comparisons, two complete VCF/TSV chains and four native workflows match pinned GATK 4.7.0.0. Sixteen guards and four publication races pass; prior genotype/unfiltered/site workflows regress. 488 Rust tests pass, six ignored, Clippy/fmt pass. No array JEXL, multiallelic genotype filtration, pending BAM/joint integration, dependencies or other-project changes. Historical milestones follow.

# Bounded genotype FT filtration — 2026-11-24

From private main `62b7b34`, adds independent VariantFiltration genotype DP/GQ integer comparisons and `isHet == 1` for one-ALT SNP GT/DP/GQ/FT input, preserving existing FT and correctly handling no-call, partial calls and INFO/DP fallback. [Scope and commands](GENOTYPE-FILTRATION.md), [original evidence](genotype-filter-results.json), [regression](genotype-filter-regression.json). Twenty complete original VCF comparisons, two exact filtration/subset/table chains and eighteen rejection/protection checks pass. Single-dot missing GT remains outside SelectVariants subset scope; other FORMAT fields and broader expressions remain rejected. Existing scalar 18-case/11-guard audit and 36 safety checks pass; 488 Rust tests pass, six ignored, Clippy/fmt pass. No pending BAM/joint, dependency or other-project changes. Historical milestones follow.

# Pinned FILTER enumeration correction — 2026-11-24

From private main `c85e07b`, replaces lexical table FILTER sorting with independently authored measured JDK21/HTSJDK5 linked-bucket enumeration. [Rule, sources and limits](FILTER-ENUMERATION.md), [probe](filter-enumeration-results.json), [exact workflow](filter-order-workflow-results.json), [regression](filter-enumeration-regression.json). Eight original processes agree across environment/input/header variations: 130 supported cases match Rust; six collision-expansion/tree cases explicitly reject. Late errors preserve outputs. All ten full workflow VCFs and TSVs now match, resolving the previous four differences; guards/races and the 18-case unfiltered workflow pass. ASCII/4096-token and linked-bin bounds apply; this is not a cross-JVM Set-order guarantee. 488 Rust tests pass, six ignored; Clippy/fmt pass. No pending BAM/joint, dependency or other-project changes. Historical milestones follow.

# Optional native workflow hard filtering — 2026-11-24

From private main `81de4a4`, composes selection → optional scalar filtration → index → validation → table using existing Rust implementations. [Contract](WORKFLOW-FILTERING.md), [evidence](workflow-filter-results.json), [regression](workflow-filter-regression.json). All ten complete VCF comparisons match after reusing verified metadata ordering; six complete TSVs match, four retain only the documented FILTER tag-order difference. Eleven guards and six publisher races pass. The unfiltered 18-case Python/original comparison, ten guards, eight races and optional REF/IDS case remain unchanged; standalone policies also regress. 488 Rust tests pass, six ignored; Clippy/fmt pass. No pending BAM/joint, dependency or other-project changes. Historical milestones follow.

# VariantFiltration scalar policy batch — 2026-11-24

From private main `68fbea7`, adds old FILTER clearing, missing-value policy and expression inversion, including their full combination in the bounded scalar CLI. [Contract](FILTRATION-POLICIES.md), [original evidence](filtration-policy-results.json), [regression](filtration-policy-regression.json). Eighteen original comparisons match complete data lines and metadata definitions (ordering not claimed); eleven new guards pass. Independent synthetic filter/index/validation/table chain agrees with FILTER-set comparison. 488 Rust tests pass, 6 ignored, 36 prior scalar safety checks pass; Clippy/fmt pass. No general JEXL, dependencies, pending BAM/joint or other-project changes. Historical milestones follow.

# Standard Cargo workflow installation acceptance — 2026-11-24

From private main `d5459d7`, validates standard `cargo install --path ... --locked --bin gatk-rust` from an exported committed source with empty dependency/target caches. Source/cache/target are removed before detached empty-PATH execution. Eighteen original-baseline VCF/TSV comparisons, indexed validation and existing-result protection, three extra guards including an existing empty directory, eight concurrent publish races, and the checked-in synthetic example pass. [Commands and boundaries](WORKFLOW-INSTALL.md), [evidence](workflow-install-results.json), [install log](workflow-install.log). Rust 1.100.0 compiler/host reused; no fresh OS/toolchain or binary-reproducibility claim. No macOS test environment/CI found; Linux restriction remains. No production Rust, pending BAM/joint or other-project changes. Historical milestones follow.

# Native single-command VCF workflow — 2026-11-24

From private main `bc1269d`, adds the Rust extension `RustVcfWorkflow`, directly reusing select/index/validate/table. [Usage and guarantees](NATIVE-VCF-WORKFLOW.md), [evidence](native-workflow-results.json), [regression](native-workflow-regression.json). Eighteen native/Python/fresh-original chains, an additional reference/known-sites case, ten failure guards and eight concurrent publication races pass. Native execution has empty PATH. Linux atomic no-replace directory publication; ordinary-failure cleanup, no crash-durability claim. Python entry remains unchanged; native diagnostics and timeout contract differ as documented. 488 Rust tests pass, six ignored. No new dependencies or pending BAM/joint changes. Historical milestones follow.

# Ordered VCF workflow and staged publication — 2026-11-24

From private main `aa0883c`, fixes sample/interval SelectVariants metadata order using pinned HTSJDK text ordering while preserving contig dictionary order. Adds a Python-stdlib orchestrator that runs only native Rust select/index/validate/table commands, with Linux atomic no-replace result-directory publication and normal-failure cleanup. [Commands and limits](VCF-WORKFLOW.md), [evidence](vcf-workflow-results.json), [regression](vcf-workflow-regression.json). All 18 multi-interval/sample/allele chains match entire ordered decompressed VCF and final TSV; six failure guards preserve old files and leave no new result/staging directory. Historical interval/subset regressions (metadata values, not order) and table audit pass; 487 Rust tests pass, six ignored; Clippy/fmt pass. No pending BAM/joint or other-project changes. Historical milestones follow.

# VariantsToTable per-ALT AD export — 2026-11-24

From private main `0fb0b24`, adds `-ASGF AD -SMA` to the existing independent table CLI: each ALT row gets reference/that-ALT depths, while GT and ordinary GF behavior stay unchanged. [Usage and scope](TABLE-ALLELE-DEPTH.md), [evidence](table-ad-results.json), [regression](table-ad-regression.json). 20 original comparisons and ten failure guards pass; complete select → validate → export TSV agrees. Intermediate selected VCF data/metadata values agree but metadata order differs (existing SelectVariants behavior). Legacy table/genotype/split audits: 57 comparisons and eight protection cases pass. 487 Rust tests pass, six ignored; Clippy/fmt pass. Other ASGF/ASF, non-split and moltenize combinations remain rejected. No dependency, BAM/joint or other-project changes. Historical milestones follow.

# ValidateVariants local known-site IDS — 2026-11-24

From private main `f438c92`, adds bounded `--dbsnp` sites-only indexed local VCF, combined with REF/ALT/count checks. [Exact semantics and commands](VALIDATE-VARIANTS.md), [original evidence](validate-ids-results.json), [regression](validate-ids-regression.json). 35 original exit/stdout comparisons, ten no-write rejection guards and pure Rust select → BGZF → index → all-category validation pass. Only lowercase rs-prefixed input tokens are checked; no overlapping known records means IDS is skipped, as in the original. This is not whole-database membership or allele identity certification. Complete resource scan and bounded in-memory overlap lookup, not index seeking or index/data association certification. Prior validation/REF and 60 SelectVariants cases pass; 487 Rust tests pass, six ignored; Clippy/fmt pass. No real dbSNP data or new dependency. Pending BAM/joint and other projects untouched. Historical milestones follow.

# ValidateVariants local FASTA REF checks — 2026-11-24

From private main `3328ba4`, `ValidateVariants -V selected.vcf -R reference.fa` checks REF plus existing ALT/count categories; IDS is explicitly not performed without dbSNP. Reuses the audited plain FASTA/FAI/dictionary reader, with full-length REF fetch and VCF/reference length checks. [Contract](VALIDATE-VARIANTS.md), [original evidence](validate-reference-results.json), [regression](validate-reference-regression.json). 36/38 cases match original exits; two documented pre-existing stricter CLI guards intentionally differ. Compressed select → index → REF validation is accepted by the original; old validation and 60 SelectVariants interval comparisons pass. 487 Rust tests pass, six ignored; strict Clippy/fmt pass. No dbSNP/gVCF support, no new dependency, no BAM/joint or other-project changes. Historical milestones follow.

# ValidateVariants local ALT/count validation — 2026-11-24

From private main `9320619`, adds an independent bounded CLI requiring explicit REF/IDS exclusions. [Usage and exact scope](VALIDATE-VARIANTS.md). 24 plain original comparisons, four BGZF comparisons, a Rust SelectVariants → index → validation chain accepted by the original, and 19 no-write rejection guards pass. [Evidence](validate-variants-results.json). Ten SelectVariants regression scripts pass; 487 Rust tests pass, six remain ignored; strict Clippy/fmt pass. [Regression](validate-variants-regression.json). This does not validate reference/dbSNP, gVCF or arbitrary field schemas. No new dependencies; GATK Apache-2.0 / HTSJDK MIT attribution retained. Pending BAM/joint integrations untouched. Historical milestones follow.

# SelectVariants BED/list exclusions and interval headers — 2026-11-24

From private main `78d2170`, -L/-XL accept local BED/interval_list via shared parsers and coordinate subtraction; interval-only standard INFO headers now match the original in tested missing/custom-definition cases. [Contract](SELECT-INTERVAL-FILES.md). New 60 full comparisons / 186 rows / 30 guards pass. Previous 40 literal cases / 82 rows now all match headers, with 25 guards. Prior VCF regressions and 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Still full scan, not random access; no stale-index guarantee, padding or intersection. Pending BAM/joint integrations untouched. Historical milestones follow.

# SelectVariants interval union — 2026-11-24

From private main `0e37d05`, repeated literal `-L` intervals combine with existing site/sample filtering and BGZF I/O. Full scan, not indexed seeking. [Usage and boundaries](SELECT-INTERVALS.md). 40 comparisons match 82 selected data rows; 20 sample cases also match headers, while 20 site cases explicitly retain the known four-definition metadata difference. 20 compressed outputs pass native indexing/original readback; 25 failure checks pass. Previous VCF audits and 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Unsupported interval files/padding/exclusion/intersection and stale-index limitations remain explicit. Pending BAM/joint work untouched. Historical milestones follow.

# SelectVariants native compressed subset workflow — 2026-11-24

From private main `575f49d`, sample subsets now reuse shared BGZF I/O and native TBI creation. [Runnable workflow and limitations](SELECT-SUBSET-BGZF.md). 17 complete comparisons / 15,300 rows match; 21 failure guards pass. Nine compressed outputs reindexed natively and read by both Rust and original CountVariants. Input spans 1,538 BGZF blocks. All existing VCF regressions and 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Full scan only; TBI/data identity not certified, VCF CSI and SelectVariants intervals unsupported. Pending BAM/joint integrations untouched. Historical milestones follow.

# SelectVariants combined FT/no-call/ALT removal — 2026-11-24

From private main `14ef193`, ALT retention now uses original selected GT, including filtered evidence, separately from count/depth statistics. Double-ALT FT, conversion, removal and partial/no-call remapping are verified together. [Contract and example](SELECT-SUBSET-COMBINATIONS.md). 72 comparisons match 936 complete rows and comparable headers; 34 new guards pass. Previous VCF regressions and 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Stars, third ALT, unknown schema and sites-only/nonvariant combinations remain refused. Pending BAM/joint work untouched. Historical milestones follow.

# SelectVariants filtered GT to no-call — 2026-11-24

From private main `56a54df`, the formal sample-subset command converts filtered GT while preserving phase, FT and evidence fields, with original-compatible conditional count removal and depth fallback. [Usage and boundaries](SELECT-SUBSET-NOCALL.md). 32 CLI comparisons match 384 complete rows and full comparable headers; 34 guards pass. Star/no-ALT original-only diagnostics remain rejected. Existing VCF regressions and 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Default unchanged; no multiallelic conversion or conversion-plus-ALT-removal. Pending BAM/joint integrations untouched. Historical milestones follow.

# SelectVariants bounded unused-ALT removal — 2026-11-24

From private main `0065430`, `--remove-unused-alternates` projects GT/AD/PL and counts for fully called selected genotypes without FT, including REF-only records and original-count projection. [Command and exact boundaries](SELECT-SUBSET-REMOVE-ALT.md).30 CLI comparisons match261 complete rows and full headers;22 guards pass. All prior retained-ALT/FT/cohort/filter regressions and487 Rust tests pass (six ignored), strict Clippy/fmt pass. Default false unchanged; selected partial/no-call GT and FT combinations refuse. Pending BAM/joint integrations untouched. Historical milestones follow.

# SelectVariants biallelic FORMAT/FT — 2026-11-24

From private main `dd6778c`, FORMAT/FT now preserves filtered genotypes but excludes them from count/depth recomputation. [Three-row witness and header rules](SELECT-SUBSET-FT.md).27 CLI comparisons match270 complete rows and full headers;26 new guards pass. DP5/99/0, FT omission/PASS and no-call behavior are confirmed. Existing single/two-ALT,128-sample and filter regressions pass;487 Rust tests pass (six ignored), strict Clippy/fmt pass. Multiallelic FT, no-call conversion and ALT removal remain refused. Pending BAM/joint integrations unchanged. Historical milestones follow.

# SelectVariants retained two-ALT SNP subsets — 2026-11-24

From private main `16543fc`, the formal sample subset supports one/two-ALT SNPs with allele-specific AC/AF and validated GT/AD/PL lengths, retaining all original ALT. [Usage and exact removal counterexamples](SELECT-SUBSET-MULTIALLELIC.md).24 CLI comparisons match244 complete rows and full headers;38 guards pass. Two original-only removal diagnostics are explicitly not implementation equivalence; removal remains refused. All prior biallelic/cohort/filter regressions and487 Rust tests pass (six ignored), strict Clippy/fmt pass. Pending BAM/joint integrations and other repositories unchanged. Historical milestones follow.

# SelectVariants bounded larger cohorts — 2026-11-24

From private main `f164327`, sample subsetting accepts2–128 input samples with arbitrary column/request order, emitting sorted selected samples. The reused original-compatible AF formatter fixes larger-AN rounding and scientific notation. [Contract and evidence](SELECT-SUBSET-COHORT.md).17 actual CLI comparisons match32,832 complete rows and full headers, including all32,640 AC/AN pairs throughAN254;20 new failure guards pass. All prior subset/filter regressions and487 Rust tests pass (six ignored), strict Clippy/fmt pass. Plain biallelic SNP/known-field constraints and pending caller integrations remain unchanged. Historical milestones follow.

# SelectVariants selected-sample FORMAT extension — 2026-11-24

From private main `3045655`, bounded `-sn` now accepts AD/GQ/PL with original-compatible field ordering, missing-value trimming and GQ99 capping. [Command, evidence and limits](SELECT-SUBSET-FORMAT.md).26 complete CLI header/data comparisons and36 new failure guards pass; prior43 subset comparisons/37 guards,13 synthetic edges,20 safety cases and100 filtering comparisons/21 guards pass.487 Rust tests pass (six ignored), strict Clippy/fmt pass. Sample/allele/INFO bounds, old no-subset behavior and pending caller integrations unchanged. Historical milestones follow.

# Formal SelectVariants sample subset — 2026-11-24

From private main `d4b20a1`, `-sn` now selects a bounded proper sample subset and recomputes AC/AN/AF/DP with original-count flags. [Contract and command](SELECT-SAMPLE-SUBSET.md).43 actual original CLI comparisons match all data rows, sample headers and sorted metadata;37 failure guards pass.13 synthetic sample-edge cases,20 safety cases,100 prior CLI comparisons and21 associated guards pass;487 Rust tests pass (six ignored), strict Clippy/fmt pass. Unknown annotations, non-SNP/multiallelic and broader sample cases explicitly reject. Existing no-subset behavior and pending caller integrations unchanged. Historical milestones follow.

# SelectVariants NON_REF type selection — 2026-11-24

From private main `26c2ca2`, the formal command accepts `--ignore-non-ref-in-types`, preserving the original ALT, genotypes and INFO statistics. [Usage, exact semantics and limits](SELECT-NONREF-TYPES.md). All 64 actual CLI complete-row comparisons against GATK 4.7.0.0 and nine new failure guards pass; existing 36 indel comparisons, 12 guards and 20 selection safety cases pass. 487 Rust tests pass (six ignored), strict Clippy/fmt pass. Default selection, caller entry points and both pending integrations are unchanged. Historical milestones follow.

# SelectVariants indel-size CLI compatibility — 2026-11-24

From private main `569ffce`, the existing public SelectVariants command now accepts original `--min-indel-size` and `--max-indel-size` parameters. [Usage, per-ALT semantics and limits](SELECT-INDEL-SIZE.md).36 real CLI comparisons against pinned GATK4.7.0.0 match complete data rows for sites-only/sampled inputs and plain/BGZF outputs, with preserved Rust headers;12 new guards and existing selection safety cases pass.487 Rust tests (six ignored), strict Clippy/fmt pass. This is a conventional VCF tool increment: neither paired writing nor two-site joint work was touched. Historical milestones follow.

# Cross-RG QNAME reference-block diagnosis — 2026-11-24

From private main `9aabe5b`, original-only probes and six new synthetic counterfactual HaplotypeCaller runs identify sample-scoped QNAME pairing followed by overlap-quality capping as the cause of the observed reference-block PL discrepancy. [Causal evidence and limits](CROSS-RG-CLEANUP.md).Eight original/probe comparisons and eight retained multi-RG refusals pass; the existing12-sample/94-row diagnostic and13 guards still pass. No Rust runtime or admission change, paired file publication, joint entry, two-site work or other-project changes. Historical milestones follow.

# Paired single-SNP annotation identity — 2026-11-24

From private main `b30ff21`, typed source/RG/QNAME/end keys now drive the shared annotation layer in an explicit diagnostic API. [Evidence, scope and remaining boundary](PAIRED-ANNOTATIONS.md).12 sample comparisons/94 complete gVCF data rows match pinned original, including new coverage/quality/position/strand distributions. A cross-RG same-QNAME counterexample differs in reference-block PL and now rejects.13 diagnostic guards and487 Rust tests (six ignored), strict Clippy/fmt and old entry regressions pass. File publication and paired joint entry were not enabled: automatic approval review rejected premature opening before prerequisite validation. Original-only cohort merges/final rows are recorded as future targets, not Rust equivalence. Two-site integration and other projects unchanged. Historical milestones follow.

# Restricted dangling-tail recovery — 2026-11-24

From private main `22802a8`, paired diagnostics now recover nonbranching substitution tails by original-compatible graph edges, including the previously failing short-tail cases. [Algorithm, evidence and remaining boundary](DANGLING-TAIL-RECOVERY.md).128 original graph comparisons match vertices/edges/candidates (58 add recovery edges); scores differ by at most2.22e-16. Eight unchanged baseline samples and two synthetic tail controls match the checked FORMAT fields. Three unsupported shape cases reject alone and after valid input;15 paired/default guards,487 Rust tests (six ignored), strict Clippy/fmt and old entry regressions pass. No full paired gVCF/joint comparison or opening; annotation identity remains pending. Two-site joint integration, other projects and dependencies unchanged; provenance retained. Historical milestones follow.

# Paired assembly and likelihood identity diagnostic — 2026-11-24

From private main `cbe0a27`, complete paired identity now survives shared activity, assembly, clipping and likelihood column mapping. [Evidence, exact remaining gap and commands](PAIRED-ASSEMBLY-MATRIX.md). Four of eight original variant samples match six PLs, capped GQ, AD and covered DP; four fail before likelihoods with one reference candidate and zero events. Original debug assembly recovers the missing SNP. New synthetic tail +4/+5 controls distinguish failure/success. Fifteen new guards, 487 Rust tests (six ignored), strict Clippy/fmt and existing caller/reference/pair regressions pass. No paired producer or joint opening, two-site integration, other-project or dependency changes. Historical milestones follow.

# Reusable paired identity/site/reference component — 2026-11-24

From private main `d590b33`, independent `paired_evidence` validates complete proper nonoverlapping FR pairs, keys records by source/RG/QNAME/end, exposes immutable records and actual site coverage, and retains both mates for reference confidence. [API, probe and remaining integration](PAIRED-EVIDENCE.md).55 component checks and18 guards pass; eight variant-sample coverage views agree with original DP/AD and five exact-reference block projections agree with original.487 Rust tests pass, six ignored; strict Clippy/fmt and old caller/joint regressions pass. Production paired calling remains closed: assembly/likelihood/annotation identity integration is not claimed. No legacy caller, two-site integration, other-project or dependency changes; license records retained. Historical milestones follow.

# Proper nonoverlapping paired single-SNP boundary — 2026-11-24

From private main `3fc2f67`, four ordinary synthetic paired families establish12 original gVCFs/69 rows and eight original merge/final runs (50/8 rows), including physical mate side, Q20/Q40/mixed and endpoint/adjacency cases. [Exact blocker, original statistics and runnable harness](PAIRED-SINGLE-SNP-BOUNDARY.md). Rust rejects all paired input at initial admission;34 producer/direct failure observations preserve files. Bare-QNAME identity, site-evidence membership and reference helper semantics prevent safe flag-only admission. No runtime/FLAG changes or paired equivalence claimed. Seven supported old runs and56 guards pass; no new full Rust test run claimed. Two-site integration and other projects untouched; licensing retained. Historical milestones follow.

# Single-SNP continuous BQ20–40 range — 2026-11-24

From private main `f1c0e01`, one bounded range now replaces exact Q30/Q40 admission in the single-SNP producers. [Stage thresholds, scope and evidence](SINGLE-SNP-QUALITY-RANGE.md).21 uniform and six overlapping/allele-correlated mixtures match81 gVCFs/432 rows,54 merged files/432 rows,54 final rows and27 debug/nine optimized direct outputs. Three original lower-boundary profiles are recorded separately and remain rejected.56 publication/invalid-value guards and existing entry regressions pass;487 Rust tests pass, six ignored, strict Clippy/fmt pass. No quality rewriting, numerical algorithm changes, two-site joint work or other-project changes. Sources/license notices retained. Historical milestones follow.

# Single-SNP exact Q30/Q40 mixtures — 2026-11-24

From private main `3cc3c92`, isolated SNP/joint-reference adapters admit exact Q30/Q40 within-/between-read mixtures. Numeric algorithms remain unchanged; finite bounded nonzero BaseQRankSum is admitted by the Rust producer schema. [Scope and executable evidence](SINGLE-SNP-MIXED-BQ.md). Four fresh original-GATK synthetic families match12 gVCFs/64 rows, eight merges/64 rows, eight final rows and four debug/four release direct outputs.56 new guards, uniform-Q30/Q40,42 Q40 stage/direct and old native/ordinary/reference/NON_REF regressions pass;487 Rust tests pass, six ignored, strict Clippy/fmt pass. No two-site joint work or other project changes. Existing license/source records retained. Historical milestones follow.

# Single-SNP uniform BQ30 admission — 2026-11-24

From private main `1314a2f`, the existing isolated SNP/joint-reference adapters admit sample-uniform Q30 or Q40; numeric algorithms and ordinary caller admission are unchanged. [Scope, commands and evidence](SINGLE-SNP-BQ30.md). Two fresh five-sample original-GATK families match10 gVCFs, four merge/four final file outputs, two direct debug and two optimized outputs.42 Q40 stage/direct regressions and40 quality/publication guards pass.487 Rust tests pass, six ignored; strict Clippy/fmt and old ordinary/reference/NON_REF/native-joint regressions pass. No two-site joint integration was retried or changed. Only gatk-rs changed; existing license and source records retained. Historical milestones follow.

# Whole-interval two-SNP producer stage; joint integration closed — 2026-11-24

From private main `17efc95`, shared calculation now performs one whole-interval call and one reference-block aggregation around one/two independently discovered SNPs. New truthful diagnostic provenance is not admitted by `rust_joint_dev`; existing file entries remain unchanged. [Scope/commands/blocker](TWO-SNP-PRODUCER.md), [complete producer evidence](two-snp-producer-results.json).

12 same-BAM original producer comparisons across3/4/5-sample synthetic cohorts match130 complete rows, including rotating contributors and reference blocks.12 old SNP outputs are byte-identical;17 diagnostic refusal checks,8 ordinary/24 reference/266 NON_REF/28 guards pass.487 Rust tests pass, six ignored; Clippy/fmt/example build pass. Automatic approval review rejected the proposed per-variant joint-inference/output integration as forbidden splicing; that edit did not execute and was not bypassed. Full two-site merge/joint verification and entry remain pending clarification/approval. Existing source/license records retained; only gatk-rs changed. Historical scopes follow.

# Same-command 3–5-sample pure Rust workflow — 2026-11-24

From private main `3ef3a99`, `rust_joint_dev` now handles exactly3–5 samples with one or two same-ALT heterozygous contributors and reference-only remaining tracks. Explicit `--contributors 1|2` selects BAM roles; omission preserves two-contributor syntax. File mode retains exact real Rust producer schemas. Existing merge/AF/projection/annotations are reused with no runtime fallback. [Commands and scope](RUST-COHORT.md), [full evidence](rust-cohort-results.json).

Six same-input synthetic families cover3/4/5 samples ×1/2 contributors.24 gVCFs/84 complete rows,18 selected input-order comparisons/144 merged rows/18 final rows,9 direct BAM runs and2 optimized five-sample runs match original4.7.0.0.100 refusal/protection checks and36 prior three-sample comparisons pass;48 original-only comparisons/48 guards remain unchanged.487 Rust tests pass, six existing ignored; strict Clippy/fmt and release build pass. This remains one isolated SNP, unchanged quality/read/reference/flat-tail limits, scan-only combined calling and no production CLI. Existing license/source records retained; no other project changed. Historical scopes follow.

# First bounded pure Rust BAM-to-joint workflow — 2026-11-24

From private main `6f7c122`, separate `rust_joint_dev` modes compose actual Rust producers, shared merge and joint inference. Explicit exact Rust schemas keep truthful provenance; original parser/admissions stay unchanged. New reference helper supports Q40/MAPQ40–60, and only a verified short terminal reference flat-PL block is admitted. [Commands and bounds](RUST-JOINT.md), [complete evidence](rust-joint-results.json).

The exact unchanged ff03e22 BAM triplet now works. Three synthetic families yield9 exact per-sample gVCFs/47 rows,18 input-order comparisons/138 complete merged rows/18 final rows, and6 exact direct BAM runs. Rust runtime has empty PATH.99 refusal/protection checks pass;487 all-target tests pass with six existing ignored; strict Clippy/fmt pass.48 old native comparisons and48 protections, plus8 ordinary/24 reference/266 NON_REF/28 guards, regress unchanged. No general CLI, larger cohort, multiple variants, compressed or indexed combined calling is opened. License/source records remain and only gatk-rs changed. Historical limitations below describe their own checkpoints.

# Complete bounded isolated-SNP gVCF producer — 2026-11-24

From private main `32ebb90`, the separate `isolated_snp_gvcf_dev` entry writes a truthful Rust-header gVCF using shared independent calling, six-PL NON_REF evidence, QUAL/MLE/ExcessHet/RankSum/SB and variant-aware flanking reference blocks. Original/reference-only entries remain unchanged. [Contract and commands](ISOLATED-SNP-GVCF.md), [full evidence](isolated-snp-gvcf-results.json), [regressions](isolated-snp-gvcf-regression.json).

12 fresh original same-input comparisons match all82 complete gVCF data rows; independent reading and original downstream GenotypeGVCFs match all12 final rows.132 RankSum API cases and23 failure/publication checks pass.476 all-target tests pass, six existing ignored; strict Clippy/fmt pass.8 ordinary,24 reference-only,266 NON_REF component and28 protection regressions pass. Java/Python are oracle tools only; Rust runtime PATH is empty.

A real three-Rust-file trial stops at the native merger's original-only producer-schema check, with no output. C uses a labeled MAPQ60 synthetic derivative, not an unmodified ff03 input. No header spoofing or admission relaxation; full pure Rust joint workflow is not claimed. Small-sample RankSum, other variants/read shapes and general calling remain unsupported. Only gatk-rs changed, with source/license records retained. Historical scopes follow.

# Isolated SNP NON_REF likelihood stage — 2026-11-24

From private main `2f877ee`, reusable `nonref_likelihoods` computes two-real-allele NON_REF evidence and six diploid PLs with genotype/GQ/AD. An optional evidence interface shares the ordinary caller implementation; normal serialization and reference-only entry remain unchanged. No variant gVCF writer or full joint pipeline is opened.

[Scope and first missing fields](NONREF-LIKELIHOODS.md), [original API/native evidence](nonref-likelihoods-results.json), [regressions](nonref-likelihoods-regression.json).266 component cases match original per-read NON_REF/PL/GT/GQ/AD;8 untouched same-BAM original GVCFs match actual candidate POS/REF/ALT and six PL/GT/GQ/AD/DP, with asymmetric support, depth, MAPQ, strands and reference context variation. Original per-read HaplotypeCaller matrices are not captured: component and full-command field evidence are distinguished. QUAL/INFO/SB and neighboring variant-aware reference blocks remain the next gaps.472 tests pass, six ignored; strict Clippy/fmt pass.8 ordinary cases and24 reference-only outputs regress unchanged;28 regression guards plus4 main-audit invalid-input refusals pass. Sources and licensing retained, only gatk-rs changed. Historical scopes follow.

# Native BAM reference-only confidence entry — 2026-11-24

From private main `5462e1f`, `reference_confidence_bam::call` now connects the existing native BAM/FASTA readers to the verified reference-confidence module. Isolated `reference_only_bam_dev bp|blocks` outputs per-base or block records after complete full-file validation. Empty evidence is supported; mismatches anywhere in any read, including outside the request, reject. No filtering/downsampling or variant NON_REF inference is substituted. Ordinary caller/main CLI and existing BAI/CSI paths remain unchanged.

[Runnable contract](REFERENCE-ONLY-BAM.md), [complete native evidence](reference-only-bam-results.json).12 same-BAM/FASTA scenarios ×2 original modes match all5128 data rows, with independent VCF decoding and empty-PATH Rust execution.74 protection/refusal checks cover original-confirmed SNP and last-read/out-of-request ALT, unsupported records, downsampling limits, malformed input and output preservation. Original SNP gVCF values identify the still-missing variant stage; no complete Rust joint pipeline is claimed.470 all-target tests pass, six ignored; strict Clippy/fmt pass. Existing ordinary caller three-sample regression passes6 field comparisons/24 protections. Sources/licenses retained, no new dependency or other repository changed. Historical scopes follow.

# Reference-only confidence and GQ blocks — 2026-11-24

From private main `ff03e22`, reusable `reference_confidence` Rust APIs now calculate reference-only likelihoods and aggregate default GQ blocks from bounded prepared exact-reference reads. Existing SNP arithmetic is reused; sequence-dependent indel informativeness, weaker-model selection, PL/GQ and DP/MIN_DP/median aggregation are implemented. No caller/gVCF entry is opened and no existing admission is relaxed.

[API and scope](REFERENCE-CONFIDENCE.md), [complete original evidence](reference-confidence-results.json), [pinned sources](reference-confidence-sources.json).12 default original HaplotypeCaller synthetic scenarios /24 commands match5100 per-position results and28 blocks, including the previously failing DP8/PL0 tail, varying depths/qualities, rounded median, GQ99 boundary, no coverage, repeats and contig end. Rust consumes independent prepared reads, not original intermediate output. Five diagnostic refusals and four unit tests cover malformed/unsupported inputs and resource limits.470 all-target tests pass, six ignored; strict Clippy/fmt pass, final probe repeats all frozen cases identically. A preliminary60 same-start read probe found original downsampling to50; the module explicitly expects prepared evidence and does not claim a BAM preparation pipeline. Variant NON_REF, raw annotations and caller integration remain missing. Existing attribution is preserved and NOTICE updated; only gatk-rs changed. Historical scopes follow.

# Caller-to-joint boundary: three-sample same-input audit — 2026-11-24

From private main `49b6cc3`, a [reproducible audit](CALLER-JOINT-BOUNDARY.md) now exercises the existing Rust caller and mixed cohort entry against the same three synthetic BAMs and fixed original GATK 4.7.0.0. No runtime/admission changes and no claimed end-to-end Rust pipeline. The first missing stage is reference-confidence gVCF emission: NON_REF likelihoods, reference blocks/MIN_DP and required raw annotations cannot be recovered by renaming ordinary VCF.

[Complete evidence](caller-joint-boundary-results.json):16 original commands,10 successful caller field comparisons,2 exact downstream intermediate/final comparisons and37 protection/refusal checks. C reads ending at the interval endpoint yield a native positive-depth/flat-PL tail block rejected by the merger; extending C reads beyond the interval lets the downstream native path match but triggers the caller's retained-read containment rule. Both cases remain explicitly bounded and rejected where unsupported. Rust executes with empty PATH; Java is only the oracle/native input producer, never a runtime fallback. Original inputs stay unchanged and failure snapshots preserve previous outputs.466 all-target Rust tests pass, six ignored; fmt passes. No other project, new dependency or license change. Historical scopes follow.

# Mixed cohort command: one to five SNP sites — 2026-11-24

From private main `7306029`, existing `native_cohort_many_dev joint-mixed` / `merge-mixed` now accept one to five separated SNP positions for three to five samples. Only the mixed exact-three-site guard changes; old `joint` / `merge` still require exactly three same-ALT sites. Site spacing >=250, source size <=1 MiB each, one ACGT contig <=4096 bases, strict producer schema and all other genotype/confidence/QD limits remain. No new executable, production CLI, dependency or algorithm.

[Current entry and scope](../native-gvcf-oracle/COHORT-MIXED.md), [reproducible count verifier](../native-gvcf-oracle/verify_cohort_mixed_counts.py), [full evidence](../native-gvcf-oracle/cohort-mixed-counts-verification.json). Twelve untouched original HaplotypeCaller families cover 1/2/4/5 sites for 3/4/5 samples, repeated single/full/trim routes and rotating contributors. Natural/reversed orders give 24 exact comparisons of all intermediate and final data rows; original GenotypeGVCFs also consumes every Rust intermediate identically. Source hashes remain unchanged, sorted sample/site order and per-site projection are independently checked, Rust runs with empty PATH. Full header provenance and all permutations are not claimed.

156 refusal/publication checks pass, including native zero/six-site inputs, old-mode rejection for new counts, fourth/fifth-site high QD/low confidence/malformed copies with absent and pre-existing outputs, resource overflows, suffix/sidecar conflicts and sample count/name errors. Directory snapshots confirm no partial or temporary output and no changes to existing files. Edited negative copies are distinct from native positive inputs. 466 all-target Rust tests pass, six existing ignored; Clippy with warnings denied and fmt pass. Previous same-ALT three-site regression passes 6 original comparisons and 65 protections. Previous mixed three-site regression also passes 14 original comparisons and 81 protections. Existing GATK Apache-2.0 / HTSJDK MIT attribution remains; no other project changed. Historical scopes follow.

# Existing cohort command: mixed multi-site SNP workflow — 2026-11-24

`native_cohort_many_dev joint-mixed REF.fa NEW.vcf SAMPLE1.g.vcf ...` now runs single-ALT, two-ALT full-retention and single-retained-ALT paths automatically within one request over the same three/four/five samples. `merge-mixed` exposes the intermediate output. Exactly three SNP sites at least250 bases apart, existing input/resource bounds and low-QD/confident-call restrictions remain. Original `joint`/`merge` and single-site entries keep their contracts; no new single-site executable or production CLI is added.

[Runnable command and scope](../native-gvcf-oracle/COHORT-MIXED.md), [implementation](../examples/native_cohort_many_dev.rs), [complete native rows and failures](../native-gvcf-oracle/cohort-mixed-verification.json). Three unchanged original HaplotypeCaller multi-site families cover branch orders single/full/trim and trim/single/full with rotating contributors.14 input-order comparisons match all144/179/198 intermediate records and three complete final rows, with fixed sorted sample/site columns and original ALT order.81 protection checks include third-site high QD, low confidence and corrupt input; no partial output or pre-existing-file damage. Rust runs with empty PATH and source hashes remain unchanged. The mixed low-confidence error was clarified and all three affected failure cases rerun without output.

466 all-target Rust tests pass, six existing ignored; all-example build, Clippy warnings denied and fmt pass. Existing same-ALT multi-site6 comparisons/65 guards, full-retention14/76 and trimmed16/85 pass. Existing posterior/projection/annotation code is composed, not duplicated; failures do not select fallback algorithms. README links the direct entry. No new dependency, unrelated repository change or license change; existing Apache-2.0/MIT attribution remains. Historical scopes follow.

# Native cohort single-ALT retention — 2026-11-24

`native_cohort_trim_joint_dev joint REF.fa NEW.vcf SAMPLE1.g.vcf ...` adds a separate three/four/five-sample, single-SNP profile requiring exactly one confident real ALT from two original different-ALT contributors. Shared AF and allele projection select the actual retained index, normalize PL/recompute GQ, preserve effective DP and pooled SB, and subset MLE/AC/AF appropriately. The previous full-retention entry keeps rejecting trimmed cases; the new entry rejects full/no retention and high QD.

[Contract, natural threshold cases and sources](../native-gvcf-oracle/COHORT-TRIM-JOINT.md), [complete native evidence and failures](../native-gvcf-oracle/cohort-trim-verification.json). Eight unchanged original HaplotypeCaller families × natural/reversed sample order give16 exact intermediate/final comparisons:14 trimmed outputs and two full-retention counterexamples run through the old entry. Native late-start fixtures exercise retaining source ALT index2 as well as index1. Weak sample DP4 survives even when projected AD is2,0, with GQ6 and PL0,6,90. All final INFO/FORMAT values are compared, not only GT.85 output/refusal protections pass; source hashes remain unchanged and Rust runtime PATH is empty.

466 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and affected example builds pass. Existing full-retention14 native comparisons/76 protections and six reference diagnostics/six refusals pass. Strict source/resource contracts remain; no production CLI, generalized no-call, high QD, other repository or new dependency changes. Existing Apache-2.0/MIT attribution remains. Historical scopes follow.

# Pure Rust distinct-ALT cohort joint output — 2026-11-24

`native_cohort_distinct_joint_dev joint REF.fa NEW.vcf SAMPLE1.g.vcf ...` connects the verified three/four/five-sample, single-SNP, two-different-ALT-contributor merger to pure Rust final inference. Reference-only samples contribute actual likelihoods to AF/MLE; their MIN_DP drives final DP/AD. Only confident full retention of both real ALTs is enabled. Low-confidence/no-call/trimmed-ALT, high-QD, unsupported evidence and shapes remain explicit failures with no partial output. Older profiles remain unchanged.

[Contract, corrected inference boundary and sources](../native-gvcf-oracle/COHORT-DISTINCT-JOINT.md), [complete native comparisons](../native-gvcf-oracle/cohort-distinct-joint-verification.json), [independent components](../native-gvcf-oracle/cohort-distinct-components-verification.json), [edited reference diagnostics](../native-gvcf-oracle/cohort-distinct-reference-verification.json).14 unchanged native producer/order comparisons match every intermediate and final row;76 protections pass. Six separately labeled weak-reference/MIN_DP diagnostics match full original output and six zero/flat cases refuse. Rust runs without Java/Python and source hashes remain unchanged.

A weak-reference counterexample found QUAL838.33 versus original838.38. The fix mirrors GenotypeGVCFs removing NON_REF before AF, rather than reusing the merge-stage four-allele posterior. Shared recurrence is reused with NON_REF excluded; old interfaces keep their semantics.3132 four-allele AF and3126 three-real-allele AF API cases match at nine-decimal Phred precision,24 projections match exactly; six reference-strength MLE counterexamples are recorded for each mode. No hardcoded native outcomes or tolerance-based admission.

455 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and all-example builds pass. Existing four-mode24 comparisons/110 guards, same-ALT cohort16/69 and legacy four-allele228 AF/168 projection regressions pass. No formal CLI, new dependency or other repository changes. Apache-2.0/MIT notices remain; historical scopes follow.

# Three-to-five-sample distinct-ALT native merge — 2026-11-24

`native_cohort_distinct_merge_dev merge REF.fa NEW.vcf SAMPLE1.g.vcf ...` adds a merge-only developer profile for three/four/five native diploid samples, one SNP, exactly two heterozygous contributors with different real ALT bases, and remaining reference-only tracks. It models multi-source arrival separately from sorted sample output, reuses contributor AD/PL remapping and expands reference-only PL3 to four-allele PL10 without inventing AD/SB. Old two-source ordering and previous profiles remain unchanged.

[Contract, source references and remaining final-inference gap](../native-gvcf-oracle/COHORT-DISTINCT-MERGE.md), [complete native records and guards](../native-gvcf-oracle/cohort-distinct-verification.json), [ordering component evidence](../native-gvcf-oracle/cohort-arrival-verification.json).14 original comparisons (six three-sample permutations and four selected orders each for four/five samples) match all49/58/64 intermediate rows exactly. Original GenotypeGVCFs on Rust intermediates matches the all-original final rows; this last step is Java, not Rust joint genotyping. Source gVCFs are unchanged original HaplotypeCaller outputs from ordinary nonpathogenic synthetic BAMs; hashes are checked and Rust runs with empty PATH.70 protection checks pass.1350 independent queue sequences match pinned HTSJDK, including all native permutations at component level.

444 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and all-example build pass. Old four-profile24 comparisons/110 protections, cohort single-site16/69 and cohort three-site6/65 pass. Final Rust multi-ALT inference remains closed: its two-sample arrays and concrete AD/SB-only layout cannot safely represent added reference tracks/MIN_DP. No production CLI, new dependency or unrelated project is changed. Existing Apache-2.0/MIT attribution remains. Historical scopes follow.

# Bounded three-to-five-sample, three-SNP native workflow — 2026-11-24

`native_cohort_many_dev merge|joint REF.fa NEW.vcf SAMPLE1.g.vcf ...` adds a separate developer entry for exactly three separated same-ALT biallelic SNPs and three/four/five samples. Contributor admission is per site (one or two), not across the whole file. All samples can contribute at different positions. Existing single-site cohort and four two-sample profiles retain their contracts; no production CLI is registered.

[Contract and reproduction](../native-gvcf-oracle/COHORT-MANY.md), [complete native rows and failures](../native-gvcf-oracle/cohort-many-verification.json). Three untouched original HaplotypeCaller families rotate contributors across451/701/951, with distinct sample spans/depths. Natural/reversed orders match all155/183/204 intermediate records and three final records in six complete comparisons; original GenotypeGVCFs also consumes the Rust intermediates identically. Rust runs with empty PATH. Source hashes, sample order, genotype membership, AN and cardinalities are independently checked.65 failure/output protections pass, including weak/high-QD last sites and a third contributor at one site; no partial outputs survive.

433 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and example builds pass. Shared-layer regressions retain24 four-profile comparisons/110 protections,12 three-sample comparisons/40 protections and16 four/five-sample single-site comparisons/69 protections. Different ALT, indels, high QD, low confidence, other site counts and wider native evidence remain unsupported by this new entry. Header/provenance and untested numerical boundaries are not claimed exact. Existing Apache-2.0/MIT notices remain; no new dependency or unrelated repository changes. Historical scopes below are preserved.

# Sample-count-driven bounded four/five-sample SNP workflow — 2026-11-24

`native_cohort_dev merge|joint REF.fa NEW.vcf SAMPLE1.g.vcf ...` uses shared slice-based merge, AF/MLE, QD and ExcessHet logic for exactly four or five samples. It is not a fourth/fifth-sample-specific algorithm. Admission remains one biallelic SNP, one/two same-ALT heterozygous contributors and reference-only remaining samples; different ALT, three contributors, low confidence, high QD and larger cohorts refuse. Old four profiles and two-/three-sample APIs retain their limits.

[Contract, command and measured difference](../native-gvcf-oracle/COHORT-JOINT.md), [complete native evidence](../native-gvcf-oracle/cohort-native-verification.json), [independent components](../native-gvcf-oracle/cohort-components-verification.json). Four unchanged producer families with distinct24/20/14/10/6 coverage and changing contributor positions × four selected input orders match all58/64 intermediate rows and complete final rows in16 comparisons. These are selected orders, not exhaustive permutations.69 failure/output protections pass. Rust runs without Java/Python; original Java is only an oracle.

Component checks match252 AF/MLE cases at nine-decimal Phred precision,300 ExcessHet cases,200 QD denominator/score cases and1012 QUAL spelling boundaries. Actual four-dual output exposed569.00 versus original569; the new entry now applies the tested general HTSJDK decimal spelling rule. Older formatting remains unchanged.422 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and example build pass. Old four-mode24 native comparisons/110 guards and three-sample12 complete comparisons/40 guards pass. No production CLI, unrelated repository, dependency or license change; existing MIT/Apache notices remain. Historical scopes below are preserved.

# Bounded three-sample native SNP: pure Rust joint output — 2026-11-24

`native_three_joint_dev` now completes the previously verified three-sample biallelic SNP merge through Rust inference and final annotations. It retains exactly three native diploid samples, one SNP, one/two same-ALT heterozygous contributors and at least one reference-only track. Different ALT, high QD, low confidence and broader native shapes refuse. The existing four-profile command and typed two-sample APIs keep their original scope.

[Contract and command](../native-gvcf-oracle/THREE-SAMPLE-JOINT.md), [complete native outputs](../native-gvcf-oracle/three-joint-verification.json), [independent components](../native-gvcf-oracle/three-components-verification.json). Two untouched producer families × six source orders match all55 merged rows and the complete original final row in12 comparisons. Rust runs with empty PATH; Java is solely an independent oracle.40 refusal/output protections pass. Sorted samples and AN6/AF/MLEAF/QD/ExcessHet are computed from all admitted evidence, with no partial publication.

Independent tests match330 AF/MLE cases (nine-decimal Phred comparison),343 ExcessHet cases,63 QD denominators/formatted scores and all three retained genotype projections.114 AF cases distinguish MLE from minimum-PL hard ALT counts. Homozygous-ALT and weak/flat evidence in component diagnostics do not expand the native producer contract.411 all-target Rust tests pass, six existing ignored; Clippy warnings denied, fmt and example build pass. Old four-profile24 native comparisons/110 guards,4311 formatting cases and9411 two-sample ExcessHet cases remain exact. Existing licenses/defaults and unrelated repositories are unchanged; this remains a bounded development command. Historical scopes follow.

# First bounded three-sample native merge — 2026-11-24

New separate `native_three_merge_dev` accepts three unchanged native gVCFs at one biallelic SNP, with one/two same-ALT contributors and at least one reference-only sample. Shared merge validation and output now cover all tracks; the old two-sample wrappers and four-profile joint command remain unchanged in scope. Different ALTs, three variant contributors, indels and broader three-sample shapes refuse. **This is merge only, not Rust three-sample joint inference.**

[Contract, reproduction and exact remaining blockers](../native-gvcf-oracle/THREE-SAMPLE-MERGE.md), [all permutations and complete rows](../native-gvcf-oracle/three-native-verification.json). Two supported untouched producer families × all six source orders match all55 intermediate rows and original GenotypeGVCFs downstream complete rows. A/B/C output order and distinct24/20/14 depth evidence are preserved. Six additional untouched different-ALT permutations are original-only diagnostics with explicit Rust refusal.38 output/refusal checks pass.

Original final AN6, AF/MLEAF and reference-excluding QD expose the remaining two-sample assumptions in AF, depth and ExcessHet components; no two-sample values are copied into a fake three-sample final row.400 all-target Rust tests pass, six existing ignored; Clippy warnings denied, formatting and all-example build pass. The existing four-mode entry retains24 native complete-row comparisons and110 protections. No production CLI, new dependency, unrelated repository or license changes. Historical scopes below remain as recorded.

# Unified explicit-profile native joint development command — 2026-11-24

`native_joint_profiles_dev PROFILE REF.fa A.g.vcf B.g.vcf NEW.vcf` provides one trial entry for existing `snp`, `insertion`, `deletion` and `deletion-snp` workflows. Mode selection happens before input processing; exactly one validated path runs with no automatic detection or error fallback. Every profile preserves its previous source/quality/resource contract. Output remains a new plain VCF, computed completely before publication. The old `native_joint_dev` name and argument interface are unchanged; no production CLI registration.

[Build, command examples and profile table](../native-gvcf-oracle/NATIVE-JOINT-DEV.md), [actual unified-command evidence](../native-gvcf-oracle/native-joint-dev-verification.json).24 untouched native input/order comparisons match all original final data rows across12 producer cases.110 protection checks include every wrong-profile combination, malformed/trailing input, duplicate samples, existing files/sidecars, wrong suffixes, missing parents and late overlap inference failure. Rust runs with empty PATH; original Java is an independent oracle. Pysam checks sample order and allele-vector sizes.

SNP orchestration is shared with the old many-SNP entry, and overlap/SNP paths load one shared distinct-ALT module. No algorithms are duplicated or limits relaxed.389 all-target Rust tests pass, six existing ignored; Clippy with warnings denied, formatting and all-example build pass. The old many-SNP command still passes10 native comparisons and43 protection checks; the old overlap command retains six exact complete-row comparisons. Input/source/license notices remain and only gatk-rs changes. This remains a limited synthetic-data development command, not complete GATK compatibility. Historical milestones below retain their original scope.

# Native deletion/SNP overlap: pure Rust joint development entry — 2026-11-24

`native_overlap_joint_dev` now connects strict native overlap merge to a star-aware AF mode and existing projection/annotation code. It writes the anchored deletion and real SNP+star rows entirely in Rust. The pair must retain both events with high confidence, with exactly the previously verified single-base deletion/SNP source shape; low confidence, partial retention, high QD, longer deletions and broader overlaps remain rejected. No production CLI change.

[Contract and reproduction](../native-gvcf-oracle/OVERLAP-JOINT.md), [complete native command evidence](../native-gvcf-oracle/overlap-joint-verification.json), [independent component evidence](../native-gvcf-oracle/star-af-verification.json). All six unchanged original producer/order comparisons match41 intermediate rows and both full final rows. Rust runs without Java/Python in PATH.224 star-aware AF and6 projection cases match the original API at the documented precision.33 output/refusal checks include second-event failures without publishing the valid anchor.

Regression:378 all-target Cargo tests passed, six existing ignored; Clippy warnings denied, formatting and all-example build pass. Ordinary AF228 cases and168 projections remain exact at their documented precision; old many-SNP10 native comparisons/43 guards and isolated-deletion4 native plus8 diagnostic comparisons/56 guards pass. Existing star-only interior rows do not become independent variants. This is a bounded development entry tested on one synthetic locus family, not arbitrary spanning-deletion or complete GATK compatibility. Licenses, default paths and other repositories are unchanged. Historical scopes below are preserved.

# Native deletion covering the other sample SNP: merge-only — 2026-11-24

New `native_overlap_merge_dev` accepts exactly one single-base deletion and the other sample's SNP at its deleted base. Three untouched original HaplotypeCaller fixture families (deletion carrier A/B and mixed strands), both input orders, match all41 original intermediate data rows. Original GenotypeGVCFs reads every Rust intermediate and reproduces both complete final rows, including the true SNP plus star. This is Rust merge interoperability, **not Rust final joint-genotyping support**; the old isolated-deletion joint entry still rejects all overlapping inputs.

[Contract and reproduction](../native-gvcf-oracle/OVERLAP-MERGE.md), [full data rows and refusal evidence](../native-gvcf-oracle/overlap-native-verification.json). Six native comparisons and29 protection checks pass. Old isolated deletion:4 native plus8 modified boundary comparisons and56 guards; insertion:46 guards; multi-SNP:10 native comparisons and43 refusals. All-target Cargo tests:367 passed, six existing ignored; Clippy with warnings denied, formatting and all-example build pass.

No general spanning-deletion admission, main CLI, real samples, new dependency or unrelated repository changes. The next specific gap is independently validating star-aware Rust site inference/retention and final annotations before connecting this merged pair to Rust joint genotyping. Existing source licenses, input limits, output protection and floating-point disclosures remain. Earlier entries below retain their historical scope.

# Isolated native single-base deletion and interior star — 2026-11-24

New `native_deletion_dev` completes strict Rust merge and joint genotyping for one single-base deletion. Existing untouched original single/dual-contributor gVCFs, both orders, match all41 intermediate rows including the canonical interior `*`, and exactly one final anchored deletion. Original GenotypeGVCFs reads each Rust intermediate with identical final output. The star belongs to the unique deletion and is not called as another concrete variant.

[Contract and reproduction](../native-gvcf-oracle/SIMPLE-DELETION.md), [complete native/boundary evidence](../native-gvcf-oracle/simple-deletion-verification.json). Four native and eight separately labeled reference-block boundary comparisons pass. Interior reference-depth changes correctly update the star evidence without changing anchor evidence.56 refusal/no-overwrite/no-partial-output checks pass.356 Cargo tests pass, six existing ignored; Clippy and old insertion, many-SNP, high-QD-trimming and random-stream regressions pass.

Only the isolated single-base deletion development entry is added. Real SNP overlap, multiple/multi-base deletions, arbitrary star input, high QD and broader contexts remain rejected. Old SNP/insertion scopes, main CLI, reference/input/depth limits and source licenses remain unchanged. The existing long-stream one-ULP caveat persists; this is not general spanning-deletion or full-GATK support. Historical milestones below describe their original gates.

# Isolated native single-base insertion development entry — 2026-11-24

New `native_insertion_dev` completes Rust merge → Rust joint genotyping for one isolated single-base insertion with one or two contributors of the same ALT. Untouched original synthetic HaplotypeCaller gVCFs, both input orders, match all40 intermediate rows and the complete final record in four comparisons. Original GenotypeGVCFs also reads the Rust intermediates exactly. The concrete ALT uses the indel AF pseudocount; the existing SNP model's default is unchanged.

[Contract, source attribution and reproduction](../native-gvcf-oracle/SIMPLE-INDEL.md), [native insertion/deletion evidence](../native-gvcf-oracle/simple-indel-verification.json). Four original deletion diagnostics show an extra `*,<NON_REF>` record from CombineGVCFs even for an isolated deletion; Rust deliberately refuses rather than silently dropping it.46 protection checks pass, including different/multiple insertions, malformed inputs and no-overwrite/no-partial-output.345 Cargo tests pass, six existing ignored; Clippy and old many-site/state/high-QD-trimming/random-stream regressions pass.

Only the explicit one-position, single-base insertion entry is added. Deletions, star alleles, longer/anchor-repeating insertions, different ALTs, high QD and unverified confidence branches remain outside its scope. Main CLI and old SNP entries retain prior guards. Existing reference/input/depth limits and source/license notices remain; this is not general indel or full-GATK compatibility. Historical milestones below preserve their original boundaries.

# Native high-QD one-ALT trimming completed — 2026-11-24

The existing `native_many_joint_dev` now also accepts verified high-QD sites after automatic removal of one real ALT. Two untouched synthetic original HaplotypeCaller pairs exchange the strong/weak samples; both input orders match every intermediate and final data row. The strong sample remains 0/1 with AD 2,22 and DP24; the weak sample projects to 0/0, AD2,0 and DP4. Both source SB vectors still contribute FS17.993/SOR6.439. QD uses24 rather than total INFO/DP28, correctly consuming the second draw in the mixed stream. Native ordinary/no-call sites do not consume draws.

[Contract, counterexamples and reproduction](../native-gvcf-oracle/TRIM-HIGHQD.md), [complete native evidence](../native-gvcf-oracle/trim-highqd-verification.json). Four new complete original comparisons and17 output/refusal guards pass.334 Rust tests pass (six existing ignored), Clippy passes, and prior high-shape/many-site/state/distinct-ALT/random-stream suites pass. The previous trimmed-high rejection diagnostic now compares complete original output successfully. Main CLI and old standalone defaults remain unchanged.

This closes the documented high-QD site-shape gap only within the bounded two-sample/five-separated-SNP developer entry. It is not general GATK compatibility. Existing input/resource/output constraints and source/license notices remain. The long-stream29 raw one-ULP differences remain disclosed despite13778 formatted exact events; no bit-exact claim. Historical milestones below retain their original gates.

# Native high-QD single-contributor and different-ALT integration — 2026-11-24

The existing `native_many_joint_dev` now accepts verified high-QD single-contributor sites and high-QD distinct-ALT sites when both real ALTs are retained. Two untouched original synthetic HaplotypeCaller producer pairs, both input orders, match all 178/177 intermediate rows and four final rows. Native ordinary and no-call sites do not advance the shared Gaussian stream; the three high shapes consume 25.36, 28.73, 30.97 in genomic order. Original GenotypeGVCFs also reads the Rust intermediates with identical final data rows.

[Contract and reproduction](../native-gvcf-oracle/HIGHQD-SHAPES.md), [native evidence](../native-gvcf-oracle/high-shapes-verification.json). Sixteen new rejection/output-protection checks pass. The existing multi-site suite passes ten native comparisons, two formerly refused diagnostics now compared against original full output, and 43 remaining refusals; eight state diagnostics pass. Old standalone high-QD/distinct-ALT paths retain prior gates.334 Rust tests pass, six existing ignored; Clippy and all selected original-command regressions pass.

High QD after trimming one real ALT remains rejected. All site/sample/reference/resource limits, no-overwrite and no-partial-output protection remain. The long-stream29 one-ULP raw differences remain disclosed despite13778 formatted exact events; no bit-exact or full-GATK compatibility claim. No main CLI registration, new dependency or source-license change. Historical milestones below retain their original admission scopes.

# Native mixed multi-SNP development entry — 2026-11-24

New `native_many_joint_dev` composes strict native merge and Rust joint inference across up to five separated SNP sites, with single contributors, same-ALT dual contributors and different-ALT contributors. Ten whole-command native comparisons (untouched original HaplotypeCaller gVCFs, three/four/five sites, both input orders) match every intermediate and final data row. Original GenotypeGVCFs also reads each Rust intermediate with identical final rows. Five native high-QD sites consume one shared stream: 25.36, 28.73, 30.97, 27.24, 28.20.

Eight separately labeled modified diagnostics verify no-call, one/two ALT retention and equal-start ALT-order changes without corrupting the shared stream. Forty-five refusal/no-overwrite checks pass, including later-site failure without publishing a successful prefix.334 Cargo tests pass, six existing ignored; Clippy, old two-site/high-QD, distinct-ALT and long QD-stream regressions pass. [Exact contract and reproduction](../native-gvcf-oracle/MANY-SNP.md), [native evidence](../native-gvcf-oracle/many-snp-verification.json), [diagnostic evidence](../native-gvcf-oracle/many-state-verification.json).

Only this explicit development entry widens site count; older commands and main CLI retain prior limits. High QD for single-contributor or different-ALT sites remains rejected. Five-site cap, reference/input/depth bounds and source licenses remain. The 29 one-ULP raw Gaussian-adjustment differences remain disclosed; no bit-exact, arbitrary-stream or full-GATK compatibility claim. Historical milestones below describe their original entry scopes.

# Native two-site high-QD developer entry — 2026-11-24

New isolated `native_highqd_joint_dev` completes pure Rust merge and joint calling for exactly two separated same-ALT SNP sites with two native contributors per site. Untouched original producer gVCFs from skewed2-reference/22-ALT synthetic coverage produce two actual high-QD sites; complete original/Rust rows match in both input orders. QD is25.36 then28.73, while ordinary→high yields19.18 then25.36, proving invocation-level consumption.

[Exact scope, native evidence and precision limit](../native-gvcf-oracle/HIGHQD-NATIVE.md), [complete evidence](../native-gvcf-oracle/highqd-native-verification.json). Fourteen refusal cases and no-overwrite/late-failure protection pass. Old native/main CLI defaults retain their guards. Long-stream29 one-ULP differences remain disclosed; no bit-exact/general-stream claim.323 Cargo tests pass, six existing ignored; ordinary/no-call stream and old multi-SNP regressions pass.

# Isolated shared high-QD random stream — 2026-11-24

A new diagnostic Rust QD stream matches13778 original formatted events, including cached Gaussian values, ordinary/no-annotation/error operations and explicit resets. Three actual original multi-site GenotypeGVCFs commands confirm the same25.36/28.73/30.97 high-QD sequence despite intervening ordinary and no-call records; an independent AF/QD adapter matches emitted QUAL/QD and omissions.

[Precise scope and remaining blockers](../native-gvcf-oracle/QD-RNG.md), [evidence including all raw differences](../native-gvcf-oracle/qd-rng-verification.json).29 raw adjusted doubles differ by one ULP; untouched native multi-site high-QD evidence and shared caller integration remain missing. Native high-QD refusal stays enabled. Existing positive/empty/error/output checks pass;309 Cargo tests pass, six existing ignored. This is a component/diagnostic milestone, not new native admission.

# Native low-confidence header-only success — 2026-11-24

The isolated `native_distinct_joint_dev` now emits a valid header-only VCF for the strictly validated default no-call branch. Untouched original Q20/Q20 producer inputs yield zero records; Q20/Q21 and Q21/Q21 yield one and two retained ALTs. Sixteen complete comparisons pass across native and separately labeled diagnostic pairs in both input orders. Common annotation checks run before no-call handling so malformed or unsupported evidence cannot silently become empty success.

[Contract, native evidence and refusal boundary](../native-gvcf-oracle/LOWCONF-JOINT.md), [complete evidence](../native-gvcf-oracle/lowconf-joint-verification.json). Sixteen refusal cases and independent empty-VCF parsing pass. Older CLI/default scopes remain unchanged; historical entries below describe their earlier refusal behavior.

# Native different-ALT single-ALT trimming — 2026-11-24

The isolated `native_distinct_joint_dev` now handles one automatically removed ALT when the resulting samples are one heterozygote and one reference homozygote. Original asymmetric-SB n37/n38 evidence confirms both samples still contribute FS/SOR, while QD excludes the projected reference homozygote. Fourteen complete merge/final comparisons pass, including untouched HaplotypeCaller Q20/Q21 producer pairs in both orders and explicit diagnostic allele/sample permutations.

[Exact branch, native versus diagnostic evidence and reproduction](../native-gvcf-oracle/TRIM-JOINT.md), [results](../native-gvcf-oracle/trim-joint-verification.json). Low-confidence, high-QD and unsupported inputs continue refusing without output. Main CLI and older native commands are unchanged. Historical full-retention-only entries below retain their original milestone scope.

# Native different-ALT final VCF development entry — 2026-11-24

New isolated `native_distinct_joint_dev` completes Rust native merge, AF/retention, genotype projection and final annotations for two samples contributing different ALTs at one SNP, with both ALTs retained. Twelve complete original-command comparisons pass: two untouched producer pairs and four labeled diagnostics, each in both input orders. All supported final data fields match, including allele-specific AD/PL, counts, model MLE values, strand/depth/heterozygosity and MQ/RankSum annotations. Runtime uses no Java/Python.

[Contract, reproduction and limits](../native-gvcf-oracle/DISTINCT-JOINT.md), [complete evidence](../native-gvcf-oracle/distinct-joint-verification.json). Trimming, low-confidence and high-QD branches explicitly refuse without output; existing commands/defaults and main CLI remain unchanged. Old native pipelines and output guards pass;306 Cargo tests pass, six existing ignored. Historical entries below describe their earlier scope.

# Native different-ALT merge entry — 2026-11-24

New isolated `native_distinct_merge_dev` merges two untouched synthetic producer gVCFs with different ALTs at one shared SNP. Both input orders match all40 original intermediate rows and downstream original GenotypeGVCFs final rows. An independent equal-start diagnostic matches22 rows in both orders while correctly changing ALT/AD/PL ordering. Existing Rust joint still refuses different ALT; no full Rust multiallelic final-output claim or main CLI release.

[Contract, exact evidence and remaining work](../native-gvcf-oracle/DISTINCT-MERGE.md), [results](../native-gvcf-oracle/distinct-merge-verification.json). Old paths and output protection pass;296 Cargo tests pass, six existing ignored. Historical entries below retain their original scope.

# Automatic ALT-retention bridge — 2026-11-24

The isolated four-allele model now automatically selects real ALTs at pinned confidence30 and feeds the retained-genotype projection.120 full-original-command diagnostic cases match retention, QUAL, MLEAC and sample fields, covering trim/full retention and both ALT orders. Two native baselines match core fields; original dual-order full rows are separately revalidated. Native different-ALT runtime remains closed pending independent merge ordering and multiallelic final annotations; no Rust full-row claim.

[Actual scope and next integration step](../native-gvcf-oracle/RETAINED-CALL.md), [core evidence](../native-gvcf-oracle/retained-call-verification.json), [original native evidence](../native-gvcf-oracle/retained-native-verification.json).

# Four-allele inference core milestone — 2026-11-24

Isolated Rust four-allele AF and retained-genotype projection are implemented.228 direct original AF cases match at nine printed Phred decimals and exact MLE counts;168 three-/two-allele projections match GT/GQ/PL/AD exactly, including ALT permutations and supplied allele removal. Hard-GT/MLE counterexamples are verified. Native different-ALT entry remains closed: automatic retention/order, multiallelic annotations and full integration still need validation.

[Core contract, remaining gaps and reproduction](../native-gvcf-oracle/FOUR-ALLELE.md), [evidence](../native-gvcf-oracle/four-allele-verification.json). Existing native/runtime guards and regression remain unchanged.

# Different-ALT native diagnostic milestone — 2026-11-24

Two unmodified original HaplotypeCaller gVCF pairs now provide a reproducible different-ALT oracle:40 merged rows and one multiallelic final row per pair, both input orders. An isolated Rust AD/PL remapper matches eight original sample/order projections. Native merge/joint still refuse this shape: current AF model supports only three alleles/six genotypes and scalar MLEAC; the observed intermediate requires four alleles/ten genotypes and per-ALT inference. No false multiallelic output or admission expansion.

[Measured blocker and minimal next path](../native-gvcf-oracle/DISTINCT-ALT.md), [complete original row evidence](../native-gvcf-oracle/distinct-alt-verification.json). Supported two-site regression remains passing. Historical entries retain their scope.

# Native two-site SNP milestone — 2026-11-24

Native developer merge/joint now supports two separated SNP loci, each with one or two same-ALT contributors. Two unmodified synthetic producer pairs match all78 intermediate records and both final SNP rows, both sample orders, and original joint genotyping of Rust merged output. Site-specific AC/ExcessHet/QUAL/strand values remain isolated. Late high-QD refusal publishes no partial VCF. Scope remains two samples, at most two SNP sites separated by at least250 bp; no general/main CLI release.

[Contract and reproduction](../native-gvcf-oracle/MULTI-SNP.md), [native evidence](../native-gvcf-oracle/multi-snp-verification.json). Historical entries retain their original scope.

# Native two-contributor SNP milestone — 2026-11-24

Two independent unmodified synthetic HaplotypeCaller gVCFs can now contribute the same ALT at one SNP through Rust merge and joint development entries. Three producer pairs match every intermediate/final data row, reverse order and original GenotypeGVCFs on Rust merge output. Upper-median RankSum, summed raw MQ and pooled SB are verified by unequal-quality and opposed-strand evidence. PL3/4 ExcessHet boundary is separately component-tested. No main CLI or broader cohort/profile release.

[Contract and reproduction](../native-gvcf-oracle/TWO-CONTRIBUTORS.md), [native evidence](../native-gvcf-oracle/two-contributors-verification.json), [component evidence](../native-gvcf-oracle/two-contributors-components.json). Historical entries retain their original scope.

# Native joint final INFO milestone — 2026-11-24

Single-contributor RankSum, recomputed ExcessHet and called AF complete the observed final INFO set in the bounded two-sample single-SNP developer path. Five original producer fixtures and 14 annotation diagnostics match complete final data rows; headers/provenance remain distinct. Component differentials cover 4,311 formatting values and 9,409 ExcessHet pairs. No general caller or main CLI release; high-QD and prior input bounds remain.

[Current contract and reproduction](../native-gvcf-oracle/FINAL-INFO.md), [command evidence](../native-gvcf-oracle/final-info-verification.json), [component evidence](../native-gvcf-oracle/info-components-verification.json). Historical entries below retain their original scope.

# Native joint MLE annotation milestone — 2026-11-24

MLEAC/MLEAF now come from the shared converged AF model and called-allele denominator, not GT-derived AC/AF. Original counterexamples reproduce unchanged AC with MLEAC1→2 at B PL5→6; this is diagnostic coverage because the native merger still refuses two SNP contributors. Five supported native producer pairs match all emitted fields. Five INFO annotations remain omitted, including ExcessHet and RankSum; no main CLI or input-profile expansion.

[Contract, scope and reproduction](../native-gvcf-oracle/MLE.md), [model evidence](../native-gvcf-oracle/mle-verification.json), [native command evidence](../native-gvcf-oracle/mle-native-verification.json). Historical snapshots below retain their original scope.

# Native joint QD/MQ milestone — 2026-11-24

The bounded two-sample single-SNP developer entry now emits verified ordinary QD and raw-statistic MQ. Raw QD >=35 explicitly refuses without output; a sub-threshold value formatted as35.00 remains valid. Decimal half-up formatting fixes measured Java/Rust boundary differences. Seven INFO annotations remain omitted; no general joint caller or main CLI release.

[Semantics, reproduction and limits](../native-gvcf-oracle/DEPTH-ANNOTATIONS.md), [command and component evidence](../native-gvcf-oracle/depth-verification.json). Historical entries below retain their original scope.

# Native gVCF joint development milestone — 2026-11-23

Two unmodified synthetic HaplotypeCaller gVCFs now pass through the existing Rust merge and shared Rust joint workflow into an ordinary VCF, with no Java at runtime. Five strand cases and GQ boundary diagnostics match every emitted field, including FS/SOR. Nine original INFO annotations remain explicitly omitted: this is not complete-row parity or a general caller release. Strict two-sample, single-SNP development scope and output protection remain.

[Contract and reproduction](../native-gvcf-oracle/JOINT.md), [measured evidence](../native-gvcf-oracle/joint-verification.json). Historical snapshots below retain their original scope.

# Current status — Milestone 116 — 2026-11-23

**Diagnostic delivery; production source and admission unchanged.** Fixed-MAPQ Q9/10/11/17/18/19 tests separate activity, tail clipping, assembly run/start and PairHMM boundaries. Q10 SNP-only refusal occurs after zero activity; mixed Q10 refusal occurs when candidate SNP500 is outside the insertion-driven active core508–593. Changing only activity threshold18 to10 does not change either Q10 witness. No claimed general root-cause fix or new low-quality support.

[Stage boundaries and limits](LOW-QUALITY-STAGES.md), [stage measurements](low-quality-stages.json), [36 full original calls and isolated traces](low-quality-pipeline.json), [verification and counterfactual summary](low-quality-verification.json). No new full historical regression was run because production code is unchanged.

# Milestone 115 snapshot — 2026-11-23

**A single short local quality-reduction tier is admitted.** In the existing developer configuration, each read may contain one contiguous BQ30..38 run of at most five bases, with the remainder BQ39..41 and MAPQ40..60. Interior and terminal fixtures are separately checked. Lower-quality active-region/ownership differences are preserved as reproducible failures, not admitted. No main CLI/gVCF or resource-limit expansion.

[Scope, reproduction and remaining boundaries](LOCAL-QUALITY.md), [candidate differences](local-quality-probe.json), [final calls/refusals](local-quality-results.json), [preprocessing](local-quality-preprocessing.json), [regressions](local-quality-regression.json). This round stops here.

# Milestone 114 snapshot — 2026-11-23

**Nonuniform BQ 39..41 is admitted in the existing developer configuration at MAPQ 40..60.** Other configurations remain restricted. Synthetic quality-array and full-call comparisons cover mapping-quality capping, SNP/short insertion/reference-only outcomes, scan/BAI/CSI and out-of-range refusal. No algorithms, budgets, main CLI or gVCF are added.

[Scope and reproduction](NONUNIFORM-BQ.md), [complete calls](nonuniform-bq-results.json), [preprocessing](nonuniform-bq-preprocessing.json), [original-path regression](nonuniform-bq-regression.json).

# Milestone 113 snapshot — 2026-11-23

**A narrow quality compatibility improvement: MAPQ 40..60 at fixed BQ 40.** Admission expands only for the developer entry's existing quiet-interval/conservative-PCR/disjoint-clipping configuration. Other profiles remain at MAPQ 60. Synthetic complete-call, quality-array, BAI/CSI and refusal checks cover the new boundary; budgets, no-coverage rejection and no-clobber publication remain unchanged. No public CLI/gVCF release.

[Exact scope and reproduction](QUALITY-BOUNDARY.md), [complete-call evidence](quality-boundary-results.json), [preprocessing](quality-boundary-preprocessing.json), [regression](quality-boundary-regression.json).

# Milestone 112 snapshot — 2026-11-23

**Standard Cargo cold build and independent executable acceptance verified.** The milestone-111 developer example builds from an exported source tree outside the repository, with freshly downloaded Rust 1.100.0, empty dependency caches and a fresh target directory. Its synthetic scan/BAI/CSI, ordinary VCF and refusal checks pass with no Java/Python on runtime PATH. No algorithm, admission, dependency or public CLI changes.

[Reproducible build procedure and limits](STANDARD-CARGO-BUILD.md), [complete build/acceptance evidence](cold-build-results.json). This reuses the host OS/linker and rustup bootstrap, not existing installed toolchain or crate caches. Release gates remain unchanged.

# Milestone 111 snapshot — 2026-11-22

**An isolated developer example can run independently; no public caller CLI is registered or released.** `bounded_caller_dev` invokes the shared API with five explicit parameters, one quiet contiguous interval and one new ordinary VCF. Native BAI/CSI, synthetic variant/reference cases and strict format/output refusals are validated without Java at runtime. Algorithms, defaults, reference formats and M5 remain unchanged.

[Build, frozen contract and limitations](DEVELOPER-ENTRY.md), [acceptance](developer-entry-results.json), [regressions](developer-entry-regression.json). All existing release gates remain in force.

# Milestone 110 snapshot — 2026-11-22

**Validation only; no caller CLI enabled.** Fifteen synthetic resource cases ran against two clean builds of the same shared API. Accepted boundary fixtures reproduce identical output; over-limit input is explicitly rejected without output. Native BAI and CSI record limits are both covered. No runtime budgets, defaults, reference formats or M5 behavior changed.

[Scope and remaining gates](RESOURCE-BOUNDARIES.md), [resource results](resource-boundary-results.json), [selected regressions](resource-boundary-regression.json). This is limited resource evidence, not complete caller release acceptance.

# Milestone 109 snapshot — 2026-11-22

**Validation only; no caller CLI or implementation expansion.** The existing quiet contiguous single-interval subset passed same-input GATK comparisons for single, duplicate, overlapping, reversed and adjacent requests, plus independently checked exact-read-edge intervals. Scan/BAI/CSI produce identical admitted calls without duplicates; invalid/unsupported requests leave no output.

[Scope, observed differences and remaining gates](INTERVAL-ACCEPTANCE.md), [union matrix](interval-acceptance-results.json), [edge matrix](interval-edge-results.json), [selected regressions](interval-acceptance-regression.json), [verification](interval-acceptance-verification.json). Default behavior, reference formats and M5 remain unchanged.

# Milestone 108 snapshot — 2026-11-22

**No caller CLI is released.** An explicit shared-API policy now permits header-only variant VCF for a single fully covered reference-only inactive domain. Default rejection is unchanged. Empty BAM, no coverage, coverage gaps, weak alternate evidence and unsupported profiles remain rejected. The original comparisons distinguish these cases rather than equating their empty outputs.

[Scope and remaining gates](INACTIVE-CALLER.md), [initial observations](inactive-caller-observations.json), [verified matrix](inactive-caller-results.json), [guards](inactive-caller-guards.json), [verification](inactive-caller-verification.json). Reference formats and M5 handling are unchanged.

# Milestone 107 snapshot — 2026-11-22

**No experimental caller command is released.** The bounded independent caller is now a shared Rust library API with typed configuration; the historical test and a direct API harness call the same implementation. No calling model/default or numerical admission is changed. New synthetic 1600-base references verify baseline output bytes and complete GATK target fields in scan/BAI/CSI modes.

Evidence: [scope and release gaps](SHARED-CALLER.md), [fresh comparisons](shared-caller-api-results.json), [historical regressions](shared-caller-regression.json), [verification](shared-caller-verification.json). General intervals, empty active domains, resource-scale acceptance and a final user entry remain unresolved. Output publication retains milestone 106's limits.

# Milestone 106 snapshot — 2026-11-20

**No experimental caller entry is released.** This stage fixes output failures in the existing ownership test entry without changing calling algorithms or model defaults.

Both completed outputs are staged, synchronized and published without replacing existing entries. Normal errors roll back this attempt's files when cleanup remains possible. The original VCF-directory/partial-trace witness is fixed. Two files are not a crash-atomic transaction; termination, concurrent replacement and cleanup failure limits are documented. Different-parent pairs are explicitly unsupported.

Evidence: [output contract and tests](OUTPUT-PUBLICATION.md), [actual caller scenarios](output-publication-results.json), [historical regression](output-publication-regression.json), [verification](output-publication-verification.json). See [user milestone](EXPERIMENTAL-CALLER-MILESTONE.md) and [release gates](CALLER-RELEASE-GATES.md). The milestone-105 I/O report below is historical.

# Milestone 105 snapshot — 2026-11-19

**No experimental caller entry is released.** The existing release gates remain in force. The [user-milestone assessment](EXPERIMENTAL-CALLER-MILESTONE.md) maps current runnable utilities/examples/tests to concrete blockers, including test-only orchestration and reproduced nontransactional trace/VCF writes.

The requested fallback adds a separate guarded test option for one shared one-base insertion/deletion with unchanged normalized coordinates and unique ownership outside all nonowner active padding. Joint/separate scan/BAI/CSI calls and clipping evidence are compared with fixed original GATK. Default behavior and public commands remain unchanged. Validation failures produce no files; the separately documented I/O failure remains a release blocker.

Evidence: [scope](SHARED-INDEL.md), [complete calls](shared-indel-results.json), [clipping evidence](shared-indel-evidence.json), [refusals](shared-indel-boundaries.json), [options](shared-indel-options.json), [entry blockers](caller-entry-gate-audit.json), [regression](shared-indel-regression.json), [verification](shared-indel-verification.json), [source and licenses](shared-indel-source.json).

# Milestone 104 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement.** Defaults and public commands are unchanged.

An explicit ignored-test option admits one shared SNP locus whose event is uniquely owned and clipped outside every nonowner active padded span before assembly. Joint/separate scan/BAI/CSI behavior is compared with fixed original GATK, including both sharing directions and intermediate evidence. Shared indels, multiple shared events/loci, foreign-padding candidates and changed ownership remain refused without output. A standalone zero-active domain also remains unsupported, separately observed against original diagnostics.

Evidence: [scope](SHARED-SNP.md), [complete comparisons](shared-snp-results.json), [clipping and evidence](shared-snp-evidence.json), [refusals](shared-snp-boundaries.json), [option guards](shared-snp-options.json), [historical regression](shared-snp-regression.json), [verification](shared-snp-verification.json), [source and licenses](shared-snp-source.json). See [release gates](CALLER-RELEASE-GATES.md).

# Milestone 103 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement. No public mixed calling command is enabled.** Defaults are unchanged.

An explicit test option shares reference-identical reads across overlapping padded evidence for two disconnected quiet requests. Joint/separate scan/BAI/CSI calls are compared with stock original GATK. Repeated physical index chunks do not duplicate records; genuinely different shared records are retained. An index omitting a shared record fails the mandatory full-scan audit. Shared alternate evidence, external events and changed ownership remain refused without output.

Evidence: [scope](SHARED-DOMAINS.md), [complete comparisons](shared-domains-results.json), [physical record/index evidence](shared-domains-index-evidence.json), [refusals and original observations](shared-domains-boundaries.json), [historical regression](shared-domains-regression.json), [verification](shared-domains-verification.json), [source and licenses](shared-domains-source.json). See [release gates](CALLER-RELEASE-GATES.md).

## Milestone 102 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement. No public mixed calling command is enabled.** Defaults are unchanged.

An explicit test-only path independently computes activity over up to two disconnected quiet requested domains with nonoverlapping padded evidence. Joint, separate, reordered/duplicated requests and justified whole-contig equivalence are compared with fixed original GATK and native scan/BAI/CSI. A gap-only SNP demonstrates why whole-contig output need not equal interval output. Cross-break reads/candidates and broader interval semantics remain refused without partial output.

Evidence: [scope](DISCONNECTED-INTERVALS.md), [complete comparisons and relationships](disconnected-results.json), [refusals and original observations](disconnected-boundaries.json), [historical regression](disconnected-regression.json), [verification](disconnected-verification.json), [source and licenses](disconnected-source.json). See [release gates](CALLER-RELEASE-GATES.md).

## Milestone 101 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement. No public mixed calling command is enabled.** Defaults are unchanged.

An explicit test-only extension separates requested activity loci from padded read evidence. Crossing reads and external reference flanks can attach to active padding; unrelated reads are explicitly accounted for. The native scan, BAI and CSI paths are checked against complete original GATK interval commands, actual per-region attachment diagnostics, candidates, prepared reads and target VCF fields. General intervals and external variation remain unsupported.

Evidence: [scope](PADDED-READS.md), [complete comparisons](padded-reads-results.json), [refusals](padded-reads-boundaries.json), [historical regression](padded-reads-regression.json), [verification](padded-reads-verification.json), [source and licenses](padded-reads-source.json). The scope document clarifies the actual earlier failure reason of the historical `repeat_shift` fixture and records the new direct ownership-guard test. See [release gates](CALLER-RELEASE-GATES.md).

## Milestone 100 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement. No public mixed calling command is enabled.** Production defaults and native BAI/CSI behavior are unchanged.

The combined test caller now has an explicit quiet-interval audit: it computes activity inside one contiguous requested union containing all retained reads, with inactive boundary guards. It does not call the full contig then filter. Whole, single, overlapping and adjacent-union modes are compared against fixed original GATK with native scan, BAI and CSI. Separately called halves, disconnected intervals and cut evidence remain unsupported; the general interval release gate remains blocked.

Latest evidence: [scope](QUIET-INTERVALS.md), [complete original matrix](quiet-interval-results.json), [boundary refusals and original-only observations](quiet-interval-boundaries.json), [historical regression](quiet-interval-regression.json), [verification](quiet-interval-verification.json), [source and licenses](quiet-interval-source.json). Prior stages retain their historical reports and scope; milestone 99 remains the default whole-contig contract. See [release gates](CALLER-RELEASE-GATES.md).

## Milestone 99 snapshot — 2026-11-19

**This remains a bounded Rust compatibility project, not a complete GATK/HaplotypeCaller replacement. No public mixed calling command is enabled.** Production defaults and native BAI/CSI behavior are unchanged.

The actual bounded combined caller now verifies whole-contig scan, explicit full range and overlapping duplicate interval unions through native BAI and CSI queries. Indexed records feed activity/assembly/genotyping only after a mandatory decoded-record scan audit. All admitted target fields and traces match; stale appended-record indexes fail. This is only the whole-contig union subgate, with no speedup claim. Partial intervals are separately compared to original GATK and refused natively; general interval-partition invariance remains blocked. No public command or default behavior changes.

| Stage | Current finding | Evidence |
|---|---|---|
| 99 | Combined caller whole-contig union/BAI/CSI subgate; general partial-domain gate blocked | [Scope](CALLER-INDEX-INVARIANCE.md), [complete comparisons](caller-index-results.json), [partial interval evidence](caller-index-interval-evidence.json), [verification](caller-index-verification.json) |
| 98 | Explicit whole-gap-outside-window clipping; touching cuts and owner shifts refused | [Scope](BOUNDARY-OWNERSHIP.md), [complete comparisons](boundary-ownership-results.json), [normalization](boundary-ownership-normalization.json), [verification](boundary-ownership-verification.json), [release gates](CALLER-RELEASE-GATES.md) |
| 97 | Local short-indel ownership with shared reference reads; no candidate merges; strict projection identity protection | [Scope](INDEL-OWNERSHIP.md), [full-command comparisons](indel-ownership-results.json), [exact calls](indel-ownership-call-matrix.json), [verification](indel-ownership-verification.json) |
| 96 | Bounded SNP overlap ownership and duplicate-free output; explicit endpoint/normalization restrictions | [Scope and results](OVERLAP-OWNERSHIP.md), [full-command comparisons](overlap-ownership-results.json), [exact calls](overlap-ownership-call-matrix.json), [verification](overlap-ownership-verification.json) |
| 95 | Varied-span short-indel and nonoverlapping SNP+indel activity/attachment passes its bounded dual-configuration suite | [Scope](INDEL-ACTIVITY-ATTACHMENT.md), [verification](indel-activity-verification.json) |
| 94 | Varied-span SNP reads, independent activity cores and repeated clipping pass the bounded suite | [Scope](ACTIVITY-ATTACHMENT.md), [verification](activity-attachment-verification.json) |
| 93 | Event-aware post-assembly trimming resolves the two historical repeat-insertion PL differences | [Root-cause fix](EVENT-WINDOW.md), [verification](event-window-verification.json) |

Latest regression evidence: [stage 98 and preceding stages](caller-index-regression.json). [Source and test-generator notices](caller-index-source.json) preserve license provenance. [The release checklist](CALLER-RELEASE-GATES.md) records the passed whole-contig subgate and remaining partial-domain, streaming/integrity, ownership, candidate-merging and public-command requirements. Equal VCF fields under one tight interval do not prove equivalent activity/evidence boundaries.

## Historical snapshots below

The following entries preserve what was known at each earlier milestone. In particular, **the milestone 91/92 two-PL failure is historical and was resolved by milestone 93 in the newer event-trimmed path**. Its old broad-window diagnostic still reproduces the failure intentionally. Old “gate blocked” statements and old publication SHAs are not the current status; use the current evidence links above. This distinction does not imply full caller compatibility.

---

# Milestone 92 — First numeric divergence traced to haplotype window length — 2026-11-19

The two controlled repeat-insertion PL failures arise before marginalization/rounding. Native reference candidates span 281 bases, original candidates 173; the same insertion candidates are 282 vs 174. Both exact PairHMM implementations initialize with log10(1/haplotype_length). The measured raw score shift follows that length term (maximum residual 8.05e-16, not an acceptance tolerance). Identical native inputs produce exactly equal original/native raw, normalized, marginalized, GL and PL values. Original Java on the native window reproduces native PL; candidate/read reordering preserves integer results.

ALT/ALT unrounded PL is 290.407782... for the native window versus 290.503821... for the original, so both correctly round to different integers across 290.5. Eighteen exact below/at/above half-integer tests pass against original methods. All 22 prior profiles and 44 complete original commands rerun with exactly unchanged record comparisons and admission decisions. Default remains 30/30; controlled retains two PL failures. No tolerance, tuned output, changed denominator or public opt-in is introduced. The remaining requirement is native indel-aware adaptive window/boundary behavior.

Only test diagnostics and reports change. Standard Rust tests, formatting, strict Clippy and existing diploid differential pass; licenses and source provenance are retained without a new dependency. See MIXED-ROUNDING-ROOT.md and mixed-rounding-{root,regression}-results.json. Safely publish the exact verified tree against private 7fdcd69, preserving history without force.

---

# Milestone 91 — Independent BAM mixed candidate audit; release gate blocked — 2026-11-19

Added a test-only native BAM/FASTA-to-candidate adapter with no original candidate/read/quality inputs or site hints. It derives the common read span, uses fixed 100-base reference flanks, and composes native assembly, PCR, likelihood normalization, mixed mapping and GQ/AD. Complete read-sequence retention, disjoint biallelic sites, high-quality same-span evidence and all-or-error artifact construction are enforced. No public mixed opt-in is enabled and production defaults are unchanged.

22 synthetic inputs run 44 original full HaplotypeCaller commands. Fifteen profiles are admitted and seven refused per configuration. Default coordinates/REF/ALT/GT/PL/GQ/AD match all 30 admitted records. Controlled coordinates/REF/ALT/GT/GQ/AD match 30/30, but two repeat-insertion PL values differ: native 290,0,290 vs original 290,0,291. The compatibility gate remains false. Zero padding had eight differences; fixed padding reduces them but is not original adaptive activity/window equivalence. Next work must resolve native indel-aware windows rather than tune output values.

93 existing tests plus 22 adapter/shared checks pass (one input-driven audit test ignored by plain cargo test and explicitly executed by scripts), along with 65 example test executions, formatting, strict Clippy and prior mixed-event/annotation/retained-indel suites. True overlap, multiallelic, low-coverage, partial-span, duplicate, leading-gap and N evidence refuse; late CRC/truncation tests leave no artifact. No dependency or imported source added; existing notices retained. See INDEPENDENT-MIXED-AUDIT.md and independent-mixed-* reports. Publish exact tested tree against private 770ad07 without force; do not present the test adapter as a released caller.

---

# Milestone 90 — Traced mixed PL discrepancy and explicit GQ/AD — 2026-11-19

Reduced mixed SNP+insertion PL mismatch to four synthetic reads. Twelve actual full GATK commands export their PairHMM inputs (default, controlled and default-with-EXACT ablation). Candidate sets match after reference flank extension and native reassembly; 384 identical-input pairs agree with original EXACT within 8.89e-16. Default raw-component preparation omitted PCR adjustment; controlled insertion raw PL 79,0,79 needs existing Q45 flooring to match 78,0,78. Native PCR quality arrays reproduce the default trace exactly. PCR-corrected raw PL matches 22/24 comparisons, and PCR plus normalization matches 24/24; no recurrence or genotype formula was altered.

Added explicit `multi_site_genotype --mixed-events --annotations` diagnostics for raw GQ and informative AD. 190 original-method profiles pass; all 24 traced full-command GT/PL/GQ/AD comparisons match. The existing six-column default output and mixed BAM refusal remain. Native default AVX debug values are not claimed numerically identical to EXACT; no final PL effect is observed in this bounded set. Four input profiles and three configurations do not establish general caller compatibility.

93 default tests, 65 example test executions, formatting and strict Clippy pass. Prior regional-SNP, mixed-event guards and likelihood-postprocess differentials pass; eight actual mixed BAM entry-point refusals suppress output. No dependencies added; Apache-2.0/MIT source attribution retained. See MIXED-PL-TRACE.md and mixed-{pl-trace,pl-ablation,annotation} reports. Next blocker remains indel-aware activity/evidence ownership before any mixed BAM-to-VCF opt-in. Publish verified exact tree against private 54d294e with expected-head fast-forward only.

---

# Milestone 89 — Experimental disjoint mixed events and allele mapping — 2026-11-19

Implemented explicit diagnostic `--mixed-events` for one-short-gap plus substitution event normalization and disjoint biallelic site mapping. Complete candidate reconstruction and whole-collection overlap/spanning-deletion/multiallelic rejection prevent silent evidence loss. Defaults and BAM caller admission remain unchanged.

All 49 assembled candidate event profiles match the original. Thirteen of fourteen mixed mapping profiles match original membership, marginalized likelihoods and GL/PL/GT; the normalization-boundary trans case is multiallelic and rejects. Twenty-eight full GATK 4.7.0.0 commands provide 27 original records per configuration: 26 match component coordinate/REF/ALT/GT, one is unavailable. Raw component PL matches 0/26 default and 15/26 controlled; GQ/AD are absent. This is component progress, not mixed BAM-to-VCF completion. The next concrete blocker is indel-aware activity/evidence ownership and complete caller likelihood preprocessing.

The normalization corpus matches 155 admitted profiles and explicitly rejects 17; true normalized cross-haplotype overlap, duplicate/multiallelic inputs and boundary guards suppress output. All 92 default tests, 65 example test executions, formatting and strict Clippy pass; prior alignment, event, retained-indel and regional-SNP differentials pass unchanged. Synthetic nonpathogen data only; existing source attribution and license notices retained, no new dependency. See MIXED-EVENT-MAPPING.md and mixed-event-mapping-{results,summary,source,verification}.json. Publish exact verified tree against private 1233a61 without force.

---

# Milestone 88 — Mixed-event acceptance and explicit blockers — 2026-11-19

Joint assembly/PairHMM evidence passes for ten synthetic SNP plus short-indel profiles: 36 candidates, 720 original HMM entries, maximum error 1.78e-15. Twenty actual full GATK 4.7.0.0 commands yield 40 records traced to assembled candidate events and original active cores. Rust mixed event normalization and SNP-only site mapping remain blockers; no mixed caller is enabled and no genotype/VCF compatibility is claimed. Attempted overlapping-anchor edits normalize to disjoint events, so true normalized overlap remains unverified. Native failures suppress output. Production code/options are unchanged; 90 tests, formatting, Clippy and prior indel/multi-SNP differentials pass. See MIXED-EVENT-ACCEPTANCE.md and mixed-event JSON reports. Publish exact tree against f0adb3b without force.

---

# Milestone 87 — Original PCR quality model and repeat-context command comparison — 2026-11-19

Added a bounded read-oriented PCR module with the original repeat-unit search (1..8), forward/backward fallback, repeat-count cap 20 and NONE/CONSERVATIVE/AGGRESSIVE/HOSTILE rate factors. It caps insertion/deletion opening qualities at read offsets 0..length-2, leaves the last base unchanged, and does not raise preexisting lower qualities. Explicit `--pcr-model CONSERVATIVE` applies it after existing clipping and before ordinary quality capping. Default NONE, strict input/manifest/refusal policies and PairHMM source/recurrence are unchanged.

All 7,604 original-method profiles and 196,924 positional repeat/unit results match exactly, including both quality arrays, direction, mixed/long repeats, low qualities and terminal positions. Twenty-seven actual full HC commands cover nine synthetic contexts in default, controlled CONSERVATIVE and controlled NONE configurations. Eight contexts are admitted: default GT matches 16/16 and PL 14/16; controlled GT/PL matches 32/32. The prior trans default-PCR PL residual is repaired (388,0,390 to 387,0,390). One long-repeat context remains rejected by Rust despite original calls; original-only records and rejection are explicit and excluded from admitted-match denominators.

Two default PL residuals remain at the right-boundary repeat fixture. Four full-command ablations show k=15 alone reproduces Rust's 387,0,390 instead of default 387,0,387; EXACT-only or JAVA-SW-only does not, while PCR-NONE-only changes to 388,0,388. This is a measured k-setting-sensitive residual, not proof of an internal path cause and not a reason to alter PairHMM. Short indels, general default assembly, confidence/annotations, phasing and gVCF remain unsupported here. Full per-field results are retained, rather than equating component success with command equality.

All 90 default tests, 22 example tests, formatting, strict Clippy and release build pass. Twelve caller guards across non-NONE models preserve indel/paired/partial-coverage/late-corruption refusals and input bytes; six invalid diagnostic cases suppress output. The prior fourteen-command baseline reruns with identical before/after field comparisons when PCR is not selected; its historical report is retained. All fixtures are synthetic nonpathogen data; no runtime dependency or upstream implementation is added. Pinned Apache-2.0 source hashes/notices and unchanged PairHMM hash are recorded.

See PCR-ERROR-MODEL.md, pcr-error-{source,results,verification}.json, pcr-caller-e2e-results.json, pcr-boundary-ablation-results.json and pcr-guard-results.json. Publish against unchanged private main 0462075 using the exact tested tree and expected-head fast-forward without force.

---

# Milestone 86 — Actual full HaplotypeCaller baseline and likelihood repair — 2026-11-19

Established reproducible full GATK 4.7.0.0 HaplotypeCaller command comparisons, not substituted component probes, from identical hashed synthetic BAM/FASTA/FAI/dictionary inputs. Six cis/trans/contig-boundary/cross-BGZF profiles run both default and labeled controlled configurations. Twelve primary commands plus two repeated cis commands and four one-setting ablations are recorded. Per-site/per-field reports retain before/after values, missing fields, commands, inputs, engine evidence, runtime and canonical record hashes.

Fixed a real shared-region pipeline gap through explicit `--caller-fixed-likelihoods`: Q45 symmetric flooring and ordinary .02 error qualification now precede allele marginalization. Any qualification-discarded read rejects the strict caller rather than being silently dropped. Raw behavior and prior rejection contracts remain unchanged without the flag. Cis PL changes from 835,0,835 to 390,0,390, matching both full original configurations. Controlled GT/PL matches 12/12 tested per-site comparisons; default GT matches 12/12 and PL 10/12. Twenty-two of twenty-four PL differences are resolved, counting two BGZF layouts/configuration repetitions rather than unique variants.

The remaining default trans site has original PL 387,0,390 versus Rust 388,0,390. A full-command one-setting ablation shows PCR-NONE alone reproduces the Rust value for this fixture; changing only EXACT PairHMM, k15 or JAVA Smith-Waterman does not. Rust lacks the default CONSERVATIVE PCR model. QUAL, INFO and AD/DP/GQ remain absent, FORMAT and headers differ, and textual FILTER dots do not establish filtering equivalence. HAPLOTYPECALLER-E2E.md enumerates unbalanced input traversal, read preprocessing, assembly, likelihood, emission and annotation steps. No complete HaplotypeCaller equivalence is claimed, and short indels remain rejected.

All 89 default tests, 22 example tests, formatting, strict Clippy and release build pass. The prior 54-matrix/eight-BAM multi-SNP suite, default refusal checks, and likelihood postprocessing's 557 original matrix profiles/18 compositions pass. Three explicit-mode input/late-corruption guards suppress stdout and preserve inputs; a unit test verifies refusal to discard poorly modeled evidence. All new fixtures are synthetic nonpathogen data; no runtime dependency or copied upstream implementation. Pinned Apache-2.0 defaults/source hashes and existing notices are retained.

See haplotypecaller-e2e-{results,verification,source}.json and haplotypecaller-ablation-results.json. Publish only against unchanged private main afb4fb0, using the exact tested tree and expected-head fast-forward without force.

---

# Milestone 85 — Opt-in multiple SNPs per active region — 2026-11-19

Added `--multi-snps` to the restricted small-contig BAM composition. Complete regional haplotype/read PairHMM rows are computed once, then original-defined per-site reference/alternate membership max-marginalizes those rows into diploid GL/PL and unphased GT. A haplotype carrying another SNP remains reference at the current site when it has no current event. This is not independent pileup guessing or a phase assignment. Default one-site mode remains unchanged.

Original GATK 4.7.0.0 EventMap, event merging and createAlleleMapper are invoked directly by the new oracle, followed by original marginalization and genotype methods. Fifty-four explicit matrix profiles verify cis/trans/four-haplotype, adjacent/separated SNPs and reversed haplotype order: maps, marginalized likelihoods, PL and GT match exactly; GL tolerance is 1e-9. Eight synthetic BAM profiles emit twenty component-matched SNP records across single/multiple active cores, with ordinary/cross-record BGZF and reversed evidence order; original VariantsToTable reads each result. Eight default-mode refusals preserve the previous constraint. Six BAM failure cases and three late-invalid component cases suppress partial output.

New core endpoint/sorting tests cover multiple records, reversed region/result order, duplicate positions, cross-core padding and incomplete manifests. All 88 default tests, 22 example tests, formatting, strict Clippy and release build pass. The milestone 84 eight-profile default regression also passes, including original activity/region/field comparison and previous failure cases. See REGIONAL-SNPS.md and regional-snps-{results,verification,source}.json.

The explicit mode requires every attached read to cover every regional candidate SNP; unsupported partial-site evidence rejects. At most 16 biallelic SNP sites per active core are supported; multi-allelic, indel, overlapping/ambiguous events and duplicate haplotypes reject. Full original site-specific evidence selection, general finalization/postprocessing, phasing, annotations, emission/confidence and HaplotypeCaller end-to-end equivalence remain absent. Existing high-quality unpaired single-M, full-scan and complete admitted-mismatch/core ownership guards remain. No general caller or complete upstream command is claimed.

All new inputs are synthetic; no new runtime dependency or copied upstream implementation. Pinned Apache-2.0 source hashes and existing HTSJDK MIT attribution/notices are retained. Publish against unchanged private main d1dd0c5 with the exact tested tree and expected-head fast-forward, preserving ancestry without force.

---

# Milestone 84 — Restricted multi-region BAM-to-VCF composition — 2026-11-19

Connected whole-small-contig BAM/FASTA evidence to SNP activity posterior, smoothing, forced active regions, padded clipping/attachment, local DAG assembly, exact-log PairHMM and diploid genotype/VCF composition in `bam_multi_region`. Each active core must own exactly one isolated SNP; all admitted-read nonreference positions must match exactly one emitted record. Duplicate, padding-owned, missing, inactive/unassembled, multi-allelic or within-region multi-site evidence rejects before stdout. Results are sorted with a common header; all-reference input is explicitly unsupported.

Eight synthetic profiles cover two/three sites, overlapping padded spans, contig-end padding and 31-byte cross-record BGZF. All 8,000 raw activity probabilities match original components (observed max absolute error zero), smoothing is within 1e-11, geometry is exact, and all 18 SNP coordinate/allele/GT/PL records match independently composed GATK 4.7.0.0 methods. Original VariantsToTable reads all merged files. Sixteen invalid-sidecar independence checks establish the new example's explicit full-scan policy, not indexed equivalence. Nine rejected-domain/late-corruption cases suppress output, including a weak inactive mismatch reaching the final coverage guard. Library tests cover adjacent core endpoints, output ordering, missing/duplicate/swapped ownership and contig disagreement.

All 86 default tests, 22 example tests, formatting, strict Clippy and release build pass. Existing six BAM bridge original-component flows and eighteen input-preservation/empty-output failures also pass. See BAM-MULTI-REGION.md and bam-multi-region-{results,verification,source}.json.

The manifest is a conservative admitted-evidence audit, not a sensitivity guarantee or production noise model. Scope remains one small contig, unpaired high-quality single-M evidence and one SNP per active core; full caller finalization, within-region multi-site genotyping, paired/indel/noisy-data calling, gVCF and full HaplotypeCaller remain unimplemented here. Existing native BAI/CSI paths are unchanged; this new example is full-scan only. All new data are synthetic; no runtime dependency or upstream implementation is added, and existing Apache-2.0/MIT provenance and notices are retained.

Publish against unchanged private main c798561 with an exact tested tree and expected-head fast-forward, preserving remote ancestry without force.

---

# Milestone 83 — Partial-region paired VCF — 2026-11-19

Added separate `--paired-partial` for complete single-M pairs that both intersect the explicit interval and remain overlapping after clipping. The admitted adapter-free domain uses either both TLEN zero or consistent forward-left/reverse-right outer-span TLEN. Original primary metadata verifies mate identity before clipping; retained reads are clipped, sorted using the pinned mapped-coordinate comparator and then overlap-adjusted/capped. Per-mate clipped lengths remain distinct. Outside/filtered/orphan/disjoint/too-short mates and adapter-dependent metadata reject. Default and prior explicit modes remain unchanged.

Eight synthetic prepared-quality/component-VCF profiles match original methods, including clipped-position ties with actual order changes, conflicts, contained/overhanging mates, zero/consistent TLEN and cross-block BAM. Sixteen BAI/CSI comparisons match full scan. Seven domain/late-corruption plus four index failures suppress output; valid BAI and CSI also preserve outside-mate rejection after successful audit. Existing six exact-span paired profiles/twelve index checks and eight unpaired indel profiles/sixteen index checks pass. All 84 default unit tests, 22 example tests, formatting, strict Clippy and release build pass. A new regression verifies refreshed BAM layout caches after clipping; cached reference/read lengths now track changed CIGAR/bases correctly. See BAM-PARTIAL-PAIRED-VCF.md and verification.

Pinned finalizeRegion source establishes clip-before-sort-before-overlap ordering and original singleton handling. This composition deliberately uses explicit intervals and RG identity isolation, rejects incomplete selected pairs and does not implement full finalization, general adapter clipping or complete HaplotypeCaller. All new inputs are synthetic, no runtime dependency added, and Apache-2.0 source hashes/notices are retained.

Publish only against unchanged private main 542bee4, preserving ancestry and exact tested tree via expected-head fast-forward without force.

---

# Milestone 82 — Opt-in exact-span paired VCF — 2026-11-19

Connected strict per-RG/QNAME identity, original-verified overlap quality adjustment and the existing experimental BAM-to-VCF path under `--paired-overlap`. Both selected mates must be complete, single-M, same-contig and exactly span the explicit region. Global primary identity checks precede selected-pair completeness; orphan/filtered/outside/partial mates reject. Equal bases cap at Q20, conflicts become Q0, followed by existing quality capping and per-read EXACT likelihoods. Default nonpaired behavior is unchanged; partial modes cannot combine. A paired-evidence developer option exposes prepared arrays for independent comparison.

Six synthetic profiles exactly match original prepared quality output and independently composed original VCF component fields, including conflicts, concordant evidence, RG collisions, reversed order and cross-record BGZF. Twelve BAI/CSI comparisons match full scan. Twelve pairing/selection/late-corruption failures and four index failures emit no partial VCF; structural failures also suppress evidence output. Existing six nonpaired BAM bridge flows/eighteen failures and eight internal-indel flows/sixteen index comparisons/nine failures pass. All 83 default tests, 21 bridge example tests, formatting, strict Clippy and release build pass. Four mode/default-pair rejection checks pass; six saved original-validated VCFs reproduce after final RG payload budget accounting. See BAM-PAIRED-VCF.md and bam-paired-vcf-verification.json.

This explicit fixed-policy experiment does not implement general paired HaplotypeCaller, fragment-level same-haplotype likelihood grouping, paired clipping, activity discovery or quality-based assembly segmentation. Sparse VCF/no fabricated confidence limitations remain. New inputs are synthetic, no runtime dependency added; pinned Apache-2.0 fragment/capping provenance and notices retained. No complete upstream command is counted.

Publish only against unchanged private main c4d9a62, preserving ancestry and exact tested tree with expected-head fast-forward without force.

---

# Milestone 81 — Strict BAM fragment diagnostic — 2026-11-19

Added an independent one-contig/single-M BAM diagnostic with explicit mapped-primary selection, RG/QNAME partitioning, unique mate roles and reciprocal coordinate/strand guards. Same-key ambiguity rejects, duplicate-marked/non-primary/QC-failed reads are excluded, and full-file validation precedes interval classification. P identifies visible overlapping pairs; S does not imply a proven orphan. Native BAI/CSI retrieval is audited against full-scan original records before pairing. QNAME is now retained by the shared decoder and included in decoded-record equality. No default caller integration or pairing activation.

Twenty per-RG original FragmentCollection profiles and forty BAI/CSI scan comparisons pass, including interval edges and same-name RG collisions. A raw-original counterexample confirms that unpartitioned GATK can pair cross-RG names; Rust partitioning/identity checks are intentional stricter policy, not claimed upstream behavior. Thirteen ambiguity/header/metadata/order/late-corruption/stale-index failures pass. Additional guards verify non-single-M, out-of-reference and unmapped-core rejection, exactly 4,096 keys with a late existing mate, and 4,097-key refusal without stdout. Existing BAM counting and twelve indexed VCF/fourteen failure regressions pass, along with 83 default unit tests, formatting, strict Clippy and release build. See BAM-FRAGMENTS.md and bam-fragments-verification.json.

All new inputs are synthetic; no runtime dependency added. Pinned Apache-2.0 FragmentCollection provenance and existing notices retained. Multi-contig, general CIGARs, TLEN/proper-pair/sample relationship validation, complete mate resolution and paired calling remain missing. Scope and policy differences are explicit.

Publish only against unchanged private main 4b21991, preserving ancestry and exact tested tree with expected-head fast-forward; never force.

---

# Milestone 80 — Explicit mate overlap quality component — 2026-11-19

Added an independent single-M known-pair `fragment_quality::adjust_overlap` library and TSV developer probe. Equal overlap bases are capped at a supplied SNV half-quality (default20); conflicts optionally become Q0; an optional indel half-quality caps explicit insertion/deletion qualities throughout overlap. Results preserve argument order without modifying inputs. Mate identity is a caller precondition; this does not discover BAM pairs, validate reciprocal mate metadata, or enable paired evidence in the existing caller.

All six quality arrays exactly match original GATK 4.7.0.0 FragmentUtils on 930 synthetic profiles; the oracle checks both strand orientations and another 930 swapped-input cases verify result order. Same/conflicting/N bases, disjoint and single-base overlap, containment, unequal lengths/qualities, different contigs, cap policies and high coordinates are covered. Thirteen late-invalid cases emit no stdout. The existing 26 indel-clipping profiles, eight original-component VCF flows, sixteen BAI/CSI comparisons and nine input/index failures pass, including continued pairing rejection. All 83 default unit tests, formatting, strict Clippy and release build pass. See FRAGMENT-QUALITY.md and fragment-quality-verification.json.

Original FragmentUtils documents unresolved overlap alignment with indels; this implementation rejects non-single-M CIGARs. Missing indel-tag defaults, actual pair discovery, flags/read groups/reciprocal coordinates, clipping and downstream fragment evidence grouping remain unimplemented. No complete upstream command or full caller equivalence is claimed. All new data are synthetic, no runtime dependency added; pinned Apache-2.0 source hash and attribution retained.

Publish only against unchanged private main 9c6ae5d, retaining ancestry and exact tested tree via expected-head fast-forward without force.

---

# Milestone 79 — Retained internal-indel partial reads — 2026-11-19

Added `--partial-indel`, extending the experimental bridge to M-I-M/M-D-M reads with one <=32-base gap strictly inside retained aligned flanks. The clipping helper updates reference start, H/M/gap/M/H CIGAR and all quality slices; the bridge retains consistent in-memory fields. Boundary cuts removing/touching a flank, partial complex gaps and pairing reject. Old single-M/default modes retain their scopes. No complete upstream command is added.

Twenty-six original clipping/CIGAR/coordinate/quality/EXACT PairHMM profiles pass, including one-base retained flanks and both orientations in the oracle. Eight original-component VCF flows derive insertion/deletion candidates from partial alternate evidence; sixteen BAI/CSI/full-scan comparisons pass. Five rejected-domain and four empty/corrupt-index cases preserve inputs and emit no stdout. Existing 13 partial-read VCF/26 index comparisons and 12 indexed VCF/14 failure cases pass, with 83 default unit tests, 21 bridge example tests, formatting, strict Clippy and release build. After keeping internal clipped CIGAR consistent, all 21 saved original-validated partial/indel VCF outputs reproduce exactly. See BAM-INDEL-VCF.md and bam-indel-vcf-verification.json.

Only synthetic inputs introduced, no new dependency or copied upstream implementation. Pinned Apache-2.0 clipping source hashes reverified and notices retained. This is bounded original-component conformance, not complete HaplotypeCaller output equivalence; explicit interval, unpaired/high-quality, raw likelihood, sparse VCF and graph limitations remain. General indel-boundary clipping is deliberately unsupported rather than approximated.

Publication targets unchanged private main e622057 with preserved ancestry, exact tested tree and expected-head fast-forward, never force.

---

# Milestone 78 — Bounded partial-read BAM-to-VCF — 2026-11-19

Added opt-in `--partial-aligned` for single-M unpaired reads overlapping the explicit interval. The reusable helper hard-clips overhang, updates coordinates/CIGAR and slices all quality arrays; the bridge uses retained bases/qualities without padding. Original exact-span short-indel support remains. Partial indels, pairing, low-quality/ambiguous original bases, custom BI/BD and retained reads no longer than k are rejected. Default exact-span behavior is unchanged. Indexed audit still compares original records before clipping.

Twenty-eight profiles match original ReadClipper coordinates/CIGAR/qualities and capped EXACT PairHMM (both strands checked by oracle). Thirteen synthetic BAM/VCF flows match independently composed original graph/events/likelihood/genotype fields and HTSJDK decoding; one derives the alternate candidate from a partial read. Twenty-six BAI/CSI comparisons match full scan. Five rejected-domain cases preserve inputs and emit no stdout. Existing six BAM bridge flows/eighteen failures, twelve indexed flows/fourteen failures and 628 soft-clipping regression profiles pass. Repeated-run cleanup was fixed in the owned synthetic-index fixture after leftover sidecars exposed a test-harness failure. All 82 default unit tests, 21 bridge example tests, formatting, strict Clippy and release build pass. See BAM-PARTIAL-VCF.md and bam-partial-vcf-verification.json.

This is bounded original-component conformance, not full HaplotypeCaller equivalence. Explicit interval replaces automatic padded-region discovery; input order is retained rather than implementing AssemblyRegion.trim sorting, and quality checks are stricter before clipping. Prior graph/annotation/confidence/single-site limitations remain. No complete upstream command is added. Pinned Apache-2.0 clipping/region source hashes and existing notices retained; no new runtime dependency or dataset. Existing clipping regression includes ignored nonpathogenic human HG18 data with unresolved independent data license; not redistributed.

Private remote main checked at 1185977; publish only with unchanged expected head, preserved ancestry and exact tested tree, never force.

---

# Milestone 77 — Audited BAI/CSI experimental VCF — 2026-11-19

Added optional native BAI/CSI interval retrieval to the BAM/FASTA experimental VCF bridge, with mandatory full-scan decoded-evidence comparison. Index mismatch and late corruption prevent all stdout. This validates index query completeness for the requested interval; it does not accelerate I/O or relax exact-span/unpaired/single-site restrictions. No new upstream command or full HaplotypeCaller compatibility is claimed.

Twelve synthetic indexed flows match full-scan VCF, original indexed counts and original VCF reading; two duplicate/overlapping-chunk cases and fourteen failures pass. Existing BAM/FASTA original-component suite, BAI/CSI regressions, 81 default unit tests and 21 example tests pass. Formatting, strict Clippy and release build pass. See BAM-INDEXED-VCF.md and bam-indexed-vcf-verification.json. Existing CSI regression includes a nonpathogenic human HG18 upstream fixture, excluded from redistribution; independent data license remains unresolved. No new runtime dependency; existing notices retained.

Private remote main checked at 623ca1a. Publication must preserve ancestry and exact tested tree via expected-head fast-forward without force.

---

# Milestone 76 — Bounded BAM/FASTA to experimental VCF — 2026-11-19

Connected native BAM/BGZF and audited FASTA/FAI/dictionary readers directly to the experimental candidate/likelihood/genotype/VCF path. A developer example takes an explicit <=512-base region and k, derives the single sample and reference length from validated headers, selects exact-span unpaired reads, applies original-style missing-BI/BD Q45 defaults and MAPQ quality capping, and buffers VCF until the entire scan/computation succeeds. The shared BAM decoder now exposes BI/BD presence so custom qualities are explicitly rejected rather than silently replaced.

Six synthetic actual BAM/FASTA flows match original input decoding/capping, independently composed original graph/events/EXACT PairHMM/genotype fields and HTSJDK VCF decoding. SNP/insertion/deletion cover normal and cross-record BGZF block layouts, CRLF FASTA, reverse flags, MAPQ20/60 and excluded reads. Actual GATK VariantsToTable confirms three normal outputs. Six sidecar checks confirm deliberate full-scan independence. Eighteen failure cases require empty stdout, unchanged input bytes and no new temporary files, with guard-specific reasons checked. Existing 27 BAM-count differential profiles, 28 BAM safety cases and 12 experimental VCF flows pass, as do 81 default unit tests, six bridge-example reader tests, formatting, strict Clippy and release build. See bam-experimental-vcf-results.json and bam-experimental-vcf-verification.json.

This first bridge is a bounded full scan, not indexed traversal; BAI/CSI support in existing commands is unchanged. Only exact-span primary unpaired ACGT reads with MAPQ>=20 (excluding255), BQ18..93 and no clipping/BI/BD are admitted. Selected unsupported overlap/pairing/quality cases fail explicitly. PCR adjustment, low-quality assembly segmentation, activity-region discovery, general clipping/attachment, typical paired-end workflows, complex sites, calibrated confidence and formal caller emission remain missing. Raw likelihoods/fixed pruning0 are explicit. No new upstream command is counted and no complete HaplotypeCaller equivalence is claimed. See BAM-EXPERIMENTAL-VCF.md for reproduction and missing fields.

Only independently generated synthetic inputs used; no runtime dependency added. Reverified pinned Apache-2.0 default-quality/capping provenance and existing GATK/HTSJDK notices retained. Private main checked at 433fb0a; publication preserves ancestry and exact tree identity through an expected-head fast-forward update without force.

---

# Milestone 75 — Experimental end-to-end single-site VCF artifact — 2026-11-19

Added an explicitly experimental prepared-reference/assembly/read -> candidate -> likelihood -> bounded diploid assignment -> one-record VCF path. It emits verified CHROM/POS/REF/ALT/GT/PL, a supplied contig length/sample, and clear experimental metadata. ID/QUAL/FILTER/INFO are missing/unapplied; no PASS, GQ, DP, AD, annotations or confidence values are invented. Candidate records can carry 0/0 or ./., distinct from original caller emission policy. No new upstream command is registered.

Twelve synthetic flows cover SNP/insertion/deletion with reference, alternate, balanced and no retained evidence. Fields match independent original GATK graph/EventMap/EXACT PairHMM/postprocessing/genotype components; original HTSJDK decodes every VCF and checks annotation absence. Actual GATK VariantsToTable reads three sample types and exactly confirms site fields, genotype alleles and PL. Three paired input/VCF fixtures are committed and reproduce byte-for-byte. Ten failed-input cases emit no partial header/record. The 910-profile genotyping plus 21 composed flows and 2,208-profile candidate-event regressions pass, as do all 81 unit tests, formatting, strict Clippy and release build. See experimental-vcf-results.json and experimental-vcf-verification.json.

Comparison is original component/field conformance and format interoperability, not complete HaplotypeCaller output equality. Input is already-usable sequence segments and explicitly prepared scoring reads, not an automatic BAM/CRAM pipeline. Full qualification/assembly, complex or multiple sites/ALT, priors, calibrated confidence, annotations, formal caller emission, gVCF and indexes remain missing. The example buffers stdout only and has no file overwrite/atomic-publication feature. See EXPERIMENTAL-VCF.md and tests/fixtures/experimental-vcf.

Only independently generated synthetic strings used; no runtime dependency added. Pinned HTSJDK MIT encoder/reader provenance and the 2013 Broad Institute reader notice are retained alongside prior GATK/HTSJDK notices. Private main checked at 85db2f4; publication preserves its ancestry and exact local tree with an expected-head fast-forward update without force. Existing BAI/CSI and graph ranking scope remain unchanged.

---

# Milestone 74 — Single-site diploid likelihoods, PL and assignment — 2026-11-19

Connected the restricted candidate-event and haplotype/read likelihood foundations for one isolated biallelic site. Maximum haplotype-to-allele marginalization, original quantized heterozygous GL summation, HTSJDK PL rounding/saturation and explicit USE_PLS_TO_ASSIGN behavior are independently verified. The assignment contract uses a fresh unannotated original no-call genotype and retains the original low-confidence reference no-call gate; it does not add population priors or claim complete caller assignment.

910 synthetic matrix profiles match marginalized likelihoods, PLs and GT exactly; maximum GL absolute error is 1.43e-14. Half-integer PL boundaries, tied/near-tied GL, saturation, zero evidence and one-sided zero probability are covered. Fifteen original graph/event/EXACT PairHMM/genotype compositions cover SNP, insertion and deletion evidence; six additional original fixed-postprocessing flows include all evidence filtered away. Ten invalid matrix batches and two invalid site profiles preserve stdout; targeted unit tests assert the multiple-site/multiple-ALT rejection reason. Prior 2,208 event profiles and 557 likelihood-postprocessing profiles pass, with all 80 unit tests, formatting, strict Clippy and release build. See diploid-genotyping-results.json and diploid-genotyping-verification.json.

The library returns candidate event identity, allele labels, marginalized likelihoods, three GL/PL values and a bounded diploid assignment. Multiple sites/alternate alleles, complex/overlapping events, general read overlap qualification, priors/posteriors, GQ/QUAL, annotations, formal VCF/gVCF output and full HaplotypeCaller remain missing. No new upstream command is counted; graph ranking limitations and BAI/CSI scope remain unchanged. See DIPLOID-GENOTYPING.md.

Only deterministic synthetic inputs used; no runtime dependency added. Pinned GATK Apache-2.0 and HTSJDK MIT provenance and original notices retained. Private main checked at 4506f59; publication preserves remote ancestry and exact local tree through an expected-head fast-forward update without force.

---

# Milestone 73 — Anchored candidate events and coordinates — 2026-11-19

Connected verified haplotype CIGARs to candidate-event extraction with one-based inclusive coordinates and REF/ALT. Separate SNPs (maxMnpDistance=0), including adjacent substitutions, and one pure anchored short indel are supported. Assembly candidate identities/order and per-candidate event lists are retained; any unsupported candidate fails the whole result. This representation contains no genotype, quality or confidence and is not a complete call or VCF output.

2,208 synthetic profiles were compared with original CigarUtils/EventMap. All 1,159 accepted profiles match exactly and contain 1,280 events; applying their events reconstructs each candidate. The 687 explicitly rejected boundary profiles correspond to original empty event lists, while 362 compound/mixed profiles remain unsupported. Eight explicit endpoint/local-slice cases confirm the boundary policy. Eighteen original graph-to-event compositions cover 27 candidates and nine events. Thirteen invalid-row batches, four resource cases and three assembly failures preserve stdout. The prior 2,808-pair alignment/1,473-profile caller CIGAR suite and 63-profile raw likelihood suite pass, as do all 76 unit tests, formatting, strict Clippy and release build. See candidate-events-results.json and candidate-events-verification.json.

Leading indels and terminal insertions are rejected rather than silently omitted as in original EventMap, including repeat shifts to a reference-slice boundary. This is an explicit stricter boundary contract, not universal compatibility. General complex events, nonzero MNP distance, cross-haplotype allele merging/marginalization, genotyping and full HaplotypeCaller remain missing. No upstream command status changes; existing BAI/CSI and assembly ranking limitations remain.

Only deterministic synthetic strings used; no runtime dependency added. Apache-2.0 source hashes and original license/notices retained. Private main checked at 36871e6; publication preserves remote ancestry and exact local tree via expected-head fast-forward update without force. See CANDIDATE-EVENTS.md.

---

# Milestone 72 — Bounded candidate-to-reference alignment — 2026-11-19

Added fixed-score Java-style affine SOFTCLIP/INDEL alignment and a restricted padded caller CIGAR builder. Substitutions and one pure indel <=32 bases support original-style endpoint/tie rules and left alignment. The graph candidate wrapper preflights aggregate work, preserves order and fails the complete batch for unsupported candidates. Compound/mixed events, partial reference coverage and assembler fallback remain explicitly unsupported.

2,808 raw pairs match the original Java engine exactly. Of 1,473 caller profiles, 1,111 accepted outputs match original CigarUtils exactly and 362 short exhaustive compound/mixed cases are explicitly rejected. All controlled identical/SNP/single-indel cases pass, including endpoints and repeats. Eighteen original graph-to-CIGAR compositions cover 27 candidate paths. Nine invalid alignment batches and three integrated invalid profiles preserve stdout. Existing 425 graph profiles (including the two known near-tie ranking differences), 63 raw likelihood profiles and 557 postprocessing profiles pass; all 74 unit tests, formatting, strict Clippy and release build pass. Evidence and source hashes are in haplotype-alignment-differential-results.json and haplotype-alignment-verification.json.

Only deterministic synthetic strings used; no runtime dependency added. Pinned Apache-2.0 provenance and original license/notices are retained. This delivers candidate CIGARs, not event extraction or complete HaplotypeCaller. General complex-event handling, reference-coordinate event maps, allele marginalization, genotyping and full calling remain missing. The inventory remains 11 partial upstream commands; developer modules are not additional completed commands. BAI/CSI behavior is unchanged.

Private main checked at ab4a540. Publication preserves remote ancestry and exact local tree using an expected-head fast-forward update without force. See HAPLOTYPE-ALIGNMENT.md for bounds, reproduction and remaining gaps.

---

# Milestone 71 — Likelihood flooring, fixed filtering and inventory reconciliation — 2026-11-19

Connected candidate matrices to original-style likelihood flooring and non-dynamic fixed-error filtering. Qualified read lengths are explicit, reference row selection uses candidate sequence, and retained/rejected original indices preserve identity. Single-allele/no-evidence/all-infinite boundaries are defined; inputs are not mutated and partial outputs are not published. This is not probability-sum normalization or genotype calling.

557 matrix profiles match original values and retained/deleted indices exactly in both transient-tag and untagged modes. Eighteen synthetic original graph -> EXACT PairHMM -> postprocessing compositions pass. Sixteen matrix and three integrated invalid cases preserve stdout. The 63-profile raw matrix regression, all 71 unit tests, formatting, strict Clippy and release build pass. See likelihood-postprocess-results.json and likelihood-postprocess-verification.json.

The tool inventory's four partial statuses were stale: actual dispatch and existing compatibility contracts confirm 11 partial commands, 297 unimplemented and none fully implemented in the 308-public-help catalog. Updated statuses and audit are in tool-inventory.json/tool-inventory-audit.json; TOOL-INVENTORY.md explains that diagnostic examples/libraries are not upstream commands and command-count ratios are not overall completion percentages. HaplotypeCaller remains unimplemented as a command.

Only synthetic data used; no runtime dependency added and Apache-2.0 provenance/notices retained. Dynamic filtering, general read attachment/preparation, reference alignment/events, marginalization and genotyping remain missing; existing assembly limits and near-tie ranking differences persist. Private main checked at e403988; publication preserves ancestry and tree identity via expected-head fast-forward update without force.

---

# Milestone 70 — Assembly candidate/read raw likelihood matrix — 2026-11-19

Connected bounded fixed-pruning graph candidates to the existing exact-log PairHMM core using explicit prepared-read bases and four quality arrays. Results keep candidate rows and original read columns, including duplicates; graph scores remain separate and are not priors. Every read, candidate length, pair and aggregate budget is checked before PairHMM work. No caller normalization/filtering or genotype calculation is silently substituted.

63 synthetic matrix profiles match original candidate sets and 5318 original EXACT PairHMM entries across 2731152 cells. Maximum log10 error is 1.78e-15; all 14 zero-probability entries match. The 4096-pair boundary and 128-read boundary pass. Sixteen malformed/resource cases preserve stdout and targeted guard reasons are checked. Existing 425-profile candidate regression passes with its two documented near-tie order differences; all 68 unit tests, formatting, strict Clippy and release build pass. Evidence/hashes are in candidate-likelihoods-results.json and candidate-likelihoods-verification.json.

No biological dataset or new runtime dependency used. Pinned Apache-2.0 source hashes and existing notices retained. Results are raw candidate/read likelihoods, not complete HaplotypeCaller output. Active-region read attachment, general preparation/PCR correction, reference alignment/events, normalization/filtering, marginalization and genotyping remain missing. See CANDIDATE-LIKELIHOODS.md.

Private main checked at 828b284. Publication preserves its ancestry and exact local tree using expected-head fast-forward update without force. Existing BAI/CSI behavior remains unchanged.

---

# Milestone 69 — Fixed-chain pruning and bounded candidate paths — 2026-11-19

Extended the unique-kmer DAG with fixed-threshold chain pruning and complete reference-endpoint path enumeration. A chain survives if it contains any reference edge or any edge meeting the threshold. Candidate scores follow original outgoing-support penalties, including dead-end denominators. Reference sequence retention is checked. More than 256 candidates fails explicitly; this is not original top-K truncation.

425 synthetic profiles match pruned graphs and 1829 candidate sequences, including 266 multi-candidate profiles. Maximum per-sequence score error is 8.89e-16. Two profiles have near-tie ordering differences due to floating-point log10 behavior; these remain documented, not presented as exact ranking parity. Nine invalid/resource cases preserve stdout. Original oracle confirms >=257 paths for the rejection fixture. The 250-profile threading regression, all 66 unit tests, formatting, strict Clippy and release build pass. See assembly-paths-results.json and assembly-paths-verification.json.

Only one anonymous sample, fixed pruning and the existing bounded unique-kmer acyclic input domain are supported. Adaptive pruning, region read attachment, repeat/cycle/complex-indel recovery, alignment, large-scale top-K extraction and genotyping remain missing. Outputs are unaligned graph candidate sequences, not variants or complete HaplotypeCaller results. Only synthetic data used, no dependency added, Apache-2.0 provenance/notices retained.

Private main checked at 3cfb61f. Publication preserves remote ancestry and local tree identity with an expected-head fast-forward update, never force. Existing BAI/CSI and activity-region behavior are unchanged. See ASSEMBLY-PATHS.md for precise limits and the ranking difference.

---

# Milestone 68 — Unique-kmer threading and reference recovery — 2026-11-19

Added an independent unpruned assembly graph foundation for reference-first, one-sample, unit-count sequence input. Total edge support reproduces the original backward-counting step and encounter-order behavior, and reference bases are recovered by traversing reference edges. The bounded domain rejects repeated kmers, internal reference-source reuse and cycles; no complex indel reconstruction or repeat resolution is claimed.

250 synthetic graph profiles match original GATK vertices, edge multiplicities/reference flags and recovered reference exactly (32324 vertices, 32443 edges). Fifteen invalid/resource cases preserve stdout. All 64 unit tests, formatting, strict Clippy and release build pass; the existing SNP posterior-to-region workflow and its evidence/BAM fixtures are rerun. See threading-results.json and threading-verification.json; this is targeted regression, not a complete assembly audit.

Input reads must already be usable sequence segments. Activity-region read/reference attachment, quality segmentation, pruning, dangling recovery, haplotype enumeration/scoring and full calling remain absent. Outputs are graphs, not variants. Only independently generated synthetic data were used; no dependency added and Apache-2.0 source provenance/notices retained.

Private main checked at 91e8249. Publication preserves ancestry and exact tree identity through an expected-head fast-forward update without force. Existing BAI/CSI and activity-region support are unchanged. See READ-THREADING.md for concrete limits and reproduction.

---

# Milestone 67 — Single-sample SNP activity posterior and regions — 2026-11-19

Connected bounded SNP evidence through integer PL conversion, default beta-binomial population prior and original reference-maximum gates to activity posterior; a developer pipeline continues through ordinary smoothing and forced region geometry. Discovery uses max(2, requested ploidy). An independently authored relative-prior recurrence avoids a new gamma dependency; finite differential tests establish numerical tolerance, not bit identity or universal compatibility.

14897 numerical profiles match original PLs and zero gates; maximum posterior error is 4.67e-15. Nine composed synthetic profiles, including both BAM/FASTA block layouts, match original region coordinates and flags exactly. Twenty posterior/pipeline invalid-resource cases preserve stdout. Prior SNP evidence, ordinary smoothing and forced-region suites pass, together with 62 unit tests, formatting, strict Clippy and release build. Results and frozen verification are in activity-posterior-results.json and activity-posterior-verification.json; no full-command audit is claimed.

Scope: single sample, default SNP prior, unit alternate weighting, no indel/soft-clip adjacency, effective ploidy 2..8, batch ordinary states and forced completion. General caller filters, read-derived HQ metadata, multi-sample/non-default priors, streaming, assembly and genotyping remain missing. Outputs are activity-region evidence, not variant calls. No external genomic data or runtime dependency added; Apache-2.0/MIT provenance and notices retained.

Private main checked at 238db06. Publication preserves its history, checks exact tree identity and uses an expected-head fast-forward update without force. Existing BAI/CSI behavior is unchanged. See ACTIVITY-POSTERIOR.md for the concrete interface and limitations.

---

# Milestone 66 — BAM/reference SNP likelihood evidence — 2026-11-19

Added bounded preassembly reference-vs-any SNP likelihood evidence and a reproducible synthetic BAM + FASTA -> native Pileup -> likelihood path. The independent original-JAR adapter reads the same BAM/reference and calls original ReferenceConfidenceModel. Outputs are genotype log10 likelihoods and accepted depths, not activity probabilities or variant calls. PL conversion, original genotyping priors/posterior and read-derived HQ metadata remain missing, so this stage is not connected directly to activity smoothing.

3813 numerical profiles plus 160 BAM-derived loci pass; maximum observed log10 difference is 4.55e-13 with 1e-9 tolerance. Both BGZF layouts produce byte-identical original/native Pileup output. Thirteen invalid/resource/no-partial-output cases pass. All 59 unit tests, formatting, strict Clippy, release build and the existing 27-case Pileup differential suite pass. See activity-evidence-results.json and activity-evidence-verification.json; this is targeted regression, not a full-command audit.

No dependency or external genomic dataset added. Source hashes and Apache-2.0 notices are retained. Private main was checked at 05ff7c2; publication must preserve its ancestry and exact local tree with expected-head fast-forward update, never force. Existing BAI/CSI support is unchanged. Scope and remaining caller steps are documented in ACTIVITY-EVIDENCE.md.

---

# Milestone 65 — HQ-soft-clip activity propagation — 2026-11-19 (Asia/Singapore)

Added numeric HIGH_QUALITY_SOFT_CLIPS state handling alongside ordinary activity states. Extents truncate toward zero, cap at the base propagation distance plus selected filter radius and clip to contig bounds. The pinned band-pass implementation repeats Gaussian kernels at the original locus for each derived state; Rust reproduces this exact behavior without re-centering, multiplication shortcuts or probability clamping. Results feed the existing forced-region geometry stage.

378 direct original-JAR profiles pass with exactly matching parsed numeric arrays in this corpus and exact radii/lengths/flags/core/padded regions. Outputs above one (up to 61 in these tests) are preserved. Ten invalid metadata/work/no-partial-output cases pass. Coverage includes fractional and zero extents, saturation by propagation/radius, contig edges, mixed states, zeros and seeded inputs. Inputs are supplied synthetic states, not activity/HQ evidence inferred from reads.

All 57 unit tests, formatting, strict Clippy and release build pass. Existing 369 ordinary-state and 939 forced-region profiles are rerun because accumulation is shared; frozen source and runner hashes are in activity-hq-verification.json. No full-command audit is claimed. Apache-2.0 provenance and notices are retained, no dependency or genomic dataset added. See ACTIVITY-HQ.md for exact numeric semantics and bounds.

Private remote was confirmed at 378576b before implementation. Publication preserves ancestry, verifies tree identity and uses expected-head fast-forward updates without force. Streaming readiness, incremental pops, BAM-derived activity/HQ metadata, region read/reference attachment, local assembly and genotyping remain missing. This stage does not expose HaplotypeCaller or claim end-to-end BAM-to-activity compatibility.

---

# Milestone 64 — Forced activity-region partitioning and padding — 2026-11-19 (Asia/Singapore)

Connected the ordinary-state activity smoother to bounded forced region completion. Excess smoothing tail is removed; strict threshold runs are split at transitions/maximum sizes, long active runs use the pinned local-minimum/tie rules, and padding is clipped to contig boundaries. Output is nonmutating batch region geometry, not a streaming profile or assembled/called variants.

939 synthetic original-JAR comparisons produce 9599 exactly matching regions, including core/padded coordinates and active flags. Cases cover binary transitions, local-minimum ties/plateaus, strict threshold equality, smoothed seeded profiles, long active/inactive runs, contig edges, 100000 states and tail trimming. Twenty invalid/resource/no-partial-output cases pass. Min-size constraints, short-run behavior and explicit signed-padding overflow refusal are documented in ACTIVITY-REGIONS.md.

All 56 unit tests, formatting, strict Clippy and release builds pass. Existing 369-profile smoothing and 628-read clipping-to-likelihood integration regressions are rerun; activity-regions-verification.json records source/runner hashes. Binary command source is unchanged and no full-command audit is claimed. No dependency added; Apache-2.0 provenance and original notices remain retained, and no new genomic data is used or redistributed.

Private remote was checked at 3f0cd4a before work. Publication preserves its ancestry, verifies tree identity and uses expected-head fast-forward updates without force. Streaming readiness, HQ-soft-clip propagation, raw activity inference, read/reference attachment, assembly and genotyping remain missing; no HaplotypeCaller command is exposed.

---

# Milestone 63 — Ordinary activity-probability smoothing — 2026-11-19 (Asia/Singapore)

Added a bounded batch Gaussian/adaptive smoothing library for contiguous Type.NONE activity probabilities. It reproduces original kernel normalization/radius selection, accumulation order, edge truncation without renormalization and unflushed right-tail behavior. Output includes kernel, numeric profile and strict per-position threshold flags; these are not assembly-region intervals. Inputs must already be activity probabilities: read-derived inference and HIGH_QUALITY_SOFT_CLIPS propagation are not implemented.

369 original-JAR/synthetic profiles pass with exact radius/length/flag agreement and maximum absolute numeric difference 6.617444900424222e-24. Twenty-two invalid/resource/no-partial-output cases pass. Coverage includes default and extreme kernels, adaptive/fixed windows, impulses/zeros, interval/contig edges, seeded profiles, neighboring floating thresholds, 100000 states and signed-32-bit coordinate boundaries. All inputs are synthetic; no biological calling claim is made.

All 53 unit tests, formatting, strict Clippy and release build pass. Existing 628-case clipping/capping/PairHMM integration is rerun and frozen source/runner hashes are in activity-verification.json. Binary command source is unchanged and no new full-command audit is claimed. No dependency added; pinned Apache-2.0 provenance and existing notices are retained. See ACTIVITY.md for API, bounds and right-tail semantics.

Private remote was confirmed at 3345062 before work. Publication preserves ancestry, checks local/remote tree identity and uses an expected-head fast-forward update without force. Activity inference, HQ-soft-clip propagation, final region readiness/splitting/extension, assembly and genotyping remain outstanding; no HaplotypeCaller command is exposed.

---

# Milestone 62 — Terminal soft-clipping foundation — 2026-11-19 (Asia/Singapore)

Added bounded mapped terminal soft-to-hard clipping with synchronized base/insertion/deletion quality slicing. The developer probe connects clipping to the existing quality-capping and exact-log PairHMM stages. It handles canonical terminal H/S and retained aligned-edge cores with internal I/D/N/=/X; ambiguous boundary structures, all-soft/empty/unmapped reads and full record/tag rewriting are explicitly unsupported. This adds no GATK command and does not expose HaplotypeCaller.

628 direct original-GATK comparisons pass, each evaluated with both strand flags. Alignment start, CIGAR, bases and clipped/capped quality arrays match exactly; maximum downstream log10 error is 3.552713678800501e-15. Twenty original reads and twenty synthetic soft-flank derivatives complement terminal combinations, seeded structures and length/CIGAR boundaries. Twenty-eight invalid-input/resource/no-partial-output cases pass. Original data remain ignored, with synthetic indel qualities and candidate haplotypes explicitly identified.

All 50 unit tests, formatting, strict Clippy and release builds pass. Existing 162333-case quality-capping and 17892-case PairHMM suites are rerun; read-clipping-verification.json records source/runner hashes. Existing binary command sources are unchanged and no full-command audit is claimed. Apache-2.0 source provenance is pinned in read-clipping-source.json; no dependency added. See READ-CLIPPING.md for exact API boundaries and remaining calling work.

Private remote main was verified at 2f9ea68 before implementation. Publication must preserve remote ancestry, compare the uploaded tree with the local commit and use an expected-head fast-forward update without force. Full record-aware clipping, PCR/DRAGstr, active regions, assembly, realignment and genotyping remain outstanding.

---

# Milestone 61 — Post-PCR quality capping — 2026-11-19 (Asia/Singapore)

Added a reusable quality-capping module feeding the existing exact-log PairHMM core. It reproduces original MAPQ-before-threshold ordering, minimum usable quality 6, signed-byte threshold boundaries and constant gap continuation. Input arrays are copied and preserved. This is the post-PCR capping stage only; clipping, PCR/DRAGstr models and missing-quality imputation are not implemented, and no HaplotypeCaller command is exposed.

162333 original-method/Rust comparisons pass, with all four quality arrays exactly equal and maximum downstream log10 error 7.105427357601002e-15. Coverage exhausts supported base qualities × MAPQ × cap switch and base qualities × thresholds, plus indel/continuation ranges, variable positional arrays and original BAM qualities/MAPQ with synthetic candidates. Eighteen safety/resource/no-partial-output cases pass. The test adapter invokes the original private method reflectively rather than recreating its logic.

All 48 unit tests, formatting, strict Clippy and release build pass. The existing 17892-case exact-log PairHMM differential is rerun; caller-quality-verification.json records frozen source and runner hashes. Binary command source is unchanged, and no full-command audit is claimed. Source/license references are retained in caller-quality-source.json; no dependency added or original genomic data redistributed. See CALLER-QUALITY.md for API, probe, strict missing-quality refusal and remaining calling steps.

Publication must preserve the private remote's existing ancestry and use an expected-head check without force. Local and remote trees are compared before updating the branch.

---

# Milestone 60 — Exact-log PairHMM likelihood foundation — 2026-11-19 (Asia/Singapore)

Added a reusable `gatk_rust::pairhmm` library and bounded stdin developer probe. The independently authored rolling-row algorithm computes raw read/haplotype log10 likelihoods against pinned GATK 4.7.0.0 `Log10PairHMM(true)` (EXACT reference). It preserves standard tristate emissions, free-leading-deletion initialization, final match/insertion summation, integer-quality transition cutoff behavior and zero-probability negative infinity. No GATK command is added; HaplotypeCaller remains unavailable.

17892 paired original-JAR/Rust calculations pass with absolute log10 tolerance 1e-10; maximum observed error is 1.4210854715202004e-14. Coverage includes all 16384 legal insertion/deletion quality combinations, all base and continuation qualities, variable per-base qualities, indels, long unfavorable sequences and maximum sequence/cell boundaries. Twenty original BAM reads with unchanged base qualities supply 100 synthetic candidate comparisons, not assembled truth haplotypes or validated variant calls. Seventeen error/resource/no-partial-output cases pass; original exception behavior and stricter supported alphabet are explicitly recorded.

All 46 unit tests (44 existing plus two new), formatting, strict Clippy and release builds pass. `pairhmm-verification.json` records the new differential and adjacent real BAI/CSI Pileup and native VCF TBI regressions with source/runner hashes. This is targeted validation, not a rerun of the historical full-command audit. Limits and reproducible invocation are in PAIRHMM.md. No runtime or Cargo dependency was added, and existing binary command source is unchanged.

GATK Apache-2.0 provenance/hashes are recorded in pairhmm-source.json; original license/notices remain intact. Rust and the Java test adapter are independently authored. Downloaded implementation references, original BAM and generated classes/data remain ignored. The private remote was verified at 1408fe3 before publication; update preserves remote ancestry with an expected-head check and no force.

Still outstanding: caller-specific read clipping and quality adjustment, PCR/DRAGstr models, active-region detection, assembly, realignment, likelihood normalization, allele marginalization, genotyping and reference-confidence output. The core matches the EXACT reference within measured floating tolerance; default AVX engine parity and complete HaplotypeCaller behavior are not claimed. Existing native BAM BAI/CSI and bounded VCF TBI support remain separate foundations.

---

# Milestone 59 — Native VCF/gVCF TBI indexing — 2026-11-19 (Asia/Singapore)

The eleventh partial command, `IndexFeatureFile`, builds native TBI for bounded sorted standard-BGZF `.vcf.gz`/`.g.vcf.gz`, optionally to a custom `.tbi`. This completes a separate native compressed-output -> index stage without runtime Java/Python. Contiguous contigs, nondecreasing positions, REF/END spans and duplicate records are handled; source and existing index are protected by same-directory staged publication and a final source-byte recheck. There is no concurrent-writer lock or combined data/index transaction.

14 paired index fixtures pass 804 independent HTSlib region queries and 56 original GATK indexed interval queries in total across original/native indexes, plus Rust count readback. Coverage includes real tetraploid VCF, synthetic gVCF, one-byte BGZF payload blocks, long records, exact 65536-byte boundaries, long END spans and the TBI coordinate boundary. 27 safety/resource/output cases pass with original exit codes fixed in the runner. Differences such as strict CRC rejection, Unicode-name refusal and empty-member restrictions are explicit in COMPATIBILITY.md. The format is interoperable, not binary-identical to original indexes.

44 unit tests, formatting, strict Clippy and release build pass. Eight affected regression runners are recorded with source/runner hashes in vcf-index-regression-results.json; the historical milestone-56 full audit does not apply to this new source. Limits include 64 MiB compressed/decoded source, one million records and TBI coordinates through 2^29. No CSI/Tribble writing, unrestricted whole-genome indexing, automatic paired publication, assembly, HaplotypeCaller or joint genotyping is claimed. Existing native BAM BAI/CSI support is unchanged.

No dependency added. Pinned Apache-2.0 GATK and file-specific MIT HTSJDK references are recorded in vcf-index-source.json with the additional 2014 Broad Institute notice retained. Rust code and synthetic fixtures are independently authored. Original datasets, external source and test runtimes remain ignored. Remote verification found private main at f0f2844 before publication; updates must preserve ancestry and use an expected-head check, without force.

---

# Milestone 58 — Native BGZF VCF/gVCF output — 2026-11-19 (Asia/Singapore)

SelectVariants, VariantFiltration and GatherVcfs now write standard BGZF for `.vcf.gz` / `.g.vcf.gz` outputs. An independently authored framer uses the existing pure-Rust flate2 DEFLATE/CRC APIs with 32 KiB input chunks, checked block sizes, deterministic headers and the standard EOF marker. No runtime Python/Java dependency or new Cargo dependency is introduced. Plain-output behavior remains covered; the existing 64 MiB uncompressed staging limit, alias/sidecar rejection and atomic replacement protection also apply to compressed output.

54 new scenarios pass: 18 original-output and independent indexing/readback cases, 33 compressed-output failure protections and three compressed-gather comparisons. Coverage includes empty headers, 5000 records, 100000-character IDs crossing blocks, original tetraploid data and synthetic gVCF reference blocks/likelihoods. HTSlib creates TBI/CSI without recompression and retrieves full contigs plus point queries; original GATK reads the data and creates TBI accepted by Rust. Decompressed Rust compressed output exactly matches its plain output. Original compressed byte identity is not claimed.

All 43 Rust unit tests, formatting, strict Clippy and release build pass. All 14 targeted affected-command regression scripts pass on the frozen source, with per-runner/source hashes verified in bgzf-output-verification.json. The milestone-56 complete 117-runner audit remains historical, not a full audit of this new code. Test data/generated genomic outputs and test-only tool installations remain ignored.

Output index creation must still be explicitly disabled. TBI/CSI creation is performed by external tools in these tests; native VCF index writing, VCF CSI input, combined data/index transactions, caller/assembly and joint genotyping remain outstanding. Gather retains stricter shard-boundary validation than GATK's compressed block-copy path, documented and tested separately. Existing VCF text/header/QUAL differences remain unchanged.

Original license/dependency notices are retained. BGZF format provenance is pinned in bgzf-output-source.json; only format facts were used and no specification text or external implementation was copied. Private remote verification found main at 540aacd with no concurrent changes. Publication preserves that ancestry using an expected-head check and no force push.

# Milestone 57 — Ordered VCF/gVCF shard gathering — 2026-11-19 (Asia/Singapore)

Added a tenth bounded command, GatherVcfs, for chromosome/interval-scattered same-sample VCF and gVCF shards. Plain and standard-BGZF input can be mixed, input indices are optional, and existing TBI sidecars are validated. Contig/sample order and metadata consistency are checked before bounded atomic plain-VCF publication. Modern and fully legacy Picard argument forms are supported with index creation explicitly disabled. Genotype and likelihood payloads remain unchanged.

50 new checks pass: 24 fixed-original comparisons/workflow cases, 20 output/CLI/resource protections, and 6 synthetic reference-confidence gathering cases. The original tetraploid fixture is split locally for real-data comparison; synthetic gVCFs cover chromosome ordering, NON_REF likelihood vectors, reference blocks and boundary errors. A gather -> hard-filter -> table workflow matches. All 41 Rust unit tests, strict Clippy, format and release build pass; all 10 targeted affected VCF regression scripts pass with source/runner hashes checked in gather-verification.json. The prior 117-runner full audit belongs to milestone 56; it is not claimed for this new source.

No sorting, allele merging, block-overlap validation or joint genotyping is performed. Internal disorder, metadata/schema differences, unsupported sidecars and oversized output are explicitly rejected. Ordinary gzip, input lists, compressed output, index generation and automatic reordering remain unsupported. Existing QUAL/header/INFO text-preservation differences remain; malformed-input codes and protective output side effects can differ from the original. Caller/assembly, CombineGVCFs, GenotypeGVCFs and preprocessing are still outstanding.

No dependency or third-party implementation was added. Pinned bundled Picard MIT source provenance and retained license are recorded in gather-source.json and NOTICE. Original inputs/generated genomic outputs remain ignored. The authorized private remote was verified at cadbb06 with no concurrent changes; updates use checked parent ancestry and never force push.

# Milestone 56 — Scalar variant hard filtering — 2026-11-18

Implemented a ninth bounded command: VariantFiltration for common site-level numeric thresholds, with repeated paired filter names/expressions. It retains all records and sorted sample payloads, unions existing FILTER tags and adds matching FILTER header descriptions. Supports plain and indexed standard-BGZF input, atomic plain VCF output, and the actual SelectVariants -> VariantFiltration -> VariantsToTable workflow. Full JEXL, genotype filtering, masks/clustering, indexing and variant calling remain unimplemented.

Shared output validation/publication now serves SelectVariants and VariantFiltration; same-path, symlink and Unix hard-link aliases plus existing index sidecars are rejected. Unsupported expression/schema/coercion cases fail explicitly, and late malformed input preserves existing output. Output is capped at 64 MiB. Independent GATK 4.7.0.0 tests cover original tetraploid data, synthetic BGZF, strict/inclusive thresholds, missing annotations, explicit dots, signed zero, integer-literal coercion and output boundaries.

30 differential/workflow cases and 36 safety checks pass. All 41 Rust unit tests and strict Clippy pass. All 117 standalone regression runners passed freshly on implementation e10e4dc. Source, runner and verification-input hashes were checked against the frozen checkout; evidence is in filtration-verification.json and full-regression-results.json. Formatting and release build also pass. Known differences are explicit: input QUAL remains unchanged instead of GATK rounding/sentinel rewriting; metadata/INFO text stays in input order; the existing VariantsToTable FILTER column sorts names where original hash iteration may differ. FILTER sets and other tested table values match.

No dependency or external implementation was added. Pinned source provenance is in variant-filtration-source.json; LICENSE, NOTICE and dependency notices remain retained. The private repository yukaiquan/gatk-rs is now established at remote snapshot d243cdd, corresponding to local d78aa4a; earlier authentication-pending notes below are historical. Further remote updates require a fresh concurrency check and a child commit of the remote history, without force-push.

# Milestone 55 — ID-list-driven variant selection — 2026-11-18

Added repeated -ids/--keep-ids and -xl-ids/--exclude-ids to SelectVariants. Literal IDs and bounded flat .list/.args files select or exclude semicolon-separated record-ID tokens, case-sensitively. Combined keep/exclude filtering preserves record order, samples, alleles and INFO; exclusion wins. ID filtering precedes genotype-based nonvariant decoding. No sample subset, allele remapping or AC/AF/AN recomputation is introduced.

Characterized and implemented exact list details: ASCII trim and comments, CR/LF/CRLF, literal BOM/non-ASCII whitespace, no recursive expansion, empty-set disabling, and CLI null resetting versus literal null inside files. Per-file and per-collection limits are explicit, and failures preserve output.

All 49 new comparisons/protection checks pass across synthetic plain/BGZF, original CountVariants data, list parsing, genotype-filter ordering, missing files and resource/encoding limits. All six existing SelectVariants differential/safety/workflow runners pass. All 41 unit tests, formatting, strict Clippy and release build pass. Current hashes are in select-ids-verification.json; the preceding 114-runner audit remains historical rather than being claimed for this new implementation.

No dependencies or imported third-party implementation were added. Fixed source provenance and retained Apache notices are documented; original genomic data and generated outputs remain ignored. Work is locally committed only. Creation of the authorized private gatk-rs repository and upload still await GitHub two-factor authentication; neither is claimed complete.

# Milestone 54 — Complete 114-runner regression audit — 2026-11-18

All 114 standalone verification runners passed freshly on implementation commit ab863a3. Every source, script and verification-input fingerprint matches the frozen checkout. This audit includes all earlier BAM/BAI/CSI, reference, VCF/index/interval, genotype/table and SelectVariants capabilities, including the new 43-case polymorphic-sites slice. The 41 Rust unit tests, formatting, strict Clippy and release build also pass. Historical attempts remain recorded separately; no old-source result was counted as final verification.

This verifies the bounded, documented implementations and their intentionally classified differences, not complete GATK equivalence. Genotype-based nonvariant filtering currently requires sites-only output; sample subsetting, canonical genotype rewriting, allele remapping/statistic recalculation, VariantFiltration and calling remain outstanding. Original licenses/notices and immutable behavioral/data provenance are retained; ignored binaries, downloaded implementation and original genomic fixtures are not tracked.

The user has now explicitly requested a new private repository named gatk-rs. This supersedes the earlier wait-for-target restriction. Creation and code transfer are not complete: the connected GitHub tools lack repository creation, the CLI is unauthenticated, and browser login is awaiting the user's authenticator code. No repository was created or pushed. Local source and audit commits remain available and ready for the authorized private destination after authentication.

# Milestone 53 — Genotype-based polymorphic site selection — 2026-11-18

Implemented --sites-only-vcf-output and bounded --exclude-non-variants in SelectVariants. The latter requires sites-only output so the feature does not silently bypass GATK genotype re-encoding. Every selected sample is decoded; called alternate alleles from unfiltered genotypes determine polymorphism. Partial calls and arbitrary ploidy participate. No-ALT and sole spanning-deletion sites are excluded; mixed spanning-deletion sites retain the original predicate semantics. Site/type filtering runs first.

Alleles, INFO/AC/AF/AN and other annotations are preserved: no sample subset, allele removal/remapping, trimming or statistics recalculation is attempted. This scope avoids producing false annotations. Duplicate FORMAT keys and genotype-emitting nonvariant selection are explicitly rejected; existing unsupported sample orders/encodings remain.

43 pinned-original comparisons pass across synthetic plain/BGZF, sites-only/empty input, the original tetraploid fixture, FT/partial calls, spanning deletions, lazy-disabled selection and malformed genotypes. Errors preserve prior Rust output; intentional unsupported differences are classified. All 41 unit tests, formatting and strict Clippy pass. Full regression is being run on frozen implementation/runner inputs; completion will be recorded separately.

No new dependencies or reused external implementation. Pinned GATK and HTSJDK behavior sources and retained Apache/MIT notices are documented; original fixtures remain ignored. Local work only; no repository creation or push.

# Milestone 52 — SelectVariants preserves sorted sample payloads — 2026-11-18

Extended SelectVariants from sites-only input to one or many samples whose names are unique, nonempty, ASCII and already sorted. Type/site filtering retains every sample and its original FORMAT payload without allele trimming, genotype rewriting or AC/AF/AN recalculation. This is a measured implementation of the original lazy no-subsetting path, not a sample subset or genotype validator.

32 comparisons passed across mixed-ploidy synthetic input and the original upstream tetraploid-multisample fixture, each plain and cross-block indexed BGZF. Selected record bytes and sample column headers match GATK; previously documented metadata differences remain. 14 edge comparisons cover phased/missing/lazy-invalid data, sample order, Unicode names, duplicate/truncated columns and explicit rejection paths. Two complete selection-to-table comparisons pass for CHROM/POS/REF/ALT/FILTER/QUAL plus GT/DP/GQ/AD/PL.

Observed safety differences are explicit: original GATK replaces the tested non-ASCII names with question marks and can emit duplicate/truncated sample payloads; Rust rejects these cases and preserves old output. Unsorted samples require unimplemented decoding/re-encoding and are rejected. Unknown options, sample selection and unsupported engine behavior remain explicit errors.

Existing sites-only selection (45 cases), selection safety (20 cases, old sample rejection replaced with unsorted-sample rejection), header-order decoding and genotype-table runners passed. All 41 Rust unit tests, formatting, strict Clippy and release build pass. Current source/runner/report hashes are in select-samples-verification.json; earlier milestone manifests and the 108-runner audit are historical, not full-current-checkout verification.

No dependency or third-party implementation code was added. Two immutable original fixtures remain ignored with URLs/hashes and licensing limits recorded in select-samples-assets.json. BAM BAI/CSI code is unchanged. Workflow gaps include sample subsetting, unsorted header normalization, expression filtering/VariantFiltration, output indexing and variant calling. Work remains local; no repository created or pushed while the private destination is unresolved.

# Milestone 51 — Sites-only SelectVariants and bounded VCF publication — 2026-11-18

Added a usable, explicitly bounded eighth command slice: type inclusion/exclusion, filtered-record exclusion and allele-count restrictions for sites-only VCF. Plain and indexed standard-BGZF input reuse existing validation; output preserves metadata/record text and uses a same-directory temporary file with deferred replacement. Output index creation and GATK command-line header generation must be explicitly disabled. Existing output indices, alias paths, sample-bearing input, breakends and unsupported options are rejected.

45 comparisons across synthetic plain/cross-block BGZF and pinned real VCF pass with exact selected record bytes. GATK header rewriting differs by design and is separately documented. 20 CLI/corruption/scope/output/resource protection checks pass. Observed GATK quirks are retained: an empty final type set disables type filtering, and MULTIALLELIC includes no-variation records. Output is limited to 64 MiB.

All 41 Rust unit tests, formatting, strict Clippy and release build pass. Existing differential.py, compressed_differential.py, variant_properties_differential.py and table_differential.py passed; hashes are recorded in select-variants-verification.json. The historical complete 108-runner audit belongs to the preceding read-filter implementation and is not represented as a full audit of this new command. Shared BAM/BAI/CSI code is unchanged.

No dependencies or external implementation code were added. Original license notices and pinned source/data provenance are retained; downloaded original fixtures and oracle remain ignored. Full sample-bearing selection, expression filtration, VCF normalization/indexing, caller/assembly/genotyping and the broader command surface remain outstanding. Private push is authorized in principle but still awaits an identified destination; no repository was created or pushed.

# Milestone 50 — Shared read filters full regression checkpoint — 2026-11-18

All 108 standalone verification runners passed freshly on implementation commit f677e43. Source, runner and verification-input fingerprints for every result were checked against the final checkout. All 41 Rust unit tests, formatting, Clippy with warnings denied and release build also pass. Earlier audit attempts remain traceable; no old-source result was reused as final verification.

The new shared additive MAPQ/availability/read-length filtering passes 102 exact synthetic comparisons and 24 real-data comparisons across CountReads/Pileup and sequential/BAI/CSI paths. All 29 CLI, corruption, unsupported-scope and filtered-terminal-deletion checks pass with their explicit classifications. Existing indexed/full-file pileup, counting, reference, VCF and table capabilities passed the same complete audit.

This is a verified core read-selection increment. Full calling/assembly/genotyping, multi-sample Pileup, arbitrary read-filter plugins and other command families remain outstanding; no complete-replica claim is made. Existing default filters stay active, and existing parsing/resource/index-association limitations remain. Dependencies, retained licenses and source/data provenance are unchanged. Local commits only; no remote push or other-project modifications.

# Milestone 49 — Shared quality and length read filters — 2026-11-18

Assessment: numerical variant calling/assembly/genotyping, multi-sample pileup and broad VCF transformation remain major workflow gaps. This stage selects shared read filtering because it immediately enables quality-controlled counting and regional pileup, reuses verified BAM/reference/index paths, and has precise pinned-oracle predicates and boundary tests. It is a functional data-selection capability, not a placeholder caller or a claim of complete engine/plugin compatibility.

Implemented additive -RF/--read-filter for MappingQualityReadFilter, MappingQualityAvailableReadFilter and ReadLengthReadFilter in CountReads and Pileup, shared across sequential, BAI and CSI traversal. Inclusive MAPQ bounds default to minimum 10/no maximum; 255 remains numeric unless availability filtering is enabled. Stored read length includes soft-clipped/inserted bases rather than reference span; minimum defaults to 1 and maximum is required. Signed bounds, reversed ranges, parameter dependencies and duplicate rejection follow the tested original behavior. Existing tool defaults remain enabled and all selected predicates combine with AND.

Targeted validation: 102 exact synthetic comparisons across both tools and three traversal paths; 24 real-data comparisons using the original full BAM for counting and existing single-sample derivation for pileup. The 29 error/boundary checks comprise 22 CLI comparisons, two corrupt-read comparisons, four explicit unsupported-scope protections and one exact filtered-terminal-deletion success. Structural BAM decoding still detects truncated low-quality reads even when the filter rejects all reads. All 41 unit tests, formatting, Clippy and release build pass. The full 108-runner regression audit is the next checkpoint.

Scope: three named additive filters only. No disabling/inverting default filters, arbitrary plugin discovery, multi-sample pileup, CRAM or numerical calling. Existing strict parsing, terminal-deletion behavior for retained reads, contribution/output budgets and index identity/completeness limitations remain. No new runtime/test dependency; pinned Apache-2.0 behavior-source hashes and retained notices are recorded in read-filter-source.json. Original/derived biological inputs and outputs stay ignored. Local commits only; no push or other-project changes.

# Milestone 48 — Indexed Pileup full regression checkpoint — 2026-11-18

All 105 standalone verification runners passed freshly on implementation commit 3f97bd9. Every recorded source, runner and verification-input fingerprint was checked against the final checkout. Previous attempts remain in full-regression-results.json; no earlier implementation result was silently reused. All 37 Rust unit tests, formatting, Clippy with denied warnings and release build also pass.

The completed workflow is native BAI/CSI regional Pileup with optional verified reference and per-position clipping to a normalized interval union. Its 66 synthetic cases include 62 exact successes and four matching empty-collection errors with deliberate output protection; 14 real-data subset queries match byte hashes; 14 index/argument protection checks, eight actual-seek comparisons and two bad-end checks pass. Eight terminal-deletion boundary cases retain their explicit strict-unsupported/error-output classifications. Whole-file Pileup, CountReads, shared BAM/reference/index facilities and all existing VCF/table commands passed the same audit.

Scope and limitations remain those in milestone 47 and COMPATIBILITY.md: single named sample, conservative complete-selected-read contribution budget, buffered bounded output, no multi-sample/custom-downsampling/CRAM/variant-calling expansion, and no index identity/completeness proof. Selected terminal-deletion reads may be rejected more strictly than GATK even when only an earlier prefix was requested. These limitations are documented, not hidden as successful exact comparisons.

Dependencies, retained license notices and source/data provenance are unchanged. No external blocker remains. Local commits only, with no remote push or other-project modification.

# Milestone 47 — Native BAI/CSI indexed Pileup — 2026-11-18

Implemented a practical reference-aware regional pileup workflow. Pileup accepts repeated -L/--intervals with literals, BED and canonical interval_list, resolves their union against the BAM dictionary, seeks through the shared native BAI/CSI reader, and clips emitted loci to selected positions. Read selection alone is not used as a substitute for locus clipping. Physical chunk merging prevents repeated/overlapping intervals from duplicating observations. CountReads and Pileup now share sidecar discovery/ambiguity handling.

Targeted validation passes: 66 synthetic BAI/CSI comparisons (62 exact successes and four matching empty-collection exit-3 errors with deliberate output protection), 14 queries on the documented real six-read single-sample subset, 14 index/argument protection checks, eight actual-seek comparisons across empty BGZF members and excluded corruption plus two bad-end protection checks. Eight terminal-deletion boundary cases explicitly retain four same-error/output-protection differences, two stricter unsupported cases and two exact empty results. All 37 unit tests, formatting, Clippy and release build pass. The complete 105-runner regression audit is the next separate checkpoint.

An important discovered semantic difference is handled explicitly: GATK Pileup rejects an explicitly empty interval collection, unlike CountReads' unbounded empty-list traversal. Rust matches exit 3 while preserving prior output. Shared empty-file diagnostics were made neutral so they no longer falsely promise unbounded traversal for every command. Selected terminal-deletion reads remain unsupported even when GATK can emit an interval before the deletion; that limitation is tested and documented rather than labeled compatible.

Scope remains one named sample, bounded selected-read projection and buffered output, existing default filters/adapter logic, optional verified plain reference, and documented BAM/index limits. The contribution budget covers complete selected-read spans, not only emitted positions. No multi-sample output, exclusions/padding/intersection, unmapped selector, custom downsampling, CRAM, index creation or variant calling. Stale-index identity/completeness cannot be established by structural validation alone.

No dependency change or copied/linked upstream implementation. Existing pinned GATK Apache-2.0 sources and index/test-tool notices are retained; real inputs and outputs remain ignored, with hashes/counts only committed. Local work only; no push or other-project changes.

# Milestone 46 — Final BAI/CSI full regression checkpoint — 2026-11-18

All 100 standalone verification runners pass on the fixed implementation in commit 43b992c. Every result was freshly rerun after the empty-BGZF-member and CSI-container repairs, and every recorded source, runner and verification-input fingerprint was checked against the final checkout. Earlier attempts, including the four obsolete historical assertions and the deliberately interrupted pre-fix audit, remain traceable in full-regression-results.json and prior commits. No result from an earlier implementation was treated as final verification.

The final implementation also passes all 37 Rust unit tests, formatting, Clippy with warnings denied and release build. Targeted evidence includes 28 BAI synthetic and five real-BAM query comparisons, 49 CSI synthetic/long-contig/real-BAM comparisons, 16 BAI and 27 CSI protection checks, eight empty-member boundary comparisons plus two invalid-end checks, four container comparisons, and the exclusive-end seek tests. CSI error differences remain explicit: five tested rejected inputs use GATK exit 3 versus Rust 2; a deliberately damaged chunk address causes upstream to count four instead of seven, while Rust rejects it and preserves the old output. These are not labeled exact compatibility.

Native BAI and CSI BAM interval reading is implemented and verified for the documented CountReads slice. CSI for VCF/BCF, index creation, indexed Pileup, CRAM and full GATK reproduction remain unimplemented. Structural index checks do not prove stale-index identity/completeness. Runtime dependencies and license scope are unchanged; pinned test-tool/specification evidence and existing notices are retained, and biological fixtures remain ignored.

No external blocker remains for this checkpoint. Local commits only; no remote push or other-project changes. See COMPATIBILITY.md for the complete scope and full-regression-results.json for reproducible audit evidence.

# Milestone 45 — Empty-member boundary repair and CSI container audit — 2026-11-18

A focused probe during the post-CSI audit exposed a real shared-reader bug: a valid chunk ending after empty BGZF members could decode the next excluded corrupt member. GATK counted one; Rust failed. The audit was deliberately interrupted after 63 completed suites, and prior results were retained. The reader now rechecks the exclusive end before each member and rejects endpoints that fall inside empty compressed members. No error was suppressed or converted into an unverified count.

Validation: eight BAI/CSI GATK comparisons with one/three empty members, intact/corrupt next members, and whole-file scan controls all pass; two invalid-end cases preserve output. A dedicated unit test proves the following corrupt member is untouched until an unbounded read explicitly asks for it. All 37 unit tests, formatting, Clippy and release build pass. Before-fix evidence is in index-empty-block-before-fix.json.

The CSI audit also corrected test packaging: ordinary gzip is not a GATK-compatible CSI container. Earlier content-error fixtures inadvertently tested that packaging error. Malformed CSI fixtures now use real BGZF and exercise their intended contents. Five corrected malformed/container cases reject in both engines with GATK exit 3 versus Rust 2; one invalid compressed address makes GATK undercount seven reads as four, while Rust rejects and preserves the old output. This stricter behavior is explicit, not classified as exact parity. All 27 safety cases pass. Four container comparisons confirm raw/BGZF CSI success and ordinary-gzip CSI/compressed-BAI rejection. Runtime decoding now enforces those format boundaries using the existing strict BGZF reader.

The final 100-runner audit will rerun all suites on this fixed implementation; no result from the interrupted source version is silently reused. No dependency/license change, remote push or other-project modification. Existing CSI geometry, BAM/interval scope and index identity/completeness limits remain.

# Milestone 44 — Native BAM CSI alongside BAI — 2026-11-18

Implemented native CSI-v1 parsing and automatic BAI/CSI sidecar discovery for CountReads. Both formats now share one bounded index representation and BGZF virtual-offset visitor. CSI supports variable bin geometry, compressed/raw index input, and positions beyond BAI's 2^29 range within BAM's signed-i32 limits. Ordered populated-bin lookup avoids huge empty-bin loops. No external process or new runtime dependency is used by the Rust executable.

Validated 49 exact GATK differentials across min_shift 10/14/17, depths 0/1/3/5/6, small/large BGZF blocks, crossing records, repeated/overlapping intervals, distinct identical physical reads, placed-unmapped reads, >512 MiB positions and the original real BAM. All 26 corruption/resource/ambiguity protection cases pass. Five malformed-index comparisons reject in both engines and preserve output, but GATK exit 3 versus Rust exit 2 remains an explicit mismatch. The exclusive-end corruption test proves CSI seeking can skip an unselected damaged block, while a full scan rejects it. All 36 Rust unit tests, formatting, Clippy and release build pass.

The full 98-runner post-CSI audit is now running from scratch. Its runner rebuilds release binaries, fingerprints sources/manifests/runner code/fixture definitions, and retains previous attempts; source changes cannot silently reuse old successes. Final full-audit results will be committed separately.

Scope: BAM CSI only, bounded geometry/counts/size and empty auxiliary payload; no VCF/BCF CSI, index creation, indexed Pileup, CRAM or new interval operations. CSI loffsets are checked but not used for pruning. Multiple BAI/CSI sidecars are rejected explicitly. Structural checks cannot establish index identity/freshness/completeness, and unvisited BAM corruption remains outside validation. No full-file audit or performance claim.

No new runtime dependency or copied/linked C/Java. The ignored test-only pysam 0.23.3 / samtools 1.21 wheel has a verified SHA-256 and retained notices; CSI specification and test-tool license scope are in csi-source.json. No biological input/output redistribution, push, or other-project changes.

# Milestone 43 — Comprehensive historical regression audit — 2026-11-18

All 94 standalone verification runners pass against the milestone-42 implementation. The serial audit avoids shared-fixture races and records per-run exit status, duration, logs and retained previous attempts in full-regression-results.json. Original/derived inputs and detailed stderr logs stay ignored. The final BAI differentials, real-input queries, corruption/protection and exclusive-boundary suites were rerun after the final implementation changes.

Four historical rejection assertions had become obsolete: CountReads -L is now implemented (unsupported -XL remains protected); malformed three-column interval_list exits 3; NaN GQ is supported (hex GQ remains explicitly unsupported); exclusion padding is implemented (duplicate exclusion-padding arguments remain rejected). The corrected tests retain rejection/output-protection checks, and a new summary_nan_gq official differential proves the formerly rejected input now matches GATK HET output. All first failures remain in the audit history; no parser change or weakened protection was used to make them pass.

This audit does not enlarge the milestone-42 compatibility scope. CSI work requested subsequently is prepared separately and has not been applied to this baseline. No dependency change, push, or other-project modification.

# Milestone 42 — BAI indexed interval counting — 2026-11-18

Implemented tracked BGZF virtual offsets/seeking and bounded BAI bin/chunk/linear-index parsing. CountReads now supports nonempty repeated -L unions over BAI-indexed BAM, merging candidate chunks before coordinate filtering so overlapping intervals do not duplicate reads. Identical names/coordinates at different physical record offsets still count separately. Both standard index naming conventions are supported individually; ambiguity is explicitly rejected.

Validated 28 GATK-built-index differentials on small/large BGZF blocks, long records crossing blocks/windows, deletion overlap, repeated/overlapping intervals, distinct identical-coordinate reads and placed-unmapped spans; five queries on the original full real BAM; 16 corrupt-index/output-protection checks. An exclusive-end bug was fixed: the next unselected BGZF block must not be decoded. The dedicated corruption-outside-query case now matches GATK success while whole-file traversal rejects the same corruption. All 34 unit tests, formatting, Clippy and release build pass. The comprehensive historical regression audit is running separately and will receive its own checkpoint.

Scope: BAI coordinates <=2^29, bounded index counts/size, local standard-BGZF BAM, existing supported BAM records and default filters. No CSI, unmapped interval selector, alternate-index CLI, indexed Pileup or interval padding/exclusion/intersection. BAI lacks a BAM identity digest; structural and visited-chunk checks cannot prove stale-index association/completeness. Unvisited corruption is not validated. No full-file audit, global sortedness proof, concurrent-input snapshot or performance claim. Existing old-output protection remains.

No new dependency or imported Java implementation. Pinned format/oracle evidence in bai-source.json, with specification license uncertainty explicitly retained. Original genomic fixtures remain ignored; only their established provenance/hashes and counts are tracked. Local commits only, no push or other-project change.

# Milestone 41 — Reference-aware BAM Pileup — 2026-11-18

Combined the BAM and indexed-reference foundations in a functional Pileup command. The BAM reader now exposes decoded bases/qualities, CIGAR and read-group/mate metadata. Pileup projects aligned bases and internal deletions to reference coordinates, applies the tested default filters and paired-read adapter masking, retrieves normalized reference bases through a 64 KiB cache, and renders the original base/quality format. Reference omission emits N. No new dependency.

Validation: 27 synthetic GATK 4.7.0.0 comparisons (25 exact successes and two matching terminal-deletion errors with deliberate output-protection differences); 17 corruption/resource/scope protection checks. A single-sample subset of the immutable real upstream BAM selected six of twenty reads and matched all 101 output loci (2218 bytes, SHA-256 db6dc73ff35ac4ea25bc160ed44649c58be17321f4d0e1ac9a1f75c17ad0b5c0). GATK-generated BAM plus GATK-extracted FASTA/FAI/dictionary also matched, including a reference-cache boundary. Regressions: 27 CountReads and nine BAM-header differentials, 28 BAM-record and 17 BAM-header safety checks. All 31 unit tests, format, Clippy and release build pass.

Scope: exactly one named sample (multiple RGs permitted), unique ASCII RG IDs, sorted passing reads and optional exact BAM/reference dictionary agreement. At most two million M/=/X/D position contributions and 64 MiB rendered output; the locus map is buffered, not a streaming active-read window. No BAI/-L queries, multi-sample support, custom filters/downsampling, metadata/verbose/insert columns, SAM-text/CRAM input or variant calling. Input failures preserve old output while successful output may overwrite; I/O failure can leave partial output. Other shared BAM/reference validation restrictions persist.

Provenance: pinned Apache-2.0 GATK source hashes in pileup-source.json. The original real fixture is multi-sample; a documented single-sample derived subset is used, not claimed as multi-sample compatibility. Original/derived biological inputs and outputs remain ignored; only hashes/metrics are committed. No independent fixture-data license was established or inferred from source-code licensing. No new dependency or copied/linked Java implementation. Local-only work with no external blocker, push or changes to other projects.

# Milestone 40 — Verified FASTA/FAI access and reference extraction — 2026-11-18

Added a shared plain-reference reader that streams through FASTA to verify FAI offsets/line geometry, sequence names/lengths and matching dictionary metadata/M5, then serves bounded one-based closed queries with real FAI-based seeks. Added FastaReferenceMaker with repeated interval unions, existing BED/interval_list inputs, dictionary-order output, GATK-compatible normalization/wrapping, and all three FASTA/FAI/M5 dictionary outputs. This is functional reference access/extraction, not a framework-only change.

Validation: 14 valid-data triple-output comparisons against pinned GATK 4.7.0.0, five matching error-code/no-output comparisons, three cross-engine second-pass reference extractions, and 23 corruption/index/resource/output-protection checks. All 30 unit tests pass, including exhaustive small-query endpoints across wrapped lines; format, Clippy and release build pass. Regressions: five original CountVariants fixtures and three GATK-converted BAM workflows. Dependency pin/checksum and all retained Rust notice hashes verified.

Limits: only local plain .fa/.fasta/.fna plus .fai and .dict; fixed line geometry, positive i32 contig lengths, <=100000 contigs, 8 MiB metadata files and 1 MiB physical lines. Up-front validation costs a complete reference scan; no fast-open cache or concurrent-file snapshot. Output <=64 MiB selected bases/128 MiB rendered FASTA; existing output/sidecars are rejected, and filesystem write failures can leave partial new outputs. No compressed reference, reference index creation, interval exclusions/intersections/padding for this command, BAM reference integration, CRAM or variant calling. No full-replica claim.

Licensing: added exact md5 0.8.0 (Apache-2.0 OR MIT, no transitive dependencies) for legacy M5 compatibility; LICENSE.md retained. Pinned GATK Apache-2.0 and HTSJDK file-specific MIT-2018 evidence/notices are in fasta-source.json and third-party notices. Independent implementation and synthetic fixtures; no upstream Java implementation copied or linked. Local-only work, no remote push or other project changes; no external blocker.

# Milestone 39 — Sequential BAM records and CountReads — 2026-11-18

Built on the BAM header foundation with bounded record, CIGAR, packed sequence/quality-layout and auxiliary-tag decoding. Added CountReads for one local standard-BGZF BAM using the fixed default well-formed-read filtering behavior, with full sequential traversal before count/output publication. Header validation is shared without requiring sample names for counting. No new dependency.

Validation: 27 valid-data comparisons against GATK 4.7.0.0; three workflows using BAM emitted by its SamFormatConverter (GetSampleName, CountReads with/without output); six malformed-record comparisons; 28 record/option/output-protection checks. Regressions: nine BAM header cases, 17 BAM header safety checks, 22 SAM cases and eight SAM safety checks, plus five original CountVariants fixtures. All 29 unit tests pass, including every truncation boundary and one-byte BGZF member splits; format, Clippy and release build pass.

Scope: no CRAM/SAM counting, reference input, indexed or interval queries, multi-input merge, custom filters or long-CIGAR CG. 16 MiB per record, existing bounded header/dictionary/block limits; strict duplicate tags, invalid quality ranges and CRC rejection. Four tested malformed-record failures match exit 3; duplicate-tag and CRC probes are explicit stricter failures (exit 2 versus upstream success). Full record semantics, bin/sort/pairing validation and decoded-base APIs remain future work. See COMPATIBILITY.md and bam-source.json for exact coverage, source/license attribution and the non-redistributed specification license uncertainty. No variant-calling or full-replica claim. Local-only work; no remote push or other project changes.

# Milestone 38 — Bounded BAM header foundation — 2026-11-18

Added independent sequential BGZF framing/CRC/size validation and BAM text/binary dictionary parsing, then integrated local BAM into GetSampleName. Supports block-spanning headers and retains existing sample order/URL encoding. Explicit resource bounds, dictionary consistency checks and protected output failures; no new dependency.

Validation: 27 unit tests, format, Clippy and release build pass; nine fixed-GATK BAM header comparisons; 17 malformed/resource protection checks; 22 SAM differential regressions and eight SAM safety checks. Header-only scope: no record/index validation, CRAM, nonstandard BGZF extras or uncompressed BAM. Pinned BAM byte-to-character header decoding differs from SAM UTF-8 and is preserved. See bam-source.json and COMPATIBILITY.md for provenance and restrictions. No remote operation.

# Milestone 37 — Shared intersection for table workflows — 2026-11-18

VariantsToTable now accepts the same grouped UNION/INTERSECTION options as CountVariants, including padding-before-intersection and unioned exclusions. Explicit and automatically discovered fields retain their existing output semantics. Updated current README/help/compatibility statements and replaced the obsolete intersection-rejection safety check with an invalid-rule check.

Validation: 56 pinned-oracle intersection comparisons across both commands and plain/IDX plus BGZF/TBI; six strict-group output-protection checks; eight table safety checks; two original-fixture automatic intersection/exclusion exports (matching output bytes and hashes); 34 existing table interval comparisons and two original automatic inclusion/exclusion regressions. All 27 unit tests, formatting, Clippy and release build pass. Stage 36 also passed all 46 exclusion differential regressions. Evidence is in intersection-differential-results.json, intersection-safety-results.json and automatic-table-intersection-results.json plus their runners.

Limits: intersection file groups remain sorted, non-overlapping and single-contig; unsupported groups return exit 2 before output mutation. Single-coordinate shorthand remains unsupported. Index identity/staleness, full-scan versus seeking, broader GATK commands, global input memory limits and existing output-I/O limitations remain unresolved. No complete-replica claim. Apache-2.0 source evidence, fixture hashes and prior component-specific notices retained; no dependency or licensing changes. Local commits only; no external blocker or remote operation.

# Milestone 36 — CountVariants interval intersection — 2026-11-18

Added grouped `-isr/--interval-set-rule UNION|INTERSECTION` to CountVariants with shared coordinate intersection. Padding precedes intersection, empty groups are neutral, disjoint nonempty groups fail with exit 1, and exclusions remain a union subtracted afterward. Original coordinate validation is retained. File groups in INTERSECTION must be sorted, disjoint and single-contig; other groups fail explicitly rather than normalizing away order-sensitive upstream behavior.

Validation: 28 plain-IDX/BGZF-TBI fixed-oracle comparisons including output/error status and existing-output protection; three restriction checks; 27 unit tests including independent coordinate membership comparisons. The 46 existing exclusion differential cases, format, Clippy and release build pass. Source provenance and retained Apache-2.0 obligations are recorded in intersection-source.json; no new dependencies or Java implementation copying. Existing indexed full-scan, stale-index, format and memory limits remain. Local-only work.

# Milestone 35 — Legacy GL selectors and implicit PL discovery — 2026-11-18

Completed the automatic-export workflow's legacy GL path. Direct -GF GL now follows original missing-attribute semantics (NA or -EMD exit 2), while shared decoding still converts GL to PL and validates errors. Automatic discovery appends PL when GL is declared without PL, retains explicit PL declaration order, moves GT first and omits genotype columns for no-sample inputs. It does not rewrite VCF data. The declared FORMAT cap remains 4096; one synthesized PL selector may increase selected columns to 4097.

Validation: 11 fixed-oracle selection/header cases (eight exact successes, three matching protected failures), two original indexed interval/exclusion automatic exports, and an implicit-PL check at the schema limit. Regressions: 11 automatic-FORMAT, 12 automatic-table, six original automatic fixtures, 30 GL likelihood, 24 custom-FORMAT, 24 SAMPLE_NAME and five original CountVariants cases (112 total). All 33 affected resource/selector/output-protection checks and 26 unit tests pass, as do format, Clippy and release build. Full unrelated interval/count-parser suites were not rerun; production changes are selector acceptance and implicit PL discovery.

Remaining: duplicate/malformed FORMAT schemas retain stricter rejection/code differences; automatic headers <=8 MiB, <=4096 declared INFO/FORMAT definitions each; GL <=100000 values, hexadecimal numeric syntax, nonzero subnormal QUAL, Unicode genotype-column names and other documented parser/index limitations remain. Output is staged before input success, not atomic against later write failures. No global input-memory guarantee or indexed seeking added.

Provenance: immutable Apache-2.0 GATK table source and MIT HTSJDK VCFHeader/Genotype hashes/URLs in gl-selection-source.json; Broad 2012 headers verified against retained notices. Independently authored code/tests; no dependency addition, Java implementation copy/linkage or tracked genomic data. No external blocker or remote operation. Evidence: scripts/gl_selection_differential.py, scripts/automatic_table_intervals.py, tests/gl-selection-cases.json and associated result reports.

# Milestone 34 — Automatic FORMAT discovery — 2026-11-18

Extended automatic table selection to declared FORMAT fields, moving GT first and preserving other declaration order while using existing sorted sample columns. Shared quoted-header schema parsing now serves INFO and FORMAT with independent 4096-definition caps. Explicit selectors continue to disable discovery; no-sample inputs omit genotype columns.

Validation: 11 fixed-oracle cases (six exact successes, one protected missing-data failure, four explicit schema/GL boundaries), four FORMAT schema/Unicode protection checks; 12 previous automatic-table and six original fixture comparisons plus six header safety checks. Regressions: 24 custom-FORMAT, 23 genotype, 27 INFO, 15 molten and five original counts (94 cases), plus 16 INFO/table safety checks. All 26 unit tests, format, Clippy and release build pass.

Limits: automatic GL still rejected in this stage pending the original implicit-PL header behavior; duplicate/malformed FORMAT schemas and non-ASCII genotype-export names retain explicit rejection differences. Header replay <=8 MiB, schema <=4096 each; no global input-memory bound. Existing quality, numeric, indexing and output-I/O limitations remain. No new dependency, imported Java implementation or licence change; source evidence stays in automatic-table-source.json. No external blockers or remote operations.

# Milestone 33 — Automatic standard/INFO columns — 2026-11-18

Added no-selector VariantsToTable export for the seven standard columns followed by declared INFO in header order. Header discovery is bounded to 8 MiB and replays original bytes into the existing validated reader. Undeclared body attributes are not inferred. FORMAT declarations without samples are ignored for selection; automatic FORMAT selection with samples is explicitly rejected in this first stage, to be implemented next.

Validation: 12 fixed-oracle comparisons (ten exact successes, one matching missing-data error with protected output, one explicit FORMAT restriction); six original plain/BGZF/dictionary comparisons; six header-boundary/output-protection checks; 16 standard-table and 27 INFO regressions, plus eight table safety checks. All 26 unit tests, format, Clippy and release build pass. Explicit-field input/parser behavior and all existing index/quality/resource limits remain. No new dependency or imported Java implementation; immutable Apache-2.0 source evidence in automatic-table-source.json. No external blockers or remote operations.

# Milestone 32 — QUAL table export — 2026-11-18

Added -F QUAL with the pinned codec/getter's logarithmic round-trip scaling and Java-style decimal/scientific display, rather than raw lexical output. Missing dot/-1 exports -10.0 and does not trigger -EMD; signed zero becomes 0.0, NaN/Infinity use original spelling. Getter values override same-named INFO, repeat across split rows and integrate with molten/duplicate fields. A dedicated display module leaves shared VCF input grammar unchanged.

Validation: 27 frozen comparisons (23 exact successes, three matching error statuses with output preservation, one explicit nonzero-subnormal rejection); six original hashed plain/BGZF/dictionary comparisons. A deterministic 2661-record normal-binary64/threshold sweep produces identical original/Rust output SHA-256 with zero mismatches. Regressions: 16 standard table, 27 INFO, 22 INFO wildcard, 18 split, 15 molten and five original CountVariants cases (103 total), plus 16 INFO/table safety checks. All 26 unit tests, formatting, Clippy with warnings denied and release build pass. Full count-parser/interval/genotype suites were not rerun; changes are isolated to QUAL rendering/selection and help. Previous QUAL rejection checks now use invalid selector QUAL?.

Limits: nonzero subnormal getter results explicitly return exit 2 and preserve output because shortest-decimal representation can differ between runtimes; underflow-to-zero is supported. The numeric sweep is finite evidence against the Java 21 fixed oracle, not an exhaustive binary64 proof. Existing raw QUAL grammar, including exact -1-only negative acceptance and lack of hexadecimal syntax, remains unchanged. Automatic field discovery, index/data association, indexed seeking, global memory bounds and other documented table limits remain open.

Provenance: immutable Apache-2.0 GATK VariantsToTable and MIT HTSJDK AbstractVCFCodec/VariantContext/CommonInfo hashes/URLs in quality-field-source.json; the identical Broad 2012 MIT headers were checked against retained notices. Independently authored Rust and synthetic fixtures; no new dependency, upstream Java implementation copy/linkage or genomic data redistribution. No external blocker or remote operation. Evidence: scripts/quality_field_*.py, tests/quality-field-cases.json and docs/quality-field-*-results.json.

# Milestone 31 — INFO prefix wildcard export — 2026-11-18

VariantsToTable now accepts a single terminal-star INFO prefix, including bare *. The requested selector produces one column of matched values, converted to original Java string representations, sorted by UTF-16 lexical order and deduplicated. Arrays display bracketed comma-space lists. Missing matches produce NA even under -EMD. Wildcard values remain scalar under -SMA and work in molten output, while exact INFO fields retain their ordinary split behavior. No column-name expansion or arbitrary glob matching is implied.

Validation: 22 exact fixed-GATK synthetic comparisons; six original hashed plain/BGZF/dictionary wide/split-molten comparisons; six resource/syntax/output-preservation checks. Regressions: 27 INFO, 18 split, 16 standard table, 15 molten and five original count cases (81 total), plus eight INFO and eight table safety checks. All 26 unit tests, formatting, Clippy with warnings denied and release build pass. Full count-parser/interval/genotype suites were not rerun; production changes are confined to table selection/rendering and help. Obsolete suffix-wildcard rejection tests now target embedded stars, and the legacy reserved-TYPE safety test now uses still-unsupported QUAL.

Limits: at most 100000 matching INFO keys per wildcard before value deduplication; over-limit requests fail with exit 2 and preserve output. INFO parsing precedes this budget, so input-map, line and aggregate memory are not globally bounded. Existing 64 MiB staged-output protection applies. Embedded/multiple stars, invalid ASCII prefixes and genotype wildcards remain unsupported. Existing schema, numeric, indexing, full-scan and output-I/O limitations are unchanged.

Provenance: immutable Apache-2.0 GATK VariantsToTable.java and file-specific MIT HTSJDK AbstractVCFCodec.java were used for behavior research; hashes/URLs are in info-wildcard-source.json, with existing licence notices retained. Rust and synthetic fixtures independently authored; no new dependency, Java implementation import/linkage or tracked genomic data. No external blocker or remote operation. Evidence: scripts/info_wildcard_*.py, tests/info-wildcard-cases.json and docs/info-wildcard-*-results.json.

# Milestone 30 — Legacy GL likelihood conversion — 2026-11-18

Shared genotype decoding now converts legacy GL log10 likelihoods to normalized PL integers, including original NaN/infinity and saturation behavior. Explicit non-dot PL takes precedence over later GL; GL before PL is still decoded and can fail. Dot skips, all-missing lists clear derived PL, partial missing/invalid inputs fail, and trailing comma behavior follows the pinned converter. Direct -GF GL selection remains unsupported; -GF PL exports the converted representation. Previously rejected GL inputs now work for custom extraction, SAMPLE_NAME, summaries and unsorted-header eager validation.

Validation: 30 frozen original-GATK comparisons (23 exact successes, six matching errors with output preservation, one explicit hexadecimal rejection); five resource/protection checks at/above the 100000-value bound, late failure, direct selector rejection and PL precedence. Regressions: 35 GQ numeric, 28 header-order, 24 SAMPLE_NAME, 23 array, 24 custom-FORMAT, two custom-X/PL GL and five original count cases (141 total), plus 13 genotype/table safety checks. All 26 unit tests, formatting, Clippy with warnings denied and release build pass. Full count-parser/interval and other table suites were not rerun; changes are confined to shared numeric/likelihood decoding and help.

Limits: GL parsing caps each decoded likelihood list at 100000 elements, returning exit 2 above it; earlier explicit PL skips later GL parsing and its budget. Hexadecimal floats and direct GL field selection remain unsupported. Allele/ploidy Number=G cardinality is not validated. Existing input-line/global memory, staged-output, full-scan/index association, Unicode genotype-column and FT constraints remain. Tests reproduce original numeric behavior without implying biological validity of exceptional likelihood values.

Provenance: fixed HTSJDK 5.0.0 GenotypeLikelihoods.java, AbstractVCFCodec.java and VCFUtils.java; hashes/URLs in gl-likelihood-source.json. Their identical MIT licence header (copyright 2012 The Broad Institute) was verified against the retained notice. Independently authored bounded Rust and synthetic tests; no dependency addition, Java implementation copy/linkage or tracked genomic input. Existing LGPL source-research records remain separate. No external blocker or remote operation. Evidence: scripts/gl_likelihood_*.py, tests/gl-likelihood-cases.json, docs/gl-likelihood-*-results.json and refreshed former GL rejection reports.

# Milestone 29 — GQ numeric compatibility — 2026-11-18

Shared GQ decoding now follows measured Java rounding to a saturated signed long followed by narrowing to signed int. Supports decimal/exponent values, floating suffixes, the pinned parser's nonfinite spellings and ASCII trimming. NaN becomes 0, positive infinity becomes missing (-1 after narrowing), negative infinity becomes 0, and values outside i32 follow original wrapping. The just-below-half rounding error from x+0.5 is removed. Repeated GQ values converting to -1 now clear an earlier value; dot continues to preserve it.

Validation: 35 fixed-oracle comparisons (30 exact successful outputs, four matching error statuses with output preservation, one explicit unsupported hexadecimal case). Regressions: 28 header-order, 23 genotype, 24 custom-FORMAT, 27 genotype-summary and five original CountVariants cases (107 total), plus five genotype and eight table safety checks. Former NaN eager-decoding rejections now match original success. All 26 unit tests, formatting, Clippy with warnings denied and release build pass. Full interval/count-parser and other table suites were not rerun; changes are isolated to shared GQ conversion and its sentinel handling.

Limits: hexadecimal floating GQ syntax remains explicitly unsupported (exit 2); malformed decimal/text syntax returns exit 3. Full Java lexical parsing parity is not claimed. GL conversion, FT token cap, Unicode names in genotype export, full-scan/index association limitations, partial-output differences and lack of global input-memory bounds remain unchanged. These results reproduce original conversion behavior, not biological validity of exceptional quality values.

Provenance: pinned HTSJDK 5.0.0 AbstractVCFCodec.java and VCFUtils.java hashes/URLs in gq-numeric-source.json. Both carry the identical MIT header (copyright 2012 The Broad Institute), verified against the retained file-specific notice. Independently authored Rust/tests; no upstream implementation copy, dependency addition, Java linkage or tracked genomic input. Existing LGPL research notices remain intact. No external blocker or remote operation. Evidence: scripts/gq_numeric_differential.py, tests/gq-numeric-cases.json, docs/gq-numeric-differential-results.json and refreshed eager/safety evidence.

# Milestone 28 — Header-order-dependent eager genotype validation — 2026-11-18

Resolved the previous SAMPLE_NAME filtered-invalid-GT difference by tracing the pinned HTSJDK codec: sample names that are not already sorted trigger eager genotype decoding. Moved the existing independently authored decoder into src/genotype.rs and reused it in the shared VCF reader before interval selection or command filtering. Header ordering uses Java UTF-16 lexical comparison, including supplementary Unicode names. Sorted sample headers retain lazy decoding; SAMPLE_NAME still uses original header order and genotype export still uses its established ordering.

Validation: 28 frozen original-GATK comparisons across CountVariants and VariantsToTable (12 exact success comparisons, 12 matching failure statuses with output preservation, four explicit unsupported GL/GQ boundaries). The former filtered SAMPLE_NAME case now matches exit 3. Regressions: 49 count parser, five original count fixtures, 24 SAMPLE_NAME, 24 custom-FORMAT and 27 genotype-summary cases (129 total), plus 13 genotype/table safety checks. All 26 unit tests (including eager validation before interval selection), format, Clippy with warnings denied and release build pass. Full interval and other table suites were not rerun; the shared decoding insertion and module move are the production changes.

Limits: existing unsupported GL and nonfinite/out-of-range GQ now also reject unsorted-header CountVariants and site-only table inputs that trigger eager decoding. Existing FT token limit likewise applies. The reader scans all records, so invalid genotypes outside requested intervals can fail even if upstream indexed seeking would skip them. Exact upstream schema, malformed-genotype, indexing/read-ahead and partial-output parity remain incomplete. No global input-memory bound or indexed seeking was added.

Source research: HTSJDK 5.0.0 AbstractVCFCodec.java at immutable commit fb578787cd8aa2f5b3900b0f3150993d5841e013; file-specific MIT header retained with copyright 2012 The Broad Institute, provenance/hash in header-order-decoding-source.json. No Java implementation copied or linked, no new dependency or tracked genomic input. Existing LGPL Tribble research attribution remains separate and unchanged. No external blocker or remote operation. Evidence: scripts/header_order_decoding_differential.py, tests/header-order-decoding-cases.json, docs/header-order-decoding-differential-results.json and refreshed SAMPLE_NAME evidence.

# Milestone 27 — First-sample table field — 2026-11-18

Added VariantsToTable -F SAMPLE_NAME: preserves the first VCF-header sample name independently of sorted genotype output columns, including spaces, Unicode and commas. It remains scalar across split ALT rows and works with molten/combined output and missing-data mode. Emitted rows validate every sample through the existing genotype decoder. Empty input emits a header; a sample-free record returns exit 3.

Validation: 24 frozen original-GATK comparisons (16 exact; five matching failure statuses with output preservation; two explicit unsupported boundaries; one measured filtered-GT decoding difference). Six original plain/BGZF/dictionary tests verify no-sample error status and output preservation, not successful exports. Regression: 24 custom-FORMAT, 27 genotype-summary, 15 molten and five original CountVariants cases (71 total), plus five genotype and eight table safety checks. All 25 unit tests, formatting, Clippy with warnings denied and release build pass. Full count/interval suites were not rerun; shared input/index code is unchanged.

Limits: duplicate samples and legacy GL decoding still return explicit unsupported errors; Unicode names with -GF retain their prior restriction. GATK can eagerly reject invalid GT in an already filtered record, while Rust skips genotype decoding there (measured original exit 3 versus Rust exit 0). This is recorded as a compatibility gap. Original codec read-ahead and partial output differ from Rust's input-error output preservation. Full genotype/schema parity, indexed seeking, index/data association and aggregate memory bounds remain incomplete.

Provenance: independently authored Rust/tests; pinned Apache-2.0 source and licence hashes in sample-name-field-source.json. No new dependencies, upstream implementation import, Java linkage or tracked genomic inputs; existing file-specific LGPL research notices are retained. No external blocker or remote operation. Evidence: tests/sample-name-field-cases.json, scripts/sample_name_field_*.py and docs/sample-name-field-*-results.json.

# Milestone 26 — Custom FORMAT extraction — 2026-11-18

VariantsToTable now accepts exact textual FORMAT field names (ASCII letters/digits/underscore/dot/hyphen), including MIN_DP, RGQ, SB, GP and caller annotations. Existing GT/DP/GQ/AD/PL/FT getters retain their special decoding. Extended fields preserve spelling, leading zeros, empty strings and comma-separated text without schema-driven numeric conversion or per-ALT splitting. Dot values are missing; later dots preserve earlier duplicate values. Only requested extended attributes are copied, and wide, multisample, split and molten layouts share this behavior.

Validation: 24 frozen GATK 4.7.0.0 comparisons (21 exact, three matching failure statuses with intentional output preservation); two explicit legacy-GL boundary comparisons; four argument/resource/output-preservation checks; six original plain/BGZF/dictionary VCF comparisons. Existing regression reports pass all 120 cases (27 filter/phasing, 23 genotype, 23 arrays, 27 genotype summaries, 15 molten, five original CountVariants), plus 13 genotype/table safety checks. All 25 unit tests, formatting, Clippy with warnings denied, release build and whitespace checks pass. Full count/interval suites were not rerun; input and index readers are unchanged.

Limits: -GF GL remains unsupported (exit 1). Decoding a sample with a GL FORMAT key now explicitly fails (exit 2), rather than silently omitting the unimplemented legacy GL-to-PL conversion. This deliberately narrows previously ignored-GL inputs, even if another custom field is requested; filtered rows and requests not requiring sample decoding may bypass it. Automatic field discovery, full schema/malformed-input parity, Unicode field names, indexed seeking and complete index/data association checks remain unsupported. Extended comma values are scalar strings. Existing 64 MiB staged-output limit and lack of a global input-memory bound remain documented.

Provenance: immutable GATK source and retained Apache-2.0 licence hashes recorded in custom-format-source.json; independently authored Rust and synthetic tests, no added dependency, source copy, Java linkage or tracked genomic data. Existing file-specific LGPL research notices remain intact. No external blockers or remote operations. Evidence: scripts/custom_format_*.py, tests/custom-format-cases.json and docs/custom-format-*-results.json.

# Milestone 25 — Genotype filter and phasing export — 2026-11-18

VariantsToTable now supports -GF FT/PS/PID/PGT. FT normalization follows measured GATK behavior: PASS/missing/all-semicolon values export NA, filter tokens sort in Java UTF-16 lexical order with duplicates/internal empty tokens retained and trailing empties removed, empty/exact-zero statuses fail with exit 3, and duplicate PASS clears while dot preserves prior state. Genotype FT does not independently filter site rows. PS/PID/PGT preserve textual spelling (including leading zeros, nonnumeric PS, empty strings, commas and phase separators); no phase inference or validation is implied. These fields remain scalar across split rows and integrate with sorted multisample and molten rendering.

Validation: 27 frozen comparisons (23 exact, four matching failure statuses with intentional output preservation), three FT token-boundary/late-failure protection checks, and six original plain/BGZF/dictionary VCF wide/split-molten comparisons. Regressions: 23 genotype, 23 array, 27 genotype-summary, 15 molten and five original count cases (93 total), plus five genotype and eight table safety checks. Former unsupported-FT tests now target unsupported GL. All 25 existing unit tests, formatting, Clippy with warnings denied and release build pass. Full noninterval-count, interval and other table suites were not rerun wholesale; input/index readers are unchanged.

Limits: FT sorting is capped at 10000 parsed tokens; input lines and aggregate memory remain outside a global budget, and existing 64 MiB output staging applies. Other FORMAT fields, automatic discovery and complete header/schema/malformed-genotype parity remain unsupported. Shared lazy genotype decoding means emitted/decoded samples get FT checks while filtered rows and NSAMPLES-only requests can bypass decoding. Existing full-scan/index-association limits and stricter error-output preservation remain unchanged.

Provenance: rechecked immutable GATK 4.7.0.0 VariantsToTable source and retained Apache-2.0 licence hashes in format-extra-source.json. Independently authored code and synthetic tests; no new dependency, upstream implementation copy, Java linkage or tracked genomic input. Existing LGPL source-research records/notices are unchanged. No external blockers or remote operations. Evidence: format_extra_differential.py, format_extra_safety.py, format_extra_upstream.py and docs/format-extra-*-results.json.

# Milestone 24 — Canonical interval_list input — 2026-11-18

Added local uncompressed UTF-8 Picard-style .interval_list parsing to the shared interval-argument reader used by CountVariants/VariantsToTable inclusion and exclusion. Supports canonical HD/SQ/PG/CO headers and five tab-separated columns with 1-based closed coordinates; checks own-file dictionary bounds, then existing VCF dictionary bounds during selection. Strand/name do not change selection. Repeated/unsorted coordinates use existing union logic; padding and exclusion compose normally. Header-only valid lists add no intervals with an explicit unbounded-traversal warning.

Resource safety: bounded 8 MiB + 1 read, 100000 intervals and 100000 sequence dictionary entries per file; record splitting stops after a sixth field to avoid a large field-vector allocation for hostile rows. These are not global multi-file or VCF memory bounds. Compressed lists, wider SAM grammar, duplicate tags/sequences and arbitrary header records remain unsupported.

Validation: 42 fixed-GATK differential cases (36 exact; six explicit stricter rejections), 16 resource/format/output-preservation checks, and two original dictionary VCF/linear-index wide/split-molten comparisons. Regressions: 32 BED, 46 exclusion, 34 interval-table and five original count fixtures (117 total). All 25 existing unit tests, formatting, Clippy with warnings denied and release build pass. Other full noninterval-count/genotype suites were not rerun wholesale; changes are isolated to interval-file parsing and help. Initial shared temporary-index interference was corrected by isolating the new runner's inputs; numeric-coordinate errors were calibrated to original exit 3 and the final suite rerun with fixed expectations.

Differences: GATK may drop missing-header/missing-dictionary-contig rows and thereby broaden an empty interval collection to all-record traversal; Rust rejects them with exit 2. Unknown header records accepted by original lenient parsing are likewise rejected. A valid empty list retains original behavior with disclosure. Dictionary length equality/reference identity is not verified: each requested coordinate must fit its own file dictionary and the VCF dictionary. Full-scan/index-association limitations and outside-region corruption behavior are unchanged.

No new upstream code import, dependency, Java linkage or dataset redistribution. Existing project/dependency licence texts and LGPL file-specific research attribution remain unchanged. No external blockers or remote operations. Evidence: interval_list_differential.py, interval_list_safety.py, interval_list_upstream.py; tests/interval-list-cases.json; docs/interval-list-*-results.json.

# Milestone 23 — Excluded interval sets — 2026-11-18

Added repeated -XL/--exclude-intervals and independent -ixp/--interval-exclusion-padding to CountVariants and VariantsToTable. Shared coordinate-set resolution subtracts normalized padded exclusions from padded inclusions, then selects overlapping records once. Exclusion-only traversal begins with the validated VCF dictionary. Spanning REF/END variants survive when retained territory still overlaps; full removal of territory returns argument exit 1, while nonempty territory with zero variants succeeds. Negative exclusion padding, empty BED and padding without exclusions match measured original behavior. Existing literals, whole contigs and BED3–6 parsing are reused.

Validation: 46 exact fixed-GATK comparisons across both commands and original-generated plain-tree/BGZF indices, including empty territory, separate padding, exclusion-only mode, BED, overlaps and invalid arguments. Three exclusion-only index/output-protection checks pass. Two original dictionary VCF/linear-index wide and split/molten comparisons pass. New unit tests compare subtraction to an independent per-base oracle over record ranges, and test max-i32 endpoints, unknown contigs and empty territory; all 25 unit tests pass. Regressions passed: 18 padding, 17 generated-tree table, 34 plain-linear/BGZF table interval, nine plain-index/count cases plus same-size scan check, five original count fixtures, and eight table safety cases (unsupported intersection replaces the former exclusion rejection). Format, Clippy with warnings denied and release build pass. Full 49 noninterval-count and unrelated genotype suites were not rerun wholesale.

Limits: intersection and additional interval-file formats remain unsupported. Existing signed-coordinate overflow rejection, per-file BED caps and lack of aggregate memory bound remain. Subtraction stores interval fragments, not a per-base genome array. Full-file scanning and index/data association limitations are unchanged; exclusion-only selection still requires a supported index and rejects the unindexed compressed-count extension. Outside-selected-region malformed data can still fail a scan; stricter index checks and stale-index differences remain documented. Existing output is preserved on input/selection failures.

No new dependency, upstream implementation import, Java linking or distribution. Existing LGPL file-specific research attribution, retained licence texts and notices remain unchanged; no blanket licence-compliance or full transitive-audit claim. No external blockers or remote operations. Evidence: exclusion_differential.py, exclusion_safety.py, exclusion_upstream.py and corresponding docs/exclusion-*-results.json reports.

# Milestone 22 — Interval-tree index acceptance — 2026-11-18

CountVariants and VariantsToTable now accept TIDX type 2/version 3 interval-tree indices for plain VCF interval scans, including fixed GATK IndexFeatureFile output. The bounded independent parser checks counts, unique/nonempty contigs, positive signed-i32 coordinates and block sizes, checked byte ranges, complete consumption and existing file-size/version/flags/MD5 restrictions. The 64 MiB index cap is unchanged. Linear per-contig feature-count validation remains intact; tree indices have no feature counts, so those checks are not invented and the limitation is explicitly logged.

New validation: 17 exact original-generated-tree table comparisons, six exact synthetic multi-block comparisons across count/table, two measured stale-coordinate scan-versus-index differences, and 16 Rust malformed-index/output-protection checks. New parser unit coverage tests every truncated prefix plus negative/oversized counts, coordinate errors, offset overflow, trailing bytes and duplicate contigs; all 23 unit tests pass. Existing regressions: nine plain interval/index cases plus same-size scan check, 34 plain-linear/BGZF table interval cases, six index/output-protection cases, five original count fixtures and two original table interval fixtures. Former interval-tree rejection cases now succeed. Format, Clippy with warnings denied and release build pass. Full 49 noninterval count and unrelated genotype suites were not rerun this stage; the changed parser is used only for plain indexed interval input.

Known differences: this adds structural acceptance, not seeking or index/data identity validation. Structurally valid stale coordinates produce zero matches in the tested original indexed query but one correct data-derived match in Rust's disclosed scan. Outside-region malformed data can still fail a Rust scan. Tree blocks do not provide record counts; contig/data correspondence and block-to-record association are unverified. Non-v3/unknown types, nonzero flags and MD5 verification remain unsupported, and validation is deliberately stricter for malformed indices.

Licence/provenance: read immutable HTSJDK 5.0.0 IntervalTreeIndex.java at fb578787cd8aa2f5b3900b0f3150993d5841e013; its own header is LGPL-2.1 (Broad Institute/MIT), recorded in interval-tree-source.json and NOTICE. Independently authored Rust and synthetic fixtures; no upstream Java implementation copied, redistributed or linked, and no new dependency. A root metadata listing returned HTTP 403 and the guessed LICENSE.txt path 404; file-specific licence evidence was successfully retrieved and no root-wide licence assertion is made. These lookups do not block the implemented scope. Existing notices retained, no remote operations or other-project changes.

Evidence: tree_interval_differential.py, tree_index_safety.py and docs/tree-*-results.json. Previous plain_interval_differential.py and table_interval_safety.py expectations now reflect successful type-2 acceptance.

# Milestone 21 — Interval-selected table export and shared input preflight — 2026-11-18

VariantsToTable now supports repeated -L/--intervals literal/BED unions and -ip/--interval-padding through the established interval implementation. Extracted CountVariants interval-aware input/index preparation into vcf_input::prepare and reused it for table traversal; existing CountVariants index checks and extension behavior are retained. Selected records integrate with filter, genotype summaries and split/molten rendering. Original interval overlap semantics include REF spans and END; empty BED and negative padding retain documented behavior.

New evidence: 34 exact table interval comparisons across plain linear-index VCF and standard BGZF/TBI, six index/output-protection cases (four matching failure statuses, one explicit unsupported interval-tree difference, one actual outside-region scan-versus-seek difference), and two original dictionary VCF/linear-index comparisons in wide and split/molten modes. The first synthetic plain run exposed auto-generated interval-tree indices, which are unsupported; successful tests use an independently oracle-accepted synthetic linear index, with the generated interval-tree index retained as an explicit rejected case. Outside-corruption testing asserts the Rust REF-validation diagnostic, avoiding an unrelated index rejection as false evidence.

Regression scope: 49 full CountVariants cases, nine plain-interval/index cases plus same-size scan check, 26 shared-input cases, 12 indexed count interval cases, 16 basic table cases and eight existing table safety checks (the formerly unsupported inclusion interval check now targets unsupported exclusion). Existing documented stricter index/CRC/output-protection differences remain. All 22 unit tests, formatting, Clippy with warnings denied and release build pass. Older complete BED/padding/genotype/sample-map suites were not rerun wholesale; new table cases directly cover BED/padding and combined genotype/split/molten behavior.

Boundaries: this is full scanning, not indexed seeking. Plain TIDX v3 linear indices only; interval-tree types remain unsupported. Index metadata does not establish data identity. Corruption outside selected regions can fail Rust while GATK succeeds via seeking. Exclusions, intersections, other interval formats and unindexed table gzip remain unsupported. Existing output limits and parser restrictions remain documented. No new dependencies, imported implementation or tracked upstream genomic data; existing Apache-2.0 and dependency notices retained. No external blockers, remote operations or other-project modifications.

Reproducible evidence: table_interval_differential.py, table_interval_safety.py, table_interval_upstream.py and their docs/table-interval-*-results.json reports. The original upstream input/linear-index hashes use the existing assets manifest.

# Milestone 20 — Genotype summary fields — 2026-11-18

Added VariantsToTable HET, HOM-REF, HOM-VAR, NO-CALL, VAR, NSAMPLES and NCALLED. Uses allele-index identity and the existing genotype validation path; supports haploid/polyploid, phased, symbolic and multisample calls. Counts describe the original site and repeat in split output, including molten rendering and combined per-sample exports. No-sample sites yield zeros. Partial and unavailable calls do not enter HET/HOM-REF/HOM-VAR/NO-CALL, while NCALLED is total minus fully uncalled; this measured behavior is explicitly documented. NSAMPLES alone preserves upstream lazy parsing without decoding invalid GT.

New evidence: 27 frozen original-executable comparisons (24 exact, three matching failure codes with intentional output-preservation differences), three explicit duplicate-GT/sample and nonfinite-GQ rejection/protection cases, six original hash-verified VCF/indexed-BGZF wide and split/molten comparisons. Existing regressions: 23 genotype, 23 array, 16 basic table, 29 derived-property and five original count cases. All 22 existing Rust unit tests, formatting, Clippy with warnings denied and release build pass. Older full CountVariants, dedicated split/molten and sample-map suites were not rerun wholesale; new cases exercise summary split/molten paths. Reports and scripts use the genotype-summary / genotype_summary prefix.

Limits remain: duplicate GT keys in decoded summaries and duplicate sample names are explicitly rejected; no full HTSJDK malformed-genotype/header or arbitrary FORMAT parity. QUAL and SAMPLE_NAME getters remain unimplemented, as do other documented unsupported formats/options. NCALLED is not a strict fully-called sample count. No new dependency, copied implementation or tracked genomic input data; fixed Apache-2.0 source/licence hashes rechecked in genotype-summary-source.json, existing notices retained. No external blockers or remote operations; work isolated to this project.

# Milestone 19 — Derived variant properties — 2026-11-18

Added reusable original-site allele property calculation and exposed VariantsToTable TYPE, EVENTLENGTH, TRANSITION and MULTI-ALLELIC. Supports SNP/MNP/indel/symbolic/mixed classification, signed maximum event length with first-ALT tie behavior, biallelic transition classification and multi-ALT status. Symbolic ALT length is zero and star length is one, matching the measured oracle. Built-in getters override same-name INFO; split and molten rows retain original-site properties.

Validation: 29 frozen GATK 4.7.0.0 comparisons passed (28 exact output/stdout/exit matches, one intentional preservation of existing output on a late missing-field failure). Five explicit malformed/unsupported-input protection cases passed. Six original small-fixture comparisons passed byte-for-byte (ordinary VCF, original indexed BGZF and dictionary VCF, each in wide and split/molten mode); jar and input hashes checked, tracked real-output evidence contains hashes only. Regressions: 16 basic table, 18 split, 15 molten and five original count cases passed, plus eight existing table safety checks. All 22 existing unit tests, fmt, Clippy with warnings denied, and release build passed. Older full CountVariants, genotype-array and sample-map suites were not rerun wholesale; those implementations are unchanged.

Boundaries: derived values describe the original site even when rows are split; symbolic EVENTLENGTH is not END/SVLEN or biological structural-variant size. Breakends and mixed missing ALT lists remain explicitly unsupported for these properties. QUAL, genotype summary counts, broader format validation and the remaining GATK commands are not implemented. Existing index-consistency and full-scan limitations remain.

No new dependency or imported implementation. Rechecked pinned table source and retained Apache-2.0 licence hashes in variant-properties-source.json. Existing notices and fixture provenance retained. No external blockers, remote operations or other-project changes. Reports: variant-properties-differential-results.json, variant-properties-safety-results.json and variant-properties-upstream-results.json; scripts of corresponding names reproduce them.

# Milestone 18 — GetSampleName SAM-header slice — 2026-11-18

Added the fourth command, expanding into SAM input: single local uncompressed UTF-8 SAM header, ordered distinct RG/SM sample names, optional Java-compatible URL encoding, no trailing output newline and empty success stdout. Actual GATK behavior allows multiple distinct samples, missing SM rendered as null, and duplicate RG IDs; this behavior was measured rather than inferred from tool prose.

New validation: 22 fixed-jar differential cases, 19 exact output/stdout/exit matches, one intentional error-output preservation difference for missing-SM URL encoding, and two explicit stricter malformed-header rejections (unknown header record and RG missing ID preceding a valid RG). Eight Rust-only unsupported-format, malformed-header, 8 MiB limit and output preservation tests pass. Recorded CLI failures, raw and encoded Unicode/special characters, missing/empty samples, duplicate tags/IDs/names, multiple samples, CRLF, program/comments and ignored malformed alignment body. Existing 22 unit tests pass; fmt, Clippy with warnings denied, and release build pass. Regressions passed: 16 table cases, five original upstream count fixtures and 25 VCF sample-map cases, retaining their previously documented differences. Full CountVariants and all older table feature suites were not rerun this stage; their implementation was unchanged. Evidence: docs/sam-sample-differential-results.json and docs/sam-sample-safety-results.json. No external blockers.

Limits: no BAM/CRAM, gzip, URI, multi-input/header merging or complete HTSJDK validation. Header validation intentionally rejects some inputs its lenient parser recovers from. This is a bounded header-only slice, not whole-command compatibility. No new dependencies; immutable source and Apache-2.0 licence verified and recorded. No remote operations or other-project modifications.

# Milestone 17 — MakeVcfSampleNameMap command slice — 2026-11-18

Added a third real command, targeting Picard 3.5.0 bundled with fixed GATK 4.7.0.0. Reads single-distinct-sample VCF 4.0–4.2 headers from local plain/gzip/BGZF files and writes path-first TSV with no header. Repeated input paths collapse; duplicate samples on distinct paths remain and warn. Modern -I/--INPUT/-O/--OUTPUT and INPUT=/OUTPUT= forms are supported. Picard argument errors reproduce exit 4 and Tool returned: 1; data/header failures exit 3. Invalid variant body text is deliberately not parsed.

New optional-index probes prevented an incorrect assumption: no index is required, but an existing compressed .tbi is consulted by upstream. Rust validates present TBI via the shared layer; ordinary plain .idx is ignored. Tests include valid BGZF/TBI and corrupt sidecars. Shared decoder documentation now distinguishes complete traversal from intentional header-only consumption; existing command logic is unchanged.

Validation: 25 official comparisons pass (24 exact output/stdout/status, one explicitly classified path-order-only difference). Rust sorts paths; Java HashMap iteration is unspecified. Actual outputs are retained and the runner permits only complete-line permutations for this exception. Five resource/unsupported-input protection checks pass. Regressions passed: 26 shared-input cross-command cases with their existing CRC deviations, 16 table cases, five original CountVariants fixtures and 22 Rust unit tests. Format, Clippy with warnings denied and final release build pass. The full 49-case count suite was not rerun; count implementation was not changed.

Scope: local UTF-8 headers only, 8 MiB per-header and 64 MiB output limits; no complete structured-header grammar, URI/BCF/file-list support, generic Picard options, full body/trailer integrity validation or global memory cap. Existing-index checks retain standard-BGZF and stricter-CRC limitations. Output-write failure can still leave partial output. Inventory marks all three commands partial.

Licensing: discovered and retained Picard's separate MIT root licence (Broad Institute 2017–2021), rather than assuming GATK Apache applies to all components. Source and licence verified against immutable Picard commit a53d7ebd975606b79ca0eaddb7bf93f555ec4db4; URLs/hashes in sample-map-source.json and original notice in third-party-notices/PICARD-3.5.0-LICENSE.txt. Rust implementation/fixtures are independently authored; no Java implementation copied, new Rust dependencies, external datasets or binary redistribution. NOTICE updated. Existing project Apache licence and broader dependency-review limitations remain.

Local-only commit; no remote operations, other-project modifications or external blockers. Evidence: tests/sample-map-cases.json, sample-map-differential-results.json and sample-map-safety-results.json; commands in tests/README.md.

---

# Milestone 16 — shared VCF input and compressed table export — 2026-11-18

Extracted file opening/magic detection, bounded first-member preflight, structural TBI checks and full multi-member decoding into src/vcf_input.rs, used by both CountVariants and VariantsToTable. Table export now accepts indexed standard BGZF, including INFO/genotype, split and molten modes. Fixed a newly verified CountVariants acceptance gap: ordinary gzip with a readable index now exits 3 like GATK. The explicit CountVariants-only unindexed extension remains unchanged. Count interval metadata checks and full-scan semantics are retained.

Validation passed: 26 new cross-command comparisons over 13 fixtures (20 exact, six deliberate stricter CRC rejections). Fixed GATK accepted the tested first/later BGZF CRC and TBI CRC mutations; Rust rejects them with exit 3 and preserves outputs. Other cases include plain/BGZF success, rich compressed genotype/INFO split+molten output, missing index, ordinary indexed gzip, compressed-empty/malformed indices and truncation. Actual output bytes/stdout/error codes and diagnostics are recorded. Every Rust failure checks prior output preservation.

Regressions passed: full 49 CountVariants cases; 12 compression cases including explicit-extension expectations; seven index cases with their existing documented deviations; eight compressed output checks; 12 interval comparisons and 12 interval protection checks; 16 plain table and 15 molten comparisons; eight table protection cases; five original upstream small count fixtures; 22 Rust unit tests. Format, Clippy with warnings denied and release build pass. Prior table suites not listed here were not rerun wholesale; the new rich compressed fixture exercises combined field and rendering paths end-to-end.

Remaining: TBI association/offset identity and indexed seeking are not implemented; only standard BGZF prefix layout is supported; table intervals, BCF/remote input and its unindexed extension remain unsupported. Existing strict-index differences and bounded preflight error-precedence limitations remain explicit. Per-line/decompression resource limits are not comprehensive. This does not imply full command or input-format compatibility.

No new dependencies, imported upstream implementation, external genomic data or licence changes. Shared flate2/index logic uses the same locked crates and retained notices. Local-only stage, no remote operations or other-project changes; no external blockers.

Evidence: scripts/shared_input_differential.py, tests/shared-input-cases.json and shared-input-differential-results.json. The former compressed table safety check now explicitly tests missing-index rejection.

---

# Milestone 15 — molten long-table output — 2026-11-18

Added --moltenize/-moltenize with optional true/false: fixed RecordID/Sample/Variable/Value columns, site fields before sorted-sample genotype fields, duplicate requested fields and empty values preserved. Record IDs count records passing the filter, not emitted long rows. Split rows share IDs; reference-only records that produce no split rows still consume an ID. Default wide output and existing field extraction remain unchanged.

Validation passed: 15 new official comparisons (13 exact outputs and two matching missing-data errors with deliberate destination preservation); three same-fixture resource checks (wide success, molten limit, molten+split limit). Regressions: 18 split, 23 genotype, 23 array, 27 INFO and 16 standard table comparisons; three split, five genotype, eight table and eight INFO protection checks; array output-limit protection; five original small CountVariants fixtures; 22 Rust unit tests. Format, Clippy with warnings denied and release build passed. CountVariants implementation is unchanged; its full 49-case report remains historical rather than newly rerun.

Limits: 64 MiB staged output also applies to temporary wide/split rows; no full input/peak-memory budget or streaming commit. Signed-64 record-ID overflow is rejected rather than wrapped. Supported input formats, field subset, header/genotype parsing restrictions and earlier intentional error/output differences remain. Molten output does not add compression, intervals, allele-specific arguments or new annotations.

No new dependencies, imported source implementation, external datasets or licence changes. Fixed-version source provenance and existing Apache/third-party notices retained. Local commit only; no remote operations, no other-project changes and no external blockers.

Evidence: tests/molten-cases.json, molten-differential-results.json and molten-output-safety-results.json; reproduction commands in tests/README.md.

---

# Milestone 14 — multi-allelic table rows and symbolic GT correction — 2026-11-18

Added --split-multi-allelic/-SMA with optional true/false. Each ALT becomes a table row; standard site fields/GT repeat, while INFO and AD/PL lists split only when actual element count equals ALT count. This deliberately follows the observed runtime list rule rather than inferring Number=A/R/G semantics or remapping genotypes. Reference-only ALT dot emits no rows after field validation. Corrected an independently observed GT rendering difference: symbolic alleles have empty base strings in genotype text while ALT retains symbolic display strings; spanning deletion * remains *.

Validation passed: 18 new pinned-oracle comparisons (15 exact successes, three matching errors with explicit output-preservation differences), including empty list elements, AD/PL splitting, false/alias modes, valid/invalid no-ALT records, symbolic/default GT, empty input and late missing data. Three explicit mixed-missing-ALT/unsupported-option/expansion-limit protection checks pass. Regressions: 23 genotype, 23 array, 27 INFO, 16 standard table comparisons; five genotype, eight table and eight INFO protection checks; array output-limit protection; five original small CountVariants fixtures; 22 unit tests. Format, Clippy with warnings denied and release build pass. CountVariants implementation remains unchanged; the full 49-case report was not rerun in this table-only stage.

Remaining: -ASF/-ASGF, molten output, FORMAT beyond the current five fields, full header/genotype/malformed-input parity, table compression/intervals and all previously recorded CountVariants index/format differences. Mixed missing ALT such as C,. is explicitly rejected in split mode. Input line/array memory is not globally bounded; output amplification is limited to 64 MiB. This is table extraction and not biallelic VCF/genotype decomposition. No complete compatibility claim.

Existing fixed upstream source provenance and Apache/third-party notices retained; no new dependencies, imported implementation or external datasets. Local commit only; no remote repository operations, no external blockers, and no other-project changes.

Evidence: tests/split-cases.json, split-differential-results.json, split-safety-results.json and reproducible scripts documented in tests/README.md.

---

# Milestone 13 — AD/PL genotype arrays — 2026-11-18

Added -GF AD and -GF PL on the existing multi-sample table path. Signed i32 arrays normalize textual spelling and preserve element order. Official probes established that invalid/empty/partial-dot/overflow elements make the entire array missing; default output is NA and -EMD produces exit 2. Wrong-length arrays and negative values are accepted like the observed oracle. Duplicate invalid arrays clear the earlier value, while a whole dot skips the occurrence. These behaviors are documented as extraction semantics, not biological/data-validity guarantees.

Validation passed: 23 new official array cases (21 exact successes and two matching missing-data errors with deliberate output protection); a separate actual array-output 64 MiB limit/protection test; 23 prior genotype cases; 27 INFO cases; 16 standard table cases; five genotype, eight table and eight INFO protection checks; five original upstream CountVariants fixtures; 22 Rust unit tests. Format, Clippy with warnings denied and release build passed. CountVariants implementation was untouched; its full 49-case report remains from milestone 12 and was not rerun this stage. Current count regression uses the original five fixtures plus unit tests.

Remaining: FORMAT fields beyond GT/DP/GQ/AD/PL, genotype schema/cardinality validation, non-ASCII sample names, full malformed-input parity, compression/intervals for table export and all previously documented CountVariants differences. No configurable input-array/line memory bound; only output size is capped. Unsupported-field safety checks now target FT rather than AD.

This is a local-only stage: existing history/work preserved, no remote lookup/creation/push or repository-link request. No external blockers. Earlier publication handoff history is retained with an explicit current-scope note. No dependencies, licences, imported implementations or external datasets changed.

Evidence: tests/array-cases.json, array-differential-results.json and array-output-safety-results.json; runnable scripts and documented restrictions in tests/README.md and COMPATIBILITY.md.

---

# Milestone 12 — multi-sample GT/DP/GQ export — 2026-11-18

Added -GF/--genotype-fields GT, DP and GQ, alone or alongside site/INFO columns. Samples sort by ASCII name, spaces normalize in headers, and requested genotype field order/duplicates are retained per sample. GT exports actual allele strings with phase/ploidy and allele order; DP/GQ normalize numeric values with observed missing and rounding behavior. Shared header events expose sample names without changing CountVariants counting/index behavior.

Validation: 23 official genotype cases pass (17 exact table/stdout/status comparisons and six matching error codes with deliberate existing-output protection differences). Includes no-sample, late malformed DP and parser look-ahead output behavior, not just happy paths. Five explicit unsupported-limit protection checks pass. Regressions pass: 27 INFO, 16 standard table, eight table safety, eight INFO safety, all 49 CountVariants, 15 multi-interval plus stale-index check, five original upstream small cases and 22 Rust unit tests. Format, Clippy with warnings denied, release build and Python runner syntax checks pass. The temporary execution-server disconnect recovered; the failed implementation attempt was confirmed not to have executed before retry.

Limits: genotype fields beyond GT/DP/GQ (including AD/PL/FT), non-ASCII/duplicate sample names and non-finite/out-of-i32-range GQ are explicitly unsupported. Other FORMAT attributes may be present but are not decoded/validated; full genotype/header malformed-input parity remains open. Filtered records are not genotype-decoded unless emitted. Existing INFO, breakend, compression, interval, output-buffer/memory and CountVariants index differences remain documented. No whole-command/full-project compatibility claim.

User additionally requested pushing to a newly created private repository and retaining GATK licensing. LICENSE was verified byte-identical to the fixed upstream file; retained oracle-notice hashes were verified. No new dependencies or imported implementation; official binaries/downloaded source/data remain ignored and untracked. No remote push occurred: local remote is unset and the exact private repository URL is still required (asked the user; available GitHub lookup did not identify a destination). See PRIVATE-REPOSITORY.md. This missing destination is the only remaining handoff blocker; no approval denial occurred.

Evidence: genotype-differential-results.json, genotype-safety-results.json and tests/genotype-cases.json. No other-project changes or repository creation.

---

# Milestone 11 — VariantsToTable INFO extraction and missing values — 2026-11-18

Added exact INFO field selection with text-preserving values, comma lists, flags, undeclared attributes, duplicate-key behavior and --error-if-missing-data/-EMD. Actual official probes established that numeric spelling is retained; absent values, explicit dot and empty values are distinct; declared Flag =0 is skipped. Standard getters take precedence over INFO collisions. A shared metadata event exposes headers to the table exporter without changing CountVariants validation/index logic.

Evidence: 27 INFO official differential cases pass (23 exact and four matching error codes with explicit output-preservation differences), including escaped header descriptions and late missing data. Eight new schema/key/resource rejection checks preserve existing output. Existing 16 table comparisons and eight table safety tests pass, with the former INFO rejection test updated to wildcard rejection. All 49 CountVariants comparisons, 15 multi-interval comparisons plus stale-index check, five original small upstream fixtures, and 22 Rust unit tests pass. Format, Clippy with warnings denied, Python runner syntax checks and release build pass. Oracle regression invocations disabled JVM perfdata files to prevent the previously recorded environmental stdout warning; no GATK processing options or actual stdout comparisons were altered.

Scope remains partial: textual extraction rather than INFO type/cardinality validation; wildcard/derived fields, genotype extraction, automatic discovery, split/melt, breakends, compression and intervals remain unsupported in VariantsToTable. INFO schemas have explicit restrictions including no duplicate definitions and a 4096-definition limit. Output remains staged up to 64 MiB, but individual line lengths and overall memory are not comprehensively bounded; output I/O failures can leave partial data. Diagnostic messages and official partial-table side effects are not replicated. CountVariants index/data identity, seeking, unsupported-format and coordinate-overflow differences remain documented unchanged.

No new dependencies, imported upstream implementation, redistributed datasets, other-project edits or remote changes. No external blockers. Evidence: info-differential-results.json, info-safety-results.json, tests/info-cases.json; reproduction commands and exact boundaries in tests/README.md and COMPATIBILITY.md.

---

# Milestone 10 — first VariantsToTable slice — 2026-11-18

Expanded beyond CountVariants with a real TSV exporter: explicit CHROM, POS, ID, REF, ALT, FILTER fields, ordering/duplicates and filtered-record switch. Factored the existing validator into a shared streaming visitor without changing CountVariants selection/index logic. New table output is staged in memory (64 MiB limit) so parsing failures preserve existing destinations. No new dependencies or copied upstream implementation; fixed-source provenance recorded in table-source.json.

Validation: 16 pinned GATK table comparisons, 13 exact output/status matches and three intentional failure-output-preservation differences with matching exit 3. Representative official/Rust error messages are recorded, not claimed identical. Eight Rust-only unsupported/limit protection checks pass. Existing 22 unit tests, 15 multi-interval comparisons plus stale-index scan check, and five original upstream small count fixtures pass. CountVariants full 49-case run had 48 exact matches and one official-JVM stdout perfdata lock warning; that same case passed an isolated retry. Both original failure and retry evidence are retained in differential-results.json and count-regression-retry-results.json, rather than hiding the environmental event. Format, Clippy with warnings denied and final release build pass.

Limited to uncompressed local VCF and the six named fields. No QUAL/INFO/genotype extraction, automatic discovery, split/melt, breakends, compression or intervals in VariantsToTable. Shared parser malformed-input limitations remain; individual line lengths are unbounded and I/O write failures can leave partial output. CountVariants remains partial: indexed seeking, comprehensive index/data identity checks, unsupported index/interval types and the documented coordinate-overflow deviation are unresolved. Both commands are marked partial in the inventory.

No external blockers, other-project modifications, new dependencies or remote repository changes. Next useful work: typed INFO extraction with missing-value behavior and dedicated parser tests, or shared compressed-input infrastructure, each characterized against the pinned oracle first.

---

# Milestone 9 — interval padding and misleading-input boundaries — 2026-11-18

Added -ip/--interval-padding for literal and BED interval unions, including plain VCF/linear IDX and BGZF/TBI. Negative values are no-ops like the observed upstream; original interval validity is checked first. Selection remains per-record and does not double count padded overlaps.

Observed important exception: GATK 4.7.0.0 counted all five records, including another contig, for -L 1:10-10 -ip 2147483647. Rust rejects padding+selected-contig-length overflow with exit 2 before output. This is an explicit correctness-oriented deviation, not exact compatibility. No attempt is made to reproduce that broadening.

BED metadata review found no acceptance bug in the tested score/strand cases: upstream also ignores those malformed metadata fields during interval loading. Ten additional cases now preserve that behavior rather than imposing new restrictions.

Validation passed: 22 unit tests; 18 padding expectation cases (17 exact/1 explicit overflow rejection); three padding argument/output protection cases; 32 exact BED comparisons; eight BED safety checks; 15 multi-interval regressions; five exact original small GATK 26/14 cases. Format, Clippy with warnings denied and release build passed. Cargo files unchanged; no dependency/licence changes or imported external code.

Remaining: exclusion/intersection rules and exclusion padding; unsupported interval/index formats; full index/data identity checks and indexed seeking. Per-file resource limits are unchanged; there is no aggregate multi-file budget. No external blockers, other-project changes or remote repository changes.

Evidence: padding-differential-results.json, padding-safety-results.json, expanded bed-differential-results.json; fixtures in tests/padding-cases.json and tests/bed-cases.json.

---

# Milestone 8 — local BED interval files — 2026-11-18

-L/--intervals now accepts local uncompressed UTF-8 .bed files with 3–6 columns, zero-based/end-exclusive conversion, comment/track/browser lines, and union with other BED files or literals. Each file is limited to 8 MiB and 100,000 intervals. Empty BED contributes no intervals; with no other selection it counts all records like GATK, and explicitly explains that behavior on stderr.

Validation passed: 21 unit tests; 22 exact official BED comparisons including ordinary VCF/linear IDX and BGZF/TBI; eight Rust-specific unsupported/corrupt/resource-limit output-protection cases; 15 literal/multi-interval regressions; five exact original small upstream cases (26/14); 12 existing interval rejection/output-protection checks. Format, Clippy with warnings denied and release build passed. No dependency or license-scope changes; all new fixtures and implementation are newly authored.

Still unsupported: compressed BED, BED7–12 block semantics, other interval-file formats, remote sources, non-union interval rules. Optional BED name/score/strand metadata is ignored rather than fully validated. There is no global multi-file resource budget. All previous full-scan, partial index/data consistency, unsupported index-type and malformed-VCF restrictions remain in effect. No external blockers and no changes to other projects or remote repositories.

Evidence: bed-differential-results.json, bed-safety-results.json, tests/bed-cases.json; reproduction commands and scope in tests/README.md and COMPATIBILITY.md.

---

# Milestone 7 — plain VCF linear indices and partial consistency checks — 2026-11-18

Plain VCF interval unions/whole-contig selections now support adjacent TIDX v3 type-1 linear .idx files. The bounded parser validates structure, block monotonicity/file bounds and indexed file size. A full scan checks per-contig record totals against index metadata before publishing output. Nonempty MD5, nonzero flags, legacy blocks and other index types/versions are explicitly rejected. The automatic GATK index builder can choose interval-tree indices; those remain unsupported.

Original small upstream cases now all match: VCF/BGZF/dictionary inputs return 26; original dictionary plain VCF with -L 1 returns 14; the BGZF conversion also returns 14. All output files are digit-only, without newline.

Validation passed: 19 unit tests; nine new plain-index expectation cases (six exact, two stricter consistency rejections, one unsupported index type); output preservation on every Rust failure; same-size/same-count changed-content scan/disclosure check; five exact upstream small cases; 49 existing count regressions; 15 multi-interval BGZF comparisons; 12 interval rejection/protection checks. Format, Clippy with warnings denied and release build passed. No dependency changes.

Limits: partial metadata consistency is not content identity. Equal-size/equal-count changes and plausible but wrong offsets can pass; actual counts come from the full data scan, not index seeking. Paths/timestamps are deliberately not binding. BGZF/TBI remains structurally checked without equivalent data-association checks. Indexed seeking, interval-tree/other Tribble variants, CSI and complete malformed-input parity remain open. Source-format references carry LGPL-2.1; URLs/hashes and scoped provenance are documented, with no upstream implementation copied or redistributed. No external blockers, other-project edits or remote changes.

Evidence: plain-interval-differential-results.json, plain-scan-semantics-results.json, upstream-countvariants-results.json and tribble-format-sources.json.

---

# Milestone 6 — interval unions and upstream small fixtures — 2026-11-18

Repeated -L/--intervals now selects a normalized union, with no double counting when one record intersects several ranges. Real duplicate records count separately. Whole-contig shorthand (-L 1) works in BGZF/TBI scan mode; all original members are validated so merging cannot hide an invalid explicit range. Each interval invocation discloses full scanning and the absence of index/data offset validation on stderr.

Validation passed: 18 unit tests including exhaustive comparison of normalized union versus a naive union; 15 new exact official multi/whole-contig cases; 12 existing exact single-interval comparisons; 12 multi-interval rejection/output-preservation checks; a stale-index full-scan count/disclosure check; 49 original count-boundary regressions. Format, Clippy with warnings denied and release build passed. No dependency changes.

Supplemental original upstream coverage: plain VCF, BGZF and dictionary VCF each return 26 with exact digit-only output files. Original dictionary plain VCF with -L 1 remains explicitly unsupported (Rust exit 2; official count 14). Converting that same dictionary data to BGZF with a newly generated official TBI yields exact count 14 in both. Report: five expectation checks, four exact and one explicit unsupported case, not five parity passes. Small fixture hashes/provenance recorded; contents remain ignored and undistributed. Large dbSNP case not run.

Remaining: plain-VCF/Tribble interval path, interval files, intersection/exclusion/padding options, indexed seeking, index/data consistency detection, full malformed-input parity. Scanning prevents stale offsets from changing the scan count but does not detect all stale indices. No external blockers; no other project or remote repository changes.

Evidence: multi-interval-differential-results.json, multi-interval-safety-results.json, upstream-countvariants-results.json; instructions and licence scope are in tests/README.md and DEPENDENCIES-AND-LICENSES.md.

---

# Milestone 5 — single interval scans — 2026-11-18

Added one -L/--intervals contig:start-end on standard BGZF plus TBI. Closed-coordinate overlap includes deletion REF spans and INFO/END blocks. Intervals are checked against simple positive-length VCF contig dictionaries. Counting performs a complete scan, so it does not trust index chunk offsets for results; it does not provide indexed random access.

Explicitly rejected: multi-interval arguments, interval files and shorthand, plain/ordinary gzip interval input, combining -L with the unindexed extension, unsupported/missing/duplicate contig metadata, duplicate END and records outside dictionary bounds. Full scanning may reject malformed records outside the selected interval; upstream index seeking may not visit them. This stricter behavior and other remaining parser limits are documented.

Validation passed: 15 unit tests; 12 new exact official interval comparisons; 12 new Rust-specific rejection/output-preservation tests; 49 existing counter differential cases; 12 exact default compressed comparisons plus extension checks; seven index checks (five exact/two documented stricter) plus extensions; eight compressed-output protection checks. Format, Clippy with warnings denied, release build and diff whitespace checks passed. Cargo.toml and Cargo.lock unchanged; no new dependency or third-party code imported.

Remaining: interval files/multiple ranges and standard interval set options; indexed seeking; index/data consistency; complete dictionary/header, genotype and allele semantics; broader damaged-input parity. Valid tested data produces reference-matching counts, but finite tests do not establish general GATK compatibility. No external blockers and no changes to other projects or remote repositories.

Evidence: interval-differential-results.json and interval-safety-results.json. Commands, supported syntax and failure behavior: tests/README.md and COMPATIBILITY.md.

---

# Milestone 4 — default index compatibility — 2026-11-18

Default compressed CountVariants now requires an adjacent readable TBI and validates its gzip integrity and standard VCF table structure. Missing index returns 2; tested malformed index returns 3. Bounded first-member preflight matches the tested small-file compressed error precedence. The previous six compressed-default differences are resolved: all 12 compressed default cases now match the fixed GATK oracle exactly.

The former unindexed behavior requires explicit --rust-allow-unindexed-compressed, which bypasses index requirements and validation. Extension behavior is tested separately on 12 compressed and seven index cases. It is not a GATK argument.

Validation: 13 unit tests; 49 existing official differential cases; 12 exact compressed default comparisons; seven index expectation checks (five exact, two explicitly stricter rejections for empty/bad-CRC indices); eight compressed-error output preservation checks. Index failures also preserve existing output. All passed. Format, Clippy with warnings denied, release build and diff whitespace checks passed. Cargo dependencies and license obligations are unchanged; the TBI parser is newly authored from the format specification.

Remaining: no interval queries or indexed random access; no index/data freshness or virtual-offset consistency checks; no CSI/Tribble; no complete HTSJDK initialization/error parity. TBI decompressed data is capped at 64 MiB. The tested upstream accepts empty/bad-CRC indices whereas Rust rejects them; this remains an intentional stricter validation difference, not exact compatibility. No external blockers; other projects and remote repositories unchanged.

Evidence: compressed-differential-results.json, index-differential-results.json, compressed-output-safety-results.json. Reproduction and limits are in tests/README.md and COMPATIBILITY.md.

---

# Milestone 3 — compressed VCF — 2026-11-18

Implemented streaming gzip/multimember gzip and sequential BGZF CountVariants, with CRC/ISIZE trailer checks through EOF before output. flate2 1.1.11 uses its pure Rust backend; six external crates are locked, with license texts and hashes retained. Upstream GATK remains pinned to 4.7.0.0.

Validation: 10/10 unit tests; 49/49 existing official differential cases; 12/12 compressed per-engine expectation checks (6 exact matches, 5 explicitly documented unindexed-reading extensions, 1 trailing-junk error-code difference); 4/4 existing-output preservation checks. Three indexed BGZF comparisons match exactly, including 10,000 records and cross-block records. Format, Clippy with warnings denied, release build and diff whitespace checks passed.

Important compatibility boundary: GATK requires an index for .vcf.gz by default; Rust reads sequentially without consulting an index. This is an intentional extension, not full compressed-engine parity. BGZF BSIZE/virtual offsets, index validation, interval queries, BCF and resource budgets remain unimplemented. Dependency review is not an advisory/security scan. No external resource blockers remain for this stage; no other project or remote repository was changed.

Evidence: compressed-differential-results.json, compressed-output-safety-results.json, rust-dependencies.json; reproduction commands are in tests/README.md.

---

# Milestone 2 — parser boundaries — 2026-11-18

Completed and validated: reject invalid REF/ALT and duplicate concrete alleles (including REF); validate INFO/END integer range and END >= POS; match tested upstream QUAL sentinel/nonfinite acceptance; use upstream exit 3 for tested malformed record errors. No external Cargo dependencies were added; upstream hashes and license scope are unchanged.

Evidence: 8/8 unit tests and 49/49 official differential cases passed, including 32 newly authored boundary fixtures. cargo fmt --check, Clippy with warnings denied, release build and git diff --check passed. Differential tests now compare fresh output-file bytes/presence for failures as well as successes. Fixed expected codes additionally guard the boundary fixtures. See differential-results.json and tests/boundary-cases.json.

Remaining: gzip/BGZF, interval/index support, other commands, complete HTSJDK ALT/INFO/FORMAT/genotype semantics, lexical numeric edge cases, exact diagnostic messages, existing-output/I/O side effects and complete dependency license mapping. No external resources blocked this milestone. The next useful step is audited compressed input and interval infrastructure, with further parser cases alongside it.

---

# Milestone 1 — 2026-11-18

Completed: isolated Rust project; GATK 4.7.0.0 pinned by commit and binary/archive hashes; 308-command public runtime inventory; initial dependency/license review with original embedded notices; independent streaming CountVariants implementation; local release executable; reproducible differential test runner.

Validation: cargo fmt --check passed; cargo clippy --all-targets -- -D warnings passed; 6/6 unit tests passed; 17/17 official GATK differential cases passed after correcting stdout and exit-code differences. Release binary smoke test returned the expected count. Detailed results: differential-results.json. Environment: Rust/Cargo 1.100.0; Java 21 (upstream tests its Java build on Java 17).

This milestone is a tested functional slice, not a complete rewrite. Only CountVariants local uncompressed VCF subset is implemented. Compression, intervals, full parser parity, other tools and full dependency license mapping remain open. No remote git repository was created and no existing project was changed. There is no perpetual background worker; this is a saved, runnable project checkpoint.

Next actionable milestone: expand parser/error/VCF-version coverage and adopt an audited BGZF/VCF/index implementation, then add interval traversal with oracle tests. See COMPATIBILITY.md for the broader sequence.
