Current note: the historical assessments below remain evidence of their recorded stages, not current command counts. A separate [explicit isolated-SNP HaplotypeCaller experiment](HAPLOTYPE-EXPERIMENTAL.md) now wraps the previously validated unpaired single-site producer. This does not satisfy all general caller gates or reopen denied integrations.

# Calling-path release gates — milestone 98

This checklist maps actual code to acceptance work, not a completion percentage. `src/main.rs` registers eleven partial tools: CountVariants, VariantsToTable, MakeVcfSampleNameMap, GetSampleName, CountReads, FastaReferenceMaker, Pileup, SelectVariants, VariantFiltration, GatherVcfs and IndexFeatureFile. Their restrictions remain in `--help` and COMPATIBILITY.md. **HaplotypeCaller is not registered.** Examples, ignored tests and original Java probes are not additional public upstream tools.

| Actual path | Current evidence | Required before promotion |
|---|---|---|
| `examples/read_clipping.rs`, `disjoint_clipping.rs`, `fragment_quality.rs`, `bam_fragments.rs` | Restricted CIGAR, quality and mate components | One common read-preparation sequence; complete-call checks of filtering, adapter/soft/hard clipping and mate overlap ordering; reject unsupported CIGARs/orphan mates before output. Whole-gap removal does not establish touching-gap behavior. |
| `examples/activity*.rs`, `snp_activity_regions.rs` | Evidence, posterior, smoothing and core components | Independent BAM inputs, stable cores under streaming and interval partitioning, including contig boundaries. No externally supplied probability TSV in a BAM command. |
| `examples/read_threading.rs`, `assembly_paths.rs`, `aligned_candidates.rs`, `haplotype_alignment.rs`, `haplotype_events.rs` | Bounded graphs and candidate/event construction | Define repeats/cycles/pruning/retries; reproduce candidates or refuse whole regions. Resolve indel-aware trimming/merging and ownership. No original candidates or site hints. |
| `examples/pairhmm.rs`, `caller_quality.rs`, `pcr_error.rs`, `candidate_likelihoods.rs`, `likelihood_postprocess.rs`, `diploid_genotype.rs`, `candidate_genotype.rs`, `multi_site_genotype.rs` | Numerical components on supplied evidence | Exact advertised final fields from independent BAM/FASTA; rounding, low depth, allele ordering, noninformative reads and excluded multiallelic cases. Numerical component agreement alone is insufficient. |
| `examples/experimental_vcf.rs` | Bounded renderer | Independently validated evidence, sample/header/reference checks and failure-atomic output. No fabricated confidence or annotation fields. |
| `examples/bam_experimental_vcf.rs` | Restricted single-site bridge with partial/paired/indexed options | Combine with activity/assembly flow; prove BAI/CSI/full-scan agreement for the combined caller, stale/corrupt index handling and boundary mates. CountReads/Pileup index support does not prove this gate. |
| `examples/bam_multi_region.rs` | Small-contig SNP experiment | Use common verified preparation, enforce resource/input limits, deterministic ordering and complete unique ownership; no partial result on failure. |
| `tests/bam_mixed_candidate_audit.rs` | Fixed-window mixed-event audits and historical diagnostics | Clearly separate oracle-fed component paths from independent ones. Only independent activity/attachment and event ownership can be promoted. |
| `tests/bam_activity_candidate_audit.rs`, `bam_indel_activity_audit.rs` | Independent varied-span activity and clipping | Consolidate duplicate adapters without changing tested admissions/refusals; expand neighboring-core and larger-input evidence. |
| `tests/bam_ownership_audit.rs`, including `GATK_RS_OWNERSHIP_DISJOINT_CLIP=1` | Unique ownership and explicit whole-gap-outside-window clipping | Resolve or exclude normalized-owner transfers, touching-gap cuts and indel merges; prove interval partition invariance. Environment-driven ignored tests are not a supported CLI. |

## Gate for a new explicitly experimental command

Current status: **not ready**. All these gates must pass together:

1. One independent library flow, reused by the public entry, requiring only documented BAM/FASTA/interval inputs. Verify it runs without Java/oracle files on PATH.
2. A frozen, enforced input contract for samples, ploidy, alleles, CIGARs, pairing, repeats, reference/index formats and resource limits. Unresolved ownership must error, never return a misleading empty VCF.
3. Same-input complete GATK 4.7.0.0 comparisons for regions, candidates, prepared reads and every advertised VCF field; independent positive/negative fixtures, boundary/mixed events, both models and representative larger nonpathogen inputs. Current synthetic matches cover only their stated range.
4. Whole-contig, interval partitions, overlapping requested intervals, BAI, CSI and full scan must produce the same admitted calls without loss/duplication. Stale/corrupt indexes must fail. This combined-caller gate remains unproven.
5. Externally readable ordered VCF with correct sample/header semantics and failure-atomic output. QUAL/annotations/reference confidence must either be implemented or explicitly excluded from the experimental contract, never populated with placeholders.
6. Deterministic results, bounded CPU/memory on long/repetitive data, clear errors, reproducible clean-checkout regression and pinned oracle/toolchain provenance.
7. Documentation distinguishes components, complete commands and historical failures. A limited command must be named/described as a Rust experiment; it must not imply full upstream equivalence.

## Additional gate for upstream HaplotypeCaller equivalence

The advertised full scope still requires complex/repetitive assembly, full read preparation, multiallelic/sample/ploidy semantics as applicable, confidence/QUAL/FILTER/INFO annotations, phasing, gVCF/reference confidence, reference/input formats, options and errors. Each needs command-level evidence. Counts of helpers/tests are not substitute evidence.

## Priority

Resolve candidate reference-coordinate trimming/merging and normalized ownership first. Then consolidate read preparation and the independent regional flow, prove BAI/CSI and interval invariance, and evaluate an experimental public command. Confidence annotations and gVCF remain separate major deliverables.

## Milestone 99 update: one bounded part of gate 4

The actual combined caller now validates whole-contig scan, explicit full range,
overlapping duplicate unions, BAI and CSI on the same two-core SNP+indel inputs.
Indexed records feed calling only after a mandatory complete-record scan audit;
there is no speedup claim. Missing/corrupt/ambiguous/stale indexes and damaged BAM
are negative gates. [Evidence and scope](CALLER-INDEX-INVARIANCE.md).

**General gate 4 remains blocked:** partial interval partitions are refused,
and separately observed original partial calls are not counted as native support.
Larger/streamed domains, partial evidence/core boundary semantics and scalable
index integrity still require validation before releasing a caller.

## Milestone 100 update: quiet contiguous domains only

An explicit test-only option computes activity within a contiguous union containing all retained reads and requiring inactive smoothing guards. Whole, single, overlapping and abutting unions pass the bounded dual-configuration BAI/CSI/scan suite. Abutting ranges in one invocation are merged by the default upstream rule; this does not prove separately invoked partition invariance. See [scope and evidence](QUIET-INTERVALS.md).

General gate 4 remains blocked: disconnected domains, truncated/outside evidence, candidate-near endpoints, normalized ownership changes and scalable integrity are not supported. The original-only tight/split/disjoint observations are not native compatibility claims. Default test behavior and public commands remain unchanged.

## Milestone 101 update: external padded evidence

The explicit test path allows crossing reads and external reference-only flanks within a contiguous quiet domain's padded evidence shard. Actual stock-caller attachment names, candidates, prepared reads and target fields are compared across scan/BAI/CSI. Unrelated records are explicitly excluded or marked unassigned; an index omitting a padded external read fails its complete-scan audit. [Scope and limitations](PADDED-READS.md).

General gate 4 remains blocked. Outside-domain events, active endpoint/partition semantics, disconnected requests and scalable integrity are unsupported. This is still an environment-driven test adapter, not a public command or a default change.

## Milestone 102 update: two disconnected quiet domains

The test-only flow independently finalizes at most two requested domains with nonoverlapping padded evidence. Joint/separate/reordered requests and scan/BAI/CSI match fixed original GATK in the defined subset. Whole-contig equality is checked only when additional unrequested variation is absent; counterexamples are separately reported. [Scope](DISCONNECTED-INTERVALS.md).

General gate 4 remains blocked: shared cross-break evidence, overlapping padding, nonquiet endpoints, more than two domains, outside-domain eligible events and scalable integrity remain unsupported. No default or public command changes.

## Milestone 103 update: shared reference evidence only

An explicit test option admits overlapping padded evidence and reference-identical shared reads for two quiet requests. It preserves distinct physical records, merges repeated physical query chunks and compares joint/separate evidence and target fields against stock GATK. An index omitting a shared record fails full-scan auditing. [Scope](SHARED-DOMAINS.md).

General gate 4 remains blocked: shared nonreference evidence, ownership changes, external candidate semantics, general intervals and scalable integrity remain unsupported. Duplicate QNAMEs still fail explicitly rather than being collapsed. Defaults and public commands remain unchanged.

## Milestone 104 update: one shared SNP locus

An explicit test option admits one shared SNP locus only with unique ownership and pre-assembly clipping outside all nonowner active padded spans. Joint/separate scan/BAI/CSI comparisons include both directions, actual attachments, clipping, candidates and target fields. [Scope](SHARED-SNP.md).

General gate 4 remains blocked: shared indels, multiple shared loci, events within foreign active padding, zero-active-domain output, general interval semantics and scalable integrity remain unsupported. No default or public command changes.

## Milestone 105 update: user milestone reassessment and shared one-base indel

**Promotion remains blocked; no new entry is enabled.** [The gate-by-gate user milestone assessment](EXPERIMENTAL-CALLER-MILESTONE.md) identifies the common-flow extraction and actual executable acceptance work. The [I/O witness](caller-entry-gate-audit.json) demonstrates that the current ignored-test wrapper can leave a trace after VCF write failure: gate 5 is not satisfied by input-validation refusal tests.

The fallback shared-indel test option admits one unshifted one-base insertion/deletion outside every nonowner active padded span. Joint/separate scan/BAI/CSI comparisons include actual original clipping/candidate/read evidence. [Scope](SHARED-INDEL.md). This does not clear the combined experimental-command gates. Default behavior and public commands remain unchanged.

## Milestone 106 update: ordinary output failure rollback

The current ownership test entry stages both complete byte strings and uses a reusable Unix no-clobber writer. Existing paths are preserved; ordinary write/publication failures are rolled back when cleanup remains available. The milestone-105 partial-trace witness is fixed for this entry. [Contract, evidence and limitations](OUTPUT-PUBLICATION.md).

Gate 5 is **partially addressed, not a crash-atomic two-file transaction**. Different-parent/cross-filesystem pairs are rejected. Process termination and obstructed cleanup may leave artifacts and require an explicit future recovery/output design. Prefer one primary VCF commit with diagnostics independent, or one appropriately atomically published directory bundle. No experimental entry is enabled; the common calling flow and other gates remain blocked.

## Milestone 107: common library orchestration

The explicit `bounded_caller::call(&Config)` API now owns the activity, assembly, ownership, likelihood and genotyping flow; event helpers are shared library code. Historical and direct typed-configuration tests call that flow. New synthetic same-input comparisons preserve baseline bytes and agreed GATK fields, including native BAI/CSI. Gate 1's extraction is complete, but the user-entry portion and gates 2–6 still require acceptance; no command is opened and no admission is broadened. See [shared caller scope and concrete remaining gaps](SHARED-CALLER.md).

## Milestone 108 update

`Config.inactive` is an explicit typed policy; `Reject` preserves the old behavior. `CoveredReference` admits only the fully covered single-domain, exact-reference, zero-activity subset documented in [INACTIVE-CALLER.md](INACTIVE-CALLER.md). Empty BAM, uncovered/low-depth domains and general inactive-domain semantics remain unsupported. No command is opened, no reference format or M5 handling is changed, and all seven release gates have not passed together.

## Milestone 109: interval validation without expansion

The existing quiet contiguous single-domain subset is verified for equivalent request unions and independently checked exact-read-edge intervals, with native scan/BAI/CSI consistency and request-domain activity traces. Unsupported boundaries and invalid coordinates remain rejected. This is scoped gate-4 evidence, not general interval support or CLI approval; all implementation/default/reference/M5 behavior is unchanged. See [scope and evidence](INTERVAL-ACCEPTANCE.md).

## Milestone 110: resource validation

Two clean builds reproduce 15 synthetic resource cases, including native BAI/CSI query-record limits and scan/retained/read/reference/file guards. No limits or admission rules changed. This is partial resource and reproducibility evidence; standalone CLI, broader resource/input contracts and combined release acceptance remain outstanding. [Scope, evidence and remaining gates](RESOURCE-BOUNDARIES.md). No command is enabled.

## Milestone 111: isolated developer prototype

An independently runnable Cargo example invokes the shared API through a frozen narrow argument contract and single-file no-clobber publication. It is not registered in the main CLI or released as a supported caller; existing gates are not waived. [Contract, acceptance and remaining limits](DEVELOPER-ENTRY.md).

## Isolated SNP gVCF development update — 2026-11-24

A separate [strict development producer](ISOLATED-SNP-GVCF.md) passes complete data-row and external-reader checks for its narrow single heterozygous SNP/Q40/single-M profile. It does not satisfy broader caller release gates, extend indexed calling, or register a production CLI. The real three-file Rust trial fails the native merger's original-producer schema; validating a truthful Rust schema and reference-track semantics remains necessary before caller-to-joint release.

## Bounded Rust producer-to-joint update — 2026-11-24

The [explicit three-sample developer workflow](RUST-JOINT.md) now passes the exact ff03e22 same-BAM full-row pipeline and two additional depth/strand/boundary families. Truthful Rust schemas, short reference-tail semantics and normal failure protection are verified independently of original-only admission. This closes that narrow producer interface, not the broader production/multivariant/indexed caller gates.

## Same-command sample-count extension — 2026-11-24

The [3–5-sample one-SNP developer workflow](RUST-COHORT.md) verifies one/two same-ALT contributors with reference-only others, selected sample permutations, actual BAM runs and strict late-failure publication. It reuses existing AF/projection logic and retains all other earlier input/schema/read/index release restrictions. General multivariant, arbitrary-sample and indexed combined calling remain outside this gate.

## Whole two-SNP producer diagnostic — 2026-11-24

Whole-interval per-sample gVCF data rows are now verified for the [bounded diagnostic](TWO-SNP-PRODUCER.md), with old entries unchanged. Two-site joint integration was rejected by automatic approval review and is not enabled; this producer evidence does not satisfy merge/final-output release gates.
