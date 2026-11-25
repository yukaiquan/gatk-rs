Current note: the historical assessments below remain evidence of their recorded stages, not current command counts. A separate [explicit isolated-SNP HaplotypeCaller experiment](HAPLOTYPE-EXPERIMENTAL.md) now wraps the previously validated unpaired single-site producer. This does not satisfy all general caller gates or reopen denied integrations.

# User milestone: an independently runnable experimental caller

Assessment updated at milestone 109, against the existing seven gates in CALLER-RELEASE-GATES.md: **not ready to expose a new entry**, including in the private repository. Repository visibility does not satisfy a release gate. No HaplotypeCaller or new experimental CLI is registered in this stage.

The intended deliverable is one explicitly named Rust experiment accepting documented BAM, indexed FASTA, intervals and output options. It must run without Java, fixtures, original intermediate files or supplied variant positions, produce only advertised verified VCF fields, and reject inputs outside a mechanically checked contract without partial output. It is not a promise of upstream HaplotypeCaller equivalence.

## What can run now

- The existing binary exposes the utility subsets listed by `./scripts/cargo-local run --release -- --help`. Those utilities do not constitute a variant caller.
- Existing `examples/bam_experimental_vcf.rs` and `examples/bam_multi_region.rs` are historical bounded experiments. They do not compose all later activity/ownership/index semantics or satisfy the current calling release gates.
- `tests/bam_ownership_audit.rs` independently consumes BAM/FASTA and intervals, calls real Rust activity, assembly, likelihood and genotyping implementations, and runs with an empty PATH during comparisons. Its environment-driven ignored test is now a thin adapter to the explicit `bounded_caller::call` library API. The surrounding Python audit scripts generate fixtures and invoke the original oracle for comparison; they are not a user-input calling interface.
- `python scripts/shared_indel_audit.py` reproduces the new shared-indel comparison fixtures. It requires the pinned oracle/test environment and does not call variants in an arbitrary user dataset.

## Gate-by-gate decision

| Existing gate | Current finding | Concrete acceptance work still required |
|---|---|---|
| 1. One independent library flow and entry | **Partial.** Orchestration and event helpers now live in the environment-independent `bounded_caller` library. Both historical and direct typed-API audits reuse it; no user entry is enabled. | The extraction is verified in milestone 107. A future accepted entry must reuse this exact flow, and all remaining gates must pass together before it is enabled. |
| 2. Frozen mechanically enforced contract | **Partial.** Current adapter enforces one sample/contig, unpaired selected primary reads, MAPQ 60/BQ 40, bounded CIGAR/depth/assembly and reference/index checks. Calls must be diploid heterozygous with GQ >=30 and at least two informative reads for each allele; read disqualification is refused. Latest shared event gates are explicit. | Freeze one coherent entry-level contract rather than an accumulation of environment flags; prove checks for every excluded format/read/allele/ownership case. Do not reinterpret successful small fixtures as a broader contract. |
| 3. Same-input complete original comparisons | **Partial.** The audit compares active cores, actual attachments, original clipping, final candidates/prepared reads and CHROM/POS/REF/ALT/GT/PL/GQ/AD in the stated synthetic subset. | New independent and representative larger nonpathogen inputs, both models, boundaries and mixed events through the eventual common flow. Keep QUAL, FILTER/INFO annotations, phasing and gVCF excluded unless independently implemented and verified. |
| 4. Combined interval/index invariance | **Partial.** Scan/BAI/CSI are compared in bounded whole/quiet/disconnected/shared cases; mandatory complete-record scans reject incomplete indexes. | General allowed partition boundaries, zero-active-domain output, shared events touching foreign padding, normalized ownership changes and scalable integrity remain unresolved. Compare semantically equivalent requests; do not call the whole contig then filter. |
| 5. VCF and failure atomicity | **Partial; entry remains blocked.** The current test adapter uses staged, no-clobber publication and normal-error rollback. The milestone-105 trace leak is fixed. Two output names are still not a crash-atomic transaction; cleanup failure/concurrent replacement limitations are explicit. | Validate the eventual entry's parser, sample/header semantics, overwrite policy, I/O failures and externally readable output using the same common flow. Existing examples are not substitute evidence. |
| 6. Determinism, resource limits and clean checkout | **Partial.** Pinned original/tool versions, deterministic fixtures and explicit budgets exist: regular inputs <=64 MiB, reference <=2000 bases, retained reads <=256, indexed records <=1024, scan <=100000, assembly depth 4..128 and assembly span <=512. | Validate adversarial/repetitive/long inputs against frozen resource limits and a reproducible clean-checkout entry workflow. Current small-reference admission is not larger-input performance evidence. |
| 7. Honest documentation | **Documented, must remain true.** Components, ignored tests, original observations and command comparisons are separated; this decision stays blocked. | Name/describe any future entry as a bounded Rust experiment, never as a complete HaplotypeCaller substitute. Publish the actual executable contract and reproducible evidence with it. |

## This stage's fallback deliverable

As requested when promotion remains blocked, the stage focuses on one shared one-base insertion/deletion. It reuses the actual activity/assembly/genotyping path and existing original-method clipping checks. Only an unshifted, uniquely owned event wholly outside every nonowner active padded span is admitted under a separate test flag. External events are not silently ignored: they must be wholly outside all active padding, where clipping removes them before assembly. The former defaults remain unchanged.

The historical I/O witness is in [entry-gate audit](caller-entry-gate-audit.json). [Milestone 106](OUTPUT-PUBLICATION.md) fixes ordinary-error publication for this test path and records its limits. See [shared-indel scope and evidence](SHARED-INDEL.md). This reduces a specific part of gate 4; it does not clear gates 1, 3 or 6 and does not authorize or enable a new entry.

## Next milestone acceptance order

1. The bounded orchestration extraction is complete in milestone 107; keep audits on this same flow. Finish acceptance of the final advertised contract without relaxing admissions or enabling an entry prematurely.
2. Close the remaining contract-specific interval/empty-region and input/resource gates using new independent data and existing regressions. Record unsupported cases explicitly.
3. Only once all seven existing gates pass together, add an explicitly experimental entry to that exact flow, verify clean-checkout operation with Java/oracle paths absent and test end-user output/failure behavior. Then report a runnable user milestone rather than another component count.

## Milestone 107 evidence

[Shared caller scope](SHARED-CALLER.md), [fresh API/complete-command comparisons](shared-caller-api-results.json), [historical regressions](shared-caller-regression.json), and [verification](shared-caller-verification.json). Typed profiles replace independent switches inside the library. The old test adapter remains compatible for admitted input and tested refusals; multiply-invalid first-error precedence is not guaranteed. New reference size is 1600 bases, still within the old 2000-base cap. No production or experimental CLI is opened.

## Milestone 108: narrow inactive-domain result

The shared API adds an explicit `CoveredReference` inactive policy, while the historical adapter retains `Reject`. Only a single fully covered (4–128 eligible reads at every requested base), exact-reference, single-M, zero-evidence domain in WholeContig/QuietInterval is admitted. The original empty BAM/no-coverage outcomes were observed separately and remain outside Rust admission. This reduces one gate-4 gap; general empty-domain, input/resource and user-entry gates remain open. M5 is deferred unchanged. See [scope and evidence](INACTIVE-CALLER.md). No CLI is enabled.

## Milestone 109: quiet contiguous interval acceptance

The existing single-domain profile passed equivalent single/duplicate/overlap/reversed/adjacent request checks and separate exact-read-edge comparisons in scan/BAI/CSI. No implementation was widened. Cut-read, active-endpoint and disconnected requests that original GATK can process remain explicit rejections in this profile. General intervals, resource/input contracts and final entry acceptance still block CLI release. See [interval acceptance](INTERVAL-ACCEPTANCE.md).

## Milestone 110: resource validation

Two clean builds reproduce 15 synthetic resource cases, including native BAI/CSI query-record limits and scan/retained/read/reference/file guards. No limits or admission rules changed. This is partial resource and reproducibility evidence; standalone CLI, broader resource/input contracts and combined release acceptance remain outstanding. [Scope, evidence and remaining gates](RESOURCE-BOUNDARIES.md). No command is enabled.

## Milestone 111: isolated developer prototype

An independently runnable Cargo example invokes the shared API through a frozen narrow argument contract and single-file no-clobber publication. It is not registered in the main CLI or released as a supported caller; existing gates are not waived. [Contract, acceptance and remaining limits](DEVELOPER-ENTRY.md).
