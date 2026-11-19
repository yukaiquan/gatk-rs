# Event-aware genotyping windows (milestone 93)

This stage fixes the independent, test-only mixed BAM/FASTA adapter's missing post-assembly trimming step. Production commands and their defaults, including native BAI/CSI behavior, are unchanged. It is not a complete HaplotypeCaller implementation or a public mixed-caller opt-in.

## Root cause and upstream ordering

At pinned GATK 4.7.0.0, `HaplotypeCallerEngine` assembles reads, obtains candidate events (including its pileup-event policy), calls `AssemblyRegionTrimmer.trim`, trims the `AssemblyResultSet`, and only then calculates read/haplotype likelihoods. The full assembly window is not automatically the PairHMM window.

The modern default trimmer unions event-specific padded spans, then intersects with the original padded assembly region. SNP padding is 20 bases; simple indel padding is 75. For a recognized tandem repeat it uses 75 plus the longest allele's repeat length. `TandemRepeat` supplies reference context immediately after the common anchor, including deleted reference bases. The underlying utility subtracts the deleted-allele repetition baseline; counting deletion bases twice gives the wrong window. Legacy trimming is a different mode and is not implemented here.

For the previous `repeat_ins_cis`/`repeat_ins_trans` failure, the independently assembled reference was chr1:131–411 (281 bases). The event at chr1:263 G→GA expands ten reference A bases to eleven alternate A bases, so its default padding is 75+11=86. Union with the SNP span gives chr1:177–349 (173 bases), the actual original scoring window. These coordinates are derived from events and reference context, not embedded in the Rust implementation. The initial PairHMM deletion state depends on haplotype length; the old longer window moved the final likelihood across a PL rounding boundary. PairHMM recursion, float handling and PL rounding have not been changed or relaxed.

Validation completed: all 26 cases ran under both configurations (52 full HaplotypeCaller commands). Each configuration admitted 19 cases / 38 records with zero selected-field differences and refused the same seven unsupported inputs. All six scoring-window traces matched reference coordinates, candidate sets and prepared read multisets exactly. The original trimmer matched all 34 direct cases; 117 default checks, 65 example checks, two corruption guards, the existing diploid differential, formatting and all-target Clippy passed.

## Bounded native implementation

`tests/support/event_window.rs` implements default SNP/simple-indel/STR padding and clipped span union. The adapter first assembles candidates solely from BAM and FASTA. Events extracted from those candidates determine the smaller window. It checks unchanged reference-only flanks and preserved event maps. Reassembly of the trimmed reference must reproduce exactly the projected original candidate set; merging or losing candidates fails. This deliberately narrower procedure is not a general substitute for GATK haplotype trimming.

The adapter uses its existing same-span read core and broad 100-base assembly padding, not a complete original activity-region traversal. Every event must remain inside that core. Every read must remain fully inside the new scoring window. Cases requiring further clipping, ambiguous event normalization, candidate merging, multiple read spans or unsupported graphs fail rather than silently dropping evidence. Full-contig repeat context is available only within the existing small-contig budget. The implementation neither consumes original candidates/quality traces nor shells out to GATK; native test invocations run with an empty PATH before the original command.

Enable this audit path only with `GATK_RS_AUDIT_EVENT_TRIM=1` on the existing ignored integration test. Without it, the historical broad-window audit remains reproducible. This is a test control, not an exposed calling command.

## Reproduction and evidence

Run from the repository root with the pinned, separately obtained GATK JAR and local Rust toolchain:

```sh
python scripts/event_window_differential.py
python scripts/event_window_audit.py
python scripts/event_window_trace.py
python scripts/event_window_guards.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --all-targets --locked -- -D warnings
```

- `event-window-unit-results.json`: exact comparison against the actual `AssemblyRegionTrimmer.trim` method, including varied repeat-unit lengths, insertion/deletion counts, contig ends and padded-span intersections.
- `event-window-audit-results.json`: original 22 cases plus four new contig-end/window-crossing cases, each from the same synthetic nonpathogen BAM/FASTA under original default and controlled EXACT/NONE/k15/JAVA configurations. Comparisons retain every original field; acceptance checks CHROM/POS/REF/ALT/GT/PL/GQ/AD exactly, without tolerance.
- `event-window-trace-results.json`: actual original PairHMM input windows, candidate sets and prepared read multisets compared after the native path has run independently.
- `event-window-guard-results.json`: late BGZF CRC/truncation rejection and absence of output artifacts.
- `event-window-verification.json`: final counts, gate status, regression and source/runner hashes.

QUAL, FILTER, INFO annotations, DP, phasing, reference confidence, full activity traversal and general paired/multiple-region calling remain unavailable. Matching the selected fields on these fixtures does not establish full command equivalence. The next integration step is faithful activity-region/read attachment and trimming, with independent endpoint/region-boundary differential tests; it must preserve current explicit refusal and output-protection behavior before any public opt-in is considered.

## License

This is a modified Rust implementation of bounded semantics studied in Broad Institute GATK's Apache-2.0 sources. Exact pinned source paths and hashes are recorded in `event-window-source.json`, with attribution in `NOTICE` and the retained `LICENSE`. No new runtime dependency, external biological dataset, upstream Java source or JAR is redistributed.
