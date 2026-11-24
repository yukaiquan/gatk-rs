# Current inventory update — 2026-11-24

ValidateVariants now has a bounded local ALLELES/CHR_COUNTS CLI: [contract and evidence](VALIDATE-VARIANTS.md). Current catalog: **12 partial, 296 not implemented, zero fully implemented**. The milestone 71 audit below is historical; its dispatcher hash and counts describe that earlier snapshot. These counts do not measure overall completion.

# Public command inventory reconciliation (milestone 71)

`tool-inventory.json` catalogs the 308 public commands in the pinned GATK 4.7.0.0 runtime help output, including bundled Picard tools. Its implementation classifications had become stale at four partial commands. Comparing the actual command dispatch in `src/main.rs` with the tested subset contracts in COMPATIBILITY.md confirms **11 partial command implementations, 297 not implemented and zero fully implemented** in this catalog.

The partial commands are CountReads, CountVariants, FastaReferenceMaker, GatherVcfs, GetSampleName, IndexFeatureFile, MakeVcfSampleNameMap, Pileup, SelectVariants, VariantFiltration and VariantsToTable. Their partial status is restricted to the documented input/argument/output domains and recorded tests; it does not assert complete upstream semantics. Each partial catalog entry links the compatibility contract. No implementation or supported domain was expanded by this bookkeeping correction.

The discrepancy was an out-of-date status list, not a separate four-command compatibility tier. `tool-inventory-audit.json` records the former/current classifications, registered command names and dispatcher hash. The dispatcher was inspected rather than inferring implementation from help text or library names.

Rust developer examples (PairHMM probes, activity diagnostics, graph/candidate probes and matrix postprocessing) and reusable library modules are not independent upstream command implementations. In particular, HaplotypeCaller remains not_implemented as a command despite tested foundations for some internal stages. Native BAI/CSI support is a capability within existing commands, not additional command coverage.

Neither 11/308 nor any ratio of help entries measures overall project completion: commands vary greatly in complexity, each partial command has remaining options/formats/error cases, and the public help catalog excludes hidden/library/workflow behavior. Do not publish that ratio as a full-GATK completion percentage. COMPATIBILITY.md and milestone evidence define actual verified scope.
