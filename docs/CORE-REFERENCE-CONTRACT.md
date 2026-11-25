# Core reference-length and coordinate contract audit

Baseline: remote `f427d8c`, implementation unchanged. This milestone is a
read-only localization of the blockers to indexed reference input, **not** a
new long-reference feature or acceptance test. [Machine-readable evidence](core-reference-contract-results.json)
records 20 checked source expressions, line numbers and file hashes.

## Independent limits

| Layer | Current contract | Why raising one constant is insufficient |
|---|---|---|
| Both experimental CLI reference inputs | `read_small` reads complete reference, <=1 MiB | No FAI/dictionary lookup is called |
| Combine merge core | One whole ACGT contig, <=4096 bases for original / <=2000 for native Rust | Header contig length and every absolute record coordinate are tied to the full array |
| Genotype merged reader | Reference text <=8192 bytes, contig <=4096/2000 bases | Independent gate beyond the CLI byte limit |
| Genotype POS | Generic numeric parser caps values at 1,000,000 | It also parses depths/INFO; removing its cap globally would weaken unrelated budgets |
| Combine record and generated block REF | `bases[POS-1]` / absolute slices | Newly generated reference rows also need true reference bases at split boundaries |
| Genotype REF/END | `bases[POS-1]`, END against full contig length | Window-local indexing must never be confused with absolute coordinates |
| Existing reference accessor | FAI length <=i32::MAX; fetched interval <=64 MiB | `open` first scans the entire FASTA to validate geometry, lengths and optional M5 |
| CSI input | Structural sidecar validation and complete gVCF scan | CSI does not remove any of the above reference, record or biological limits |

File byte length, contig length, requested reference range and absolute POS/END
are separate quantities. A small gVCF can legitimately describe a short interval
at a large absolute position on a large contig; the present validators cannot
handle that by accepting a shortened FASTA. Cropping and renumbering, padding
with fabricated bases, changing contig lengths to window size, or simply
skipping REF validation would be incorrect.

## Reuse boundary and reference identity

`src/reference.rs::Reference::fetch` has useful checked FAI offset arithmetic,
absolute one-based coordinates and bounded reads across wrapped lines. However,
`Reference::open` first reads every sequence line: it checks dictionary/FAI
agreement, names/order, actual offsets/line geometry, actual sequence lengths
and optional per-contig M5. Reusing it unchanged would reduce retained sequence
memory but would **not** meet a claim that only the needed reference ranges are
read. Bypassing that scan would silently remove existing checks.

A local slice cannot establish a whole-contig M5 identity. An eventual partial
reader must define what is validated per invocation (dictionary/name/length,
FAI arithmetic/file bounds, actual requested bases) and what requires a trusted
reference manifest or separate full-file verification. It must explicitly
report this distinction, not imply full identity from metadata alone. No such
new identity contract has been implemented or verified in the core commands.
The default core commands currently do not consume FAI/dictionary at all; this
is an existing narrow plain-FASTA contract, not newly added index validation.

## Smallest credible implementation/acceptance slice

1. Separate an immutable full-contig identity/length from a bounded absolute
   coordinate accessor. Retain the current in-memory accessor for old paths.
2. Route Combine's input REF checks **and generated reference-row bases** through
   that accessor. Keep POS/END and full header length unchanged. Bound requested
   ranges and cache size independently of position.
3. Route Genotype's REF checks through the same abstraction, and split coordinate
   parsing from depth/annotation scalar budgets. Preserve malformed-input and
   out-of-contig rejection.
4. Independently specify and validate the FAI/dictionary/file identity contract;
   do not change the shared full-scan reader's safety behavior to make a new
   entry appear efficient.
5. First validate a modest ordinary synthetic contig above 4096 bases and a short
   single-SNP interval at a nonzero offset. Compare full original merged/final
   rows at their original absolute coordinates. This does not require generating
   a >2^29 reference. Then cover wrapped-line seeks, REF mismatch, wrong FAI
   offset/geometry/length, wrong dictionary name/length/M5, interval bounds,
   overflow and late failure without publication. These are **future gates**, not
   tests passed in this milestone.

No new mode is exposed before those checks. Genotype is the narrower first
consumer: inference already takes validated merged records; reference use is
concentrated in its validator. Combine additionally creates block-start REF
values, so fixing only the input-record checks is incomplete.

## What was actually verified

The audit script read source and the existing frozen manifest, asserted all 20
listed implementation anchors and verified the existing reference hash. The
natural-pair original evidence uses a **1600-base** reference and SNP at **500**;
it supplies no long-reference or high-absolute-coordinate evidence. No new
reference/gVCF/BAM, caller or original oracle run was generated. No wrong-FAI or
wrong-dictionary experiment is claimed for a nonexistent new mode. Production
code, default contracts, output protection and all previously rejected paths
remain unchanged.

```sh
python3 scripts/core_reference_contract_audit.py --out /new/audit.json
```

The script refuses to overwrite its report and fails on source-anchor drift.
Do not treat this report as a stable proof after implementation changes; rerun
and review it. No changes to dependencies, licenses, attribution, other projects
or user data were made.
