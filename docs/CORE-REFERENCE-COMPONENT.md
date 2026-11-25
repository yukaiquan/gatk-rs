# Bounded reference component; Combine indexed entry remains closed

Baseline: `04a8769`. The reviewed natural matching pair manifest
`original-rust-pair-baseline.json` uses a 1600-base reference. The existing
6000/10000-base paired diagnostics in `genotype-indexed-reference-results.json`
were coordinate-translated from earlier evidence, explicitly documented as
**derived**, not untouched naturally matching caller products. No additional
qualifying natural long-reference pair was established in the reviewed evidence.
This milestone therefore follows the component-only delivery gate: it does not
expose `CombineGVCFs --rust-indexed-reference` or change its small reference limit.

## Implemented component

`src/core_reference.rs::BoundedReference` extracts the already validated Genotype
reference path into a reusable object. It enforces a regular reference <=1 MiB,
exactly one contig <=16384 bases, and uses the same `Reference::open` full streaming
FASTA layout/FAI/dictionary/optional M5 audit. Its `base(position)` takes an absolute
one-based full-contig coordinate, fetches the true indexed byte, and rejects
out-of-range or non-ACGT queried bases. Full reference validation still scans the
file; local fetches are not a claim of sparse disk reads or whole-reference
identity when M5 is absent. Existing Genotype uses this same object with unchanged
producer and reference contracts. No new input/header/coordinate rewriting occurs.

A future Combine implementation must use this accessor for both input REF checks
and newly generated reference-block starting bases. The latter may be absent from
all input record starts. The component tests cover such positions without
claiming the merge algorithm is connected to it.

## Actual validation

Three new unit tests cover:

- All 10000 absolute base positions against independently retained sequence bytes,
  including positions 60/61, 4096/4097, 4501/8701 and the final base; position zero,
  beyond-contig and integer-limit requests fail.
- Wrong FAI offset/line geometry, dictionary name/M5 and a malformed last reference
  byte all fail during open, before any result can be generated.
- The contig boundary 16384 is accepted; 16385 is refused.

[Saved-file regression](core-reference-component-results.json) reuses the prior
three translated Genotype diagnostics unchanged. All final data rows remain
identical, eight existing REF/FAI/dictionary/bad-record negatives remain rejected,
and a ninth check confirms Combine still rejects the indexed-reference option.
Reference/sidecar/merged-input hashes are recorded and checked unchanged. No new
gVCF input, coordinate transformation, Java caller/oracle invocation, or BAM was
performed by this audit. The reference-only unit fixtures are ordinary synthetic
sequences, not biological samples.

```sh
cargo test --locked --bin gatkrs core_reference::tests
cargo build --locked --bin gatkrs
python3 scripts/core_reference_component_audit.py --out tests/work/NEW-component
```

Before Combine admission, obtain the required matching original paired baseline
without editing coordinates/dictionary lengths to make it fit, connect record
and generated-block bases to the same accessor, and compare complete original
merged rows plus the independent Genotype final rows. Include split boundaries,
REF/FAI/M5/late-record failures and unchanged default behavior. Component-level
success does not substitute for that acceptance. Existing license, attribution,
dependencies, forbidden paths and other repositories remain unchanged.
