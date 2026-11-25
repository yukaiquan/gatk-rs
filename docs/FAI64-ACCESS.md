# Checked 64-bit FAI access

Subsequent change: [region reference access](REGION-REFERENCE-ACCESS.md) removes region Combine sequence reconstruction while retaining its limits. The bottleneck table below records the preceding milestone.

`gatk_rust::fai_access::Layout` is a reusable plain-FASTA transport component.
It checks FAI geometry, converts one-based sequence positions to physical file
positions with checked u64 arithmetic, and reads an inclusive window using
`Read + Seek`. Memory is bounded by the requested window and a hard 64 MiB cap.
It supports LF and CRLF, full/short final lines and a final line without newline.
A cross-line window uses one initial seek followed by sequential reads; each
crossed separator is validated. Errors return no partially populated vector.

The existing `Reference::fetch` now uses this component, with the same query cap,
uppercase/IUPAC handling and coordinate semantics. `Reference::open` is unchanged:
it still scans the entire FASTA, audits layout/FAI/dictionary agreement and verifies
M5 when supplied. This is not a scheme for skipping reference identity checks.
No command option, input profile or maximum contig length was expanded.

## Offset, coordinate and identity are separate

- Physical file offsets are u64. The real sparse-file test seeks to 4 GiB + 37
  and reads a seven-byte cross-line window, then detects truncation at the end.
  Its artificial sparse payload is not a valid complete biological reference.
- Independent arithmetic tests cover sequence positions through 2^33 and compare
  offsets against u128 arithmetic. Invalid geometry and multiply/add/end overflow
  are rejected before allocation or I/O.
- CSI indexes compressed variant records. It neither supplies FASTA offsets nor
  certifies FASTA identity. This change makes no new CSI claim.
- This low-level component returns raw bytes, checks only crossed separators,
  and does not validate a dictionary, M5, alphabet or bytes outside its query.
  Public reference users retain the higher-level audit and alphabet policy.
  As before, a complete audit does not make a mutable input file immutable.

## Remaining core bottlenecks

| Layer | Current limit or representation | This change |
|---|---|---|
| Ordinary Combine | whole reference text, one contig <=4096 bases (Rust producer <=2000); absolute `bases[pos-1]` at emitted block starts | unchanged |
| Combine region profile | opens audited BoundedReference, additionally rejects >4096, then reconstructs the entire sequence one base at a time | unchanged |
| Ordinary Genotype | <=8192 reference text bytes and <=4096 bases, direct absolute byte indexing | unchanged |
| BoundedReference / indexed Genotype | reference file <=1 MiB, one contig <=16384; absolute base queries | uses shared fetch internally; limits unchanged |
| General Reference | FAI sequence length <=i32::MAX, metadata/line limits, complete streaming scan before reads | unchanged |
| New FAI transport | u64 coordinates and offsets, <=64 MiB per query | reusable, separately tested; no full-reference identity claim |

Thus removing a small-reference constant would not safely deliver arbitrary
chromosome shards. The merger still needs an accessor throughout its absolute
REF/block-start logic, independent producer/coordinate evidence, and a proven
large-reference identity/validation contract. No arbitrary-size CLI is enabled.
No BAM, HaplotypeCaller, multisite or previously refused work was performed.

## Evidence and reproduction

[Machine-readable results](fai64-access-results.json) include source hashes and
complete saved-reference/core regression results. The seven distinct new tests
cover all subranges across LF/CRLF wrapping and terminal forms; >4 GiB offsets
and >u32 sequence coordinates; geometry/overflow; query budgets before I/O;
truncation and bad separators; one-seek behavior and injected seek failure;
and actual sparse-file read/truncation. They run in seven compiled targets
because Reference is reused by path: 49 executions are not 49 distinct cases.

```sh
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
python3 scripts/core_reference_component_audit.py --out tests/work/NEW-fai-core
python3 scripts/combine_region_audit.py --out tests/work/NEW-fai-combine
python3 scripts/genotype_region_audit.py --out tests/work/NEW-fai-genotype
python3 scripts/core_cohort_cli_audit.py --out tests/work/NEW-fai-cohort
```

Rust: 635 passed, six ignored. All fmt/Clippy checks pass. Frozen, already approved
input regressions: three indexed Genotype rows/nine guards; two region merge +
final comparisons/19 guards; two direct region final rows/17 guards; and 16 cohort
merges, 32 final comparisons/88 guards. Runtime CLI comparisons use empty PATH.
Original results are frozen GATK 4.7.0.0 evidence, not a fresh Java run or proof
of large-coordinate CLI support. Existing M5/FAI/dictionary rejection tests pass.
All new file content is ordinary artificial test material; no real data used.
The standard-library-only refactor adds no dependencies or third-party code;
existing Apache-2.0 license and attribution remain unchanged.
