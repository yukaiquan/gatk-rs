# Limited CSI-to-data association component

`gatk_rust::csi_association::read_checked(data_file, index_file)` is an independent
bounded core component. It reads already-open regular files, validates CSI using
the existing parser, completely decodes BGZF data with CRC/EOF checks, and compares
CSI against the scanned records before returning text. It does not genotype.
The component was initially delivered without CLI integration. The subsequent
[Genotype region opt-in](GENOTYPE-CSI-ASSOCIATION.md) now uses it explicitly;
default Genotype and all Combine input behavior remain structural-only.

The parser now retains ordered contig names and ordinary bin/chunk ranges, so the
component does not implement a second CSI parser. BGZF line decoding exposes the
same virtual offsets already used by native index creation. Every normal chunk
endpoint must equal an actual scanned record boundary. Every record's contig must
be in CSI and its absolute interval and virtual byte span must be covered by a
chunk in an enclosing bin. VCF `END` is honored; malformed/duplicate END fails.
Header declarations alone are not used as evidence for indexed contigs.

## Exact scope and limits

Both compressed files and decoded text are capped at 1 MiB. Existing CSI geometry
and structural limits apply (min_shift 14, supported depth). Association work is
bounded by records × (names + bins + chunks) <=1,000,000, with checked/saturating
budget arithmetic. This is a small-file component, not the large-file workflow.
Scanning completes before returning any data. Callers remain responsible for
sidecar selection, source stability and safe output publication.

This checks necessary association conditions, not arbitrary random-query
correctness or file identity. It does not validate loffset acceleration, pseudo-bin
counts, n_no_coor or every redundant/extra index entry. A different file with the
same names, intervals and virtual layout can pass, and is explicitly demonstrated.
The finite record-boundary contract is tested against the cases below, not claimed
for every possible conforming external CSI. No cryptographic binding, immutable
snapshot or CSI-based random access is introduced.

## Executed evidence

13 checks use existing pysam/HTSlib and native `IndexFeatureFile`:

- Eight accepts: each index implementation against short artificial one-record
  text, header-only empty VCF, a >64 KiB header line spanning BGZF blocks, and the
  already-approved positive-depth region merged file. Returned text is exact.
- Four rejects: contig mismatch, position moved to a different bin, changed
  virtual layout, and an empty CSI attached to a nonempty file.
- One deliberately accepted same-layout content replacement, documenting the
  identity limitation rather than concealing it.

All nonempty normal cases are also queried using HTSlib with an explicit index
path and compared with complete expected records. The region file is the prior
same-session `SR.g.vcf`; its five rows match the frozen original region oracle,
and no explicit zero-depth fields are admitted by the harness. No BAM, Caller,
multi-site or rejected confidence-file execution occurs. Synthetic text is
metadata and a single nominal A/T record, not a biological sample.

Four CSI unit tests pass, including structural truncation/hostile geometry, exact
association boundaries, and a many-chunk work-budget guard. Repository Clippy and
formatting pass. The initial system Python lacked pysam; the existing repository
HTSlib environment was then used, with no dependency installation.

[Actual acceptance/rejection results, environment and frozen file hash](csi-association-results.json).

```sh
./scripts/cargo-local build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/csi_association_audit.py --out tests/work/csi-association-v2
./scripts/cargo-local test --locked --lib vcf_csi::tests -- --nocapture
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
```

Use a fresh directory. No source licenses, dependencies or producer identities
changed. Integrating this into a public input path requires explicit acceptance
of the small-file/work budget and wider normal-index compatibility checks.
