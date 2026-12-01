# Scoped ACGT reference windows

The existing audited FASTA session now offers an inclusive, 1-based ACGT-only
fetch at absolute contig coordinates. It accepts up to 4096 bases per window and
rejects invalid contigs, coordinates outside the reference, and ambiguous bases
inside the requested window. Ambiguity elsewhere is allowed by this accessor.
FASTA/FAI/dictionary validation, optional M5 checking, and source-change checks
are unchanged. A session still performs one full streaming audit at open.

The existing indexed GenotypeGVCFs path uses the accessor for REF comparison.
This change does not expand supported inputs or remove any CLI reference,
ploidy, or variant-profile guard. It is not mixed-ploidy CLI parity.

## Verification

- 253 Rust unit tests passed; 2 existing tests were ignored.
- The development example compared 24 windows to independent direct FASTA byte
  offsets on the existing synthetic 536,872,000-base fixture, including positions
  above 2^29 and FASTA line crossings. It also rejected windows overlapping
  the N padding and a requested end beyond the contig. One full audit consumed
  543,582,916 FASTA bytes.
- Reproduce the optional long-fixture comparison after generating the fixture
  described in [the mixed-ploidy baseline](HIGH-COORDINATE-MIXED-BASELINE.md):
  `cargo run --locked --example check_scoped_acgt_dev -- /path/to/fixture/ref.fa`.

Next integration gate: admit an explicit, verified interval for existing
indexed command profiles and test absolute record spans (including block END)
before any extension to mixed-ploidy deletion/SNP calls.
