# Internal mixed-ploidy transport: actual low-coordinate evidence

This stage starts at `bdc224828b236c98717791962267bb2b678a1b3c`. It does not
relax any command's reference, sample, source or variant admission guards.

## Implemented

`mixed_ploidy_input::Sample` parses each sample's GT, AD and PL independently.
Supported internal bounds are ploidy 2/4/6, 1–4 alleles, 84 PL entries, 4096
sample-text bytes and 16 FORMAT columns. A fully missing field differs from an
all-zero vector; omitted trailing fields remain missing. A lone `.` GT cannot
establish ploidy and is rejected; `./././.` establishes four. Partial missing AD,
wrong cardinality, duplicate FORMAT, negative/overflowing counts and phased GT
are rejected under this limited contract. Other FORMAT fields are not validated.

PL transport delegates to the existing `poly_number_g` kernel (and its diploid
optimization), rather than introducing a second numerical algorithm. This is
not AF inference or final genotype assignment.

The development checker reads actual single-sample Broad Caller files, locates
covering blocks or an actual deletion span, computes the allele map, PL and AD,
then compares against independently generated Broad Combine rows. It matches
samples by header name rather than argument order, and checks merged no-call GT
widths. Missing AD stays missing; an absent concrete ALT receives zero AD only
when a source AD vector exists. `*` mapping requires a source left-anchored deletion
covering the queried position. Ambiguous coverage is rejected. This checker is
not a production VCF parser, merger, provenance validator or complete span audit.

## Reproduce

Use the pinned Broad 4.7.0.0 local JAR hash documented in
[the recovery evidence](RECOVERED-WINDOW-GATE.md), Python with pysam 0.23.3, and
an installed `gatkrs` binary. `$WORK` must be a new directory; `$JAR` and `$GATKRS`
are explicit local paths. No data or downloaded tools are part of this patch.

```sh
mkdir "$WORK"
python scripts/high_coordinate_mixed/build_inputs.py --workdir "$WORK" \
  --anchor 1168 --length 2000 --acgt-padding
python scripts/high_coordinate_mixed/run_audit.py --workdir "$WORK" \
  --anchor 1168 --jar "$JAR" --rust "$GATKRS"
cargo build --offline --locked --example check_mixed_transport_dev
for scenario in first second; do
  for order in ABC CBA; do
    target/debug/examples/check_mixed_transport_dev \
      "$WORK/audit/$scenario-$order.g.vcf" \
      "$WORK/audit/$scenario-C.g.vcf" "$WORK/audit/$scenario-B.g.vcf" \
      "$WORK/audit/$scenario-A.g.vcf"
  done
done
cargo test --offline --locked --lib mixed_ploidy_input
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --lib --tests \
  --example check_mixed_transport_dev -- -D warnings
```

## Measured results and limits

Two independent small-reference oracle runs were made: first with N padding,
then with deterministic ACGT padding to remove the unrelated ACGT guard. Each
run executes six real Broad Caller, four Combine and four Genotype commands.
Roles are (6 deletion / 2 SNP / 4 uncovered) and (4 deletion / 6 SNP / 2 reference).
For each role set, Broad ABC/CBA outputs have identical full merged and final
rows (six merged, two final); Broad sorts the sample columns. Each dataset also
passes 48 HTSlib 1.21 queries on Rust-generated CSI.

Across both datasets and orders, the Rust checker passes eight comparisons:
144 sample GT-width/AD/PL checks, 2448 computed PL entries, and 24 deletion-span
mappings. These are repeated combinations of two role sets, not eight distinct
variant scenarios. Truncated PL, wrong ploidy, partial missing AD, and replacing
`*` with a concrete ALT each fail without a success report. The nine selected
numeric/FORMAT tests and strict Clippy pass.

The installed command chain STILL DOES NOT PASS. On the small all-ACGT fixture:
Caller rejects its unsupported read/window geometry; explicit ploidy is
unsupported. Combine rejects the contributor/heterozygous-genotype contract;
Genotype rejects the mixed-width reference-block genotype. No output is created.
On N padding, Caller/Genotype instead hit the earlier ACGT guards. No guards were
removed. INFO, QUAL, AF, final calls/AN/AC/MLEAC, and generation of complete Rust
merged/final rows are NOT validated by the new transport checker. Broad final
rows are recorded only as an oracle, never used to generate Rust results.

The next concrete integration boundary is the combined-file parser's assumption
of diploid no-call reference blocks, followed by per-sample AF and annotations.
Passing this transport comparison does not justify releasing mixed-ploidy CLI
support, long-coordinate calling, or a production workflow.
