# Offline mixed-ploidy merge, then independent genotyping

This is a development-only path, not a change to CombineGVCFs/GenotypeGVCFs CLI
admission. Inputs are the six existing artificial low-coordinate single-sample
**Broad HaplotypeCaller 4.7.0.0** gVCFs, locked by SHA-256 in
`scripts/high_coordinate_mixed/merge-single-sha256.json`. It is not a Rust Caller
cold run. Neither Rust executable reads a Broad merged or final file.

`offline_mixed_merge` reads all three inputs, checks single-sample column width,
constant 2/4/6 ploidy, GT/AD/PL cardinality, depth constraints, complete contiguous
coverage, absolute REF/END against the audited reference window, and source and
contig declarations. The audit driver establishes exact input identity; source
text alone is NOT authenticity. This does not replace full public provenance
or schema admission. A single Session performs the complete reference audit;
it is checked for changes before output is published.

The bounded sweep splits reference blocks at sample boundaries, emits individual
deleted positions, constructs real ALT plus deletion star plus NON_REF, and maps
PL through the existing per-ploidy Number=G implementation. AD maps real observed
alleles, assigning zero only for absent output ALT, not for a missing AD field.
Combined GT remains no-call at the original ploidy. INFO DP sums active sample
DP; raw MQ and rank annotations come only from the variant starting at that
position. Caller MLE annotations are validated then discarded, not copied as
joint estimates. Sample columns follow name order, as in these Broad runs.
The completed output is re-parsed by the independent combined-block validator
before any write. New-file publication reuses the existing no-clobber publisher.

## Verified boundary and results

Exactly three samples; one contig; <=4096-base requested window; <=1 MiB per
plain input and output; <=64 records per sample; <=128 header lines;
<=65536 bytes/line. At most two event starts, one concrete contributor at each.
The exercised events are one three-base deletion and a different sample's SNP
inside its span, plus reference or uncovered third sample. Unknown event
shapes, insertions, multiple contributors at the same event, duplicate samples,
coverage holes, changing ploidy, phased/partial GT and missing PL are rejected.
Repeated/complex event semantics, other cohorts, CSI input and public CLI are
not established. The offline parser is intentionally narrower than VCF.

Two role configurations times ABC/CBA input order:
- 24 merged data rows (6 per run) are byte-identical to the saved actual Broad
  Combine outputs, including PL widths 6/15/28 and 10/35/84 at the star site.
- Four newly written merged files are reopened by the independent Rust offline
  genotyper. All INFO and GT/AD/DP/GQ/PL values of 8 final records match Broad;
  AF/MLEAF tolerance 0.0005001, other numeric values 1e-5, integers exact.
- Final literal data rows still differ in INFO formatting and missing FORMAT
  serialization, as documented in OFFLINE-QD-EXCESSHET.md.
- HTSlib 1.21 reads all intermediate and final outputs. Late incomplete END,
  truncated PL, wrong REF, dictionary/source mismatch, duplicate samples and
  extra concrete contributor and existing output are rejected without publishing a new result.

## Reproduce

Use an existing fixture directory and new report directory. The runner requires
pysam (tested 0.23.3); the Rust examples do not require Python/Java at runtime.

```sh
cargo build --offline --locked --example check_mixed_merge_dev --example check_mixed_fields_dev
python3 scripts/high_coordinate_mixed/check_merge.py --workdir "$FIXTURE" --merger target/debug/examples/check_mixed_merge_dev --genotyper target/debug/examples/check_mixed_fields_dev --output "$NEW_REPORT"
cargo test --offline --locked --lib mixed_ploidy_input
cargo test --offline --locked --lib existing_diploid_gold_and_explicit_star
cargo test --offline --locked --lib diploid_conditional_call_and_tie_guard
cargo clippy --offline --locked --all-targets -- -D warnings
```

The merger invocation is `REF CONTIG START END SINGLE1 SINGLE2 SINGLE3 NEW_OUTPUT`;
coordinates are explicit, not shifted. The existing offline genotyper remains
locked to its tested window. No original samples, references or raw test files
are bundled in the source patch. Default CLI and previous recovery artifacts
are unchanged. The next substantive gap is multiple concrete contributors at
one event: joint raw annotation aggregation and same-ALT/different-ALT merging
need an independent Broad oracle before opening that branch.

Three focused numeric/FORMAT tests pass, including the two existing diploid
golden tests. The combined parser is exercised by all four file-chain runs;
its name matches no standalone unit test, so no unit-test count is claimed.

The subsequent OFFLINE-SAME-ALT.md increment separately verifies two identical
SNP contributors with a reference third sample. Its narrower SNP exception
does not remove the multi-contributor deletion rejection described above.
