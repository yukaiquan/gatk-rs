# Isolated absolute six-ploid deletion gVCF

Base `050eeeca3162e23b9d30d62134920b613101fdae`. Scope is the same locked,
completely artificial, nonpathogenic, nonrepeat single-base deletion at a true
coordinate above 2^29. This closes the independent Caller data-row stage; public
HaplotypeCaller, Combine and Genotype admission is unchanged.

## Implementation

The previous guarded absolute assembly route now supports a callback inside its
existing reference Session and BAM/CSI snapshot boundary. The original numeric
API returns the same evidence. The new callback computes annotation and reference
blocks and serializes the truthful Rust header before final source stability
checks return. It does not reopen/audit the whole reference and never allocates
a whole-contig sequence. Runtime has no oracle path or subprocess.

QUAL and MLE counts come from the existing mixed-ploidy AF kernel with the
single-sample six-ploid likelihood vector and indel pseudocounts
`10, .00125, .00125`, not the SNP pseudocount. Rank sums, SB and RAW_MQandDP use
actual informative read assignments, qualities, strand and anchor query offsets.
The verified branch requires three actual ALT copies out of six. ExcessHet is
not synthesized for this non-diploid sample.

A reference-aligned buffer expands each admitted D to one gap with no base
quality; D advances the reference offset but not the query offset. Existing
indel-aware reference informativeness masks are reused, then PL values are
calculated for six copies. Called REF occupies anchor and the following deleted
base. Those positions cannot enter a reference block. SNP and old diploid
reference implementations are unchanged. Unit tests cover span exclusion,
seven-value arrays, depth and zero-coverage behavior.

`check_absolute_six_deletion_gvcf_dev` publishes a single new plain file through
the existing no-clobber writer only after all calculation and input checks.
The source is `gatk-rust-absolute-six-deletion-development-v1`; it does not
pretend to be Broad and is not admitted to downstream replay contracts.

## Actual independent comparison

The pinned Broad 4.7.0.0 oracle was previously executed from this exact original
artificial BAM and reference. The acceptance script checks its frozen hashes;
Rust only receives BAM/CSI, FASTA and interval. All **29 data rows match byte for
byte**, including QUAL/INFO/FORMAT. Headers intentionally identify different
producers and are not claimed byte-identical.

The measured anchor is 536872081, TG -> T,<NON_REF>, GT0/0/0/1/1/1, AD15,15,0,
DP30, GQ8, QUAL511.04, with 28 PL values. There are 28 reference blocks with
seven-value PL, including uncovered zero-depth blocks. The preceding block ends
at anchor-1 and the next starts at anchor+2. These values are recorded results,
not constants used by the implementation.

The executable runs with empty PATH and checks exactly one complete reference
audit. HTSlib reads the produced complete gVCF, verifies ploidy/PL dimensions,
block occupancy and boundary restart. Existing outputs are retained unchanged;
complex clip+deletion, truncated BAM, missing CSI, insufficient interval and
wrong reference must fail without publishing a file or partial stdout.

## Reproduce

```sh
cargo build --offline --locked --examples
PATH='' target/debug/examples/check_absolute_six_deletion_gvcf_dev \
  "$HIGH_FIXTURE/ref.fa" "$DELETION_BASELINE/SIXDEL.bam" \
  artificialHigh:536871812-536872312 "$NEW_GVCF"
python scripts/high_coordinate_mixed/check_absolute_six_deletion_gvcf.py \
  --fixture "$HIGH_FIXTURE" --baseline "$DELETION_BASELINE" \
  --bin-dir target/debug/examples --output "$NEW_ACCEPTANCE"
cargo test --offline --locked --lib deletion_tests
cargo test --offline --locked --lib absolute_window
cargo test --offline --locked --lib tetraploid_reference
cargo test --offline --locked --lib mixed_af
cargo clippy --offline --locked --all-targets -- -D warnings
```

Prerequisites are the same external local artificial fixture described in
`ABSOLUTE-SIX-DELETION-BOUNDARY.md`; no raw fixture is in the patch. The optional
`check_absolute_six_deletion_rows_dev REF BAM INTERVAL` returns data rows for
independent comparison; it does not publish a VCF file.

Regression scope: unchanged low-coordinate diploid deletion 22 rows, both
low-coordinate distinct-ALT final orders, high-coordinate native compressed SNP
chain decoded whole-file identity, and existing failure/no-clobber tests.

Not verified: other dosage, repeated/adjacent/complex/multiple deletions,
general indel assembly, a deletion BGZF/CSI output bundle, downstream source
admission, or production usage. No Combine/Genotype work in this increment.
No public CLI, threshold or reference budget relaxation; no push/upload/deploy.
