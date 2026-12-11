# Eight-sample remote-reference Combine (experimental, plain only)

This increment continues `c24ddc4e25a3ed224f9a232c3679506407f0a53d` and
only enables the independently tested Combine step. Eight-sample Genotype and AF
remain unchanged and reject this sample count. No final VCF is delivered here.

## Contract and implementation

The existing `--rust-experimental true --rust-input-mode rust-pair` profile accepts
`--rust-cohort-size 8` only for eight checked plain Rust sources: exactly two
single-SNP remote-reference producers, contributing at distinct positions at least
250 bases apart, and six reference-only tracks. Each SNP producer must cover the
other SNP with positive reference evidence. Exactly two reference-only tracks are
canonically uncovered at each site; all four uncovered tracks must be different.
The two remaining reference tracks cover both sites.

The parser collects at most eight `-V` values and subsequently checks the exact
count and selected profile. The existing per-source schema, sample uniqueness,
reference/REF, record/cardinality, contiguous coverage, depth, CIGAR-derived Caller
source, and phase restrictions remain. Data determine contributors, uncovered
tracks, block boundaries and allele-vector projections; no runtime sample names,
positions, or expected PL/AD values were introduced. No probability or annotation
formula changed. Three/five contracts retain their original coverage restrictions.
Other counts, source combinations, events and compressed/bundle transport are not
admitted by this extension. Existing input and reference budgets are unchanged.
Source labels identify validated schema versions, not cryptographic authenticity.

The first installed candidate exposed a separate five-argument collection limit,
which rejected the sixth `-V` before reaching the new cohort contract. Its logs and
outputs are preserved in `$ROOT/evidence/eight-combine-final`. The corrected final
installation is `$ROOT/install-eight-combine-v2/bin/gatkrs`.

## Actual acceptance

The driver independently reran Broad GATK 4.7.0.0 and Rust Caller/Combine from the
same artificial BAM/FASTA and parameters, orders A-B-C-D-E-F-G-H and
H-C-F-A-G-B-E-D. Broad gVCFs never entered Rust. Rust processes used an empty PATH.
Both orders have 33 identical merged data rows, also identical to the prior
`c24ddc4e` oracle. Every column, including INFO ordering, GT/AD/DP/GQ/PL/MIN_DP/SB,
reference blocks and END is compared literally. Sample names/order and readability
are independently checked with HTSlib. Run-dependent header metadata is excluded.

Each order's eight Caller data files also match Broad, with row counts
31,31,15,29,15,15,29,15 for A through H. At the left SNP A contributes,
E/H are uncovered; at the right SNP B contributes, C/F are uncovered. D/G cover
both; source positions and all sample fields remain data-derived. The merged
zero-depth reference sample evidence remains uncalled and flat, not a covered
reference call. Final AN/QUAL are outside this increment's acceptance.

Fourteen negative checks refuse without new output: duplicate sample, missing or
unknown source, late invalid END, REF mismatch, truncated PL, nonflat zero-depth PL,
duplicated reference coverage, mismatched cohort count, missing source mode,
compressed output, CSI bundle, existing output and eight-sample Genotype. The
existing output hash stays unchanged. In particular Genotype refuses the genuine
new persisted Rust merge; its AF implementation is not invoked or enlarged.

Full commands, hashes, all compared rows and error messages are in
[eight-remote-reference-combine-results.json](eight-remote-reference-combine-results.json).
The final cold run took 32.63 seconds (run provenance, not a speed benchmark).

## Reproduce

From the original source directory with its retained locked artificial fixtures:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  ../tools/cargo/bin/cargo install --locked --offline --path . \
  --root ../install-eight-combine-replay
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --eight-sample --combine-only \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-eight-combine-replay/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/eight-combine-replay
```

Output directory must be new. Input/reference/jar locks are checked first; missing
fixtures fail. Additional synthetic reference BAMs are generated deterministically
from locked geometry and the actual artificial reference; their hashes are recorded.
No raw BAM/FASTA or external jar is included in the recovery patch.
`acceptance_complete=true` with `combine_only=true` is only Caller/Combine acceptance.
Omit `--combine-only` for older three/five end-to-end tests; eight-sample final
calling remains unsupported.

## Retained checks and limits

Fresh old three/five two-SNP full chains and their 13/15 negative checks pass.
After the final argument-collector correction, both orders' Combine/Genotype for
these old cohorts were replayed with the final installed binary: all eight outputs
match their fresh Broad-validated rows. Project tests pass 421 tests, with eight
existing ignored tests; strict all-target Clippy passes. The independent Genotype
parser, joint workflow and AF source files are unchanged from the base commit.

No generic eight-sample multi-site, indel, phase, mixed-ploidy, compressed, large
reference or production support is claimed. Default behavior remains unchanged.
Only artificial nonpathogen data were used; no push, deployment or upload occurred.

Subsequent final-calling acceptance: [EIGHT-REMOTE-REFERENCE-GENOTYPE.md](EIGHT-REMOTE-REFERENCE-GENOTYPE.md). The earlier boundary above is historical evidence, retained without rewriting its results.
