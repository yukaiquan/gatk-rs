# Distinct-ALT artificial diploid Caller evidence

Base `df0312a7def8cf9035512d4e14a524daa0db0026`. This increment establishes the
first independent step and freezes the actual downstream blocker. It does not
change runtime algorithms, source admission, public CLI or resource limits.

A newly generated 2000-base random reference (seed 87405, unique local 15-mers)
and two raw artificial nonpathogenic BAMs have one SNP at POS1169, REF=A.
ALT1 supports C, ALT2 supports G. Each has 30 single 110M reads at staggered
starts, MQ60/BQ40, 15 reference and 15 ALT observations. The one requested
interval is `artificialLow:900-1400`. Each sample is diploid. The source FASTA,
FAI/dictionary, BAM/BAI hashes and executed commands are retained independently.
No previous fixture or source tag is rewritten.

## Actual Caller result

The current installed `gatkrs HaplotypeCaller --rust-experimental true` runs
from each original BAM with empty PATH. Each complete **20-line gVCF data
section matches independent Broad 4.7.0.0 byte-for-byte**, including 19 reference
blocks and one variant. HTSlib reads both Rust products. Source headers remain
genuine Rust, not copied Broad metadata.

Both single-sample variants have GT=0/1, AD=15,15,0, DP30, GQ99,
PL=581,0,581,626,626,1253, QUAL573.64. The differing ALT is discovered from each
BAM. These expected numbers occur only in evidence/tests, not runtime code.
No-clobber and too-narrow read-containment negatives fail without new output.

## Actual Broad downstream, not Rust downstream

New Broad Combine and Genotype processes consume only independent Broad Caller
outputs. Input order matters for ALT order in this fixture:

| Input order | Merged ALT | Final ALT | ALT1 GT | ALT2 GT |
|---|---|---|---|---|
| ALT1, ALT2 | G,C,NON_REF | G,C | 0/2 | 0/1 |
| ALT2, ALT1 | C,G,NON_REF | C,G | 0/1 | 0/2 |

Sample columns remain ALT1,ALT2 in both cases. NON_REF above denotes the literal
`<NON_REF>` symbolic allele. The combined file has four alleles including it,
so each diploid PL has **10 entries**, not six. After removing NON_REF, the final
three-allele PL has six entries. For a sample whose own ALT is first:

`581,0,581,626,626,1253,626,626,1253,1253`

For a sample whose own ALT is second:

`581,626,1253,0,626,581,626,1253,626,1253`

AD is respectively 15,15,0,0 or 15,0,15,0. The existing checked Number=G
component reproduces both expansions with maps [0,1,2,2] and [0,2,1,2], and
subsets both correctly to six entries. A new regression freezes these actual
oracle vectors and rejects treating a six-entry source as four alleles. This is
PL projection evidence only: it does not infer ALT ordering or prove whole-file
Rust merge/final equivalence.

Broad final QUAL is 1146.52, AC=1,1, AN=4, AF=0.250,0.250. These are **Broad-only
final observations**, not independently produced Rust joint calls.

## First concrete blocker

Both permutations of the genuine Rust Caller gVCFs were passed to the existing
`native_distinct_merge_dev`. Both reject before publication:

`unexpected or conflicting producer declaration: ##source=gatk-rust-isolated-snp-development`

The current replay-based low-coordinate chain separately requires exactly three
samples with ploidies 2/4/6; it is not a two-diploid substitute. The underlying
newer merge kernel's multi-contributor branch also requires identical concrete
SNP alleles. No guard is removed here. The next bounded change needs an exact
input-bound two-diploid replay contract plus independently verified distinct-ALT
union ordering and projection, not a source-label replacement or guessed sort.
Rust merged/final output for this pair remains unverified and unavailable.

## Reproduce

```sh
cargo build --offline --locked --bin gatkrs --examples
python scripts/high_coordinate_mixed/check_distinct_alt_callers.py \
  --jar "$PINNED_GATK_4_7_JAR" --binary target/debug/gatkrs \
  --output "$NEW_ARTIFICIAL_DIRECTORY"
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --all-targets -- -D warnings
```

Python requires pysam; the generator pins the Broad jar SHA before running it.
It invokes the real installed Rust command, never uses Broad gVCF as Rust input,
and records all independent commands and hashes. The new output directory must
not exist. This is a small synthetic evidence test, not production support.
The old low-coordinate mixed SNP and high-coordinate dosage-trio final are
regressed separately; no old artifacts are overwritten. Recovery includes only
code/tests/documentation, not raw fixtures. No push, upload or deployment.
