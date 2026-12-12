# Three-sample overlap differential: retained guard, not acceptance

This is a test-only increment over the accepted two-sample deletion/interior-SNP plain chain. No Caller, Combine, Genotype, numerical kernel, default or admission guard changed. The three-sample chain is **not supported by this checkpoint**.

## New independent evidence

The driver calls the existing pair cold-run driver first, creating new artificial reference/BAM files and independently running both installed Rust and pinned Broad GATK 4.7.0.0. It retains the exact two-sample 22/21 Caller rows, 41 merged rows and 2 final rows in both orders, and all 36 existing negative/no-publication checks.

A third independent BAM is then generated from the same artificial reference, with sample C, 16 exact-reference single-M unpaired reads, eight staggered starts (330 through 337 zero-based), length185, BQ40 and MAPQ60. Both event positions are genuinely covered. This is not a zero-information sample. Each engine runs its own Caller over `chr1:300-610 -ERC GVCF`; Rust uses its existing explicit reference-only mode. Both C gVCFs have **16 complete data rows** and match byte-for-byte, including the sample header, END/MIN_DP/DP/GQ/PL. The original A/B Caller outputs are generated from raw BAM in the same invocation, not borrowed from Broad.

Broad independently completes ABC and CBA orders: **56 merged records and 2 final records each**. The final records are identical between those orders. C is `0/0` at both sites, with DP16 and GQ48. At the deletion anchor its AD is `16,0` and PL is `0,48,716`; at the interior SNP/star its AD is `16,0,0` and PL is `0,48,716,48,716,716`.

| Actual Broad field | Pair | Trio with covered C |
|---|---:|---:|
| Anchor AN | 4 | 6 |
| Interior AN | 4 | 6 |
| Anchor QUAL | 405.88 | 405.25 |
| Interior QUAL | 457.26 | 456.59 |
| Interior ExcessHet | 1.7609 | 0.9691 |

Anchor AC stays1, interior AC stays1,1; AF/MLEAF become0.167 (or0.167,0.167). These numbers are observations, not values used to generate any Rust output. The change in QUAL proves that appending reference GT columns or adjusting AN alone would not be sufficient.

## First actual Rust blocker

In each order, installed Combine is called with its own three Rust Caller files and:

```
--rust-experimental true --rust-input-mode rust-pair
--rust-single-deletion true --rust-three-sample true
```

It returns exit1 before producing a merged file:

```
ERROR: selected isolated-variant profile requires exactly two original plain gVCFs and plain merged output; no other profile or index option
```

The text comes from the existing profile-combination guard in `src/combine_gvcfs.rs`; the supplied files are genuine Rust files, not original/Broad files. No Rust trio Genotype is executed because no valid Rust trio merge exists. Broad merged/final files are never substituted into Rust inference.

Static inspection identifies why removing that guard is insufficient:

- `merge_access` admits `Shape::DeletionSnp` only for two sources and requires one event on each track; it has no tested reference-only third track for this shape.
- `validate_rust_deletion_overlap` currently validates eleven columns and two samples. The added reference sample changes the interior FORMAT/PL projection and must be checked independently, including MIN_DP and missing AD.
- `overlap_joint`, `distinct_joint::joint_star` and retained-call star arrays require two samples. The ordinary cohort AF API explicitly uses non-star semantics, so substituting it would change the meaning of spanning deletion.
- `joint_count` dispatches sample_count3 to its SNP three-sample calculation before its two-sample indel branch. It is not an already verified trio indel-anchor route.

These are inspected implementation boundaries, not additional executed failures. The next useful code step is a checked third covered-reference track in the overlap merger, then sample-list-aware indel-anchor and star inference verified against these new real Broad values. This test does not authorize arbitrary new events or bypass source checks.

## Reproduce

Python requires pysam; Java and the pinned Broad4.7.0.0 jar are required. The candidate must be an installed binary. The output directory must not exist.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_trio.py \
 --record-blocker --binary ../install-overlap-joint/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/diploid-overlap-trio-new
```

The report contains exact command vectors/logs, input hashes, both complete Broad final records, Caller comparisons and first rejection. Hashes of raw reference/index/BAM files are checked again after all runs. `complete=true` means the diagnostic finished; **`full_chain_exact=false` remains explicit**. Without `--record-blocker`, this incomplete chain exits unsuccessfully rather than masquerading as acceptance.

Locked offline Rust tests (459 passed,10 ignored) and strict all-target Clippy were rerun. The original pair was cold-run in this test, including its 36 negative checks. Existing six/twelve compressed cohort artifacts are preserved, not claimed as newly rerun in this test-only increment. No synthetic raw data, binaries, jars or bulky logs are committed. No real/production/pathogen data, main update, deployment, compression expansion or numerical change is part of this work.
