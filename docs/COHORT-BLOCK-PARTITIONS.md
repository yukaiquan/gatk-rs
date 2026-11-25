# Unaligned artificial cohort reference blocks

This extends the existing internal annotated six/twelve-sample single-SNP model. It does not change public CombineGVCFs/GenotypeGVCFs admission, native producer schemas, or caller behavior. All material is explicitly artificial and nonpathogenic; no BAM, HaplotypeCaller, multisite, or previously denied SNP-in-flat-terminal-block experiment was run.

## Implementation

The merger no longer assumes three aligned input/output rows. It validates each bounded input track for complete, ordered, nonoverlapping coverage, collects every sample boundary plus the SNP boundaries, and emits the resulting partition. It retains each covering record's depth, GQ and PL. At the SNP, reference evidence is projected from the block that actually covers that position. It does not borrow adjacent values or fabricate missing samples.

Every emitted REF is read from the actual one-based start in the supplied validated short reference string, including newly created block starts. Original GATK retains boundaries even when adjacent values coincide; a one-base reference output has INFO `.` instead of `END=POS`. Rust follows both observed rules. Reference access is still the existing bounded in-memory short-reference contract, not a claim of FAI/long-reference support.

`block_partition.rs` supplies common coverage/coordinate checks to both the actual internal merger and independent final-file parser. The latter reopens the complete merged file, locates exactly one SNP, validates every reference row and derives the final row from its fields. It no longer assumes the SNP is row two. The older unannotated profile retains its three-row restriction.

Bounds: one contig of at most 4,096 bases, exactly six or twelve samples, one internal biallelic SNP, positive nonflat reference evidence throughout, at most 256 input rows per sample and 256 merged rows. Existing source, per-sample depth, SB/MQ, annotation and confidence limits remain. Gaps, overlaps, unsorted rows, invalid coordinates, wrong REF, truncation, duplicate samples and excess budgets fail before publication. Missing coverage and zero-depth behavior are not enabled.

## Actual evidence

Pinned GATK 4.7.0.0 independently ran CombineGVCFs and GenotypeGVCFs for eight cases: six samples with one/three ALT contributors and twelve with one/six, each in forward/reverse input order. Reference samples have a positive-depth block spanning the SNP; contributors have a SNP flanked by differently partitioned reference blocks. Depths differ inside/outside the SNP block. A second, stronger run also varies GQ/PL between blocks, preventing success by always reusing the first reference block.

The final stronger run passes:

- Eight full Rust merged outputs: 15, 15, 15, 15, 26, 26, 25, 25 rows; **162 complete intermediate records** equal the original.
- Sixteen independent final outputs: both original and Rust merged inputs, **all final data fields equal** the original, including genotype evidence and annotations.
- Twenty-five guards: missing blocks, gap, reversed/overflow END, bad late PL width, wrong original/split REF, missing/tampered annotations, final-file corruption, existing outputs, and unchanged public rejection of six/twelve samples.

Every Rust invocation runs with empty PATH and consumes actual files. No frozen expected value is an algorithm input. Headers retain their honest original or Rust identities; equivalence is asserted for all data rows, not metadata bytes. Results and hashes: [original](cohort-block-oracle-results.json), [Rust](cohort-block-results.json).

The old aligned annotated matrix still passes eight merges, sixteen finals and 25 guards. Existing public three-sample final regressions pass 24 comparisons/67 guards; four/five sample regressions pass 16 merges, 32 finals/88 guards. Cargo all-targets: 674 passed, six ignored; all-target Clippy, formatting and private-driver tests pass. The new common coverage unit test exercises gaps, overlaps, reverse spans, coordinate overflow and one-base blocks.

## Reproduce

Use fresh directories, the repository's existing locked toolchain/dependencies and pinned original JAR:

```sh
./scripts/cargo-local build --locked --bin gatkrs
python3 scripts/cohort_annotation_diagnostic.py --unaligned \
  --out tests/work/blocks-oracle
python3 scripts/cohort_annotation_final_audit.py \
  --oracle tests/work/blocks-oracle --out tests/work/blocks-rust
```

Omit `--unaligned` for the prior aligned baseline. The private driver compiles the shared source modules, merges inputs, writes a new file, and invokes independent inference on that file. There is no installed six-plus command added by this work.

Remaining: true native producer evidence beyond five samples, partial/different coverage, larger and multiallelic cohorts, long references and broader confidence/state behavior. This closes the three-aligned-record assumption within the internal artificial contract; it does not establish general production gVCF compatibility. Existing Apache-2.0 licensing and GATK attribution are unchanged; boundary behavior is established by the pinned independent command comparisons.
