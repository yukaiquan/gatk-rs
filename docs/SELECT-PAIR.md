# Single-pass SNP / INDEL split (Linux extension)

```sh
gatkrs SelectVariants --rust-split-types true \
  -R reference.fa -V final.vcf.gz -O new-split-directory \
  --rust-output-bundle CSI
```

The new directory contains `SNP.vcf.gz`, `INDEL.vcf.gz`, and their `.csi` files. Omit `--rust-output-bundle CSI` for the same two BGZF files without indices. This is an explicit Rust extension, not an upstream GATK option. Only the five displayed parameter names are accepted (each once); `--rust-split-types` requires `true`. No intervals, sample selection, ALT trimming, filter expressions or additional options in this entry. Existing ordinary SelectVariants invocation behavior is unchanged.

The implementation calls the existing complete-reference audit and VCF visitor once, uses the same allele-type classifier and canonical `-R` header, and streams two bounded BGZF sinks. INDEL here means the existing exact INDEL type, not MIXED or every non-SNP record. All source records are validated even if neither sink selects them. Optional indexing separately scans **each newly written output**; this does not re-read the source VCF or reference. Reference layout, FAI, dictionary and M5 validation have not been removed. Reference allele correctness itself remains a ValidateVariants concern, as in the existing SelectVariants `-R` contract.

Input is local plain VCF or standard BGZF under the existing single-sidecar TBI/CSI structural-check/full-scan contract. Structural checks do not establish that an index belongs to the data. Existing line/header, 1024-sample, CSI structure and coordinate budgets remain; the selected-record/header buffer is at most 8 MiB. No unbounded full-output buffer, reference cache or cross-process trust cache is introduced. ASCII reference metadata path restrictions remain. Source files must remain stable during execution; no immutable snapshot is promised.

Both files, and optional indices, are completed in a private sibling directory before Linux no-replace directory publication. Ordinary errors clean the stage; existing directories, files and symlinks are never replaced. Concurrent same-target processes produce one winner. Abrupt process termination can leave a private stage; atomic visibility is not a claim of crash durability or cleanup after SIGKILL. Use a trusted destination parent.

> Since [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) an ordinary SelectVariants run with `-R` reads only the `.fai` and `.dict`, not the whole FASTA, so the audit counts below are those of the time of writing. The split still checks the whole reference once. Lines can be longer and samples more than stated above.

## Actual verification

`select-pair-results.json` records ten complete decompressed-byte comparisons:

* Both actual `9cef844` final-file input orders, with and without CSI, match the `6863a1d` frozen original SNP and header-only INDEL outputs (eight comparisons).
* An existing approved original-normalized final VCF with SNP and eight short insertions/deletions matches fresh pinned GATK 4.7.0.0 selection (two comparisons). No BAM or Caller is run.

All installed Rust invocations run outside the checkout with an empty PATH. HTSlib opens the explicitly named CSI and queries the SNP/INDEL positive records. For an empty VCF, both native and independently HTSlib-generated CSI contain no record-bearing contig: full iteration is empty, and an explicit `chr1` query raises the same missing-iterator error. The header and sample columns still exist and match the original exactly.

Nineteen guards include existing paths, concurrent publication, late malformed source, late BGZF corruption, dictionary/M5 failure, malformed CSI, ordinary write failure (SIGXFSZ ignored so EFBIG is handled), and unsorted data failing index construction **after the output files have been staged**. Neither failed bundle is published. Two additional old-mode byte comparisons are included in this guard count.

The test-only counters are incremented at the actual reference audit and source visitor, not estimated from the algorithm. On the approved frozen source, paired execution measured **1 reference audit / 1 VCF visit**, versus **2 / 2** for two ordinary invocations. This is a scan-count result, not a measured large-genome throughput or speedup claim. The ordinary test suite passed 675 tests with seven explicitly ignored fixture-dependent tests; the new counter test was separately executed and passed. Clippy with warnings denied and formatting checks pass.

Since version 0.1.4, site selection writes header, QUAL, FILTER and INFO as HTSJDK does (`src/vcf/canonical.rs`), so both files are also the same as upstream for an input whose INFO fields are not sorted. Full-byte equivalence is claimed only for the compared inputs.

## Reproduce with the retained approved fixtures

```sh
./scripts/cargo-local install --path . --locked --offline --root tests/work/new-pair-install
upstream/csi-oracle-venv/bin/python scripts/select_pair_audit.py \
  --bin tests/work/new-pair-install/bin/gatkrs --out tests/work/new-pair-audit
GATK_SPLIT_REFERENCE="$PWD/tests/work/nonref-likelihoods/balanced24/ref.fa" \
GATK_SPLIT_INPUT="$PWD/tests/work/region-bundle-installed-final/SR-final/final.vcf.gz" \
GATK_SPLIT_OUTPUT="$PWD/tests/work/new-pair-counts" \
  ./scripts/cargo-local test --locked --offline --bin gatkrs \
  frozen_pair_counts_actual_scans -- --ignored --nocapture
```

The test consumes only saved approved fixtures; it does not recreate upstream caller inputs. The audit harness requires Python/pysam and Java for independent verification, while the installed split requires neither. Output directories must be new. Existing GATK/HTSJDK attribution and licenses are unchanged; no third-party source was copied for this change.
