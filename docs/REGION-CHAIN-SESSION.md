# Same-session Combine → saved file → independent Genotype

The internal `native-gvcf-oracle/region_chain.rs::Context` holds only one audited
reference Session. `combine` calls the existing region merge adapter and writes a
new plain merged gVCF. `genotype` opens that actual file through the bounded input
reader and invokes the existing complete merged-input parser with the Rust region
producer contract. It receives no genotype evidence retained by Combine. Each
stage checks the same reference before and after computation and again before
publication. No new statistics, producer identity or schema relaxation is added.

This interface is internal and compiled by the dedicated audit harness. It is not
registered in `gatkrs`, and separate CLI processes still audit independently.
The intersection remains the existing short, one-ACGT-contig <=4096 reference,
<=1 MiB audited reference/input budgets, two-sample single-SNP region contract.
Only the saved positive-depth region fixture was executed this round. The script
checks hashes and rejects nonpositive source DP before running Rust. No new
biological fixture, BAM, Caller, confidence-file test or multi-site flow is used.

## Measured evidence

The same naturally matching extracted inputs used in the installed 9cef844 region
handoff are read unchanged from `core-region-input-v3`. The independent frozen
original GATK result is `docs/core-region-input-results.json`; no new Java command
was run and expected rows are used only for comparisons after Rust exits.

One process, empty PATH, both SR/RS input orders:

- Both merged files match all five original data records.
- Both independently reread final files match the complete one-record original
  VCF, including sample columns and INFO annotations.
- Actual full-audit starts = **1**, bytes audited = **1845**. The counter is
  incremented at the real full-layout audit entry, not inferred from outputs or
  assigned by the harness. `thread_audit_runs()` counts all audit starts on that
  thread, including failures; the harness measures its before/after difference.
- Seven failure checks: four existing-file attempts preserve exact bytes, late
  malformed merged input produces no final file, late malformed source produces
  no merge, and deleting the original FAI prevents any new final output.
- The session reports eight successful computations: four initial stage
  computations and four recomputations before publication rejects existing files.
  This counter does **not** count published artifacts. Invalid records/source
  checks do not advance it.

[Actual rows, hashes and measurements](region-chain-session-results.json).

The four reference-session unit tests also pass (including source replacement,
truncation, changes during requests, missing sidecars, M5 and working-directory
checks). Both harness and repository Clippy pass. Formatting passes. The first
harness compilation exposed duplicate module imports; it was corrected to reuse
native `block`/`schema` modules before any file-chain run. No full suite or broader
core-profile regression is claimed.

## Publication and reuse limits

Each stage uses the existing no-clobber single-file writer. These are caller-owned
private staging paths, **not** an atomic two-file result bundle. A successful merge
is retained if later genotyping fails, and earlier successful outputs remain.
The failing stage does not publish its result. The caller is responsible for
staging-directory lifetime and any later directory transaction. Metadata checking
is not a filesystem snapshot; existing concurrent-mutation limitations remain.
No full audit, dictionary or M5 check is skipped; no cross-process cache is trusted.

```sh
python3 scripts/region_chain_session_audit.py --out tests/work/region-chain-session-v2
./scripts/cargo-local test --locked --lib reference::session::tests -- --nocapture
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
```

Use a fresh output directory. This is two orders of one approved fixture, not two
independent biological scenarios. Dependencies, licenses and upstream attribution
are unchanged.
