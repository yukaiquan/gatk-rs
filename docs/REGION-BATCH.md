# Bounded same-process independent region batch

`region_chain::Context::batch(&[Request])` is an internal interface accepting
1–32 independent requests, each with two input paths and a NEW destination
directory. One Context retains one fully audited reference Session across batches.
Inputs are read serially with existing bounds. No genotype evidence is shared
between requests or between stages: each request writes `merged.g.vcf`, then the
existing independent parser reopens that specific file to produce `final.vcf`.

Each request uses a private same-parent staging directory and existing Linux
no-replace directory publication. A request succeeds only after both files exist
and reference checks pass. Ordinary failures remove that request's stage and
produce an ordered error result, allowing following requests to proceed. Existing
files/directories/symlinks are never replaced. Cleanup failures are reported with
the path, not hidden. Destination parents must be trusted against concurrent entry
replacement; crash durability or cleanup after process termination is not claimed.
The batch itself is not atomic: earlier successes remain on later failures.

The API preserves the existing short reference, two-sample single-SNP region
contract. It adds no public CLI, long-contig admission or cross-process cache.
Repeated independent requests are not a multi-site calling workflow. Reference
mutation still poisons the shared Session; it is not silently reopened.

## Executed result

The prior approved positive-depth extracted files and pinned-original frozen
region results were used unchanged. Input hashes and positive DP are checked
before execution. One process with empty PATH ran:

- A six-request batch: four successes, one late malformed source, one already
  existing destination containing a sentinel. Following requests still succeed.
- A 32-request batch alternating the two saved input orders, all successful.
- Empty and 33-request batches rejected before any request computation.

All 36 successful requests match complete frozen original five-row merged output
and one-row final output. Exactly **one actual full reference audit**, 1845 bytes,
was measured across all 38 requests. There were 72 successful stage computations.
Each successful directory contains exactly the two expected files; the existing
sentinel is unchanged, failed output absent, and no private stage remains.
[Per-request order/hashes and counters](region-batch-results.json).

These are repetitions of one fixture, not 36 distinct biological cases. No BAM,
Caller, new variant set, confidence-file regression or previously refused action
was executed. Four Session unit regressions, harness Clippy, repository Clippy and
format checks pass. Initial build hit disk exhaustion; only reproducible audit
`target` caches were removed, retaining all inputs and evidence. A subsequent
Clippy cleanup-branch issue was fixed before the successful execution.

```sh
python3 scripts/region_batch_audit.py --out tests/work/region-batch-v3
./scripts/cargo-local test --locked --lib reference::session::tests
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Use a fresh output directory. No license, attribution or dependency changes.
