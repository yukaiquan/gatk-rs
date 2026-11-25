# Same-process validated reference reuse

`gatk_rust::reference_session::Session` opens a plain FASTA once, performs the
existing complete layout/FAI/dictionary/M5 audit, retains that same FASTA file
handle and parsed sidecar data, and serves multiple checked requests. It has no
serialized or cross-process cache. No CLI mode or existing input limit changes.
The original per-command paths remain intact.

The internal `merge_region_session` adapter reuses the existing region merge
engine and absolute reference callback. It still requires one ACGT contig <=4096,
reference file <=1 MiB and the exact previously verified two-sample single-SNP
region schema. It returns an unpublished string only after request checks succeed.
It neither reopens FASTA nor reconstructs a full sequence per request.

## Two-stage file handoff

The internal [region chain context](REGION-CHAIN-SESSION.md) now shares this session
across actual merge publication and independent reopened-file genotyping. Its
audit measures one full scan for both input orders without changing public CLI.

## Working-directory boundary correction

A relative FASTA path used to remain relative in the session's source-check paths.
After a caller changed its process working directory, the next request checked the
wrong FASTA/FAI/dictionary names and poisoned an otherwise valid session. Opening
now anchors the path to the original absolute location before both the audit and
stamp capture. It does not canonicalize symlinks: replacement at the original
pathname remains visible to the existing identity checks. No reference validation
is skipped, and this is not a new session implementation or cross-process cache.

The isolated subprocess regression opens `test.fa` relatively, changes working
directory, then makes three requests across two artificial text contigs, including
a line boundary. It measures the actual full-audit counter: exactly one scan, and
`audited_bytes` equals the original file length. Removing the original FAI after
those requests prevents the next closure from running, returns no result, keeps
the completed-request count at three and permanently invalidates the session.
The subprocess prevents cwd mutation from racing other unit tests.

Executed on Linux: all four reference-session tests pass, including M5 rejection,
changes during computation, replacements, truncation and sidecar failures;
Clippy all-targets and formatting checks pass. Only the existing artificial text
reference fixture was used. No variant-file regression, BAM, Caller or rejected
confidence test was executed. There is no new production CLI or claim that
independent per-shard processes now share an audit. Existing internal merge and
genotype adapters can reuse this same session; separate processes still audit
independently.

```sh
./scripts/cargo-local test --locked --lib reference::session::tests -- --nocapture
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
```

## Checks, identity and limits

Before initial open, the session records metadata for FASTA, FAI and dictionary;
after the complete audit it compares these snapshots and the actual open FASTA
handle. Each request checks them before and after computation. On the tested
Linux environment stamps include device/inode, size, mtime and nanosecond ctime.
File replacement, ordinary same-length writes, truncation, missing sidecars and
observed metadata changes invalidate the session permanently. A fresh session
must perform a new complete audit. Computation errors alone do not invalidate an
unchanged source. No partial request result is returned on a failed postcheck.

This is change detection, not immutable snapshots or a locking protocol. It cannot
promise detection against privileged metadata spoofing, unusual filesystem timestamp
semantics or every hostile concurrent mutation. There remains a time interval
between the last check and a caller publishing returned bytes. A request closure
must compute only and must not publish, leak intermediate bytes or hide errors.
The tested caller publishes only successful returned data with the existing
no-replace writer. Already published results from earlier successful requests
are retained if a later request fails; the series is not one atomic transaction.
Non-Unix stamps lack device/inode/ctime and are not a validated reuse platform
in this milestone. No cross-process trust is introduced.

The component uses the general Reference layer's existing i32::MAX contig bound,
metadata and line limits, 64 MiB query limit and optional M5 semantics. The region
adapter separately keeps the smaller core limits. The complete first scan remains
mandatory and O(file size). Subsequent requests make metadata checks and local
reads without repeating this scan. Sidecars are retained as parsed metadata,
not repeatedly read or treated as an external shared cache.

## Actual evidence

[Results](reference-session-results.json) report:

- One Rust process consuming the same approved frozen region inputs in orders
  SR, RS, RS, SR, followed by a successful identical retry: five successes,
  four published merged files, each complete data row matching the frozen
  GATK 4.7.0.0 baseline. These are reordered/repeated requests of one verified
  window, not evidence for arbitrary different windows or multi-site integration.
- A malformed subsequent input publishes nothing; the next valid request can
  still use the unchanged session. An existing destination remains unchanged.
  The driver executes with empty PATH and does not call Java/Python.
- Three distinct component tests: two pure artificial contigs of 20000 and 18000
  bases, reversed/repeated queries, exact cross-line output, failed query recovery,
  mutation/replacement/deletion detection, request-time mutation preventing
  publication, and M5 rejection. A thread-local test counter increments at the
  actual full scan loop; four successful reordered reads plus a failed query and
  recovery produce exactly one audit. The audit byte count equals file size.
  These tests are compiled in seven targets (21 executions, not 21 unique cases).
- Existing public region regression: two complete merged/final comparisons,
  19 guards. Existing cohort regression: 16 merges, 32 final comparisons, 88 guards.
- 656 Rust tests passed, six ignored; fmt and all-target Clippy passed.

The larger component-only FASTA consists of repeated artificial A/C bytes with
computed M5 and two contigs. It is not a HaplotypeCaller input/producer claim and
does not expand core long-chromosome or multi-contig admission. No BAM, Caller,
previously refused trials or user data were used. Original comparisons reuse
approved saved results; no new original biological pipeline was run.

```sh
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local build --locked --bin gatkrs
python3 scripts/region_session_audit.py --out tests/work/NEW-session
python3 scripts/combine_region_audit.py --out tests/work/NEW-session-region
python3 scripts/core_cohort_cli_audit.py --out tests/work/NEW-session-cohort
```

The harness requires saved approved fixtures and the repository toolchain/dependency
cache; it builds an offline scratch Cargo driver. It is not a new installed batch
command. Existing license/NOTICE attribution remains; no dependency was added.
