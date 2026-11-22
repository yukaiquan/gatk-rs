# Shared bounded caller — milestone 107

The actual activity → attachment/clipping → local assembly → event ownership/window → PairHMM → biallelic genotyping flow now lives in `src/bounded_caller/mod.rs`. `bounded_caller::call(&Config)` consumes explicit paths and typed options and returns a complete in-memory `CallOutput { vcf, trace }`. It does not read environment variables, launch Java/subprocesses, consume oracle intermediates, accept candidate sites, or write output files. Event-window and ownership helpers are library code too; historical test helper paths only re-export that implementation.

`tests/bam_ownership_audit.rs` now translates its historical environment interface into this API and passes the complete result to the existing no-clobber pair writer. The direct `tests/bounded_caller_api.rs` harness calls the same API with deliberately poisoned legacy environment variables and an empty PATH. It repeats each successful call in the same process to detect hidden state. Neither harness is a supported CLI.

**No HaplotypeCaller or experimental command is registered.** The extraction closes the duplicated orchestration part of release gate 1; it does not clear the seven gates together. The API is a research interface, not a stable production contract or a claim of general GATK equivalence.

## Explicit configuration and unchanged admission limits

`Config` contains BAM and FASTA paths, optional semicolon-separated intervals, `PcrModel::{None, Conservative}`, `ReadAccess::{Scan, Indexed}`, `Clipping::{InternalIndel, DisjointIndel}` and one `EvidenceProfile`. There is no implicit PCR model or inferred profile. BAI/CSI selection remains native through the existing adjacent-index rules. Indexed access still performs the mandatory complete-record scan audit; no speedup is claimed.

| Evidence profile | Existing bounded semantics |
|---|---|
| `WholeContig` | Whole-contig request, original default test admission |
| `QuietInterval` | One contiguous requested union with quiet endpoint guards |
| `QuietPadded` | Quiet request plus eligible reads in padded evidence |
| `Disconnected` | At most two requested domains, disjoint padded evidence |
| `SharedReference` | Disconnected domains may share reference-identical evidence |
| `SharedSnp` | Previously verified single, uniquely owned shared SNP subset |
| `SharedIndel` | Previously verified single, unshifted one-base shared indel subset; requires `DisjointIndel` clipping |

These profiles encode valid nesting; callers cannot independently enable inconsistent parent/child switches. All underlying read/event/refusal checks remain. The old environment adapter still rejects invalid or conflicting switches. With multiple invalid inputs, adapter configuration validation can now precede file traversal; no identical first-error precedence is promised for such multiply-invalid inputs.

The numerical/input subset is unchanged: one matching contig and sample; unpaired eligible primary reads; MAPQ 60/BQ 40; the existing restricted CIGAR, reference/dictionary, identifier, sorting and duplicate-name checks; complete normalized event ownership; diploid heterozygous biallelic calls with GQ >=30 and at least two informative reads per allele. Unsupported reads, ambiguous/foreign events, disqualified likelihood reads, empty active domains, or omitted observed events fail rather than returning a partial result. Existing explicit budgets remain: regular BAM/FASTA inputs <=64 MiB, reference length <=2000, retained reads <=256, indexed records <=1024, scanned records <=100000, assembly depth 4..128 and assembly span <=512. See the code and historical scope documents for additional checks; these limits are not performance or adversarial-input certification.

Only CHROM/POS/REF/ALT and GT/PL/GQ/AD are compared as calling outputs. QUAL, FILTER/INFO annotation, phase and reference-confidence/gVCF remain unimplemented. The historical test-only VCF source/header is deliberately retained for byte regression, not relabeled as a released caller.

## Verification and reproducibility

- `shared_caller_baseline.py` builds the exact milestone-106 Git tree (`ff95a8a93572f7dac4d93a32ff5718ca4ac1fabc`, remote commit `300e0bf`) in an isolated temporary checkout and preserves its executable for comparisons. The current working source is not used as its baseline.
- `shared_caller_api_audit.py` generates fresh deterministic random, nonpathogen 1600-base references and synthetic BAMs: one SNP, cis SNPs and a nonoverlapping SNP plus insertion. Across two PCR configurations and scan/BAI/CSI it checks 18 cases against full GATK 4.7.0.0 and requires byte-identical VCF/trace from baseline, legacy adapter and direct API. Six complete original commands provide the oracles. Seven profiles are separately checked against the baseline. Six negative inputs check quality, paired reads, duplicate names, truncation, no variation and missing index; refusals and absence of outputs must match. Inputs are hashed and temporary fixtures removed. No original intermediates or known variant positions enter Rust configuration.
- `shared_caller_regression.py` reruns the existing complete-command, clipping, interval/index, refusal and output-safety chain through the refactored adapter, then restores all historical JSON reports. This includes the 13 ordinary-output scenarios from milestone 106. Historical observations are not rewritten as new evidence.
- Unit/helper tests are reused in their new library location. Six redundant helper-test executions disappear from older test crates; the helper assertions themselves are retained. Default Rust tests now report 200 passed and 6 ignored (the sixth is the new explicit API harness); examples report 65 passed. Strict Clippy and rustfmt are checked separately.

On a checkout containing the recorded history, with Rust, Java and the pinned test-only indexer available:

```sh
python scripts/fetch-oracle.py
python -m venv upstream/csi-oracle-venv
upstream/csi-oracle-venv/bin/pip install pysam==0.23.3
python scripts/shared_caller_baseline.py
python scripts/shared_caller_api_audit.py
python scripts/shared_caller_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/shared_caller_verify.py
```

The existing `cargo-local` wrapper uses an isolated `.cargo`/`.rustup`; restore that installation before using it. The GATK archive/JAR are hash-checked against `upstream-lock.json`. pysam 0.23.3 generates test indexes only and is not a runtime dependency. See the recorded verification for the toolchain actually used.

## Output and remaining release gates

The compute API has no output path and returns nothing on error. Publication remains a separate responsibility. The existing test adapter uses milestone 106's same-parent, no-clobber pair writer; normal rollback remains conditional on cleanup availability and is **not crash-atomic two-file publication**. New entry-level I/O/parser semantics still need acceptance.

Still unresolved: a fully accepted user entry and coherent final advertised subset; general partition/empty-domain and foreign-padding/normalization behavior; scalable index integrity; representative larger/repetitive/adversarial input validation; final command parser, header and output failure/recovery checks. New 1600-base fixtures are additional independent evidence inside the existing small-reference limit, not a performance demonstration or grounds to widen admission. Gate 1 is partial until an accepted entry reuses this exact flow. Gates 2–6 remain partial/blocked; gate 7 must keep reporting these limits.

No new third-party source or Cargo dependency is introduced. Existing project implementations and their source/license records are moved/reused; LICENSE, NOTICE and dependency notices remain. The original GATK binary and synthetic working data stay ignored and are not distributed in the Rust repository.

## Milestone 108 update

`Config.inactive` is an explicit typed policy; `Reject` preserves the old behavior. `CoveredReference` admits only the fully covered single-domain, exact-reference, zero-activity subset documented in [INACTIVE-CALLER.md](INACTIVE-CALLER.md). Empty BAM, uncovered/low-depth domains and general inactive-domain semantics remain unsupported. No command is opened, no reference format or M5 handling is changed, and all seven release gates have not passed together.
