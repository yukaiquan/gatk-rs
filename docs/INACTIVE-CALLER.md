# Covered reference-only inactive output — milestone 108

The shared Rust API now has an explicit `InactivePolicy::{Reject, CoveredReference}` configuration field. The historical adapter sets `Reject`; the enum default is `Reject`. There is no new CLI, no gVCF/reference-confidence mode, no reference-format expansion, and no M5 change. This research API addition requires Rust callers constructing `Config` to specify the policy.

`CoveredReference` permits a header-only VCF only after the existing complete input/index validation, activity calculation and quiet-boundary checks finish, and only if:

- the evidence profile is `WholeContig` or `QuietInterval`, with one requested domain;
- there are no active regions, no observed events, and every unsmoothed activity probability is exactly zero;
- every requested reference position has 4–128 eligible reads in its pileup;
- all retained reads have a single M CIGAR and match their reference slice exactly;
- all existing sample/contig, reference, quality, flags, read-name/order, file-size and read/resource checks pass.

A failure does not return a partial result. No early return bypasses BAM traversal, CRC validation or the mandatory BAI/CSI full-scan consistency check. The existing output writer remains separate; its no-clobber and ordinary-error rollback limits are unchanged. The empty VCF ends immediately after the sample header newline, without a blank data record. Active results keep the old rendering byte-for-byte.

## Observed original behavior, not presumed equivalence

Fresh nonpathogen random references (seed 470108) and abstract synthetic reads were supplied to fixed GATK 4.7.0.0. Seven cases were kept distinct: covered whole contig, covered quiet interval, uncovered whole-contig tail, empty BAM with a declared sample, no-coverage interval, depth one, and a single uncovered interval endpoint.

In the 28 original commands (seven cases × two index formats × two model configurations), GATK exited successfully, emitted the declared sample header with zero variant records, and its assembly-region diagnostics contained no active core. This does **not** establish equivalent evidence quality or justify admitting every case in Rust. The 107 baseline refused all seven; the initial observations are retained separately.

The current matrix has 112 Rust executions: seven cases × BAI/CSI × two models × scan/indexed × reject/opt-in policy. Only the two fully covered cases under opt-in succeed (16 executions). Their inactive core boundaries match GATK diagnostics; sample columns match; pysam independently opens the header-only VCF with zero records. All other 96 executions refuse without VCF or trace. In particular, empty BAM, no coverage, incomplete coverage and low depth remain unsupported even where original GATK emits a header-only file.

Seven additional guards cover a weak alternate read among 128 reads, depth 129, late BAM CRC corruption, corrupt BAI, corrupt CSI, an unsupported shared-domain profile, and a pre-existing output file. They preserve pre-existing files and leave no new output or staging. A previously supported active SNP case is byte-identical under both policies. Thus absence of an activity peak is not used to erase alternate evidence or skip input validation.

## Regression and reproduction

The existing 18 scan/index comparisons against full GATK and the milestone-106 baseline, seven profile checks and six default refusal checks were rerun. All 13 milestone-106 output-safety scenarios were rerun. Regular Rust tests, examples, strict Clippy and formatting were run. This stage does **not** claim a fresh rerun of the entire long historical regression chain; milestone 107 retains that evidence. Historical JSON files are restored byte-for-byte after the selected regression.

```sh
python scripts/inactive_caller_audit.py --verify
python scripts/inactive_caller_guards.py
python scripts/shared_caller_api_audit.py
python scripts/output_publication_audit.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/inactive_caller_verify.py
```

Prerequisites are those in SHARED-CALLER.md: hash-locked original JAR, project Rust installation, pinned test-only pysam and the independently rebuilt milestone-106 comparison executable. `inactive_caller_audit.py` without `--verify` is an observation mode for the code being executed; the retained initial observations were captured before this implementation and are historical, not a substitute for the verification run.

## Remaining gates and provenance

This closes only a small explicit inactive-domain case. General empty-domain behavior, uncovered loci, padded/shared/disconnected inactive requests, arbitrary interval boundaries, wider input/resource contracts and the final user entry remain unaccepted. A zero-record variant-only VCF is not proof that every reference base is confidently homozygous reference. No confident reference blocks or fabricated QUAL/GT annotations are produced.

M5 validation remains for a separate input-contract stage; `src/reference.rs` is unchanged. Existing calling default, CLI registration, dependencies, LICENSE and upstream source records are unchanged. The new admission guard and synthetic test code are original project work; no real samples, biological reference datasets or third-party implementation were added.
