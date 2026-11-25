# CSI, command rename and capacity review

This is a focused review of public CSI generation/full-scan workflow, the gatkrs rename and the proposed capacity change. It is not a claim that every GATK command or every dataset is supported. Whole-project command coverage is tracked separately.

## Confirmed defects fixed

- `prepare_stream_scan` previously treated every sidecar `symlink_metadata` error as absence. Only NotFound now means absent; permission/path/metadata errors propagate explicitly. The probe runs only for compressed inputs so unrelated plain VCF paths do not acquire sidecar filename restrictions. Unit tests cover NotADirectory and dangling symlinks; actual CLI tests cover NAME_MAX and ordinary plain input at a long filename. A valid TBI plus dangling CSI still rejects ambiguity in streaming mode.
- README incorrectly said native CSI generation and VCF CSI were unsupported. Current text now distinguishes native VCF CSI generation and explicit streaming VCF scans from unsupported BCF, CountVariants CSI input and BAM index creation. No historical result files were rewritten.
- General CLI help incorrectly said streamed SelectVariants excluded intervals/ALT trimming. It now links the verified subsets. Executable naming remains gatkrs; the private repository, Cargo package, VCF producer identities and upstream attribution are unchanged.

## CSI EOF decision, based on execution

A generated CSI with only its final 28-byte empty BGZF member removed is accepted by both the native structure reader and HTSlib 1.21, and yields complete query hits. This is retained as deliberate index compatibility. It does not mean arbitrary truncation is accepted: truncating one more byte (inside the data member) or truncating the decoded CSI structure fails in both engines. A streamed source VCF missing its EOF member is still rejected. No BAM reader behavior was changed to implement a CSI-only policy.

## Actual checks

[Focused results](csi-quality-review.json) cover those transport cases, zero-record output with readable zero-reference CSI, POS=2,147,483,647 with a real HTSlib query, rejection at POS+1, metadata errors, long plain filenames, broken/dual sidecars, version spelling and active Python script paths. Native commands run with empty PATH; all inputs are abstract synthetic final VCFs.

The capacity change has separate [before/after, structure and input-byte evidence](CSI-CAPACITY.md). Full CSI generation and full low/long-coordinate workflow audits were rerun, including explicit `.csi` query paths, no-overwrite, late-stage failure and racing publication. Cargo all-target tests passed 494 tests, 6 ignored; Clippy and formatting passed. The focused audit initially matched its own obsolete-path assertion literal; that audit-only false positive was corrected and the full audit rerun.

The rename's prior [cold-install evidence](GATKRS-RENAME.md) verifies a sole installed gatkrs binary outside the source checkout. The fresh [cold installation audit](quality-install-results.json) passed 18 complete workflow comparisons, 3 guards and 8 publication races, plus standalone CSI and CSI workflow checks. It used an empty dependency cache, target and install root, reused the installed Rust compiler, and ran the installed binary outside the checkout with empty PATH. The source_commit in the evidence precedes only this documentation amendment.

Remaining limits: structural index checks do not establish data/index association or freshness; native VCF CSI traversal is a full scan, not seeking; decoded index and input budgets remain finite; source mutation after final checks and process-kill/power-loss cleanup are not guaranteed. Index EOF acceptance is narrower than accepting partial structure. Actual 16/64 GiB byte-cap boundaries were exercised with small injected unit-test budgets, not full-size files. Pending caller entrances and other repositories are untouched.
