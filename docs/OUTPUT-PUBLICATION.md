# Caller test output publication — milestone 106

The ignored `bam_ownership_audit` entry now uses the reusable `output_pair::write_new_pair` writer after the entire VCF and diagnostic trace have been computed. This fixes the ordinary-error witness recorded at milestone 105: a directory at the VCF destination no longer leaves a new trace. No calling algorithm/admission/default model or public command is changed, and no experimental caller entry is opened.

## Current contract

- Both destinations must name different absent entries in the same existing canonical parent directory. Existing files, directories, hard links and symlinks (including dangling ones) are refused. Alias paths resolving to one destination are refused. Different parents, including cross-filesystem pairs, are unsupported and rejected before staging.
- The implementation currently requires Unix identity checks and a local filesystem supporting hard links and directory synchronization. Unsupported operations fail; there is no fallback to an overwriting rename.
- A fresh private directory is created in the output parent. Both byte strings are written completely to newly created files and synchronized before either destination is installed. Staged directory/file modes are 0700/0600 subject to the process umask.
- Publication uses atomic **no-clobber hard-link creation per path**, which protects a destination that appears after preflight. On a normal returned error, the writer attempts to remove its published links, staged files and staging directory. A replacement with a different filesystem identity is preserved; unexpected staging entries are never recursively deleted.
- With an exclusively controlled, stable parent and a filesystem that still permits cleanup, ordinary write/sync/publication errors leave no artifacts owned by this attempt. Existing contents are not overwritten. If cleanup itself fails or ownership changes, the error explicitly reports `rollback/cleanup incomplete` and affected paths. It does not silently claim that cleanup succeeded.

## Explicit limits

**Rollback is not crash-atomic two-file commit.** Readers may observe the first complete file before the second link exists. Kill/abort/panic/power loss can leave staging, one output, or both outputs before success is returned. Synchronization improves durability but does not make two independent names a transaction. No panic-unwind or crash recovery protocol is implemented.

The caller must prevent concurrent mutation/replacement of the parent directory, mounts, or this attempt's entries. Identity checks protect observed replacements but are not a defense against adversarial rename/unlink races between check and removal. Filesystem failure, revoked cleanup access, or external entries can prevent rollback; those states are reported rather than deleted indiscriminately. Do not claim unconditional cleanup under those conditions.

Cross-directory/cross-filesystem publication is intentionally not attempted. This new output-path restriction and refusal to overwrite replace the old test adapter's unsafe writes; numerical behavior and public CLI defaults are unchanged. The other historical examples/test adapters have not been converted and are not covered by this writer's guarantee.

## Verification

Eight library tests cover successful exact contents, existing outputs in both positions, directory/dangling-symlink conflicts, aliases/missing/different parents, ten injected I/O boundaries (including partially written staging, one or two published links and final directory sync), an actual competing destination during the second hard link, replaced published entries, and obstructed cleanup. The last two explicitly verify preservation/reporting of foreign entries rather than promising universal rollback.

`output_publication_audit.py` builds fresh synthetic nonpathogen BAM/FASTA under an owned temporary directory and invokes the actual ignored caller with an empty PATH. Thirteen scenarios check success and unchanged target fields against a pinned historical comparison, retrying existing outputs, VCF/trace directory conflicts, pre-existing files, a dangling symlink, identical/alias paths, a missing parent, different parents, an input-file destination and a real kernel write failure. The write failure uses a child-only 32-byte file-size limit with SIGXFSZ ignored, producing EFBIG rather than killing the process. Complete before/after tree snapshots prove preservation and absence of new artifacts. The temporary fixture is removed after testing.

Historical BAM/FASTA command comparisons and damaged-input/refusal suites are rerun separately; the milestone-105 I/O-failure JSON remains a historical record, not a description of current behavior. New behavior is recorded in [output results](output-publication-results.json), [historical regression](output-publication-regression.json) and [final verification](output-publication-verification.json).

```sh
./scripts/cargo-local test --locked output_pair
python scripts/output_publication_audit.py
python scripts/output_publication_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/output_publication_verify.py
```

## Future experimental entry decision

Prefer **one primary VCF commit**, with diagnostics independently requested/reported so their status is not confused with the VCF transaction. If a jointly visible VCF/diagnostic artifact is required, publish a single directory bundle using a suitable same-filesystem atomic no-replace directory operation and an explicit recovery/durability design. Neither design is exposed as a new entry in this stage.

Gate 5's observed ordinary-write leak is fixed for this test path, but general entry I/O/overwrite/recovery semantics, a common calling library flow and the remaining release gates still require acceptance. The existing milestone-105 witness can be reproduced at its recorded commit; use the new output audit on current HEAD.

The writer and tests are original project code using only Rust/Python standard libraries and existing synthetic fixture helpers. No new dependency or third-party source is added; existing LICENSE/NOTICE and upstream provenance remain.
