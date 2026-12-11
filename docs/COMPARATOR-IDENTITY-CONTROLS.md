# Comparator fault controls and sample identity permutation

Test-only follow-up to local3dcfa373 / remote684e7fd4. No Caller, Combine,
Genotype, scientific component, default or existing comparator implementation
changes. Uses only retained artificial nonpathogen six/twelve-sample, two-distant-
SNP, same-ALT multi-contributor plain inputs and the installed accepted binary.

## Missing coverage and new checks

The cold-chain driver already compares exact data rows and sample header order,
and has runtime malformed-input tests. It lacked direct tests proving that the
comparison itself rejects a structurally readable lost sample or altered PL.
The new script extracts and executes the actual existing `rows`/`compare`
functions from its AST, without importing/rerunning the entire driver and without
copying its comparison logic.

For each cohort and both original input orders (four accepted final VCFs):

* Remove one sample column from both #CHROM and every data row. HTSlib can read
  the resulting smaller file, but the exact comparator must reject it.
* Increment one non-minimum PL entry, preserving GT and all other fields.
  HTSlib can read the file, but the exact comparator must reject it.

All8 fault controls reject; all4 unchanged-file controls pass. None of these
fault-injected final files is submitted to a scientific command.

## Identity rather than argument-order check

For each six/twelve cohort and two input orders, cyclically relabel the same
sample-name set in temporary copies of each previously verified single-sample
Caller gVCF. Scientific rows, source markers and all other metadata stay intact.
Each old name moves to a different name, so ALT/reference/no-coverage identities
really change; this is not just a permutation of -V arguments.

Broad4.7.0.0 Combine/Genotype and installed Rust Combine/Genotype then independently
consume their own relabelled Caller copies. All16 command invocations succeed.
The4 merged files and4 final files match Broad exactly (data rows and sample
header), and also match the old Rust output under the explicit bijection and
sorted columns. Consequently totals/INFO stay unchanged while each complete
sample field follows its new name. Across controls and both comparison axes,
20 comparisons pass. Source file SHA256 values are rechecked at the end; no
original artifact was modified. Elapsed12.88s is a run duration, not a benchmark.

This is a retained-gVCF identity transport/regression test, not a new BAM-to-Caller
cold run, new science range or new provenance guarantee. Broad outputs are only
comparison targets; Rust commands consume Rust Caller copies. The identity-mapped
old final file is generated only after both independent computations, for a
separate identity invariant check. Existing runtime guards remain unchanged.

## Reproduce

With the retained fixture reports and products (absent inputs fail):

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_comparator_identity.py \
 --root .. --binary ../install-multi-genotype/bin/gatkrs \
 --output ../evidence/comparator-identity-replay
```

The output directory must be new. Rust commands use empty PATH; HTSlib/pysam only
reads. [Report](comparator-identity-results.json) records commands, input hashes,
binary/comparator hashes, each bijection and each negative check. Only this script,
document and small report are added. No raw fixtures or binaries are included.
Runtime Rust tests/Clippy are not rerun for this Python-only change; their prior
459-pass/strict-Clippy acceptance is retained, not represented as a new run.
