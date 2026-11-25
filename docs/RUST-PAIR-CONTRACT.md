# Natural two-sample Rust producer pairs: evidence boundary

Update: a later [original-only three-pair baseline](ORIGINAL-RUST-PAIR-BASELINE.md) now supplies combined/final evidence for selected saved pairs. The audit below records the earlier absence; Rust integration remains unopened.

At private main `0a79774`, **natural saved pairs exist, but this audit does not
establish a verified two-sample merge**. No public/internal admission or runtime
code changes are made.

## What is actually available

Nine saved SNP producer outputs and ten saved pure-reference outputs share the
same FASTA SHA-256 (`4d7d6579323220979917868d6bdb9ff2fb659360a747c75595a23e8f95da7397`)
and `chr1:301-750` interval. They form90 natural candidate pairs, with distinct
unchanged sample names `sample` and `REF`. No file is renamed, relabeled, spliced,
resampled or regenerated. Their complete rows match the existing individual
original baselines. The audit also rechecks the other three SNP/two reference
outputs but does not pair mismatching references/intervals.

Both producer schemas match their existing exact Rust templates, retaining
`gatk-rust-isolated-snp-development` and
`gatk-rust-reference-only-development`. The SNP has six NON_REF PLs and the
reference blocks have three PLs; all90 cases have exactly one reference record
covering the SNP position. That raw record is recorded in the report, including
GT, DP, GQ, MIN_DP and PL. No missing field is filled, likelihood expanded,
sample value borrowed or new combined row constructed. A matching interval and
individual-row equality are necessary conditions, not combined-model evidence.

[Machine-readable report](rust-pair-contract-results.json) includes file hashes,
exact schema checks, samples, intervals, concrete variant/reference evidence and
the reviewed source hashes.

## Why an entry is not opened

The reviewed saved baseline roots are `core-tail-final`,
`isolated-snp-gvcf-v1`, `reference-only-bam` and `caller-joint-edge` (219 VCF files,
excluding directories/symlinks). None contains a two-sample `sample`/`REF` header.
Thus no independent **combined and final** original baseline for these natural
pairs was located in those approved evidence families. This is not an assertion
about every file elsewhere in the workspace. Original individual producer rows
cannot substitute for the missing pair-level oracle. No new original run is
performed in this audit.

There are also two separate code-contract gaps:

* Public Combine calls the original-input `merge`, not the Rust-input profile.
  `merge_rust_cohort` explicitly requires3–5 samples. Neither rule is changed,
  and original/Rust producer types are not mixed by default.
* The current Genotype reader's Rust merged mode means the output of the
  original-producer merger. It requires the original-derived merged declarations
  and two `HaplotypeCaller_<sample>` provenance records. A faithful merger of
  Rust-native producers cannot invent those original command records. Reusing
  the source label alone would still fail exact schema validation. The internal
  Rust-cohort metadata writer intentionally omits original provenance.

These are substantive consumer contracts, not permission to rewrite headers.
No new merge or Genotype path is attempted, and no automatic rejection was
encountered in this read-only audit. The blocker is absent pair-level evidence
and an unvalidated consumer schema, not a claimed new approval denial.

## Next acceptance conditions, not an implemented integration

A later separately reviewed step needs an independent original merge/final
baseline for a selected *existing*, naturally matching pair, in both input
orders, without rewriting producer files. A new two-sample Rust contract would
then need explicit source selection, sample/interval/schema validation and
correct block splitting, reference likelihood expansion and annotation handling.
Any faithful merged schema must be independently admitted by the consumer
without fabricated original provenance. Complete intermediate/final records,
DP0 versus missing evidence, failure cleanup and existing-file protection must
be verified before exposure. Existing original-input and3–5-sample paths must
remain unchanged. No paired, multi-site or denied flat-terminal-block test is
included or implicitly authorized by these conditions.

```sh
python3 scripts/rust_pair_contract_audit.py > /NEW/report.json
```

The script only reads approved saved artifacts, manifests and source, printing a
report. Missing fixtures fail; it never creates BAMs, invokes callers/mergers,
uses Java, or alters input files. Two identical runs and `git diff --check` pass.
No Rust algorithm tests were rerun for this documentation/evidence-only change.
Attribution, dependency and licensing files are unchanged.
