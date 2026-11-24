# Cross-read-group QNAME: reference-block discrepancy diagnosed

Based on private main `9aabe5b`. This increment changes only test oracles, synthetic diagnostics and documentation. Rust runtime, one-RG rejection, pair validation, output protection and both blocked integrations are unchanged. No paired gVCF publisher or joint entry was implemented or retried.

## First evidence change

The pinned original `AssemblyBasedCallerUtils.cleanOverlappingReadPairs` partitions reads by **sample**, then calls `FragmentCollection.create`. That collection keys pending records by **QNAME**, without RG in the key. In the observed fixtures, four records share each QNAME across two RGs. Two later records with overlapping physical spans are joined across RGs even though they are not each other's original RG-scoped mate. This happens before reference likelihood calculation; it is not PL rounding or block aggregation.

The original `FragmentUtils.adjustQualsOfOverlappingPairedFragments`, invoked with the reference-confidence settings `true, OptionalInt.empty(), OptionalInt.empty()`, caps the agreeing overlapping bases at Q20. The original `finalizeRegion` bytecode shows this cleanup is applied to both retained and hard-clipped pileup read collections. The probe sorts with the original ReadCoordinateComparator, prints the exact collected pairs, calls the unchanged cleanup method in memory and then the original ReferenceConfidenceModel at chr1:600 (reference T). It writes no BAM or VCF.

The fixture's underlying RG-scoped pairs remain nonoverlapping. This diagnosis describes GATK's actual QNAME grouping in the bounded example; it does not declare general cross-RG data valid, infer arbitrary collision behavior or enable a Rust emulation of the cleanup.

## Causal controls and complete original calls

[Raw evidence](cross-rg-cleanup-results.json) records two samples, each unchanged plus three explicitly labeled synthetic counterfactuals. Six new pinned HaplotypeCaller runs complement the two frozen original outputs. No original input is overwritten; altered BAMs are test controls only, never runtime input rewriting or an admission workaround.

| Sample/control | Quality histogram at600 before cleanup | After cleanup | Before PL | After PL / original block PL |
| --- | --- | --- | --- | --- |
| Z unchanged | Q24×14, Q32×10 | Q20×24 | 0,72,770 | 0,72,593 |
| M unchanged | Q26×14, Q38×10 | Q20×24 | 0,72,858 | 0,72,593 |
| Z namespaced QNAME | Q24×14, Q32×10 | unchanged | 0,72,770 | 0,72,770 |
| M namespaced QNAME | Q26×14, Q38×10 | unchanged | 0,72,858 | 0,72,858 |

Renaming QNAME with the RG prefix removes all12 cross-RG collected pairs. Both complete resulting original gVCF data-row sets equal the previously validated unique-name mixed-strand originals. Swapping only RG labels preserves all original data rows, the12 collected pairs and the Q20 cap. Setting all input BQ to20 makes before/after identical while the12 pairs still form. All eight probe-after PL arrays exactly match the actual original reference block covering600. DP24/GQ72 stay unchanged while the third PL changes. No float tolerance is used for these PL/data-row comparisons.

The stored traces include both RGs, QNAMEs, pair ends and starts, so the explanation is inspectable without relying only on a final genotype. Original output hashes and JAR hash are checked. Pinned bytecode snapshots for the three cleanup classes are retained under the local work directory with hashes in the evidence.

## Guards and reproduction

All eight inputs still fail the current Rust multi-RG annotation guard with empty stdout—including the namespaced control. Thus the controls were not used to bypass the existing admission limit. Existing single-RG regression passes12 whole-row comparisons/94 rows and13 guards. No Rust code changed, so the previous487-test result is historical; no new full Rust test run is claimed.

```sh
upstream/csi-oracle-venv/bin/python scripts/cross_rg_cleanup_audit.py \
  --prepared tests/work/paired-annotation-audit \
  --cohort tests/work/rust-cohort-v1 --out tests/work/cross-rg-new
```

The script compiles `tests/oracles/CrossRgCleanupProbe.java` against pinned GATK4.7.0.0, creates new ordinary synthetic controls, runs original HaplotypeCaller and compares the in-memory cleanup/likelihood results. Prepare prerequisites as in [PAIRED-ANNOTATIONS.md](PAIRED-ANNOTATIONS.md); use a new output directory. Existing regression was rerun with `scripts/paired_annotation_recheck.py` into `tests/work/cross-rg-old-regression`.

Source provenance: GATK commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8; JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Fragment source/license records remain in [bam-fragments-source.json](bam-fragments-source.json) and [fragment-quality-source.json](fragment-quality-source.json). This independently authored test adapter links only the original oracle during tests; Apache-2.0 source notices and project LICENSE/NOTICE remain retained. No real biological samples, new dependencies or other projects were used.
