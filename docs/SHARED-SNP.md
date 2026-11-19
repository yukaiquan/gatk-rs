# One shared SNP across disconnected domains — milestone 104

`GATK_RS_OWNERSHIP_SHARED_SNP=1` is an ignored-test option requiring the existing shared-domain, disconnected, quiet-interval and padded-read options. Defaults and public commands remain unchanged. This is not general shared-variant calling or a released HaplotypeCaller replacement.

## Admission rule

Each nonreference read shared across evidence domains, or containing an event outside the requested domains, must have exactly one SNP. Across these records there may be only one shared/external event locus. A requested SNP must have a unique active-core owner and lie outside every other active region's padded span. An external SNP must lie outside every active padded span. Thus it is removed by regional clipping before assembly in the nonowner region, not merely excluded from final output.

The event manifest checks admission and completeness; it does not seed assembly or supply candidate positions. Activity is computed only in the requested domains. Independent candidate assembly, projection, completeness, allele mapping and output ownership checks remain. Existing single-sample/unpaired/biallelic/depth/quality/resource restrictions still apply. Shared indels, multiple events per shared read, multiple shared loci and SNPs intersecting foreign active padding fail explicitly.

This rule follows pinned original `AssemblyRegionIterator` sharing by padded overlap and `AssemblyBasedCallerUtils.finalizeRegion` hard clipping to the padded span before assembly. The guard deliberately stops at that early boundary. It does not infer safety from a final no-call or assume that events outside only the later genotyping window can be ignored.

## Evidence

Synthetic nonpathogen BAM/FASTA fixtures contain two quiet requests, 350–501 and 600–751, and two shared reads spanning 401–700. One shared read carries a SNP; the other matches reference. The shared SNP belongs to the left region with a local insertion/deletion in the right, or to the right region with a local SNP in the left. Both sharing directions are checked. No source-generated candidates or read-preparation results enter Rust.

The audit compares joint, left-only and right-only requests using scan, BAI and CSI with full original GATK 4.7.0.0 default and controlled configurations. Target fields are CHROM/POS/REF/ALT/GT/PL/GQ/AD. Actual original attachment names, original-method CIGAR/coordinate/base clipping, full-command candidate windows/sequences and prepared read/quality multisets are also compared. The evidence helper explicitly checks the alternate base survives owner-region attachment and preparation, and is absent from reference-identical nonowner attachment before assembly. Joint and separate per-core evidence and output unions must agree in this subset. Whole-contig equivalence is not asserted.

The alternate shared read changes owner AD to `11,11`, while the other region retains `12,10`. Dropping it from an index changes original AD to `11,10` at both sites; native traversal rejects the missing record through mandatory full-scan equality. This is an integrity-policy difference from original GATK, not a speedup or general stale-index detection claim without scanning.

Negative fixtures cover two events on one shared read, two shared loci on different records, a SNP at 502 inside foreign active padding, an ownership-changing normalized indel, duplicate names, late partial-site clipping, missing/corrupt/ambiguous indexes, damaged BAM and an omitted shared alternate record. Separate original observations document behavior without treating native refusal as equivalence. Option guards verify the path remains disabled without the new flag or its parent option. All refusals leave neither VCF nor trace, including late failures.

A separate fixture contains only the one shared SNP and an otherwise reference-identical second domain. Joint and owner-only runs are compared exactly. For the independent inactive domain, original activity diagnostics and the absence of PairHMM rows confirm that no active assembly occurs; native still explicitly refuses its unsupported zero-active-region path. These observations are not counted as successful native calls and do not relax the empty-region guard. [Evidence](shared-snp-inactive.json).

The final evidence set contains 44 exact full-command comparisons (36 two-active-region and 8 single-event joint/owner cases), 88 native scan/index checks, 56 boundary/integrity refusals, 12 option-guard refusals and 8 inactive-domain refusals. Sixteen additional original observations (12 boundary/integrity and 4 inactive-domain) are kept separate from passing comparisons. The verification report also records the historical regression result and Rust/example test totals.

## Reproduce and remaining gates

Use the pinned upstream jar/Java compiler and isolated pysam fixture environment already documented by the project:

```sh
python scripts/shared_snp_sources.py
python scripts/shared_snp_audit.py
python scripts/shared_snp_boundaries.py
python scripts/shared_snp_evidence.py
python scripts/shared_snp_options.py
python scripts/shared_snp_inactive.py
python scripts/shared_snp_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/shared_snp_verify.py
```

[Complete comparisons](shared-snp-results.json), [clipping and joint/separate evidence](shared-snp-evidence.json), [refusals](shared-snp-boundaries.json), [option guards](shared-snp-options.json), [historical regression](shared-snp-regression.json), [verification](shared-snp-verification.json), [source/license provenance](shared-snp-source.json).

General interval/caller release gates remain blocked. Shared indels, multiple shared loci, foreign-padding candidates, zero-active-domain output, broader clipping/pairing, scalable integrity, general calling confidence/annotations and public command integration are not established. Existing Apache-2.0 and dependency notices are retained. No new runtime dependency, upstream source/binary redistribution or external biological dataset is added.
