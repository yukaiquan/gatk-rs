# One shared one-base indel — milestone 105

This stage does not expose an experimental calling entry. The [user-milestone assessment](EXPERIMENTAL-CALLER-MILESTONE.md) keeps the original release gates intact and identifies concrete orchestration, I/O, interval and validation blockers. The work below is the requested fallback, inside the existing independent ignored-test flow.

## Enforced subset

`GATK_RS_OWNERSHIP_SHARED_INDEL=1` requires shared-domain/quiet/disconnected/padded options and `GATK_RS_OWNERSHIP_DISJOINT_CLIP=1`; it is mutually exclusive with the shared-SNP option. Default behavior and registered commands do not change.

A nonreference read shared by evidence domains, or carrying an external event, must contain exactly one one-base internal insertion/deletion and no other event. Across these reads there may be only one event interval. Its CIGAR-derived anchored reference coordinates must equal its normalized event coordinates. Normalization shifts are explicitly refused even when they might have the same owner; this is a bounded native admission restriction, not an original-GATK limitation.

A requested event, including its complete REF span and anchor, must belong to one active core. It must not overlap any other active region's padded span. An event outside the requested domains must lie wholly outside every active padded span. Therefore the other region receives a read from which the complete gap/anchor context has already been removed by original-compatible clipping before assembly. Events touching foreign padding, shifted ownership/coordinates, multiple shared events/loci and longer shared gaps fail. No final no-call inference or candidate-site hint is used.

Inherited restrictions remain: one sample/contig, nonpaired selected primary reads with MAPQ 60 and every base quality 40, one/two active cores and bounded reference/read/assembly resources. Emitted calls must be diploid heterozygous, GQ >=30 and have at least two informative reads for each allele. Read disqualification, homozygous/reference-only calling and broader quality behavior are not admitted.

The original implementations used for comparison are pinned: `AssemblyRegionIterator` attaches by padded overlap; `AssemblyBasedCallerUtils.finalizeRegion` clips before assembly; `ReadClipper.hardClipToRegion` uses inclusive reference bounds. The native flow uses existing Rust activity, assembly, likelihood and genotyping components and the already verified disjoint-gap clipper. It independently discovers candidates from BAM/FASTA. Original diagnostics are read only by the comparison driver.

## Comparison scope

Generated nonpathogen BAM/FASTA fixtures cover left/right ownership of a one-base insertion/deletion, with a local SNP in the other core. Two records span both regions; one matches reference and one carries the indel. Requests are 350–505 and 600–751. The left endpoint range was extended beyond the older SNP-only fixture because indel-adjacent evidence must also remain outside the unchanged 51-base quiet guard. No production guard was relaxed.

Joint, left-only and right-only requests are compared with complete original GATK 4.7.0.0 calls under default and controlled configurations. Native scan and actual BAI/CSI traversal must agree after mandatory complete-record scan auditing. The suite contains 48 exact full-command comparisons and 96 native mode checks. It checks active cores, actual original attached names, clipped coordinates/CIGAR/bases, candidate windows/sequences, prepared read/quality multisets and CHROM/POS/REF/ALT/GT/PL/GQ/AD.

The [clipping evidence](shared-indel-evidence.json) checks that the gap remains in owner-region attachment and preparation, but is absent from reference-identical foreign-region evidence before assembly. Per-core joint/separate evidence and final calls agree in the admitted fixtures. Owner AD is `11,11`, other-core AD is `12,10`. No whole-contig equivalence or broader interval support is inferred.

Sixty-two input/integrity refusals cover two events on one read, two shared loci, an external anchored gap inside foreign padding, normalization shifts, longer gaps, duplicate names, late partial-site evidence, missing/corrupt/ambiguous indexes, damaged BAM and an index omitting the alternate shared record. Twenty-four option guards check absence, missing parent/clipping options and conflicting SNP/indel options. These validation refusals leave no VCF or trace. Twelve separate original boundary/integrity observations are not counted as positive comparisons.

**I/O atomicity is a separate unresolved blocker.** The existing ignored-test wrapper writes trace before VCF. An intentionally invalid VCF destination leaves a trace after the write error; [the entry audit](caller-entry-gate-audit.json) reproduces this on owned scratch paths and cleans them afterward. No claim of all-failure atomicity or user-ready entry is made. The test wrapper's overwrite/I/O policy must be replaced and validated before promotion.

## Reproduce and remaining work

```sh
python scripts/shared_indel_sources.py
python scripts/shared_indel_audit.py
python scripts/shared_indel_boundaries.py
python scripts/shared_indel_evidence.py
python scripts/shared_indel_options.py
python scripts/caller_entry_gate_audit.py
python scripts/shared_indel_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/shared_indel_verify.py
```

[Complete calls](shared-indel-results.json), [input refusals/original observations](shared-indel-boundaries.json), [option guards](shared-indel-options.json), [historical regression](shared-indel-regression.json), [verification](shared-indel-verification.json), [source/license provenance](shared-indel-source.json).

General interval calling, zero-active-domain output, normalized owner transfers, foreign-padding indels, shared SNP+indel combinations, longer shared gaps, pairing/complex CIGARs, representative larger inputs, transactional output and a common entry-level library flow remain unestablished. Source/NOTICE attribution and existing BAI/CSI/pysam provenance are retained; no new runtime dependency, upstream source/binary redistribution or external biological dataset is added.
