# Mixed-site PL tracing and bounded GQ/AD

Milestone 90 starts from private commit 54d294e. The comparison is reduced to four synthetic nonpathogen reads (two reference and two cis SNP+insertion reads), with original-depth, trans deletion and repeat-deletion controls. Mixed BAM-to-VCF calling remains disabled; existing defaults are unchanged.

## First divergence and correction

Original full HaplotypeCaller commands export their actual PairHMM inputs through `--pair-hmm-results-file`. Four input profiles each run default, controlled (EXACT/PCR NONE/k15/JAVA SW) and separately labeled default-with-EXACT configurations: twelve commands, twenty-four site comparisons, not twenty-four independent variants. Every comparison starts from identical BAM/FASTA. Full input hashes, commands, engine logs, candidate sequences, quality arrays, likelihood matrices and per-record comparisons are retained in mixed-pl-trace-results.json.

Original reference windows are 151, 160 or 172 bases versus the local 81-base slice. Adding the corresponding reference flanks to local candidates produces exactly the original candidate sets in these fixtures; native assembly on those windows independently recovers the same sets. The span difference is real, but does not establish a graph algorithm mismatch. No known event list is used to generate candidates.

For default configuration, the earliest substantive preprocessing discrepancy is missing CONSERVATIVE PCR adjustment in the prior *raw component comparison*. Existing native PCR adjustment reproduces every original insertion/deletion quality entry. The original controlled configuration uses NONE and matches the prepared read inputs without this adjustment. Native and original EXACT recurrence on identical traced inputs agree within 8.89e-16 across 384 pairs. Original default AVX output is not asserted numerically identical to EXACT; the debug dump has only six digits after the decimal and the replay retains its observed error. This engine/precision difference does not change final PL in the twelve runs tested.

For the four-read controlled insertion, local raw PL is `79,0,79`, versus original `78,0,78`. Applying the existing symmetric Q45 likelihood floor and ordinary evidence qualification yields `78,0,78`. The twenty-read version changes `394,0,395` to the original `390,0,390`. No evidence is discarded. Allele membership, max marginalization and GL/PL already match the original methods on the same matrices. Thus the correction is composition of the existing PCR and normalization stages; no PairHMM recurrence or genotype formula is modified to fit fixtures.

The independent ablation reassembles local read evidence, applies native PCR (NONE or CONSERVATIVE), scores and normalizes, then maps mixed sites. It uses original VCF only for comparison, not as an input. PCR-corrected raw PL matches 22/24 comparisons; PCR plus Q45 matches 24/24. GT, PL, GQ and AD all match for the corrected composition. The default-with-EXACT ablation remains distinct from the genuine default AVX run. This limited evidence does not resolve every milestone-89 context or enable general mixed calling.

## GQ and AD diagnostics

`multi_site_genotype --mixed-events --annotations` adds two diagnostic columns: uncapped integer GQ and reference/alternate AD (`.` when absent for a no-call genotype). Existing six-column output remains unchanged unless the new option is selected.

GQ is computed from the unrounded best-versus-next-best genotype log10 likelihood gap, with original nonnegative Phred rounding. VCF comparison caps it at 99 according to HTSJDK's GQ field accessor; the diagnostic retains the uncapped value. Unsupported integer overflow explicitly rejects. AD counts each read only when its best allele exceeds the other allele by **more than** 0.2 log10 units. Ties and uninformative reads do not increment AD. AD is absent for a no-call genotype and is not invented from PL or total coverage.

190 original-method profiles cover threshold-adjacent values, reverse evidence, low-confidence calls, no-call AD and random matrices. Actual original genotype assignment supplies GQ; the original DepthPerAlleleBySample method supplies AD. Twelve complete-command trace replays match all 24 GT/PL/GQ/AD comparisons. These annotation results use the explicitly supplied evidence matrix; general caller annotation-evidence selection remains outside scope. Invalid/all-impossible evidence and GQ overflow reject the entire batch, including after valid earlier input.

## Reproduce and limits

Run, in order:

1. `python3 scripts/mixed_pl_trace.py`
2. `python3 scripts/mixed_annotations.py`
3. `python3 scripts/mixed_pl_ablation.py`

The pinned original jar checksum is checked. Trace files and BAM inputs are regenerated under ignored tests/work; reports retain the necessary values. Eight actual native BAM entry-point guards still refuse mixed inputs without partial output. Existing multiallelic, overlapping, spanning-deletion and boundary guards remain.

This is a trace-backed component composition, not an original-equivalent Rust command. The Rust activity/evidence path still needs indel-aware read admission, clipping, normalized-span ownership and completeness audits. Broader preprocessing, site-specific annotation evidence, general multiallelic support, confidence/emission, phasing and gVCF remain unsupported. No new mixed BAM opt-in or default behavior change is introduced.

All 93 default tests, 65 example test executions, formatting and strict Clippy pass, along with the existing regional-SNP, mixed-event guard and likelihood-postprocessing suites. No dependency is added. GATK Apache-2.0 and HTSJDK MIT attribution/notices are retained; exact sources and hashes are in mixed-pl-trace-source.json and verification in mixed-pl-trace-verification.json.
