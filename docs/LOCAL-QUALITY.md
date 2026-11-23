# Milestone 115: one short local quality reduction

The existing developer configuration now admits one contiguous run of **at most five bases at BQ30..38 per read**, with all remaining bases at BQ39..41. Zero reduced bases remains valid. MAPQ40..60 and all other existing limits remain unchanged. This admission rule checks read positions/qualities only; it does not use known variant positions. Other API configurations retain their previous quality contract.

The supported reduction may lie near a variant or at either read end. Longer runs, separated reduced positions, BQ below 30, missing quality and BQ above 41 are still rejected. No lower-quality clipping algorithm, main CLI or gVCF was added. Existing activity, clipping, capping and likelihood algorithms are reused.

## Evidence

`python scripts/local_quality_probe.py` reconstructs a **temporary, nonproduction** BQ10..41 candidate from the pinned milestone-114 source tree, then runs 24 fixed-GATK original commands and 72 scan/BAI/CSI checks. [Probe results](local-quality-probe.json) retain both matches and mismatches. All tested BQ30 local cases match. BQ10 around the SNP produces six divergent access-mode results:

- SNP-only input: original GATK produces no variant records; candidate Rust rejects because there is no active region.
- SNP-plus-insertion input: original emits only the insertion; candidate Rust rejects because an event has no unique active-core owner.

These are the first observed pipeline boundaries, not a claim to have fully traced every numeric cause. A rejected candidate is not counted as a compatible empty VCF. Original BQ10 terminal agreement in these small fixtures is also insufficient to admit general low-quality reads. Production retains explicit BQ10 rejection.

`python scripts/local_quality_audit.py` tests the final actual implementation: [38 original GATK 4.7.0.0 commands and 114 Rust checks](local-quality-results.json). There are 63 accepted exact-field comparisons and 51 refusal checks. Cases distinguish a five-base reduction around the SNP, nearby reduction, left/right terminal reduction, mixed values within the patch, SNP-plus-short-insertion and reference-only output. Scan/native BAI/native CSI are separately exercised. BQ29/10, six-base runs and separated reductions are rejected; depth-two reference evidence and uncovered requested positions remain rejected. Original records and refusal results are recorded separately. Accepted CHROM/POS/REF/ALT/GT/PL/GQ/AD agree exactly without tolerance or hardcoded output.

`python scripts/local_quality_preprocessing.py` provides [44 synthetic quality-capping comparisons](local-quality-preprocessing.json). Interior/terminal patterns include BQ10/29/30..38, background BQ41 and MAPQ40/60. All four capped arrays match the original private-stage oracle. This validates capping only, not a complete low-quality clipping implementation.

`python scripts/local_quality_regression.py` runs [previous-path regressions](local-quality-regression.json): the full milestone-114 matrix (135 checks plus seven configuration refusals), original 12 valid calls and 20 refusals, 13 no-clobber/publication scenarios, unit/example tests and Clippy/format checks. Historical evidence is restored. It does not rerun every historical milestone.

All data is independently generated abstract synthetic BAM/FASTA; no real samples or pathogen reference is used. Java/pysam are validation tools only. Rust subprocesses run with empty PATH and generate candidates independently. Existing [GATK quality source/license provenance](caller-quality-source.json) applies; new scripts/fixtures and admission logic are original project work, with no new dependencies or copied external Rust code.

## Remaining boundaries

One sample, unpaired evidence, quiet contiguous intervals, file/record/read/window budgets, reference/M5 handling, index integrity, no-coverage refusal and ordinary VCF no-clobber publication remain unchanged. Low-quality active-region/event ownership and general quality trimming are still incomplete. This round ends with this bounded tier and its reproducible failures; it does not open the next quality tier or waive release gates.
