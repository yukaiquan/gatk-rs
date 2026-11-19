# Likelihood flooring and fixed-error filtering (milestone 71)

`likelihood_postprocess` adds single-sample original-GATK-tested postprocessing to the raw candidate/read matrix. `normalize_and_filter` operates on an explicit candidate-major matrix, reference row index and qualified read lengths. `process_candidates` resolves the reference row by its base sequence in the CandidateLikelihoods result rather than assuming that graph ranking places it first.

## What normalization means here

GATK AlleleLikelihoods.normalizeLikelihoods floors poor likelihoods; it does **not** subtract the best value or make columns sum to probability one. For each read, the floor is best eligible log10 likelihood plus the supplied negative cap. Values strictly below that floor are raised; all other values are unchanged. In symmetric mode the reference can be the best eligible allele. In asymmetric mode the reference is excluded from selection of the best, but its own value can still be raised by an alternate-derived floor. Single-row matrices are unchanged. Cap -infinity disables flooring. An all-negative-infinity column remains negative infinity; unsupported NaNs are rejected instead of assigned an arbitrary best allele.

The library then follows the original non-dynamic filtering branch: threshold = -4 * min(2, ceil(qualified_length * expected_error_rate)). A read is rejected only when its best likelihood across all rows is strictly below that threshold; exact equality survives. Qualified length must be supplied explicitly (1..4096), corresponding to the original transient HMM-quality-array length when present, otherwise read length. Error rate must be finite in [0,1]. The developer pipeline uses its explicitly prepared read length. This is not DRAGEN dynamic quality filtering, and its result is not a genotype posterior.

The result retains the complete floored matrix before filtering, ascending original indices for retained/rejected reads, and a compact filtered matrix. Caller-owned original reads remain available through those indices; this does not implement the full GATK filtered-evidence object lifecycle. Input matrices are not mutated, duplicated observations retain separate identities, and no candidate rows are removed. All reads may legitimately be rejected, yielding one empty row per candidate.

## Domain and interfaces

Require 1..256 rows, 0..128 columns and at most 4096 entries, a valid reference row, equal row lengths and nonpositive finite values or negative infinity. Zero evidence columns are supported; zero allele rows are explicitly rejected. Positive values, NaN, malformed dimensions, unsupported length/rate/cap and resource overflow fail. The supported cap is any negative finite number or negative infinity; zero and positive infinity are invalid. All validation occurs before returning modified values.

The standalone `likelihood_postprocess` developer example reads TSV reference-index/cap/include-reference/error-rate/comma-qualified-lengths/semicolon-separated-matrix-rows. Each row contains comma-separated log10 values; dot represents an empty length list or matrix row. Output is retained indices, rejected indices, complete floored rows and filtered rows. Dot represents an empty list/row. Limits: 8 MiB input, 10000 profiles, one million total input entries and 32 MiB output; errors exit 2 without partial stdout.

The existing candidate_likelihoods example keeps its default raw output. Opting into `--fixed-postprocess CAP INCLUDE_REFERENCE ERROR_RATE` computes the full raw assembly/PairHMM matrix, resolves the reference sequence, floors and filters. Output adds retained/rejected original indices and reports remaining read count; DP-cell metadata still describes raw PairHMM work. Candidate rows then contain filtered likelihood columns. Graph scores remain separate. Invalid modes such as dynamic postprocessing are rejected. This is a developer pipeline, not a GATK CLI command or full caller implementation.

## Independent original comparison

Run `python3 scripts/likelihood_postprocess_differential.py`. The Java adapter constructs original AlleleLikelihoods, invokes its original normalizeLikelihoods, then invokes the original ReadLikelihoodCalculationEngine default fixed-error filter. A stub implementation of the unused likelihood-computation interface throws if called; no normalization/filter algorithm is recreated in the adapter. Each numerical profile is run with both a transient HMM-quality length (physical dummy read length differs) and an untagged physical read of the supplied length.

557 matrix profiles match original floored values exactly and retain/reject the same original read indices in both modes. Cases cover reference rows at different positions, reference inclusion/exclusion, disabled caps, all-infinite columns, threshold equality/adjacent floating values, error-rate ceil transitions, extreme finite values, zero columns, maximum 4096 entries and seeded matrices. Sixteen invalid matrix/budget cases and three invalid integrated modes preserve stdout.

Eighteen composed synthetic paths independently build candidates with original GATK graph classes, compute original EXACT PairHMM likelihoods, then apply original flooring/filtering. Native retained/rejected indices match exactly and retained likelihoods agree within the existing 1e-10 raw PairHMM tolerance. All/none/some read rejection, duplicate identity and a reference candidate outside the first row are covered. All inputs are independently generated synthetic data, not patient/pathogenic data. The original 63-profile/5318-entry raw matrix regression is rerun after extending its developer example.

All 71 unit tests, formatting, strict Clippy and release build pass. Results and frozen verification are in likelihood-postprocess-results.json and likelihood-postprocess-verification.json. This is targeted numerical/workflow regression, not full-command or clinical validation.

## Remaining caller work and licensing

Still missing: dynamic qualification, general BAM/active-region read attachment, complete read preprocessing/PCR/DRAGstr models, candidate-reference alignment and event extraction, multi-sample behavior, allele marginalization, genotype likelihoods/priors/calls and gVCF output. Existing repeated/cyclic assembly restrictions, finite candidate budgets and near-tie ordering differences remain. Native BAI/CSI behavior is unchanged. Outputs are postprocessed likelihood matrices and read-selection indices, not variants.

Pinned Apache-2.0 source hashes for AlleleLikelihoods, ReadLikelihoodCalculationEngine and PairHMMLikelihoodCalculationEngine are in likelihood-normalization-source.json and were reverified. Existing upstream LICENSE/NOTICE and component obligations remain retained. Rust, adapters and synthetic fixtures are independently authored; no runtime dependency or external dataset added. Original sources/JAR/generated classes remain ignored.

The accompanying inventory correction is bookkeeping: TOOL-INVENTORY.md records 11 genuinely registered partial commands rather than the stale four. These library modules and diagnostic examples do not make HaplotypeCaller an implemented command, and command counts do not measure overall completion.
