# Preassembly SNP likelihood evidence (milestone 66)

This is a bounded reference-vs-any evidence library, not an activity probability calculator or HaplotypeCaller command. `activity_evidence::snp_likelihoods` accepts an uppercase reference base, aligned bases, raw Phred qualities, ploidy and minimum quality. It returns accepted reference/nonreference depths and unnormalized log10 genotype likelihoods indexed by alternate-copy count (0 through ploidy). It matches the SNP-only, unit alternate-weight, non-flow, preassembly branch of pinned GATK 4.7.0.0 ReferenceConfidenceModel.

## Supported domain and numerical behavior

Reference/read bases are ACGTN; comparison is literal (including N). Qualities are 0..127; missing quality 255 and larger unsigned values are rejected. Ploidy is 1..8 and depth at most 10000. Empty evidence is valid and returns zero likelihoods/depths. Only qualities strictly greater than the supplied minimum participate, matching the original method. Heterozygous sums reproduce the original 1e-4 Jacobian lookup quantization and difference cutoff 8; accumulation retains upstream order and ploidy denominator subtraction. No normalization, PL rounding, priors, posterior inference or activity threshold is applied.

The caller must supply ordinary aligned bases without insertion/deletion/soft-clip adjacency; this numerical API cannot determine CIGAR context. It does not implement deletion quality, alternate weighting, flow reads, read realignment, HQ soft-clip count inference, caller read filters or multi-sample genotyping. Do not feed these log10 likelihoods directly into the activity smoother. The intervening original PL conversion and MinimalGenotypingEngine prior/posterior calculation remain absent.

The developer example accepts five TSV columns: reference, base string, comma-separated qualities, ploidy, minimum quality. Dot denotes an empty base/quality list. Output is reference depth, nonreference depth and comma-separated log10 likelihoods. Input is limited to 8 MiB, 10000 loci and one million total bases. All output is buffered until success; invalid input exits 2 without partial stdout. This developer protocol is not a GATK CLI contract.

## End-to-end evidence validation

Run `python3 scripts/activity_evidence_differential.py` with the hash-verified pinned JAR available. The independently authored Java adapter invokes original ReferenceConfidenceModel directly. 3813 profiles cover ploidies 1..8, qualities 0..127, threshold boundaries, empty/all-filtered evidence, mixed bases, seeded profiles and depth 10000. Thirteen malformed/resource-limit cases verify failure without partial output.

The integration fixture is an independently generated 1000-base ACGT repeat and 30 mapped, unpaired, MAPQ-60 reads with only M CIGAR, forward/reverse flags, varied substitutions and qualities. No patient/pathogen data are used. Two BGZF layouts (17 and 60000 uncompressed bytes per block) exercise cross-block BAM records. Native Pileup reads BAM plus indexed FASTA; its output matches original GATK Pileup byte-for-byte. Those native pileup bases/qualities feed the Rust evidence module. A separate original-JAR adapter reads the same BAM/FASTA through HTSJDK and computes original likelihood evidence for 80 loci per layout, including uncovered positions. Accepted depths match exactly. Maximum observed log10 difference across 3973 comparisons is 4.547473508864641e-13 (tolerance 1e-9).

This is a reproducible BAM + FASTA -> pileup -> SNP likelihood validation path, not a general BAM-to-activity command. The controlled fixture meets the restricted domain; arbitrary CIGAR/filter semantics are not validated here. BAI/CSI support remains available in existing tools but is not newly exercised by this whole-file fixture. Existing 27-case Pileup differential regression is also rerun; no full-command audit is claimed. Results and verification hashes are in activity-evidence-results.json and activity-evidence-verification.json.

## Remaining caller steps and provenance

Activity posterior computation, read-derived HQ metadata, streaming activity-region readiness, read/reference attachment, local assembly, realignment and full genotyping remain missing. Existing smoothing/HQ propagation/forced region geometry still operate on supplied numeric activity states. No complete calling claim is made.

Pinned Apache-2.0 sources and hashes are listed in activity-evidence-source.json. Original LICENSE/NOTICE are retained. Rust, fixtures and the test adapter are independently authored; original Java sources, JARs, generated classes and BAM fixtures remain ignored. No dependency or external genomic dataset was added; existing component-specific obligations still apply.


## Later integration

Milestone 67 adds PL conversion and the single-sample default-prior SNP posterior plus ordinary smoothing/forced-region composition. See ACTIVITY-POSTERIOR.md; the broader caller limitations described above remain.
