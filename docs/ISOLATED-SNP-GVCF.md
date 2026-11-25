# Isolated SNP gVCF development producer

Current command wrapper: [explicit experimental HaplotypeCaller](HAPLOTYPE-EXPERIMENTAL.md) reuses this single-SNP path without widening its contract.

Current quality update: the single-SNP producer/joint-reference helper admit [continuous BQ20–40 with mixtures](SINGLE-SNP-QUALITY-RANGE.md). Historical Q40 evidence below remains unchanged.

Current integration: the later [explicit Rust joint workflow](RUST-COHORT.md) resolves the historical schema/terminal-tail boundary below for its strict 3–5-sample one-SNP contract. The standalone producer itself is unchanged.

From private main `32ebb90`, `isolated_snp_gvcf_dev` writes a complete, independently readable uncompressed gVCF for one discovered heterozygous biallelic SNP and its flanking reference blocks. It uses the shared Rust activity/assembly/PairHMM path, six-PL NON_REF component, single-sample AF/ExcessHet, bounded RankSum and variant-aware reference-confidence suffix costs. Candidate coordinates are inferred from BAM and reference; no variant hints, Java processes or oracle files are runtime inputs. Ordinary caller and reference-only admissions are unchanged.

```sh
cargo build --locked --example isolated_snp_gvcf_dev
./target/debug/examples/isolated_snp_gvcf_dev reads.bam ref.fa chr1:301-750 new.g.vcf
```

The entry accepts exactly four positional arguments. It supports only one matching ACGT contig up to 2000 bases, one declared sample, one quiet explicit interval, coordinate-sorted unpaired forward/reverse single-M reads, Q40 throughout and the existing caller's MAPQ40–60 range. All reads must satisfy the inherited full-read containment/assembly limits, overlap the SNP, survive preparation and be allele-informative. At most128 total reads and50 at one alignment start; duplicate names and mismatches other than the independently found SNP reject. RankSum requires both allele groups nonempty and at least one group with10 reads; the small-sample exact-permutation branch is not implemented. Only heterozygous output is admitted. Scan only here; this does not extend or remove the project's existing BAI/CSI support.

No pairing, clipping/indels, second variant, gVCF compression/index creation, arbitrary whole-genome input, generalized no-call or reference-only fallback is added. The ordinary caller's existing refusals remain prerequisites. Reference-only inputs use the separate reference-only entry with its own stricter contract.

Output must end in `.g.vcf`. Existing output/sidecars refuse; all records and header are computed before the shared staged no-overwrite publisher is called. Normal failures create no partial new file or temporary debris and preserve existing files. This is a single-file publisher, not a multiple-artifact transaction. Inputs must remain stable during invocation; the diagnostic adapter rereads BAM/FASTA and does not claim concurrent input-mutation protection.

## Evidence

[Full results](isolated-snp-gvcf-results.json), [unchanged-path regressions](isolated-snp-gvcf-regression.json), [new source hashes](isolated-snp-gvcf-sources.json).

Twelve fresh fixed GATK4.7.0.0 HaplotypeCaller runs on the same ordinary synthetic BAM/FASTA match all82 gVCF data rows byte-for-byte, including QUAL, every INFO/FORMAT field, SB ordering and both flanking block boundaries/DP/MIN_DP/PL. Cases include balanced/asymmetric depths, MAPQ40/60, mixed strands, a different reference sequence, allele-dependent MQ, deliberately different REF/ALT read spans yielding nonzero ReadPosRankSum, and the exact `ff03e22` A/B inputs. The132 separate original MannWhitneyU API comparisons cover ties, direction and asymmetric sample sizes at12-decimal Z serialization; they do not establish raw-bit equality or small-sample support.

Every Rust gVCF is decoded by an independent pysam reader. Original GenotypeGVCFs is run on both the freshly produced original and Rust gVCFs; all12 complete final data rows match. This Java use is an oracle/interoperability check, not a Rust runtime fallback. Rust executes with empty PATH. Headers intentionally identify `gatk-rust-isolated-snp-development`, not HaplotypeCaller; header byte equality is not claimed.

23 actual-entry refusal/publication checks cover small RankSum groups, bad intervals/containment, absent/truncated inputs, unsupported qualities/pairing/extra mismatch, suffixes, sidecars, directories and missing parents. Output snapshots verify preservation and no partial files.476 all-target Rust tests pass, six existing ignored; Clippy with warnings denied and fmt pass. Prior8 ordinary outputs,24 reference-only byte-identical files,266 NON_REF API cases and28 guards regress unchanged.

## Three-sample trial and remaining boundary

The audit really attempts `native_cohort_many_dev joint-mixed` on three Rust-produced gVCFs. A/B use the exact `ff03e22` BAMs; C is separately labeled synthetic MAPQ60 derivative of that reference BAM, because the unchanged reference-only adapter requires MAPQ60. C's complete rows independently match a fresh original HaplotypeCaller run. No original input is overwritten.

The first actual failure is:

```
unexpected or conflicting producer declaration: ##source=gatk-rust-isolated-snp-development
```

The existing native merger deliberately accepts only its pinned original producer schema. No source header substitution, fabricated GATK command line or relaxed parser is used. The full pure Rust caller-to-joint pipeline remains closed. Next work is an explicit validated Rust-producer contract, followed by reference-track admission (the exact edge C also has the previously recorded positive-depth flat-PL tail). Merely changing the source label cannot establish those semantics.

## Reproduction

Prepare the previously documented synthetic fixtures with `scripts/nonref_likelihoods_audit.py` and `scripts/caller_joint_boundary_audit.py --reference-span edge`. Build all examples, then run the new audit with the project's pysam test interpreter:

```sh
./scripts/cargo-local build --locked --examples
upstream/csi-oracle-venv/bin/python scripts/isolated_snp_gvcf_audit.py \
  --prepared tests/work/nonref-likelihoods \
  --boundary tests/work/caller-joint-edge \
  --out tests/work/isolated-snp-gvcf-new
python3 scripts/nonref_regression.py \
  --prepared tests/work/nonref-likelihoods \
  --reference-fixtures tests/work/ref-confidence-native-v2 \
  --reference-baseline tests/work/reference-only-bam \
  --boundary-fixtures tests/work/caller-joint-edge \
  --out tests/work/isolated-snp-regression-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

Output directories must be new. Oracle JAR hash is verified from upstream-lock.json. The harness runs two independent original jobs concurrently; no biological dataset, Java JAR or generated fixture is committed. Reused AF/ExcessHet/NON_REF/reference-confidence source and license records remain applicable; new normal RankSum behavior references GATK4.7.0.0 Apache-2.0. No dependency or other repository changes.
