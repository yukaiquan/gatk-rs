# First bounded pure Rust BAM-to-joint workflow

Current quality update: the single-SNP producer/joint-reference helper admit [continuous BQ20–40 with mixtures](SINGLE-SNP-QUALITY-RANGE.md). Historical Q40 evidence below remains unchanged.

Historical initial three-sample contract. The current [3–5-sample extension](RUST-COHORT.md) changes only sample/contributor cardinality and explicit BAM role selection; all other input/schema/publication restrictions below remain applicable.

From private main `6f7c122`, `rust_joint_dev` composes the real Rust SNP and reference-only producers with shared merge/AF/projection/annotation code. No subprocess, Java/Python fallback, supplied variant coordinate, original intermediate or rewritten source data is used. One ordinary final VCF is published only after all stages succeed. This is a separate development example, not a production GATK command.

## Direct invocation

```sh
cargo build --locked --release --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 A.bam B.bam C.bam
```

A and B must be the two supported SNP contributors; C must be reference-only. The two SNP BAMs may be exchanged. Roles are explicit and never selected by trying another algorithm after failure. Sample names come from BAM read groups and final columns are sorted. The exact `ff03e22` three BAMs now work unchanged, including reference sample C's MAPQ40 and positive-depth flat-PL terminal block.

The example also accepts real files produced by the two Rust development producers, in any sample order:

```sh
cargo build --locked --release --example isolated_snp_gvcf_dev
./target/release/examples/isolated_snp_gvcf_dev A.bam ref.fa chr1:301-750 A.g.vcf
./target/release/examples/isolated_snp_gvcf_dev B.bam ref.fa chr1:301-750 B.g.vcf
./target/release/examples/rust_joint_dev reference ref.fa C.bam chr1:301-750 C.g.vcf
./target/release/examples/rust_joint_dev merge ref.fa combined.vcf C.g.vcf A.g.vcf B.g.vcf
./target/release/examples/rust_joint_dev joint ref.fa final.vcf B.g.vcf C.g.vcf A.g.vcf
```

`merge` writes the gVCF-like intermediate under a plain `.vcf` filename; `joint` writes ordinary final VCF. `bam` does not publish intermediate files. All destinations must be new, with no index sidecars. Reference helper output must end in `.g.vcf`; merged/final outputs use plain `.vcf`. Shared staged publication protects existing files and leaves no new partial output on normal failures. Input files must remain stable during invocation; no concurrent-input-mutation guarantee is added.

## Explicit producer contracts

[Strict validator](../native-gvcf-oracle/rust_schema.rs) validates every declaration against the separate [SNP schema](../native-gvcf-oracle/rust-snp-schema.txt) and [reference schema](../native-gvcf-oracle/rust-reference-schema.txt), plus exact contig/length and one simple sample column. Number/Type/descriptions, all65 default GQ bands, source and FORMAT/INFO declarations are checked. Missing, duplicate, extra, conflicting or mixed provenance fails. Schemas are the actual truthful Rust headers, not copies of GATK provenance. Validation establishes serialization compatibility, not authenticity of whoever supplied a file.

The original-only schema parser is unchanged. New file mode rejects original HaplotypeCaller files, unknown sources and mixed original/Rust sources; old native commands still reject Rust sources. Exactly two SNP-producer files and one reference-producer file are required, and declared kind must agree with records. The merged header uses SNP field definitions (same shared Number/Type semantics as the reference producer), a Rust merge source and no invented GATK command line. Final headers come from the existing Rust joint renderer. Header bytes are intentionally not original-identical.

Shared record validation enforces contiguous equal intervals, matching reference bases, one same-position/same-ALT heterozygous SNP per contributor, GT/AD/DP/GQ/PL/SB cardinalities and relationships, raw MQ depth, MLE counts/frequencies and allowed annotations. The new branch additionally verifies SNP QUAL against the six-PL posterior, requires all three finite RankSum values, zero Q40 BaseQRankSum/one-sample ExcessHet, MAPQ40–60 raw-moment bounds and maximum128 SNP depth. Reference DP is <=200 and GQ agrees with PL. No values are replaced to make admission succeed.

Positive-depth flat PL is supported only on the reference-only source's final block, length1–10, with GQ0, all PL0 and DP=MIN_DP. It is kept as evidence, never turned into missing data. Interior/longer/inconsistent flat blocks reject; flat evidence at the SNP still fails the existing joint contract. Old native block parsing retains its previous rejection. Zero-minimum blocks keep the existing separate semantics.

## Bounds

Exactly three diploid samples, one isolated biallelic SNP shared by two heterozygous contributors, and one reference-only track. Reference is one ACGT contig <=2000 bases with the existing local FASTA/index contract; BAM mode uses one explicit quiet interval and full scans. Existing SNP assembly/ownership/coverage/quality limits remain: unpaired single-M, Q40, MAPQ40–60, informative spanning evidence, at most128 reads, at least10 reads in one allele group, no other mismatches. Reference helper requires sorted unique forward unpaired exact-reference single-M30–512 reads, Q40/MAPQ40–60, at most200 records and50 at a start. The old reference-only entry still requires MAPQ60/BQ20–60.

File inputs retain the common <=1 MiB read bound. No wider cohort, second SNP, different ALT, indel, pairing, unsupported low-confidence/high-QD branch, compression, reference fallback or production CLI is opened. Existing BAI/CSI support elsewhere is unchanged; this new composed workflow is scan-only. Passing synthetic cases does not establish genome-scale or arbitrary-data compatibility.

## Verification and reproduction

[Complete evidence](rust-joint-results.json), [old native regression](rust-joint-old-regression.json), [ordinary/reference/NON_REF regression](rust-joint-caller-regression.json).

Three ordinary synthetic families cover the exact unchanged ff03e22 inputs, asymmetric depth/mixed strands with reference depth3, and MAPQ60/padded reference depth12 with different sample names (reference sorts first). Nine same-BAM original HaplotypeCaller runs match all47 per-sample gVCF rows. Six sample permutations per family give18 original CombineGVCFs/GenotypeGVCFs comparisons: all138 intermediate and18 final rows match, including every INFO/FORMAT field. Six direct BAM calls (both contributor orders in each family) independently match final rows. All Rust executions use empty PATH, and inputs are hash-checked unchanged. Independent pysam decodes the gVCFs/final VCF. Java is only the fixed4.7.0.0 oracle.

99 actual-entry refusal/publication checks cover field declarations, provenance, bad third samples, record/role inconsistency, QUAL versus PL, SB/raw MQ, flat tails, old-entry refusals, no-overwrite/sidecars and late bad BAMs.487 all-target Rust tests pass, six existing ignored; strict Clippy/fmt pass.48 old native mixed comparisons match previously pinned full original rows with48 no-overwrite checks; these original commands are not rerun in the regression.8 ordinary caller outputs,24 reference-only byte-identical files,266 NON_REF component cases and28 guards remain unchanged.

```sh
./scripts/cargo-local build --locked --examples
upstream/csi-oracle-venv/bin/python scripts/rust_joint_audit.py \
  --boundary tests/work/caller-joint-edge --out tests/work/rust-joint-new
python3 scripts/rust_joint_regression.py \
  --prepared tests/work/cohort-mixed-counts-native \
  --baseline tests/work/cohort-mixed-counts-verification --out tests/work/rust-joint-old-new
python3 scripts/nonref_regression.py \
  --prepared tests/work/nonref-likelihoods \
  --reference-fixtures tests/work/ref-confidence-native-v2 \
  --reference-baseline tests/work/reference-only-bam \
  --boundary-fixtures tests/work/caller-joint-edge --out tests/work/rust-joint-caller-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

Prepare existing fixtures using their linked historical audit instructions. All output directories must be new. New family generators and commands are in the audit; JAR hash is pinned in upstream-lock.json. Runtime code is original orchestration over already attributed GATK4.7.0.0 (Apache-2.0) / HTSJDK (MIT) semantics; existing source/license records remain. No dependency, upstream implementation, JAR or biological dataset is added. No other project changed.
