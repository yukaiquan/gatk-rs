# Pure Rust bounded joint workflow

An independent developer example now runs the existing bounded merge, site posterior and sample projection in one Rust process, producing a new ordinary VCF. It takes two local plain-text single-sample gVCFs plus their local reference. Java is only an oracle dependency; the Rust executable neither launches external programs nor consumes original intermediate results.

```sh
./scripts/cargo-local build --locked --example bounded_joint_dev
./target/debug/examples/bounded_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
```

The main CLI is unchanged. This is for abstract, non-pathogenic synthetic inputs only, not a general GenotypeGVCFs replacement. It does not establish a BAM-to-joint-calls workflow. Unmodified HaplotypeCaller outputs remain outside the merge metadata contract. No input restriction of the merger was relaxed.

## Admitted intersection and output

All existing limits in [the merge contract](../README.md), [site model](../site-qual/README.md) and [sample projection](../../genotype-kernel/README.md) apply. The new intersection additionally requires exactly one real biallelic SNP across the merged data; other records may only be reference blocks already validated by the merger. Empty/no-SNP and multiple-SNP inputs fail. Two different samples are ordered by the existing merger. Only fixed default prior and confidence settings are available. Retained SNP samples must satisfy the projection's explicit GQ, normalized PL, DP/u16, MIN_DP and AD limits; errors fail the whole operation even if confidence would withhold the record.

The original six likelihoods and explicit depth enter site inference **before** sample projection. Missing stays missing; DP0 with PL remains present. At the final sample stage, missing and zero-depth can both become attribute-free `./.` without changing the already-computed posterior. Positive-depth flat evidence is never reclassified as missing: the existing merge validator rejects it, so that previously validated component-level capability remains unavailable in this composite workflow. No claim of end-to-end support for it is made.

Supported output fields are CHROM/POS/REF/ALT, QUAL, FILTER (`.` in tested cases), and GT/AD/DP/GQ/PL. INFO is deliberately limited to AC, AN and DP. AF, MLEAC, MLEAF, ExcessHet, QD and other original annotations are **not implemented and not emitted**. Header bytes and full annotation parity are not claimed. A supported SNP below the fixed confidence threshold yields a valid header-only VCF, not a fabricated low-quality call.

Output must be a new plain lowercase `.vcf` file with a nonempty stem; compressed and gVCF destinations are rejected. Existing entries and adjacent `.idx`, `.tbi`, `.csi` entries (including dangling links) block publication. Calculation and validation complete before the existing staged no-clobber writer publishes. Its ordinary-error cleanup, Unix filesystem and caller-controlled-directory conditions apply; there is no crash-recovery guarantee and sidecar checks do not lock against concurrent replacement. The intermediate merge is in memory, avoiding a second published output to roll back.

## Reproduce and inspect

```sh
./scripts/cargo-local build --locked --example bounded_joint_dev --example combine_gvcfs_dev
python3 joint-oracle/closed-loop/verify.py --out tests/work/closed-loop-new-run
```

Use a fresh directory. The local GATK 4.7.0.0 JAR hash is checked. The independent pysam reader in the existing oracle virtual environment checks VCF structure. These are test dependencies only. Runtime admission checks enforce format/resource restrictions, not the biological provenance of input; synthetic-only use is the developer contract.

[Recorded verification](verification.json), 2026-11-23:

- Four independent whole pipelines, each with both input orders and empty runtime PATH. Native merge rows match original CombineGVCFs. Final supported fields and AC/AN/DP match original GenotypeGVCFs directly from parsed records. The original pipeline receives the same two inputs and reference, not Rust output.
- ALT PL0=38 with missing second sample gives QUAL30.64; explicit DP0 gives31.41; positive reference evidence gives29.92 and header-only default output. PL0=39 with reference evidence gives30.92 and is emitted. No values or thresholds are selected by case name in runtime code.
- Six input failures (positive-depth flat PL, no SNP, two noncoincident SNPs, extra metadata, inconsistent GQ, compressed/corrupt input) and twelve destination/protection failures leave no new output or temporary artifacts. No-SNP and two-SNP cases assert the specific site-count error after successful merge validation.
- Standard regression: 201 passed, 6 ignored. Examples: 71 passed. Fmt and strict all-target Clippy passed. Existing merge oracle: both orders 10/3 exact rows, independent fixture 6/1, 30 refusals. Existing projection oracle: 12 legacy sample matches, 22 boundary cases and four AF handoffs.

The only changes to existing examples expose their unchanged bounded merge/read functions and extract projection formatting into a reusable function called by both old and new entries. No new algorithm, prior, numeric tolerance, dependency or main-CLI registration was added. No production/Q10 or biotools code changed. Generated data and logs stay in ignored `tests/work`; the compact verification JSON records the measured result.

## License and next gaps

New orchestration and fixtures are authored for this project. Existing root LICENSE/NOTICE, Broad Institute GATK 4.7.0.0 Apache-2.0 attribution and component source records remain applicable; see the linked component READMEs. No upstream source, binary, genomic dataset or third-party dependency is newly redistributed.

This is the first small native joint loop, with four verified configurations, not evidence of arbitrary two-sample compatibility. Further work must independently validate broader reference-confidence metadata and GQ bands, original HaplotypeCaller interoperability, full annotations, additional allele/sample configurations and their refusal boundaries. In particular, positive-depth flat input cannot be enabled here by bypassing the existing merge contract.
