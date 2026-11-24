# Native low-confidence default no-call outcome

2026-11-24, based on private main90f3af6. The isolated `native_distinct_joint_dev` now publishes a valid ordinary VCF with headers and no data rows when its existing AF/retention model produces no confident retained real ALT. This is a successful default no-call result **only after strict native source and bounded annotation validation**. It is not error recovery, suppression of exceptions, or support for arbitrary empty/missing input.

## Native producer evidence established before admission

[prepare_lowconf_native.py](prepare_lowconf_native.py) constructs two independent four-read ordinary synthetic BAMs at the same SNP, one contributing A and the other C. Each has two reference and two ALT reads. The default original HaplotypeCaller4.7.0.0 gVCFs are passed unchanged to original CombineGVCFs and GenotypeGVCFs. No producer VCF or likelihood is edited for this evidence.

| ALT-read qualities A/B | Source reference PL A/B | Original final data |
|---|---|---|
| Q20/Q20 | 37/37 | no rows |
| Q20/Q21 | 37/39 | one ALT, QUAL60.52 |
| Q21/Q21 | 39/39 | two ALTs, QUAL62.52 |

Both samples remain individually heterozygous in their source gVCFs. Therefore no rows in the first case does not mean no source SNP, no reads or malformed evidence. The strict merger still finds exactly one shared SNP and two different real ALTs. The native one-ALT and two-ALT results match every final field, including low-depth PL/GQ, negative RankSum, AC/MLE counts, FS/SOR, ExcessHet and QD. Reverse input order is independently verified.

## Behavior change and refusal boundary

The previously verified retention core returns `None` on its fixed-default no-call branch. After all source records have been decoded and validated, the joint workflow now converts that specific value into the same VCF header used for ordinary nonempty results. Errors propagate unchanged. A helper shares header construction between both outcomes; no placeholder variant or dummy annotation is written.

Depth, SB bounds, raw MQ moments and optional RankSum values are validated before this decision. Moving common annotation validation earlier prevents an unsupported MQ budget from disappearing behind an empty output. Original strict checks still reject bad late records, malformed likelihoods, inconsistent GQ/depth/strand values, phasing, indels, unsupported producer annotations, extra sites, duplicate samples and resource violations. Supported nonempty calls still calculate QD and refuse its unimplemented >=35 branch.

Publication remains staged and non-overwriting: output must be a new plain `.vcf`, with no existing index sidecars. Empty success has exit0, a readable header and zero records. Invalid/unsupported inputs have exit2 and create no output or temporary residue. The main CLI, older native joint command, reference-only/no-coverage inputs and broader cohort/variant shapes are not expanded.

## Separate controlled diagnostics

Five edited diagnostic pairs use source PL=[n,0,80,90,100,120]: four n37/n38 combinations and an additional n1/n1 weak-evidence pair. They are explicitly labeled modified diagnostics, never passed off as original HaplotypeCaller outputs. They bracket default allele-retention behavior and are compared in both input orders. Prior whole-VCF allele-trimming tests remain separate and active.

The [verifier](verify_lowconf_joint.py) compares all intermediate and final data rows from the same inputs; [evidence](lowconf-joint-verification.json) records the three untouched native pairs plus five diagnostic pairs, each in both orders:16 complete comparisons. Rust executes with empty PATH; Java supplies only the oracle. Pysam independently parses both empty and nonempty output, checks sample names and allele-dependent AD/PL cardinalities. Header byte equality with original command provenance is not claimed.

Sixteen explicit refusal tests cover unknown annotation, phasing, incorrect GQ, malformed PL, indel, late-file corruption, raw-MQ budget, too-small SB, four output-name shapes, three pre-existing sidecars and high QD. These tests use the low-confidence profile wherever applicable, so a generic catch-and-return-empty implementation fails. Existing destinations are separately retried and must remain byte-identical. Original native input hashes remain unchanged.

## Regression and reproduction

The existing twelve full-retention comparisons, fourteen trimming comparisons, multi-SNP, same-ALT dual-contributor and single-contributor paths are rerun with their output/refusal checks. The prior low-confidence refusal in the full-retention harness is replaced by this positive-and-negative suite; high-QD and all other guards remain. Cargo306 tests pass, six pre-existing ignored; fmt and all-target Clippy with warnings denied pass.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_lowconf_native.py --out tests/work/lowconf-native-new
python3 native-gvcf-oracle/verify_lowconf_joint.py --prepared tests/work/lowconf-native-new --out tests/work/lowconf-new
python3 native-gvcf-oracle/verify_distinct_joint.py --out tests/work/lowconf-full-regression-new
python3 native-gvcf-oracle/verify_trim_joint.py --prepared tests/work/trim-native-boundary --out tests/work/lowconf-trim-regression-new
```

The generator reuses only the ordinary synthetic reference from the frozen `tests/work/distinct-alt/distinct_alt` fixture; both sample BAMs and source gVCFs are newly produced. See [DISTINCT-ALT.md](DISTINCT-ALT.md) for initial preparation and local dependencies. The verifier constructs its own high-QD negative from that existing strong native fixture rather than requiring previous test-output directories.

Pinned GATK4.7.0.0 JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Existing source/provenance and Apache-2.0/MIT notices in [RETAINED-CALL.md](RETAINED-CALL.md), [DISTINCT-JOINT.md](DISTINCT-JOINT.md) and [TRIM-JOINT.md](TRIM-JOINT.md) apply. This change only handles the existing model result and validates/publishes it; no new inference algorithm, dependency, Java implementation or real biological data is added. Original orchestration and synthetic tests are independently authored.
