# One explicit-profile native joint development command

`native_joint_profiles_dev` is a single **development example**, not a registered GATK command. It accepts two already-produced native gVCFs and a reference, then performs the selected bounded Rust merge and joint workflow to a new ordinary VCF. It does not run HaplotypeCaller, Java, Python or another executable at runtime. Validation may use the pinned original tools separately.

## Build and try

With a standard Rust/Cargo toolchain, from the repository root:

```sh
cargo build --locked --example native_joint_profiles_dev
./target/debug/examples/native_joint_profiles_dev --help
./target/debug/examples/native_joint_profiles_dev snp REF.fa A.g.vcf B.g.vcf NEW.vcf
```

In the existing cloud workspace, `./scripts/cargo-local` selects its local toolchain and can replace `cargo`. Exactly five positional arguments are required. `--help` alone prints usage and exits0. Unknown modes, wrong argument counts, unsupported inputs and output failures exit2 with an explanation. Valid computation exits0. Quote filesystem paths containing spaces normally.

Choose exactly one profile:

| Profile | Existing accepted shape | Existing implementation/contract |
| --- | --- | --- |
| `snp` | One to five SNP positions, separated by at least250 bases; one contributor, same ALT contributors or two distinct ALTs as already supported | [Multi-SNP](MANY-SNP.md), including its linked subsequent QD/retention extensions |
| `insertion` | One isolated left-anchored single-base insertion, same allele in one or two contributors | [Insertion](SIMPLE-INDEL.md) |
| `deletion` | One isolated left-anchored single-base deletion; its canonical interior star does not become another call | [Deletion](SIMPLE-DELETION.md) |
| `deletion-snp` | One single-base deletion in one sample covering exactly the other sample's SNP; both final events confidently retained | [Overlap joint](OVERLAP-JOINT.md) |

For example, after generating the documented synthetic fixtures:

```sh
./target/debug/examples/native_joint_profiles_dev deletion-snp \
  tests/work/overlap-native/deletion_A/ref.fa \
  tests/work/overlap-native/deletion_A/A.g.vcf \
  tests/work/overlap-native/deletion_A/B.g.vcf \
  tests/work/overlap-demo.vcf
```

`NEW.vcf` must not exist and its parent directory must already exist. Only ordinary uncompressed `.vcf` output is accepted. Existing destination files and `.idx`, `.tbi` or `.csi` sidecars are protected. `.g.vcf`, `.gvcf`, compressed suffixes and stdout output are not offered by this entry. All computation finishes before the existing single-file staged publisher runs; an unsupported later event must not leave earlier rows or temporary residue. There is no intermediate output option here; the older merge examples remain available separately.

## No implicit profile selection or broader input claim

A profile is selected before reading or merging inputs. Exactly one pair of existing merge/joint implementations runs. Errors propagate directly: there is no auto mode, retry under another profile, or successful fallback after rejection. The supplied profile is an instruction to validate that shape, not permission to bypass its validator. Deliberately choosing a wrong profile must fail.

Profiles are not composable within an invocation: a file mixing an isolated insertion and distant SNP is not admitted merely because both appear in this table. This entry retains the strict two-diploid-sample native producer schema, ACGT reference cap4096, local input cap1MiB, contiguous equal producer intervals, supported annotations and existing sample-depth/quality bounds. It does not accept arbitrary gVCFs. Source concrete genotypes, symbolic alleles, covered reference blocks and indel anchor constraints retain their existing validation. Indel/overlap high QD, overlap partial retention and low confidence still refuse. Only the SNP profile owns the existing shared QD stream and its already verified retention/no-call behavior. See each linked contract for the exact limits; the unified command changes none of them.

The SNP orchestration is extracted to `many_joint.rs`; both the old many-SNP example and this entry call that same function. The overlap and SNP routes share one loaded distinct-ALT module. No inference or annotation algorithm is copied into the new CLI wrapper. Old entry commands remain available with their original syntax.

## Reproducible acceptance

All generated directories below must be fresh. Original JAR and Python/pysam are generation/oracle dependencies, not runtime dependencies.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_many_snp.py --out tests/work/many-snp-expanded
python3 native-gvcf-oracle/prepare_simple_indel.py --out tests/work/simple-indel
python3 native-gvcf-oracle/prepare_overlap_native.py --out tests/work/overlap-native
python3 native-gvcf-oracle/verify_native_joint_profiles_dev.py --out tests/work/native-joint-unified-final
```

The verifier reads unchanged original HaplotypeCaller products from all three producer families, checks source hashes before/after, invokes fresh original CombineGVCFs and GenotypeGVCFs in both input orders, and compares **all final data rows** with the actual unified binary. Rust runs with empty PATH. Pysam independently reads final output and checks sample order, no star-only row, and AD/PL cardinality. Header provenance and descriptions are not claimed byte-identical. Wrong-profile attempts span every fixture and every other profile; each mode also exercises trailing corruption, duplicate samples, suffix/sidecar conflicts and missing output directories. Separately modified low/high-confidence overlap diagnostics prove late failures leave no partial anchored call. [Complete rows and refusal evidence](native-joint-dev-verification.json).

The command remains experimental and is intended for these ordinary synthetic nonpathogenic fixtures. The validation does not establish general real-data compatibility or a complete GATK replacement. Original Apache-2.0/MIT notices and source attributions remain; this wrapper adds no dependency, biological dataset or copied upstream algorithm.

A separate [three-sample merge-only example](THREE-SAMPLE-MERGE.md) validates one biallelic SNP with a reference-only sample. It does not expand any of the four joint profiles above.

The independent [four/five-sample cohort example](COHORT-JOINT.md) uses sample-count-driven shared logic with a separately tested bound. It does not alter this command’s two-sample profiles.

## Explicit zero-depth reference evidence

The existing `snp` file profile additionally accepts one canonical zero-depth reference sample alongside one informative heterozygous contributor, at exactly one biallelic SNP. It retains all six zero PLs during posterior inference, then writes the zero-depth sample as `./.` with no borrowed fields. AN/AF/MLEAF and annotations use the proper projected contributors. Missing producer fields, positive-depth flat evidence, multiple zero-depth sites, high QD and other unverified states still reject. See [complete saved-input original comparison and boundaries](../docs/JOINT-ZERO-DEPTH.md). This change is not wired into BAM/caller/cohort APIs.
