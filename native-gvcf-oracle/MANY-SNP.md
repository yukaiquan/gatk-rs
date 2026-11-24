# Bounded native mixed multi-SNP joint workflow — 2026-11-24

**Subsequent verified extension:** [HIGHQD-SHAPES.md](HIGHQD-SHAPES.md) admits high-QD single-contributor and fully retained distinct-ALT sites through the same entry. High-QD trimmed distinct ALT is subsequently verified in [TRIM-HIGHQD.md](TRIM-HIGHQD.md). The original milestone below records the prior gate and evidence; current verification converts those two old refusal probes to full original-command comparisons.

Based on private main `a646bc4`. The new `native_many_joint_dev` development example accepts two diploid samples with one to five separated SNP sites on one contig. It composes the existing strict native merge, per-site biallelic/distinct-ALT inference and annotations; it does not register a production CLI or run Java during Rust execution.

## Contract and changes

The whole input is validated by the existing native HaplotypeCaller producer schema: ordinary ACGT reference up to 4096 bases, local inputs up to 1 MiB each, equal contiguous producer intervals, covered reference blocks and supported heterozygous SNP records. Sites must be at least 250 bases apart. There can be one SNP contributor, two contributors with the same ALT, or two contributors with different ALTs at a site. Indels, overlapping/nearby sites, additional samples, arbitrary producer schemas and unsupported annotations remain rejected. Joint sample depth remains 1..200.

`merge_many` explicitly enables this scope. The older `merge` and `merge_distinct` entry points keep their two-site and one-site contracts. The merger tracks source arrival order across the **entire** input and stores the reverse-arrival ALT order separately at each distinct-ALT position. It does not restart the merge priority queue at each site. AD/PL remapping and reference-block union use the existing implementations.

The joint development entry starts fresh inference and annotation values at each site, dispatching by real ALT count. It owns one `QdStream` for the complete command. High QD is supported only for biallelic sites with two native SNP contributors. Ordinary single-contributor and distinct-ALT sites do not consume Gaussian values. High-QD single-contributor sites and high-QD distinct-ALT sites still fail explicitly; no-call or unsupported inputs are not used as an error fallback. Biallelic low-confidence outcomes retain their old refusal. Distinct-ALT no-call/retention uses its previously validated model.

The final header supports Number=A/R/G for both biallelic and distinct-ALT rows. Every row is computed before publishing. Both modes accept a new ordinary `.vcf` path only, never overwrite existing output or index sidecars and use the existing staged single-file publisher. `merge` emits the intermediate gVCF records (including `<NON_REF>`) in plain VCF text; `joint` emits final ordinary variant rows. There is no compressed writer or new Rust HaplotypeCaller/gVCF-generation claim.

## Untouched native evidence

`prepare_many_snp.py` creates deterministic ordinary nonpathogenic synthetic BAM/FASTA inputs and invokes the pinned original GATK 4.7.0.0 HaplotypeCaller independently for each sample. No producer gVCF record is edited. It generates five cases:

| Case | Site profiles in genomic order |
|---|---|
| mixed_three | single contributor, distinct ALTs, high QD |
| mixed_four | high QD, distinct ALTs, single contributor, high QD |
| mixed_five | high QD, single contributor, distinct ALTs, high QD, high QD |
| reordered_five | distinct ALTs, high QD, single contributor, high QD, high QD |
| high_five | five high-QD same-ALT dual-contributor sites |

Sites begin at 451 and are spaced by 250 bases. High-QD profiles have BQ/MAPQ 80 and 2 reference/22 ALT reads per sample; ordinary profiles have BQ/MAPQ 40 and balanced alleles for contributing samples. Strand patterns alternate. Original HaplotypeCaller still emits the supported heterozygous source records. Original CombineGVCFs and GenotypeGVCFs run on the exact input files in both AB/BA orders.

`verify_many_snp.py` compares **all intermediate and final data rows**, with no tolerance or field exclusions. It also runs original GenotypeGVCFs on every Rust merged output, checks input hashes before/after, runs Rust with empty PATH and independently parses output Number=A/R/G cardinalities using pysam. Headers intentionally differ in provenance and descriptions; header byte equality is not claimed.

The native five-high-site sequence is `25.36, 28.73, 30.97, 27.24, 28.20`. The mixed cases consume the same prefix despite intervening ordinary sites. This is actual whole-command native evidence, not values injected into a gVCF. It detects resetting at each row and consuming random values at ordinary sites.

## Diagnostics and failures

`verify_many_state.py` deliberately modifies **separate copies**, never the native evidence. It exercises a distinct-ALT no-call between high-QD sites, one-ALT retention, two-ALT retention and equal-start source ordering. Full intermediate/final rows must match original commands in both orders. These modified probes supplement, rather than replace, native input evidence. The no-call probe checks that the next high-QD site still receives the second Gaussian value.

Negative copies in `verify_many_snp.py` cover late DP 201, malformed final records, unknown annotations, phased GT, indels, reversed/duplicate records, sixth-site input, high-QD single/distinct contributors, unknown mode, unsupported output suffixes, existing output and index sidecars. Directory byte snapshots must remain unchanged on failure, including no temporary residue. The DP 201 case passes merge validation and fails after earlier valid sites have been computed: no successful prefix is published.

An initial extreme-PL probe exceeded the older numeric model limit before reaching the intended high-QD guard. It was corrected to values within the established PL range; no implementation bound was relaxed. An initial equal-start diagnostic omitted END on a single-base reference block and was corrected to satisfy the existing producer contract. These were diagnostic construction errors, not passing native evidence.

## Completed checks

- Ten native complete-command comparisons pass: all intermediate/final data rows, both orders, Java-on-Rust interoperability and independent output parsing.
- Eight separate diagnostic comparisons pass, including an input-order-dependent ALT permutation and no-call between high-QD sites.
- Forty-five refusal/output-protection checks pass.
- `cargo clippy --locked --all-targets -- -D warnings` and 334 Rust tests pass; six pre-existing tests remain ignored.
- Old two-site native, two-site high-QD, distinct-ALT and QD component/actual-command regressions pass. The latter still records 13,778 formatted exact events and 29 one-ULP raw differences.

[Native evidence](many-snp-verification.json) and [diagnostic evidence](many-state-verification.json) contain actual observed rows and rejection reasons.

## Precision and scope

The existing long-stream component comparison still has 29 adjusted raw doubles differing by one ULP from Java, while all 13,778 formatted events match. See [QD-RNG.md](QD-RNG.md). This change does not claim bit-exact arithmetic, arbitrary platforms, arbitrary streams or additional random consumers. Native admission is capped at five sites and thus at five Gaussian draws. High-QD distinct-ALT/single-contributor input remains outside this increment. Neither this example nor the earlier limited callers replaces full GATK.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_many_snp.py --out tests/work/many-new
python3 native-gvcf-oracle/verify_many_snp.py --prepared tests/work/many-new --out tests/work/many-check
python3 native-gvcf-oracle/verify_many_state.py --prepared tests/work/many-new --out tests/work/many-state-check
# Rust execution needs neither Java nor Python:
target/debug/examples/native_many_joint_dev merge REF.fa A.g.vcf B.g.vcf NEW-INTERMEDIATE.vcf
target/debug/examples/native_many_joint_dev joint REF.fa A.g.vcf B.g.vcf NEW-FINAL.vcf
```

Use fresh output directories. Original JAR SHA256 is `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; the GATK tag is pinned to `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`. Java and pysam are validation dependencies only. See the committed verification JSON for observed rows and errors.

## Sources and licensing

This increment reuses the existing original Rust implementations and pinned GATK/HTSJDK semantics with their existing Apache-2.0/MIT notices. The orchestration and synthetic generators are independently authored; no upstream implementation source, OpenJDK source, new dependency or biological dataset is added. The documented Java Random mathematical contract implementation and its precision caveat remain unchanged. Generated BAM, gVCF, JAR and build artifacts are not committed.
