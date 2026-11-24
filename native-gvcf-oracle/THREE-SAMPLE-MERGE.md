# First bounded three-sample native merge — 2026-11-24

Subsequent [bounded pure Rust three-sample joint entry](THREE-SAMPLE-JOINT.md) verifies this biallelic slice. The historical merge-only evidence and remaining different-ALT limitation below remain as recorded.

Based on private main `2cf0d02`. `native_three_merge_dev` is a **separate merge-only development example**. It accepts exactly three native diploid producer tracks with one shared biallelic SNP position, one or two heterozygous contributors using the same ALT, and at least one entirely reference-only sample. The existing four-profile joint command remains strictly two-sample; there is no implicit sample-count expansion or Rust three-sample final inference claim.

## Native producers and observable semantics

`prepare_three_native.py` generates three independently processed ordinary nonpathogenic synthetic BAMs, then invokes pinned original GATK4.7.0.0 HaplotypeCaller. No source gVCF is edited. A has24 reads starting near310, B20 near350, and C14 near390, on the same deterministic random2000-base contig. Their different spans create different reference-block boundaries; their different depths/likelihoods make column omission or duplication observable. The requested producer interval remains300–610.

Three producer families share the locus451:

- `single`: A is T/A; B and C are reference-only, with distinct20/14 depth evidence.
- `same_alt`: A and B are T/A; C remains reference-only.
- `different_alt`: A is T/A, B is T/G, C is reference-only. This is an **untouched native original diagnostic and explicit Rust rejection**, not supported output.

For each family the verifier runs all six input permutations through original CombineGVCFs and GenotypeGVCFs, checking sorted output sample names A,B,C. For the two supported families, every one of55 Rust intermediate data rows matches the corresponding original row exactly. Original GenotypeGVCFs then reads each Rust intermediate and produces the same complete final row. This is12 native merge/downstream comparisons. The additional six native different-ALT permutations are recorded separately and refuse without output. Header provenance/descriptions intentionally differ; the sample-column header and complete data rows are checked, not header byte identity.

Rust merger execution has empty PATH. It receives only the reference and three untouched source gVCFs, never original intermediate/final results. Source hashes are checked before/after. Pysam independently reads the Rust intermediate, checks all three columns,55 rows and C's DP/MIN_DP14 plus six-value projected PL at451. [Complete permutation evidence](three-native-verification.json).

## Implementation boundary

The old two-input wrappers now call a shared bounded input-list merger. Header validation, decoding and equal producer interval checks cover every source. Duplicate names are detected after sorting all samples. Each output boundary selects an active record from every track, and the sample header and FORMAT values include the complete sorted vector. INFO/DP sums active variant depths and reference MIN_DP across all three records; reference evidence is not copied from another sample.

The three-input wrapper fixes SNP mode, exactly one real position and at least one reference-only track. Different ALTs are rejected before remapping, so it does not reuse the two-source priority-queue algorithm for three sources. At most two variant contributors remain; the existing one/two-contributor median and raw-MQ annotation rules therefore keep their already verified domain. Three concrete contributors, indels, multiple sites, extra samples and arbitrary missing/unsupported producer input are outside this slice. Reference cap4096, individual input cap1MiB, native schema/quality bounds and contiguous covered producer intervals remain.

The result is staged only after the entire merge succeeds. Existing destination files and index sidecars are never overwritten. The new output pathname is plain `.vcf`, containing intermediate gVCF records; it is **not** a final variant-call file. There is no `joint` mode. Old four-profile syntax rejects a third input rather than accepting it silently.

## Why final Rust inference is not enabled

The original final rows demonstrate concrete three-sample requirements:

| Original family | AN | AC / AF | MLEAC / MLEAF | QUAL | QD | ExcessHet |
| --- | --- | --- | --- | --- | --- | --- |
| single |6|1 /0.167|1 /0.167|456.29|19.01|0.0000|
| same ALT |6|2 /0.333|2 /0.333|841.16|19.12|0.9691|
| different ALT diagnostic |6|1,1 /0.167,0.167|1,1 /0.167,0.167|836.18|19.00|0.9691|

Total DP is58. QD in the first two cases uses the variant-contributing depths24 and44, respectively, rather than all58 reads. These are observations from original inference, not values generated or copied by the Rust merger.

The existing final workflow explicitly requires two sample columns, its AF model accepts `[Evidence;2]`, QD accepts `[Sample;2]`, native MLEAF requires AN4, and ExcessHet receives a two-sample array. Simply adding C to a VCF row or replacing4 with6 would leave incorrect confidence and annotation semantics. A next stage must independently validate three-sample posterior/retention, called AN, MLE, variant-depth QD and ExcessHet before connecting final output. Different-ALT merging additionally needs validated three-source arrival/ALT order and reference-sample Number=R/G expansion. Both remain closed here.

## Reproduction and protection

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_three_native.py --out tests/work/three-native
python3 native-gvcf-oracle/verify_three_native.py \
  --prepared tests/work/three-native --out tests/work/three-native-verify
# Use fresh generated/output directories.
target/debug/examples/native_three_merge_dev REF.fa A.g.vcf B.g.vcf C.g.vcf NEW.vcf
```

The original JAR hash is pinned in scripts/evidence; original Java and pysam are producer/oracle dependencies, not Rust runtime dependencies. Refusal tests cover unsupported two-ALT native inputs, third-track trailing corruption/duplicate/gap/unequal endpoint, absence of a reference-only sample, duplicate sample names, wrong input count, old-profile arity, destination/suffix/sidecar conflicts and missing parent directories. Directory byte snapshots must remain identical after each refusal, with no partial output or temporary residue.

## Attribution

This extends independently authored Rust orchestration over the existing pinned GATK4.7.0.0 native merge behavior and HTSJDK-referenced representation. Existing Apache-2.0/MIT notices and source attribution remain. No new dependency, copied upstream implementation, real sample or biological dataset is added. Only gatk-rs changes; no formal CLI registration.
