# Native high QD after removing one ALT — 2026-11-24

Based on private main `44351eb`. The existing bounded `native_many_joint_dev` now allows the previously rejected combination of high QD and automatic removal of one real ALT. This is enabled only through its command-owned stream, after the existing validated retention/projection/annotation routines. The old standalone distinct-ALT command still has no random stream and keeps its high-QD refusal. No main CLI or general input scope is opened.

## Untouched producer evidence

`prepare_many_snp.py --trim-high` makes two ordinary nonpathogenic synthetic BAM pairs. Original GATK 4.7.0.0 HaplotypeCaller independently generates the source gVCFs; none of their records is modified. Both pairs have five separated source sites:

1. Same-ALT dual-contributor high QD at 451.
2. Two different source ALTs at 701, with one strong and one weak sample.
3. Ordinary single-contributor SNP at 951.
4. Native low-confidence distinct-ALT no-call at 1201.
5. Full-retention distinct-ALT high QD at 1451.

In `trim_strong_A`, sample A has 2 reference/22 ALT reads at BQ/MAPQ 80 at site 701; sample B has 2 reference/2 different-ALT reads with reference BQ 40 and ALT BQ 20, MAPQ 60. `trim_strong_B` exchanges these evidence strengths, regenerating BAMs and original gVCFs rather than renaming or editing records. Strong reads are forward-strand; weak reference reads are reverse and weak ALT reads forward, so dropping the weak sample's SB is detectably wrong.

The strong source is still heterozygous, AD 2,22,0, GQ 18, PL 918,0,18,924,84,1008. The weak source is also heterozygous, AD 2,2,0, GQ 37, PL 37,0,78,43,84,127. These lie within the existing strict producer schema. Original joint inference removes the weak real ALT and projects that sample to GT 0/0, AD 2,0, DP 4, GQ 6, PL 0,6,90. The strong sample remains GT 0/1, AD 2,22, DP 24. The retained ALT changes from A to C with the sample-strength exchange at reference T.

## Counterexamples established by the original command

The trimmed site's final QUAL is 939.53 and INFO/DP is 28. The QD denominator is 24, from the projected variant sample. Thus raw QD is about 39.147 and needs Gaussian adjustment. Dividing by total INFO/DP would instead give about 33.555, skip adjustment and shift every later random value. The actual three high sites have QD `25.36, 28.73, 30.97`; the intervening ordinary and native no-call sites do not advance the stream.

Both original source SB arrays survive into the merge: strong `2,0,22,0`, weak `0,2,2,0`. Both still contribute to final strand annotations even though the weak sample projects to reference. The final FS is `17.993`, SOR `6.439`; dropping the weak contribution would incorrectly remove the strand imbalance. MQ is `77.46`, reflecting both sources. ReadPosRankSum differs between the strength-swapped cases (2.36 versus 0.00); tests compare actual complete rows rather than forcing sample exchange to leave all annotations identical.

The change removes only the temporary high-QD trimming refusal inside the explicit stream path. It keeps the already implemented projected-AD depth selection and pooled pre-projection SB. No new inference or numerical formula was needed or copied. Existing permitted trimmed genotypes, AF bounds, source format and resource constraints still apply.

## Verification and publication protection

`verify_trim_high.py` executes both input orders for each untouched pair. All 179 or 181 intermediate data rows and all four final rows must match the original commands exactly. Original GenotypeGVCFs also reads the Rust intermediate and reproduces the same final rows. Source hashes remain unchanged. Rust runs with empty PATH; Java is only the oracle. Pysam checks actual BAM allele/quality/MAPQ profiles and final VCF header/sample/Number=A/R/G cardinalities.

Additional assertions explicitly check the retained allele count, projected sample GT/AD/DP, both complete intermediate SB vectors, QUAL/depth threshold counterexample and random-state sequence. This validates more than a coincidental final QD match.

Negative copies are separate from native evidence. They cover invalid SB at the trimmed site, phased GT, later-site depth 201, bad annotation/zero depth at the otherwise legitimate no-call site, malformed final records, existing outputs, unsupported suffixes and existing index sidecars. Directory byte snapshots must remain unchanged on failure; an earlier successful site cannot leak a partial VCF. The depth test checks the distinct-ALT routine's actual `bounded sample depth` error, not the biallelic routine's differently worded error.

The previous `verify_high_shapes.py` trimming refusal becomes an explicit complete original-command comparison, supported by this new native evidence. Other rejection tests remain. [Native evidence](trim-highqd-verification.json) records actual full rows and failure messages.

## Completed regression

Four new native complete-command comparisons and 17 protection checks pass. Clippy with warnings denied and 334 Cargo tests pass (six existing ignored). Previous high-shape tests pass four native comparisons, one now-supported diagnostic comparison and 15 refusals; the many-site suite passes ten native comparisons, two diagnostics and 43 refusals. Eight state diagnostics and twelve old distinct-ALT comparisons also pass with their guards. The long QD stream still matches 13,778 formatted events and discloses the same 29 raw one-ULP differences.

## Remaining boundaries and precision

Two samples, at most five separated SNP sites, at least 250 bp separation, strict original producer schema, equal contiguous covered intervals, ACGT reference up to 4096 bases, 1 MiB source files and joint DP 1..200 remain. This is not general multiallelic/indel/zero-depth/gVCF support and does not claim full GATK replacement. Old standalone command defaults stay unchanged.

There are still 29 one-ULP raw adjusted-double differences in the long Gaussian-stream component test, despite 13,778 exact formatted events. No bit-exact or arbitrary-platform claim is made; the native entry consumes at most five draws. See [QD-RNG.md](QD-RNG.md).

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_many_snp.py --trim-high --out tests/work/new-trim-high
python3 native-gvcf-oracle/verify_trim_high.py --prepared tests/work/new-trim-high --out tests/work/check-trim-high
target/debug/examples/native_many_joint_dev joint REF.fa A.g.vcf B.g.vcf NEW.vcf
```

Use fresh destinations. Pinned original JAR SHA256: `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; GATK source commit: `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`. Generated BAM/gVCF/JAR/build files are not committed. Existing Apache-2.0 GATK and MIT HTSJDK source notices remain. This original orchestration adds no dependency, upstream/OpenJDK source or real biological dataset.
