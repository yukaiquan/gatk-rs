# Native high-QD single-contributor and distinct-ALT sites — 2026-11-24

**Subsequent verified extension:** [TRIM-HIGHQD.md](TRIM-HIGHQD.md) closes the high-QD one-ALT-trimming gate using untouched original producer evidence and sample-strength exchange. The account below preserves this milestone's earlier boundary; its old trimming refusal probe now compares complete original output.

Based on private main `d895190`. This increment connects two previously refused shapes to the **existing** `native_many_joint_dev` entry: a high-QD single SNP contributor with a covered reference sample, and a high-QD distinct-ALT site where both real ALTs remain retained. The same command owns one QD random stream across these and the existing same-ALT dual-contributor sites. Main CLI, old standalone native entries and all input/resource bounds remain unchanged.

## Native evidence, not edited likelihoods

`prepare_many_snp.py --high-shapes` creates two independent ordinary nonpathogenic synthetic BAM pairs and runs fixed original HaplotypeCaller 4.7.0.0 on each. Both gVCFs remain untouched. BQ/MAPQ 80 with 2 reference/22 ALT reads produces supported heterozygous high-QD source SNPs; the reference-only sample at a single-contributor site has 24 reference reads. A low-confidence distinct-ALT site has two reference and two ALT reads per sample, reference BQ 40 and ALT BQ 20, MAPQ 60. HaplotypeCaller emits both source SNPs, but original GenotypeGVCFs makes no call there. Thus absence is an observed native no-call, not a missing input or diagnostic edit.

| Case | Five source positions, in genomic order |
|---|---|
| new_shapes | high single contributor; ordinary single contributor; high distinct ALTs; native distinct no-call; existing high same ALT |
| new_reordered | existing high same ALT; native distinct no-call; high distinct ALTs; ordinary single contributor; high single contributor |

Positions are 451, 701, 951, 1201 and 1451 on one 2000-base artificial contig. Every high source SNP has GT 0/1, AD 2,22,0, GQ 18 and PL 918,0,18,924,84,1008. The low-confidence source SNPs have AD 2,2,0, GQ 37 and PL 37,0,78,43,84,127. The full files, source fields and hashes are produced by the reproducible commands; nothing is substituted into their records.

Final QUAL is 909.92 at the high single-contributor site and 1820.54 at the high distinct-ALT site. Their variant-sample depths are 24 and 48, respectively, so each raw QD exceeds 35. The existing same-ALT high site has QUAL 1826.53 and depth 48. In either order the high sites receive QD `25.36, 28.73, 30.97`; ordinary and no-call sites consume no Gaussian value. Four final records remain from five source sites.

## Implementation and bounds

The biallelic per-site routine now permits its already-computed raw QD to reach the command-owned stream for a single-contributor site. It retains the depth denominator derived from projected variant samples; it does not divide by total INFO/DP.

`distinct_joint::joint_with_qd_stream` passes an explicit borrowed stream into the existing automatic-retention, projection and annotation routine. A legitimate no-call returns before QD adjustment. Ordinary QD leaves the stream untouched. Full two-ALT retention uses the same raw-depth calculation and shared Gaussian stream. **High QD after trimming away one real ALT remains an explicit error**, because this round has no untouched native evidence for that combination. The old `distinct_joint::joint` wrapper passes no stream and retains its old high-QD rejection.

No AF/PL/AD inference, annotation formula or RNG algorithm is copied or replaced. Existing supported shape checks remain: two samples; at most five separated SNP positions; separation at least 250; covered equal producer intervals; strict source schema; 4096-base maximum reference; 1 MiB input files; joint sample depth 1..200. Indels, unsupported annotations/producer genotypes and biallelic low-confidence outputs retain their refusals. All final rows are completed before the staged, non-overwriting single-file publication.

## Verification

`verify_high_shapes.py` runs both original input orders for both native pairs:

- All 178 or 177 intermediate records and all four final data rows match the original commands exactly, including GT/PL/AD/QUAL/QD/FS/SOR/ExcessHet/MQ/RankSum and allele-specific fields. Header provenance/descriptions intentionally differ.
- Original GenotypeGVCFs on every Rust intermediate produces the same complete final rows.
- Rust executes with empty PATH; Java is only the independent oracle. Pysam independently checks actual BAM allele counts, BQ/MAPQ and final VCF Number=A/R/G cardinalities.
- Input hashes are unchanged before and after comparison. The native no-call position is absent, and the following high site receives the correct next Gaussian value.
- Sixteen rejection/output-protection checks include existing outputs, high-QD ALT trimming, later DP 201, malformed records, unsupported annotation or zero depth at the otherwise legitimate no-call site, unsupported suffixes and existing index sidecars. Byte snapshots remain identical on failure, with no successful prefix or temporary residue.

Negative copies are explicitly separate from native producer evidence. The high-QD trimmed-ALT diagnostic uses valid bounded likelihoods, reaches the targeted trimmed-QD guard and fails before publication. Zero depth and bad annotations cannot masquerade as a no-call.

The earlier `verify_many_snp.py` now checks its two formerly refused diagnostic shapes against original full commands instead of continuing to expect rejection. This is supported by the new untouched native evidence, not by weakening assertions. All other prior guards remain active.

## Regression results

Clippy with warnings denied and 334 Cargo tests pass (six existing ignored). The earlier many-site suite passes ten native complete comparisons, two now-supported diagnostic full-output comparisons and 43 retained refusal checks. Eight state diagnostics, four old high-QD native comparisons, twelve old distinct-ALT comparisons and their output guards pass. The QD stream regression confirms 13,778 formatted exact events and the same 29 recorded raw one-ULP differences. All checks used the existing fixed original version, not assumed field values.

## Precision, provenance and reproduction

The existing long-stream comparison still records 29 one-ULP raw adjusted-double differences while all 13,778 formatted events match. This change does not claim bit-exact arithmetic or platform-independent arbitrary streams. At most five sites can consume random values per invocation. See [QD-RNG.md](QD-RNG.md) for raw differences and the documented independently authored Java Random contract implementation.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_many_snp.py --high-shapes --out tests/work/new-high-shapes
python3 native-gvcf-oracle/verify_high_shapes.py --prepared tests/work/new-high-shapes --out tests/work/check-high-shapes
target/debug/examples/native_many_joint_dev joint REF.fa A.g.vcf B.g.vcf NEW.vcf
```

Output directories and destination VCF must be new. The original JAR SHA256 is `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365` (GATK 4.7.0.0, source commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`). Generated BAM/gVCF/JAR/build artifacts are not committed. [Evidence](high-shapes-verification.json) records observed rows and failures.

This increment is original Rust orchestration around existing licensed/reference-traced components. Existing GATK Apache-2.0 and HTSJDK MIT notices remain; no new dependency, copied upstream/OpenJDK implementation or real biological dataset is added. This is still a bounded development entry, not general GATK replacement or production CLI admission.
