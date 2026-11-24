# Native two-site high-QD command integration — 2026-11-24

Based on private main0e5bd48. New isolated `native_highqd_joint_dev` accepts a narrowly verified native shape and runs **Rust merge → Rust joint inference/annotations → ordinary VCF**, sharing one QD stream across the complete invocation. Java is only the independent oracle. The old native commands and main CLI retain their previous admission rules and high-QD refusal.

## Native evidence obtained before opening the entry

[prepare_highqd_native.py](prepare_highqd_native.py) generates ordinary nonpathogenic synthetic BAMs for two samples and two SNPs at451/701, separated by250 bp. Both source gVCFs are untouched output from default original HaplotypeCaller4.7.0.0; none of their PL, AD, QUAL, SB or annotations is edited. Original CombineGVCFs and GenotypeGVCFs consume those exact files.

Initial balanced12-reference/12-ALT coverage at BQ/MAPQ80 produced QD19.30, not a high-QD event. The reproducible `--balanced` option retains that control. Increasing quality alone was therefore insufficient in this fixture; no inferred quality value was substituted into a gVCF.

The successful high-QD profile has2 reference and22 ALT reads per sample, at BQ/MAPQ80. HaplotypeCaller still calls each source0/1, AD2,22,0, GQ18 and PL918,0,18,924,84,1008. Thus it fits the existing strict heterozygous producer schema; no homozygous-source or format admission was relaxed. Pysam independently verifies BAM qualities, mapping qualities and base counts at both loci, including aligned orientation of reverse reads.

| Native input | First final site | Second final site |
|---|---|---|
| high_pair | QUAL1826.53, QD25.36 | QUAL1826.53, QD28.73 |
| ordinary_first | QUAL920.50, QD19.18 | QUAL1826.53, QD25.36 |

High-site depth is48, so raw QD is approximately38.05. The second high site consumes the cached next Gaussian; the ordinary first site consumes none. Both sites are real variants in original producer files, not diagnostic copies. Their different strand distributions yield distinct FS/SOR, and every final field is compared, not only QD.

## Exact admission and implementation

The new developer entry requires exactly two separated SNP sites, two distinct diploid samples and **two native SNP contributors at each site, with the same ALT at that site**. Existing native parser, contiguous coverage, reference, size, annotation and DP1..200 constraints remain. The merge contract enforces at least250 bp separation. More sites, a single site, single-contributor/ref-block combinations, different ALTs, indels, unsupported confidence/genotype shapes and zero-depth/malformed evidence remain rejected by this entry. No broader gVCF output or general calling CLI is added.

The existing depth calculation was factored into `raw_qd`; its old wrapper still rejects rawQD>=35. Only the new explicit entry passes one invocation-owned `QdStream` through the existing per-site inference loop. The state is created once, not once per row. Ordinary QD returns unchanged without advancing the stream. All sites and annotations are calculated before the existing staged publisher writes a new plain `.vcf`; no error path writes a successful prefix.

The old `native_joint_dev` and `native_distinct_joint_dev` do not receive this state. Their existing high-QD guard remains active. The legal no-call behavior of the distinct-ALT entry and its bad-input protections remain unchanged; this new two-site entry does not silently admit additional no-call shapes.

## Actual verification

[verify_highqd_native.py](verify_highqd_native.py) and [evidence](highqd-native-verification.json) record:

- Two independent untouched producer pairs, each AB and BA: all intermediate records and both complete final data rows exactly match original4.7.0.0 commands.
- Original GenotypeGVCFs independently reads each Rust merged gVCF and reproduces the original final rows.
- Rust executes with empty PATH. Final VCF headers/samples and two records are independently read by pysam. Header byte identity with original command provenance is not claimed.
- Input hashes are unchanged before/after. AB/BA Rust output files are byte-identical; each new invocation starts the default stream anew.
- Fourteen refusal shapes: later-site DP201, later malformed record, unknown annotation, phased source, zero depth, wrong site count, single-contributor site, four unsupported suffixes and three pre-existing index sidecars. Directory snapshots show no new output or temporary residue. The later-site DP failure occurs after an eligible first high-QD site has been evaluated; no partial first row is published.
- Existing destinations remain unchanged. Both native high-QD cases still fail through the old native command, proving no accidental default widening.

The shared-stream regression is rerun:13778 original formatted events, ordinary/no-call/error/reset behavior, and three diagnostic original multi-site commands still match. The original native multi-SNP regression also passes all78 intermediate/two final rows in each pair plus failure/output protection. Cargo323 tests pass, six pre-existing ignored; fmt and all-target Clippy with warnings denied pass. Test totals include shared modules compiled through several examples, not323 new algorithms.

## Precision limit remains disclosed

The long isolated stream still has29 one-ULP raw adjusted-double differences from Java, with identical tested two-decimal output; see [QD-RNG.md](QD-RNG.md) and its recorded bit patterns. No bit-exact or cross-platform claim is made. This entry is limited to two sites, hence at most the first two Gaussian draws per invocation, whose formatted values and whole-VCF behavior were independently validated on the untouched native inputs above. This does not justify arbitrary-length streams or additional consumers sharing the same RNG.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_highqd_native.py --out tests/work/highqd-native-new
python3 native-gvcf-oracle/verify_highqd_native.py --prepared tests/work/highqd-native-new --out tests/work/highqd-check-new
target/debug/examples/native_highqd_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
python3 native-gvcf-oracle/verify_qd_rng.py --out tests/work/highqd-stream-new
```

The generator uses the existing local original JAR and pysam setup; it creates its reference and BAMs independently. The verifier's negative shape controls use the prior `two-contributors/both_forward` and `multi-snp/mixed_sites` synthetic fixtures. `--balanced` recreates the non-high-QD exploratory control without changing gVCFs after generation. Pinned JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365.

## Sources and licensing

This integration and synthetic data generation are independently authored. Existing GATK4.7.0.0 Apache-2.0 and HTSJDK MIT notices/provenance remain applicable, as documented in [QD-RNG.md](QD-RNG.md), [MULTI-SNP.md](MULTI-SNP.md), and [DEPTH-ANNOTATIONS.md](DEPTH-ANNOTATIONS.md). The Java Random mathematical API-contract implementation is unchanged; no OpenJDK source is copied. No dependency, upstream implementation or real biological dataset is added. Generated BAM/gVCF/JAR files remain outside commits; compact evidence preserves hashes, observed inputs and complete compared rows.
