# Full-command synthetic HaplotypeCaller comparison

Milestone 86 establishes actual GATK 4.7.0.0 **HaplotypeCaller command** comparisons from identical synthetic BAM/FASTA inputs. These runs do not substitute a collection of component probes for the original command. They show a bounded improvement and explicit remaining differences, not complete caller compatibility.

## Reproduce

```
python3 scripts/haplotypecaller_e2e.py
python3 scripts/haplotypecaller_ablation.py
```

The runner verifies the pinned JAR SHA-256 from `upstream-lock.json`, generates deterministic random nonpathogen ACGT reference/read fixtures (seed 470084), writes audited FASTA/FAI/dictionary and coordinate-sorted BAM with RG/sample/platform metadata, and invokes original BuildBamIndex with an explicit output path. Generated inputs, VCFs and logs remain under ignored `tests/work/haplotypecaller-e2e`. The tracked JSON records commands, input hashes, JAR hash, Java/platform, engine evidence, canonical original-record hashes and every compared field before/after the repair. Repeated cis commands produce identical records; headers/log timestamps are not expected to be byte reproducible.

Six profiles cover cis and trans two-SNP regions, the left/right contig-clamped activity/padding boundaries (positions 16/21 and 980/985), and 31-byte BGZF blocks for cis/trans. Every profile uses twenty unpaired 81-base single-M Q40/MAPQ60 reads. This is high-support synthetic evidence, not biological or clinical validation. There are twelve primary full HC invocations and two repeated commands; the ablation adds four full HC invocations.

The default original command is `java -XX:-UsePerfData -Xmx512m -jar JAR HaplotypeCaller -R FASTA -I BAM -O VCF`. The separately labeled controlled command adds:

```
--pair-hmm-implementation EXACT --pcr-indel-model NONE --kmer-size 15
--smith-waterman JAVA --native-pair-hmm-threads 1
```

The controlled comparison is not presented as default GATK behavior. Exact commands for every output are in `haplotypecaller-e2e-results.json`.

Rust before repair: `bam_multi_region BAM FASTA 15 --multi-snps`.
Rust repaired explicit mode: add `--caller-fixed-likelihoods`.
The raw default mode is preserved, including its known PL differences. `--plan` still describes activity/regions only and does not certify subsequent likelihood processing or calling success.

## Measured repair and residual

The old regional pipeline used raw PairHMM likelihoods. The original command applies a symmetric global mismapping likelihood floor before allele marginalization. The new shared `likelihood_postprocess::process_caller_fixed` uses the pinned ordinary policy: log10 floor delta -4.5 (Q45), reference included, fixed error rate .02 and non-dynamic poor-model evaluation. The example feeds the processed matrix into both one-site and multi-SNP regional genotype/VCF paths. To preserve strict complete-evidence auditing, **any evidence that this policy would discard rejects the entire run**; it is not silently removed from the mismatch manifest.

For cis sites 251/256, the old Rust PL `835,0,835` becomes `390,0,390`, matching both complete original configurations. Across twelve primary command comparisons (twenty-four per-site comparisons), the repair resolves twenty-two PL differences. All twelve controlled per-site GT/PL comparisons match. Default per-site GT matches 12/12 and PL matches 10/12; the two remaining comparisons are the same trans position represented in two BGZF layouts.

The trans position 251 default original PL is `387,0,390`; repaired Rust and controlled original are `388,0,390`. Original default uses the CONSERVATIVE PCR indel model; Rust does not implement it. In the single-fixture, one-setting-at-a-time ablation, `--pcr-indel-model NONE` alone changes the original value to the Rust value. Changing only EXACT PairHMM, k=15, or JAVA Smith-Waterman does not. This isolates a setting effect on this fixture, not general proof that all preprocessing differences have been resolved. See `haplotypecaller-ablation-results.json`.

## Preprocessing and downstream differences that are not balanced

| Stage | Comparison conditions and remaining differences |
| --- | --- |
| Input/index | Byte-identical BAM and reference within each comparison, hashes recorded. HC traverses an original-generated BAI; this Rust example full-scans. Existing native BAI/CSI support is unchanged, but this example does not claim indexed traversal equivalence. |
| Upstream preparation | No BQSR, marking duplicates or other external preparation is applied to either synthetic input. No duplicate-marked, secondary, paired or soft-clipped evidence is generated. This does not validate those real-world preprocessing workflows. |
| Read handling | HC logs show its filters; high-quality admitted fixtures avoid their thresholds. Rust retains stricter single-M/unpaired/all-sites-covered requirements and rejects unsupported evidence instead of matching general HC read selection. General adapter/quality clipping, overlap handling and site-specific evidence policies are not balanced. |
| Activity/assembly | Default padding is 100. Rust's bounded forced activity finalization/DAG assembly is not asserted to reproduce every internal HC region, trimmed assembly or candidate. Rust k=15 and pruning threshold zero differ from original default k=[10,25] and min-pruning=2; controlled k=15 only balances that setting. High support does not establish general pruning/dangling/repeat equivalence. |
| Likelihoods | Controlled EXACT/PCR-NONE parameters align selected numerical/model choices. Default PCR modeling remains absent in Rust and has a measured residual. New fixed normalization is aligned; dynamic qualification, full postprocessing lifecycle and silently discarded reads remain unsupported. |
| Genotyping/emission | Diploid single-sample unphased GT/PL are compared, but Rust lacks original priors/confidence-based emission, full allele selection, physical phasing and annotations. HC's default call threshold is 30; Rust's experiment does not implement that emission gate. These high-support passing cases cannot validate low-support sensitivity or no-call behavior. |
| Output | Rust emits sparse candidate VCF with missing QUAL/annotations; HC emits QUAL, INFO and AD/DP/GQ. FORMAT schema and metadata/source headers differ. FILTER `.` matches textually in these records and is not a PASS or filtering-equivalence claim. No gVCF/reference-confidence/joint calling is validated. |

Short indels remain rejected in this pipeline. This stage does not broaden them on the strength of SNP comparisons: default PCR modeling, event/allele padding and spanning-event semantics still need independent full-command acceptance.

## Field-level results

Every per-site input/output value, missing record and field status is retained in `haplotypecaller-e2e-results.json`, including before/after repair. The table below aggregates the repaired output; denominators are twelve per-site comparisons per original configuration (including BGZF-layout repetitions), not twelve unique biological variants. Header/source differences are recorded separately. No missing field is replaced with an invented original value.

| Field | Default equal / 12 | Controlled equal / 12 | Other observed status |
| --- | ---: | ---: | --- |
| ALT | 12 | 12 | none |
| CHROM | 12 | 12 | none |
| FILTER | 12 | 12 | none |
| FORMAT | 0 | 0 | different |
| FORMAT/AD | 0 | 0 | missing_rust |
| FORMAT/DP | 0 | 0 | missing_rust |
| FORMAT/GQ | 0 | 0 | missing_rust |
| FORMAT/GT | 12 | 12 | none |
| FORMAT/PL | 10 | 12 | different |
| ID | 12 | 12 | none |
| INFO/AC | 0 | 0 | missing_rust |
| INFO/AF | 0 | 0 | missing_rust |
| INFO/AN | 0 | 0 | missing_rust |
| INFO/BaseQRankSum | 0 | 0 | missing_rust |
| INFO/DP | 0 | 0 | missing_rust |
| INFO/ExcessHet | 0 | 0 | missing_rust |
| INFO/FS | 0 | 0 | missing_rust |
| INFO/MLEAC | 0 | 0 | missing_rust |
| INFO/MLEAF | 0 | 0 | missing_rust |
| INFO/MQ | 0 | 0 | missing_rust |
| INFO/MQRankSum | 0 | 0 | missing_rust |
| INFO/QD | 0 | 0 | missing_rust |
| INFO/ReadPosRankSum | 0 | 0 | missing_rust |
| INFO/SOR | 0 | 0 | missing_rust |
| POS | 12 | 12 | none |
| QUAL | 0 | 0 | unavailable_rust |
| REF | 12 | 12 | none |
| SAMPLE | 12 | 12 | none |

## Validation and provenance

The new explicit mode also rejects partial-site evidence, indel input and late BAM corruption without partial stdout or input modification. A shared-policy unit test verifies both Q45 flooring and refusal to discard poor-model evidence. Existing multi-SNP component/default-guard regressions and the original likelihood-postprocessing differential suite remain separate from the command-level report. See `haplotypecaller-e2e-verification.json`.

Source/default-policy hashes and existing Apache-2.0/MIT notices are referenced in `haplotypecaller-e2e-source.json`. All data are independently generated synthetic sequences; no runtime dependency, upstream implementation or external dataset is added or redistributed.


Milestone 87 adds explicit PCR adjustment and a new full-command report in [PCR-ERROR-MODEL.md](PCR-ERROR-MODEL.md). The historical no-PCR results above remain unchanged; the new model repairs the trans PCR residual while separately recording a k-sensitive boundary residual.
