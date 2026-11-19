# Explicit exact-span paired BAM-to-VCF experiment (milestone 82)

```sh
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7 --paired-overlap --indexed-audit
python3 scripts/bam_paired_vcf_differential.py
```

The new `--paired-overlap` option connects strict per-RG/QNAME mate identification to original-verified overlap quality handling and the existing experimental VCF path. **Both selected mates must have single-M alignments spanning exactly the requested interval.** This deliberately narrow first integration supports complete same-contig pairs only. Partial, disjoint, indel/clip, orphan, filtered-mate, mixed unpaired and multi-contig cases reject. Combining this flag with partial modes rejects. Without it, paired reads remain unsupported and existing default/unpaired behavior is unchanged.

Before any calling, full-file primary mapped records (excluding secondary/supplementary, duplicate-marked and QC-failed) are checked for coordinate order, valid mapped single-M layout, declared RG/name, mate roles and coordinates. The whole-file identity map is keyed by RG/QNAME; more than two records or inconsistent reciprocal mate reference/start/strand metadata reject, even outside the requested interval. Each selected key must have exactly two surviving reads. MAPQ filtering cannot silently turn a complete pair into accepted singleton evidence. Same-name records in different groups remain isolated; all declared groups must still share the single sample required by the existing bridge. TLEN/proper-pair truth and unmarked PCR duplication remain unverified.

Each selected read first passes the pre-existing original-base ACGT/BQ18..93 checks, MAPQ>=20 excluding255, no BI/BD and exact-span guards. Overlap adjustment is then applied in BAM argument order: equal bases cap each BQ at Q20; conflicting bases become Q0. This explicitly chooses original FragmentUtils `setConflictingToZero=true`, default SNV half-quality and **no indel-quality cap**. Q45 missing-BI/BD defaults are unchanged. Existing original-checked MAPQ/quality capping and GCP10 follow the adjustment. The new Q0 values are allowed into that capping stage rather than fabricated back to their original values.

Both adjusted mates feed the existing assembly segments and per-read EXACT PairHMM evidence in encounter order. There is no same-haplotype fragment likelihood grouping, fragment-level downsampling, adapter processing, activity discovery or quality-based assembly segmentation. Hence this is an explicit component experiment, **not complete paired HaplotypeCaller behavior**. Raw likelihoods/fixed pruning and the sparse single-site VCF limitations remain; QUAL/GQ/DP/AD are not invented. Policy metadata distinguishes the overlap cap from the still-disabled PCR indel adjustment model.

`--paired-evidence` additionally requires `--paired-overlap` and emits the prepared sample/reference/sequence/quality TSV instead of VCF for developer differential inspection. It is emitted only after identity, scan and quality validation; it does not require a variant candidate to exist. Ordinary paired mode buffers the complete VCF until computation succeeds. Input failures emit no partial output. Index mode still audits decoded original records before selection/adjustment against a full scan, and cannot hide a missing mate. It makes no speedup claim.

Existing file/region/read/index/graph budgets apply. The paired identity buffer adds at most 4,096 keys and 8 MiB of counted sequence/quality/CIGAR/QNAME/RG payload (not a total-memory claim); selected evidence remains at most 128 reads, or 64 complete pairs. No BAM or temporary output file is written.

Six synthetic profiles cover concordant mates, conflicting SNP bases, RG-isolated same names, MAPQ20/60, reversed encounter order and normal/cross-record BGZF layouts. Prepared native quality arrays match actual original FragmentCollection + FragmentUtils + quality capping output byte-for-byte. Supported VCF fields match independently composed original graph/EventMap/EXACT PairHMM/genotype calculations and original HTSJDK reading. Twelve BAI/CSI comparisons match scan VCF. Twelve mate/selection/late-corruption failures and four index failures produce no partial VCF; structural mate guards also test evidence-output suppression. Existing nonpaired exact-span and internal-indel differential suites remain regressions.

No new runtime dependency or biological dataset. All added fixtures are synthetic. Existing Apache-2.0 sources/notices and provenance are retained in bam-paired-vcf-source.json. No complete upstream command is newly counted.


Milestone 83 adds a separate [partial-region paired option](BAM-PARTIAL-PAIRED-VCF.md) for adapter-free single-M mates that both remain valid and overlap after clipping. It follows the verified clip-sort-adjust sequence, rejects outside/incomplete mates and leaves earlier modes unchanged.
