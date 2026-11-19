# Partial-region paired VCF experiment (milestone 83)

```sh
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7 --paired-partial --indexed-audit
python3 scripts/bam_partial_paired_vcf_differential.py
```

`--paired-partial` is a separate opt-in, not combined with `--paired-overlap`, `--partial-aligned` or `--partial-indel`. It retains the same one-contig, single-sample, per-RG/QNAME identity checks and original-primary-record index audit. Both selected mates must be mapped single-M reads, survive all selection, intersect the explicit interval and still overlap **each other** after clipping. Each retained read must be at least 10 bases and longer than k. Orphan, filtered or wholly outside mates reject; disjoint retained mates and unsupported indel/clipped input reject. Default mode and earlier explicit modes retain their behavior.

## Original order and bounded domain

Pinned GATK 4.7.0.0 AssemblyBasedCallerUtils.finalizeRegion processes soft clips/low-quality tails, clips adapters, clips to the padded region, sorts by ReadCoordinateComparator, then adjusts overlapping-pair qualities. The original helper filters away empty/outside reads and can pass remaining singletons onward. This experiment deliberately rejects an incomplete selected pair instead. It uses the supplied interval rather than discovering a padded assembly region.

All original input bases remain restricted to ACGT/BQ18..93 with no BI/BD; therefore soft-clip processing and hardClipLowQualEnds at threshold17 are no-ops in this domain. Adapter clipping must also be a no-op: either both TLEN values are zero (unknown fragment size), or the reads are forward-left/reverse-right with equal/opposite TLEN exactly spanning the outer alignment endpoints. Other nonzero fragment metadata reject. This is a conservative adapter-free subset, not an adapter trimmer or validation of all biological fragment metadata. The actual original adapter method is invoked by the oracle and asserted not to change the admitted inputs.

Native single-M hard clipping then intersects each read with the interval, updates CIGAR/start and slices qualities. Cached BAM reference/read lengths are refreshed too; this fixes a stale alignment-end cache after clipped records were modified. A direct regression asserts the resulting end and well-formed layout. Original unmodified records remain the basis for reciprocal mate identity; clipping does not imply that PNEXT should be rewritten. The bridge sorts retained reads using the original one-contig mapped comparator order: position, strand, QNAME, flags, MAPQ, mate reference/start and TLEN, with stable exact ties. ASCII QNAME ordering matches the original string comparison in the admitted BAM domain.

After sorting, the existing verified quality component applies Q20 to equal overlap bases and Q0 to conflicting bases, then the existing quality cap/GCP10/EXACT evidence path runs. Each mate retains its own clipped length and position; nonoverlap portions of the two reads are not quality-capped by overlap adjustment. Per-read likelihoods remain independent, with no new same-haplotype fragment grouping or calibrated confidence.

Original cleanOverlappingReadPairs partitions by **sample**, whereas the project's explicit identity safety policy partitions by RG/QNAME. The oracle composes the original clipping/comparator/FragmentCollection/FragmentUtils methods under the documented RG partition. This verifies the bounded components and admitted file outputs, not wholesale equivalence to finalizeRegion or complete HaplotypeCaller. Cross-RG same-name handling remains an intentional stricter policy.

`--paired-evidence` is supported with this new mode for prepared sequence/quality TSV inspection instead of VCF. All current buffer/file/read/graph budgets and sparse single-site VCF limits remain. Index mode still requires full-scan audit before clipping/selection and makes no speedup claim. No output is emitted until the relevant validation/computation completes.

## Validation and provenance

Eight synthetic original-quality/component-VCF profiles cover overhanging and contained reads, concordant and conflicting bases, zero/consistent nonzero TLEN, normal/cross-block BAM and clipped-coordinate ties that reorder forward/reverse reads. Sixteen BAI/CSI comparisons match full scan. Seven orphan/outside/short/adapter-required/disjoint/metadata/late-corruption failures and four index failures suppress output. Valid BAI and CSI also preserve the explicit outside-mate rejection after the index audit succeeds. Structural cases also suppress the evidence probe. Existing exact-span paired and unpaired indel suites remain regressions. See bam-partial-paired-vcf-results.json and verification.

Newly reviewed Apache-2.0 AssemblyBasedCallerUtils and ReadCoordinateComparator hashes plus reused clipping/fragment provenance are retained in bam-partial-paired-vcf-source.json and NOTICE. No runtime dependency or external dataset added; new fixtures are synthetic. General adapter clipping, arbitrary TLEN, outside-mate singleton calling, paired indels and complete calling remain missing.
