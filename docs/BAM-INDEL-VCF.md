# Retained internal-indel partial-read clipping (milestone 79)

```sh
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7 --partial-indel --indexed-audit
python3 scripts/bam_indel_vcf_differential.py
```

The new opt-in includes the prior single-M partial mode and admits exactly `M-I-M` or `M-D-M`, with one gap of at most 32 bases. The gap must remain wholly internal after clipping, with at least one aligned base on **each** side. Only M flanks may be removed. Contained partial reads are retained unchanged. A cut in a deletion, at an insertion boundary, or removing an entire flank/gap rejects explicitly; complex, repeated, multi-gap, =/X and clipped partial CIGARs are not added. Paired reads remain rejected. The earlier `--partial-aligned` flag retains its single-M scope.

A reusable helper validates CIGAR/read/quality lengths and coordinates, calculates the inclusive reference intersection, advances start by left M clipping, retains the internal gap and emits H/M/(I or D)/M/H. Removed tails consume the same number of reference and read bases in this bounded domain; insertion length is never added to the reference span, and deletion length is never added to the sequence offset. All quality arrays are sliced in sync. The bridge keeps its in-memory clipped CIGAR consistent and consumes retained sequence/qualities; it emits no BAM. Reverse-strand BAM bases are already alignment-oriented.

Pinned GATK ReadClipper.hardClipToRegion delegates to reference-coordinate clipping and ClippingOp/CigarUtils hard clipping. Original code has additional deletion-boundary and removed-gap handling; this slice deliberately rejects those cases. It does not approximate them. No upstream code was newly copied; existing Apache-2.0 source hashes/notices are retained in bam-indel-vcf-source.json.

The primitive and composed experimental VCF are checked separately. Direct profiles cover insertions/deletions of 1, 2, 5 and 32 bases, left/right clipping, and one-base retained flanks; the original oracle checks both orientations, CIGAR, coordinate, base/indel qualities, capping and EXACT PairHMM. Eight synthetic workflows derive insertion/deletion candidates from partial alternate reads plus a reference read, covering left/right/both overhang and contained reads, normal and cross-record BGZF blocks. CHROM/POS/REF/ALT/GT/PL are compared through independently composed original graph/EventMap/PairHMM/genotype components and original HTSJDK reading. Sixteen BAI/CSI/full-scan comparisons use original-generated BAI and test-only HTSlib CSI. Rejected domain and empty/corrupt-index checks require empty stdout and unchanged input files. This is not complete HaplotypeCaller output equivalence.

All previous explicit-interval, strict original-base quality, unpaired/single-sample, retained-length>k, graph, likelihood, sparse-field, budget and full-scan-audit limitations remain. No region inference, paired-read adjustment, annotations, calibrated confidence or new upstream command is claimed. Original raw records are audited before clipping in indexed mode, with no speedup claim. Full-span indel behavior is unchanged. Policy metadata names the new mode.

Only synthetic inputs are introduced; no runtime dependency or external dataset added. Existing licenses/notices are preserved. See results and verification JSON for exact counts and regressions.
