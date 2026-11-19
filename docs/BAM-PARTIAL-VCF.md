# Single-M partial reads in experimental BAM-to-VCF (milestone 78)

```sh
./scripts/cargo-local build --release --locked --example bam_experimental_vcf
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7 --partial-aligned --indexed-audit
python3 scripts/bam_partial_vcf_differential.py
```

`--partial-aligned` permits selected unpaired reads that overlap but do not exactly span the explicit interval, provided their entire CIGAR is one M operation. Reads wholly inside the interval are retained. Left/right overhang is hard-clipped to the inclusive reference intersection: bases and base/insertion/deletion quality arrays are sliced identically and start is advanced by the left cut. The reusable helper returns the corresponding H/M/H CIGAR. BAM bases are already alignment-oriented; reverse reads are not reverse-complemented again. The bridge consumes retained sequence and qualities, not a rewritten BAM record, and does not emit BAM or auxiliary tags.

This reproduces the bounded `ReadClipper.hardClipToRegion` primitive in pinned GATK 4.7.0.0. `AssemblyRegion.trim` uses that primitive on its padded interval and then sorts reads; this example instead uses the explicitly supplied interval and preserves BAM order. It does not reproduce activity inference, padding selection, whole region preprocessing or the complete HaplotypeCaller workflow.

Existing unmapped/secondary/supplementary/duplicate/QC/MAPQ selection remains unchanged. All original read bases and qualities must satisfy existing high-quality ACGT checks before clipping, including removed tails: this intentionally rejects low-quality tails that a broader preprocessing pipeline might discard. Pairing, BI/BD, clipping operators, partial indels, =/X partial CIGARs and other unsupported shapes fail. Retained partial reads must be longer than k; no evidence is silently dropped for being too short. Original exact-span short-indel support is retained. All prior file, graph, sequence, selected-read and single-site budgets remain active.

Missing BI/BD defaults remain Q45; after clipping, MAPQ/base-quality capping and GCP10 are unchanged, with PCR adjustment disabled. Retained reads feed both graph segments and raw PairHMM evidence, followed by existing biallelic diploid assignment. There is no synthetic padding of short reads to the reference interval. A partial read need not generate a new candidate path; reference/alternate graph connectivity and existing graph rejection rules still apply.

Both flags may be combined in either order. With `--indexed-audit`, original decoded overlapping records are compared against full scan **before** clipping and filtering. Index omission/corruption cannot be hidden by clipping. Default mode remains strict exact-span and previous outputs remain unchanged. Partial mode emits explicit policy metadata; unsupported inputs produce exit 2 and no stdout. Output remains sparse experimental VCF, without QUAL/GQ/AD/DP or fabricated annotations, and is not formal caller emission.

Validation compares original clipping coordinates, CIGAR, all quality arrays, MAPQ-capped arrays and EXACT PairHMM values on a boundary matrix; the oracle checks both orientations. Synthetic BAM flows cover left/right/both overhang and contained reads with SNP or exact-span short-indel candidates. A SNP flow derives its alternate candidate from a partial alternate read plus a full reference read. Every flow checks original clipping/preparation and independent original graph, EventMap, PairHMM and genotype fields, independent HTSJDK VCF reading, and full-scan/BAI/CSI equality. This is original component conformance, not complete HaplotypeCaller VCF equivalence. Results are in bam-partial-vcf-results.json.

No runtime dependency or external dataset is added. Pinned Apache-2.0 source hashes are reverified and retained notices preserved (bam-partial-vcf-source.json). New fixtures are synthetic. Existing soft-clipping regression also uses the ignored nonpathogenic upstream human HG18 alignment fixture; its independent data license remains unresolved and it is not redistributed.


Milestone 79 adds a separate `--partial-indel` opt-in for [retained internal short indels](BAM-INDEL-VCF.md), preserving at least one aligned base on both sides. Cuts touching/removing gap flanks reject; prior single-M mode and all complete-caller limitations remain.
