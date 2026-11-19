# Experimental multi-region SNP composition

Milestone 84 connects whole-small-contig BAM evidence to SNP activity posterior, band-pass smoothing, forced region finalization, padded read attachment/clipping, local assembly, exact-log PairHMM, diploid genotyping and one merged VCF. It is a developer example, not the upstream HaplotypeCaller command or a production variant caller.

```
./scripts/cargo-local build --release --locked --example bam_multi_region
# Use the executable path reported by cargo (the workspace uses a local target directory).
bam_multi_region reads.bam reference.fa 15 > result.vcf
bam_multi_region reads.bam reference.fa 15 --plan
```

The optional plan prints raw activity probabilities, smoothed probabilities and core/padded region coordinates. It is diagnostic only: a successful plan does not imply supported assembly or VCF output. The default prints VCF only after all regions and the coverage audit succeed. Errors exit 2 with no stdout; shell redirection may itself truncate a destination, so write to a new file.

## Admitted domain and explicit policy

- Exactly one matching BAM/FASTA contig, length 1..2000, uppercase ACGT after reference normalization; audited plain FASTA/FAI access. BAM and FASTA regular files at most 64 MiB.
- One declared sample across unique read groups. Exclude unmapped, secondary, supplementary, QC-failed and duplicate-marked records. Every other primary record must be unpaired, flags 0/16, declared RG, well-formed single-M, complete ACGT bases, BQ 18..93, MAPQ 20..254, and no BI/BD tags. Unsupported retained evidence rejects the whole run, even if outside active cores.
- At most 100,000 scanned records and 256 retained reads; each read at most 512 bases and longer than the selected k (2..31). One nonreference allele per observed position.
- Activity uses raw qualities, diploid SNP reference-confidence likelihoods, the existing posterior/default priors, radius 50/sigma 17 adaptive smoothing, threshold .002, forced regions of size 50..300 and padding 100. No read-derived soft clips, indel activity or streaming emission.
- Each active padded span is at most 512 bases, with at most 128 attached reads, and at most 16 active regions. Attach every admitted overlapping read in BAM order, hard-clip to the padded span, require retained length greater than k, cap qualities using the existing policy, default gap-open Q45 and continuation Q10.
- Existing bounded unique-k-mer/DAG assembly, pruning threshold zero, candidate-path, alignment, likelihood and genotype limits remain. No full GATK finalization, adapter clipping, read correction, likelihood normalization/filtering, annotation or caller emission thresholds. Read attachment preserves input order; it is not claimed to reproduce full caller sorting/downsampling.
- Full BAM scan only in this new example; `.bai`/`.csi` sidecars are deliberately not consulted. Existing native BAI/CSI support and indexed-audit examples remain available. The sidecar-independence tests are not indexed-query correctness or performance claims.

## Ownership and no-partial-result contract

Each active region must produce exactly one isolated biallelic SNP. Its coordinate must belong to that region's unpadded core. Padding does not confer output ownership. Adjacent cores must be contiguous/nonoverlapping, every active core must have exactly one result, common headers/contig must agree, and positions must be unique. Final records are coordinate sorted under one header.

A manifest records every nonreference base in admitted reads across the whole contig. Every output SNP must match its manifest REF/ALT, and every manifest position must appear exactly once in output. An inactive weak mismatch, unassembled mismatch, candidate only in another region's padding, duplicate, multi-allelic observation or multiple candidate sites within one active region therefore rejects instead of silently omitting evidence. This deliberately strict policy is unlike a real caller's handling of sequencing noise; it does not prove sensitivity to absent or excluded evidence. All-reference input also rejects rather than claiming a completed no-variant analysis. Multiple distant SNPs in separate active cores are supported; multiple SNPs within one local assembly are not.

The VCF includes real component-derived GT and PL, with missing QUAL/FILTER/INFO and no invented GQ/DP/AD or confidence values. It remains an experimental candidate/genotype representation: an emitted candidate need not satisfy full caller variant-emission criteria. It is not gVCF, reference confidence, joint/multisample calling, paired/indel calling or general multi-contig analysis.

## Validation and provenance

Run `python3 scripts/bam_multi_region_differential.py`. The fixed SHA-verified GATK 4.7.0.0 JAR independently decodes synthetic BAM, computes reference-confidence evidence and activity posteriors, smooths/partitions profiles, clips padded reads, assembles candidates, extracts events and computes PairHMM/genotype fields. This is an original-component composition comparison, not a full HaplotypeCaller end-to-end equivalence assertion. Actual original `VariantsToTable` also reads each merged VCF. All new data are independently generated synthetic sequences; no biological datasets are added.

See `bam-multi-region-results.json` for measured profiles/failures and `bam-multi-region-verification.json` for checks/source digest. Library tests additionally exercise adjacent core endpoints, reversed result ordering, missing/duplicate/core-swapped results, inconsistent contigs and manifest coverage. Existing component provenance, retained upstream licenses/notices and source hashes are referenced in `bam-multi-region-source.json`. No new runtime dependency or upstream implementation is copied or linked into the Rust binary.


Milestone 85 adds an explicit `--multi-snps` option described in [REGIONAL-SNPS.md](REGIONAL-SNPS.md). The one-SNP-per-core rules above remain the default; the option retains all core ownership and complete mismatch coverage requirements.


Milestone 86 adds explicit `--caller-fixed-likelihoods` for either regional serialization mode; see [HAPLOTYPECALLER-E2E.md](HAPLOTYPECALLER-E2E.md). It applies the verified fixed Q45 symmetric likelihood policy and rejects any evidence discard. Raw default behavior and strict ownership/coverage constraints remain unchanged.
