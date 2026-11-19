# Experimental bounded BAM/FASTA-to-VCF bridge (milestone 76)

`bam_experimental_vcf` connects the existing native BAM/BGZF and audited FASTA/FAI/dictionary readers to the experimental single-site pipeline. It discovers candidates from selected BAM read bases, uses the existing quality cap and EXACT PairHMM, and emits the previously verified sparse VCF fields. No prepared sequence/quality TSV is required from the user. This is a narrow explicit-region experiment, not a general HaplotypeCaller implementation.

## Interface and input domain

```sh
./scripts/cargo-local build --release --locked --example bam_experimental_vcf
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7
```

Arguments are BAM, plain FASTA, contig, one-based inclusive region start/end and k-mer size. The reference requires its `.fai` and `.dict`; existing layout/dictionary/MD5 auditing and normalized reference retrieval are reused. BAM textual/binary dictionaries must be valid and its ordered dictionary must exactly match FASTA names and lengths. The sample name is derived from BAM read groups: unique IDs, one nonempty SM each, and a single common sample. Selected read RG tags must refer to a declared group.

BAM and FASTA must be regular local files <=64 MiB each; at most 100,000 BAM records are scanned, with <=128 selected reads. The explicit reference slice is <=512 bases and k is 2..31. Existing graph, sequence, pair-count and aggregate PairHMM/alignment budgets remain active. Standard BGZF BAM is supported, not SAM or CRAM. Reference slices outside contig bounds, repeated/cyclic graph inputs and complex/multiple candidate events remain unsupported.

## Exact read selection and preparation

The bridge deliberately scans the BAM from start through EOF, preserving record order and structural error checking even after selected reads. It does **not** consume or validate BAI/CSI sidecars; none is required. Native indexed CountReads/Pileup support remains unchanged. Full-scan behavior is tested with absent and deliberately irrelevant sidecars; do not mistake this bridge for indexed interval access.

Unmapped, secondary, supplementary, QC-failed and duplicate records are excluded, as are records on another contig or outside the region and MAPQ<20 or MAPQ=255 records. Remaining overlapping reads must satisfy all of these restrictions, otherwise the entire operation fails:

- Unpaired primary alignment, with only the optional reverse-strand flag. BAM bases are already in alignment orientation; no second reverse-complement is applied.
- Alignment start and end exactly equal the requested reference interval. Partial overlap and overhanging reads are rejected, not silently trimmed or discarded.
- Valid declared RG and existing well-formed-read checks; CIGAR M/=/X and at most one I or D, with no soft/hard clipping, skip or padding. There is no clipping/region read-attachment approximation.
- Uppercase ACGT sequence, complete base qualities 18..93. Lower-quality segments and missing qualities are rejected instead of fabricated or silently assembled.
- No BI or BD tags. Their presence is now exposed by the shared BAM decoder specifically so custom qualities cannot silently be overwritten by defaults.

For absent BI/BD, insertion/deletion qualities are the original ReadUtils Q45 defaults. The existing original-checked cap applies MAPQ and the base threshold 18; GCP is explicitly 10. PCR/DRAGstr adjustment is not performed. Those are documented model parameters/defaults, not confidence or annotation placeholders. Original ReadUtils and original private quality-capping methods are invoked in the test adapter for comparison.

All selected read strings are assembly segments and all selected reads are scoring evidence. Graph construction uses the existing fixed pruning threshold **0**, user-selected k, unique-kmer DAG domain and bounded complete candidate enumeration. Raw likelihoods feed the existing isolated biallelic diploid model; dynamic/fixed read filtering, overlap weighting, downsampling and general activity-region discovery are not implicitly introduced. Typical partially overlapping paired-end coverage is outside this first bridge's domain.

## Output and cleanup

The complete VCF is printed only after reference validation, full BAM traversal, read qualification, assembly and genotype computation succeed. It retains experimental metadata plus an explicit BAM policy line. Sample/contig lengths come from validated headers. Only supported coordinates, REF/ALT, GT and PL are emitted; confidence and annotations remain absent, with FILTER `.` rather than PASS. Candidate records can carry 0/0 or ./., and this is not original caller variant-emission policy.

Input/computation errors exit 2 without a header or partial record. The tool opens inputs read-only, creates no temporary files and has no output-path/overwrite option. Shell redirection is outside this stdout contract; atomic file publication is not implemented. No indexes or gVCF are produced.

## Reproduction and validation

Run `python3 scripts/bam_experimental_vcf_differential.py`. It generates independently authored synthetic BAM/FASTA inputs under `tests/work/bam-experimental-vcf`. For example, `snp-normal/reads.bam`, `snp-normal/ref.fa` and `snp-normal/result.vcf` are a reproducible complete demonstration. The `-split` variants split records across 31-byte uncompressed BGZF blocks, use CRLF/short reference lines, reverse flags and MAPQ20 instead of MAPQ60.

Six valid SNP/insertion/deletion flows are independently decoded with original HTSJDK BAM/FASTA readers and original quality defaults/capping. Prepared evidence is compared through the existing VCF pipeline, and final fields are independently checked using original graph, EventMap, EXACT PairHMM and genotype components. Original HTSJDK decodes all resulting VCFs; actual GATK VariantsToTable reads the three normal layouts. This proves the stated original-component/field and file-interoperability scope, **not complete GATK HaplotypeCaller output equivalence**.

Eighteen failure cases cover late truncation/garbage, unsupported pairing/clipping/partial coverage, low/missing qualities, BI/BD, unknown groups, ambiguous bases, reference-only assembly, read budgets, dictionary/sample mismatches and missing/stale FAI. They require empty stdout, unchanged input bytes and no new temporary files. Guard-specific reasons are checked where relevant. Existing BAM counting/default-filter and safety suites, plus experimental VCF differential tests, are targeted regressions. Results/hashes are in bam-experimental-vcf-results.json and bam-experimental-vcf-verification.json.

## Provenance and remaining work

No dependency or external biological dataset added. Reverified pinned Apache-2.0 ReadUtils/PairHMM provenance and reused BAM/FASTA/VCF research records are listed in bam-experimental-vcf-source.json. Existing GATK Apache-2.0 and HTSJDK MIT notices remain retained. New bridge, original-method adapter and synthetic fixtures are project-authored; original Java implementations/JAR remain ignored.

Paired/partial reads, real clipping/attachment, low-quality assembly segmentation, custom BI/BD/PCR handling, indexed bridge traversal, general assembly/region discovery, multiple sites/ALT, priors, calibrated confidence, annotations and formal caller emission remain missing. There is no new upstream command registration; the inventory remains 11 partial commands. Existing BAI/CSI and near-tie graph ranking limitations remain unchanged.


## Audited BAI/CSI experimental VCF (milestone 77)

The BAM/FASTA example now offers `--indexed-audit`: actual native BAI/CSI interval queries are checked against all decoded overlapping full-scan records before output. Missing/ambiguous/stale or corrupt indexes reject; no fallback or speedup claim. Exact-span unpaired/single-site restrictions remain. See [BAM-INDEXED-VCF.md](BAM-INDEXED-VCF.md) for bounded audit semantics and verification; no additional upstream command is counted.


Milestone 78 adds opt-in [single-M partial-read clipping](BAM-PARTIAL-VCF.md) to the experimental BAM bridge, combinable with audited BAI/CSI. Default exact-span behavior and all general-caller limitations remain; partial indels/pairing and short retained evidence reject explicitly. No new upstream command is counted.


Milestone 79 adds a separate `--partial-indel` opt-in for [retained internal short indels](BAM-INDEL-VCF.md), preserving at least one aligned base on both sides. Cuts touching/removing gap flanks reject; prior single-M mode and all complete-caller limitations remain.


Milestone 82 connects the bounded components through an [explicit exact-span paired VCF option](BAM-PAIRED-VCF.md). It requires complete single-M pairs, rejects other paired scenarios and leaves default calling unchanged; this is not complete paired HaplotypeCaller behavior.


Milestone 83 adds a separate [partial-region paired option](BAM-PARTIAL-PAIRED-VCF.md) for adapter-free single-M mates that both remain valid and overlap after clipping. It follows the verified clip-sort-adjust sequence, rejects outside/incomplete mates and leaves earlier modes unchanged.
