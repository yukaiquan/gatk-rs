# Experimental single-site VCF output (milestone 75)

The existing supported reference string, usable assembly segments and explicitly prepared scoring reads can now produce one independently readable VCF 4.2 record. The pipeline is bounded graph construction -> candidate alignment/events -> EXACT PairHMM -> optional explicit fixed postprocessing -> isolated-site diploid assignment -> VCF. It is **not a BAM/CRAM-to-VCF HaplotypeCaller replacement** and is not a calibrated production callset.

## Verified and intentionally absent fields

The serializer computes the supported genotype first and then renders a complete document. CHROM/POS/REF/ALT derive from the original-checked anchored event. GT is the bounded unphased assignment and PL is the verified three-element diploid likelihood vector in 0/0,0/1,1/1 order. The header declares the real supplied contig length and sample name and labels the source/scope as experimental.

ID, QUAL, FILTER and INFO are `.`: respectively no assigned identifier, no site confidence, filters not applied, and no annotations. These are VCF missing/unapplied markers, not invented values or assertions of compatibility. In particular **FILTER is not PASS**. No GQ, DP, AD, allele counts/frequencies, likelihood-based site QUAL, reference-confidence blocks or other annotations are emitted. Although the bounded assignment uses an internal best/next-best rule, this stage does not claim complete caller GQ semantics or expose that as GQ.

A discovered candidate record is retained even if the sample assignment is 0/0 or ./.; this is an experimental candidate-genotype export, not original caller variant-emission policy. If explicit filtering leaves no evidence, the original-checked result is ./.:0,0,0, not a fabricated confidence estimate. A reference-only assembly without an alternate candidate event is rejected rather than fabricating a variant or reference block.

## Interface and sample files

`experimental_vcf::render_single_site_vcf` takes an AssemblyPaths, matching selected likelihood matrix, contig, one-based reference-slice start, explicit whole-contig length and sample name. It invokes the existing isolated-site genotype bridge, so malformed preconstructed genotype fields cannot bypass that calculation. The complete reference slice must fit a positive signed-32-bit contig length. Samples are 1..255 ASCII letters/digits/underscore/dot/hyphen, excluding dot alone; contig metadata follows the existing restricted names and excludes dot alone. Metadata injection and inconsistent reference extents are rejected.

The developer example is:

```sh
./scripts/cargo-local build --release --locked --example experimental_vcf
./target/release/examples/experimental_vcf sample_A 1000 < tests/fixtures/experimental-vcf/snp.input.tsv
```

Input is the same six-column contig/start/k/reference/comma-assembly-segments/pruning-threshold header and prepared-read/four-quality-array lines as candidate_genotype. Optional trailing arguments are `--fixed-postprocess CAP INCLUDE_REFERENCE ERROR_RATE`; they explicitly select existing flooring/filtering. The supplied reads must already be appropriate for the site; no overlap qualification, clipping or PCR preparation is invented. Library/example graph, sequence, matrix and input bounds remain inherited. No new upstream command is registered.

Committed independently generated synthetic examples:

- `tests/fixtures/experimental-vcf/snp.vcf` and `snp.input.tsv`
- `tests/fixtures/experimental-vcf/insertion.vcf` and `insertion.input.tsv`
- `tests/fixtures/experimental-vcf/deletion.vcf` and `deletion.input.tsv`

Each VCF contains one balanced-evidence sample and is reproducible from its paired input with sample_A and contig length 1000. The example writes stdout only, after all computation and validation succeeds. It has no output-path overwrite/atomic-publication feature; errors exit 2 with no partial stdout. It does not produce BGZF, indexes, multiple records, gVCF or multiallelic records.

## Validation and honest comparison scope

`python3 scripts/experimental_vcf_differential.py` compares the decoded fields to independent original GATK 4.7.0.0 graph, EventMap, EXACT PairHMM, postprocessing and genotype components. Twelve synthetic flows cover SNP/insertion/deletion with reference-only evidence, alternate-only evidence, balanced evidence and no retained evidence. Original bundled HTSJDK independently decodes every output and verifies absent QUAL/FILTER/INFO/GQ/DP/AD and exactly GT/PL. Actual GATK VariantsToTable independently reads the three committed sample types and checks site fields, genotype alleles and PL. The test also verifies byte-for-byte fixture reproduction; `--write-fixtures` intentionally regenerates fixtures only after semantic checks pass.

This is original **component/field conformance and file interoperability**, not full HaplotypeCaller output equivalence. Ten failure cases cover metadata injection, invalid contig/reference coordinates, missing alternate events, unsupported multiple sites, malformed read input and unsupported options; none emits a partial header or record. Frozen checks/results are in experimental-vcf-results.json and experimental-vcf-verification.json. Existing genotyping and candidate-event suites are targeted regressions, not a complete upstream audit.

## Sources, license and remaining scope

No runtime dependency or external genomic data is added. Pinned HTSJDK VCF encoder/reader provenance is in experimental-vcf-source.json; the reader's 2013 Broad Institute MIT header is retained at third-party-notices/HTSJDK-5.0.0-VCFFileReader-LICENSE.txt. The existing GATK Apache-2.0 and HTSJDK MIT notices and prior-stage provenance remain intact. New Rust serialization, thin Java reader adapter and synthetic fixtures are authored for this project; original sources/JAR remain ignored.

Full read/region qualification, general assembly, multiple/overlapping sites and alternate alleles, genotype priors, GQ/QUAL, formal caller emission/filtering, annotations, reference confidence and complete HaplotypeCaller remain missing. Existing graph ranking limitations and native BAI/CSI scope are unchanged; experimental stdout output does not imply new BAM input support or a completed upstream command.


Milestone 76 adds a [bounded BAM/FASTA input bridge](BAM-EXPERIMENTAL-VCF.md) upstream of this serializer. It supersedes the prepared-TSV-only input limitation for its explicit exact-span unpaired-read domain; the general caller/annotation/confidence limitations remain.
