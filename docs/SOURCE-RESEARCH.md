# Source research, milestone by milestone

This was the NOTICE file until version 0.1.1. It records which sources the VCF and BAM tools were checked against. What the program contains today is in [LICENSES.md](LICENSES.md) and [NOTICE](../NOTICE). Paths are given from the root of the repository.

gatk-rust is an independent experimental compatibility project, not an official Broad Institute release.
Behavioral baseline: Broad Institute GATK 4.7.0.0. Upstream license and embedded third-party notices are retained under docs/third-party-notices and LICENSE.
Rust implementation and synthetic test inputs were newly authored for this project; no upstream genomics datasets are redistributed.

Compression dependencies and their retained licenses are listed in docs/rust-dependencies.json and docs/rust-dependency-notices/.

MakeVcfSampleNameMap behavior targets Picard 3.5.0, Copyright (c) 2017-2021 Broad Institute, distributed under the MIT License. Its upstream license is retained at docs/third-party-notices/PICARD-3.5.0-LICENSE.txt; pinned source provenance is in docs/sample-map-source.json. This Rust slice and its synthetic tests are independently authored, not a redistribution of the Java implementation.

Tribble interval-tree format research consulted HTSJDK 5.0.0 IntervalTreeIndex.java, copyright 2007-2010 Broad Institute and MIT, whose file header states LGPL-2.1. Immutable provenance is recorded in docs/interval-tree-source.json. The bounded Rust format reader is independently authored; no upstream Java implementation is redistributed or linked.

VCF sample-order decoding research consulted HTSJDK 5.0.0 AbstractVCFCodec.java, copyright 2012 The Broad Institute, with an MIT licence header retained at docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt. Immutable provenance is in docs/header-order-decoding-source.json. No upstream Java implementation is copied or linked.

GQ numeric behavior research also consulted HTSJDK 5.0.0 VCFUtils.java (MIT, copyright 2012 The Broad Institute); its licence header is identical to the retained AbstractVCFCodec notice. See docs/gq-numeric-source.json for immutable provenance.

GL-to-PL research additionally consulted HTSJDK 5.0.0 GenotypeLikelihoods.java (MIT, copyright 2012 The Broad Institute), with the same retained file-specific licence header. Immutable provenance is recorded in docs/gl-likelihood-source.json; Rust conversion is independently authored.

QUAL getter research additionally consulted pinned HTSJDK VariantContext.java and CommonInfo.java (MIT, copyright 2012 The Broad Institute), whose identical licence headers match the retained AbstractVCFCodec notice. See docs/quality-field-source.json.

Automatic GL/PL selection research consulted pinned HTSJDK VCFHeader.java and Genotype.java (MIT, copyright 2012 The Broad Institute); verified headers match the retained AbstractVCFCodec notice. See docs/gl-selection-source.json.

Reference FASTA output research consulted HTSJDK 5.0.0 FastaReferenceWriter.java and FastaReferenceWriterBuilder.java (MIT, copyright 2018 The Broad Institute). The identical file-specific header is retained at docs/third-party-notices/HTSJDK-5.0.0-FastaReferenceWriter-LICENSE.txt; immutable hashes are in docs/fasta-source.json. No Java implementation is copied or linked. The pinned md5 0.8.0 crate is Apache-2.0 OR MIT; its copyright/license notice is retained in docs/rust-dependency-notices/md5-0.8.0/LICENSE.md.

GatherVcfs behavioral research targets bundled Picard 3.5.0 (Broad Institute, MIT). Its pinned source URL/hash are recorded in docs/gather-source.json; the license is retained in docs/third-party-notices/PICARD-3.5.0-LICENSE.txt. The Rust gather implementation and synthetic gVCF fixtures are independently authored; no upstream Java implementation is copied or linked.

Native TBI indexing research consulted HTSJDK 5.0.0 TabixIndexCreator.java, Copyright (c) 2014 The Broad Institute, under the MIT License retained at docs/third-party-notices/HTSJDK-5.0.0-TabixIndexCreator-LICENSE.txt. Pinned provenance is in docs/vcf-index-source.json. The Rust implementation is independently authored; no upstream Java implementation or specification text is redistributed or linked.

Terminal read-clipping research uses pinned Apache-2.0 GATK sources in docs/read-clipping-source.json. Rust and the original-JAR adapter are independently authored; original notices remain retained and genomic input data are not redistributed.

Candidate-event extraction research references pinned Apache-2.0 GATK sources recorded in docs/candidate-events-source.json and the existing alignment sources. New Rust code, synthetic fixtures and the thin original-method adapter are authored for this project; existing original license and notices remain retained. No original Java implementation is linked into Rust.

Diploid genotype marginalization/GL/PL/assignment research references pinned Apache-2.0 GATK and MIT HTSJDK sources in docs/diploid-genotyping-source.json. Existing Broad Institute notices remain retained, including the HTSJDK 2012 MIT header at docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt. New Rust code, synthetic tests and thin original-method adapter are authored for this project; no Java implementation is linked into Rust.

Milestone 77 reuses existing native BAI/CSI and BAM/VCF modules without new runtime dependencies or copied upstream source. Provenance and retained notices are referenced in docs/bam-indexed-vcf-source.json. New fixtures are synthetic; the existing CSI regression also reads an ignored upstream human HG18 BAM fixture whose separate data license remains unresolved. No upstream dataset or Java binary is redistributed.

Milestone 79 retained-indel clipping reuses pinned Apache-2.0 GATK ReadClipper/ClippingOp/CigarUtils provenance and existing notices. New Rust logic and synthetic tests are authored for this project; no new runtime dependency or copied upstream implementation. See docs/bam-indel-vcf-source.json.

Milestone 80 overlap quality adjustment references Broad Institute GATK FragmentUtils.java at pinned commit 0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8, under the retained Apache-2.0 GATK license. Attribution and source hash are in docs/fragment-quality-source.json. The bounded Rust module and synthetic adapter/tests add no runtime dependency; the original Java source/JAR are not redistributed or linked into Rust.

Milestone 81 fragment identification references pinned Broad Institute GATK FragmentCollection.java under the retained Apache-2.0 license. Source hash and explicit strict-policy differences are recorded in docs/bam-fragments-source.json. New Rust orchestration and synthetic tests add no runtime dependency; original Java source/JAR are not distributed or linked into Rust.

Milestone 84 multi-region orchestration reuses pinned GATK Apache-2.0 and HTSJDK MIT components/provenance listed in docs/bam-multi-region-source.json. Existing upstream licenses, attribution and notices remain retained. New Rust orchestration, coverage guards, thin oracle extension and synthetic tests are project-authored; no runtime dependency, copied upstream implementation or external dataset is added. Original Java sources/JAR are not redistributed or linked into Rust.

SelectVariants indel-size filtering independently implements observed GATK 4.7.0.0 containsIndelLargerOrSmallerThan and bundled HTSJDK VariantContext.getIndelLengths semantics. Existing Apache-2.0 GATK and MIT HTSJDK notices retained; no dependency or copied Java implementation added. See docs/SELECT-INDEL-SIZE.md.

SelectVariants NON_REF type-selection behavior was independently checked against pinned GATK 4.7.0.0 and HTSJDK VariantContext/Allele predicates (Apache-2.0 and MIT notices retained). Newly authored Rust logic and synthetic fixtures are described in docs/SELECT-NONREF-TYPES.md; no upstream implementation or new dependency is redistributed.

Bounded SelectVariants sample subsetting and count/depth rewriting were independently implemented and checked against pinned GATK 4.7.0.0 (existing Apache-2.0/HTSJDK MIT notices retained). docs/SELECT-SAMPLE-SUBSET.md records actual-command evidence, provenance and restricted scope. All new fixtures are synthetic; no new dependencies or upstream datasets are redistributed.

Selected-sample AD/GQ/PL encoding was independently implemented from actual pinned GATK 4.7.0.0 CLI comparisons; docs/SELECT-SUBSET-FORMAT.md records behavior and bounds. Existing GATK Apache-2.0 and HTSJDK MIT notices apply to consulted original components; no upstream implementation or biological data is redistributed.

Larger SelectVariants sample subsetting reuses the existing independently authored VCF numeric formatter. Pinned HTSJDK VCFEncoder.formatVCFDouble and original GATK 4.7.0.0 CLI were consulted; existing MIT/Apache-2.0 notices retained. docs/SELECT-SUBSET-COHORT.md records exhaustive synthetic AC/AN evidence and bounds. No upstream data or implementation redistributed.

Retained two-ALT SelectVariants sample selection is independently authored and checked against pinned GATK 4.7.0.0. docs/SELECT-SUBSET-MULTIALLELIC.md separates delivered behavior from original-only unused-ALT diagnostics. Existing Apache-2.0/HTSJDK MIT notices retained; no upstream implementation, biological fixtures or new dependencies redistributed.

Biallelic FORMAT/FT sample-selection behavior and header repair were independently tested against pinned GATK 4.7.0.0; docs/SELECT-SUBSET-FT.md records exact synthetic witnesses and scope. Existing Apache-2.0/HTSJDK MIT notices retained, with no copied upstream implementation, biological data or new dependencies.

Bounded unused-ALT projection was independently implemented and verified against pinned GATK 4.7.0.0 CLI outputs; docs/SELECT-SUBSET-REMOVE-ALT.md records normalization, confidence, REF-only and rejection behavior. Existing Apache-2.0/HTSJDK MIT notices retained; only newly authored ordinary synthetic fixtures, no upstream implementation or biological data redistributed.

SelectVariants filtered-GT-to-no-call behavior (2026-11-24): independently implemented against the pinned GATK 4.7.0.0 CLI and its HTSJDK writer using synthetic VCF. Existing upstream Apache-2.0 and HTSJDK MIT attribution applies; no new dependencies or copied test data. See docs/SELECT-SUBSET-NOCALL.md.

SelectVariants FT/no-call/ALT-removal combinations (2026-11-24): independent Rust implementation validated against pinned GATK 4.7.0.0 using synthetic VCF. GATK Apache-2.0 and HTSJDK MIT provenance remains under the existing notices. No new dependency or copied upstream fixture; see docs/SELECT-SUBSET-COMBINATIONS.md.

SelectVariants compressed sample-subset workflow (2026-11-24): reuses existing native BGZF/TBI modules; interoperability independently verified against pinned GATK 4.7.0.0 with synthetic VCF. Existing upstream/HTSJDK/dependency notices apply; no new dependency or copied fixture. See docs/SELECT-SUBSET-BGZF.md.

SelectVariants interval unions (2026-11-24): reuse native interval/VCF components, independently checked against pinned GATK 4.7.0.0 on synthetic VCF. Existing GATK Apache-2.0 and HTSJDK MIT notices apply; no new dependency or copied fixtures. See docs/SELECT-INTERVALS.md.

SelectVariants BED/interval_list exclusion and interval-mode INFO definitions (2026-11-24): shared native parsers and definitions independently verified using synthetic data against pinned GATK 4.7.0.0. Existing Apache-2.0/HTSJDK MIT provenance applies; no new dependency or copied upstream fixture. See docs/SELECT-INTERVAL-FILES.md.

ValidateVariants local validation (2026-11-24): behavior independently checked against
GATK 4.7.0.0 ValidateVariants (Apache-2.0) and its bundled HTSJDK
VariantContext validateAlternateAlleles/validateChromosomeCounts (MIT).
Rust implementation and synthetic audit fixtures are newly written; no Java code,
reference data or third-party fixtures are copied. Existing upstream license
texts remain applicable; no dependency was added.

ValidateVariants REF extension (2026-11-24): independently checked against pinned
GATK 4.7.0.0 ValidateVariants / ReferenceUtils and bundled HTSJDK validation;
reuses this project's existing reference reader. Apache-2.0 / MIT attribution
above applies. Only new ordinary synthetic fixtures; no new dependencies.

ValidateVariants IDS extension (2026-11-24): independently implements pinned
GATK 4.7.0.0 getRSIDs / applyValidationType behavior and HTSJDK validateRSIDs
semantics (Apache-2.0 / MIT respectively), verified using newly generated local
synthetic known-site VCFs only. No dbSNP database, upstream data or Java code
is included; no new dependency. Existing license texts and attribution apply.

VariantsToTable allele-specific AD export (2026-11-24): independently implemented
from pinned GATK 4.7.0.0 runtime behavior of addGenotypeFieldsToRecords and verified
with newly generated synthetic VCF fixtures. GATK Apache-2.0 / bundled HTSJDK MIT
attribution above remains applicable; no copied data or new dependency.

Local VCF workflow/header ordering (2026-11-24): metadata comparison independently
checked against GATK 4.7.0.0 and bundled HTSJDK VCFHeaderLine/VCFContigHeaderLine
comparison behavior (Apache-2.0 / MIT attribution above). Synthetic fixtures and
Python standard-library orchestration are new; no external data or dependency.

RustVcfWorkflow orchestration and native publication audit are original project additions. They reuse existing attributed implementations, add no dependencies, and are not upstream GATK commands. Existing source and dependency notices continue to apply.

The native workflow installation audit and workflow-demo fixtures are original project additions using wholly synthetic data; no dependencies or upstream algorithm implementations were added.

The scalar VariantFiltration policy extension is independently authored and behavior-tested against pinned GATK 4.7.0.0 using synthetic fixtures; it adds no dependencies or general JEXL interpreter. Existing upstream/source attribution remains applicable.

Optional native workflow filtering reuses the existing independently authored scalar-filter and metadata-ordering implementations. The new integration audit uses wholly synthetic fixtures, introduces no dependencies, and retains prior source/license attribution.

The table FILTER enumeration module is independently authored from pinned behavioral experiments. GATK 4.7.0.0 (Apache-2.0), HTSJDK 5.0.0 (MIT) and OpenJDK21 HashSet documentation/source (GPLv2 with Classpath Exception) were consulted to verify collection behavior; no upstream implementation was copied, translated or vendored. Source links and explicit supported limits are recorded in docs/FILTER-ENUMERATION.md.

The bounded genotype FT filtering module and synthetic differential audit are independently authored, verified against GATK 4.7.0.0 executable behavior, and add no dependencies or copied upstream implementation. Existing Apache/source attribution remains applicable.

The genotype AD/PL payload extension and native workflow composition are independently authored and verified with wholly synthetic pinned-GATK comparisons. No new dependencies or copied upstream implementation were added; existing attribution remains applicable.

The short-indel final-VCF subset extension and its synthetic workflow audit are independently authored against pinned GATK executable behavior. No upstream source/test fixtures or dependencies were added; existing attribution remains applicable.

Short-indel genotype filtration shares the independently authored bounded allele-shape validation with final-VCF subsetting. Synthetic complete-output comparisons verify pinned GATK behavior; no upstream source or data was copied and no dependencies were added.

Short-indel unused-ALT removal reuses independently authored genotype projection and subset logic. Synthetic complete-output experiments verify the pinned original behavior, with no copied implementation, test data or new dependencies.

The two-ALT short-indel default subset extension is independently authored and behaviorally verified using synthetic VCF/FASTA against pinned GATK. No upstream implementation, biological data or dependencies were added; existing attribution remains.

Two-ALT indel suffix/prefix trimming and ordering protection are independently authored from pinned original executable experiments using synthetic VCF/FASTA. No upstream source/data or dependencies were added; prior attribution remains.

Bounded post-trimming coordinate reordering uses Rust stable sorting over the existing output buffer. It is independently authored and verified against pinned GATK with synthetic fixtures; no upstream implementation, biological data or new dependencies were added.

Native VCF CSI construction consults the public CSI v1 specification and HTSlib 1.21 tbx.c (MIT; Genome Research Ltd. and Broad Institute). Provenance is in docs/vcf-csi-source.json and the file-specific notice in docs/third-party-notices/HTSlib-1.21-tbx-LICENSE.txt. Rust implementation is independently authored; HTSlib/pysam remains an isolated test oracle, with no new runtime linkage or dependency.
