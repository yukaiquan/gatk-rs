# Source research, milestone by milestone

This was the NOTICE file until version 0.1.1. It records which sources each step of the strict modes was checked against. What the program contains today is in [LICENSES.md](LICENSES.md) and [NOTICE](../NOTICE). Paths are given from the root of the repository.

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

PairHMM likelihood research targets pinned Apache-2.0 GATK 4.7.0.0 sources recorded in docs/pairhmm-source.json. The Rust rolling-row implementation and original-JAR test adapter are independently authored; no Java implementation is linked into the Rust binary, and original genomic data are not redistributed. Broad Institute license and notices are retained as above.

Post-PCR quality-capping research reuses the Apache-2.0 GATK sources recorded in docs/caller-quality-source.json. Rust and the original-JAR reflective test adapter are independently authored; original notices remain retained.

Terminal read-clipping research uses pinned Apache-2.0 GATK sources in docs/read-clipping-source.json. Rust and the original-JAR adapter are independently authored; original notices remain retained and genomic input data are not redistributed.

Ordinary activity-probability filtering research targets pinned Apache-2.0 GATK sources listed in docs/activity-source.json. The Rust implementation, synthetic profiles and direct-original-JAR test adapter are independently authored; original notices remain retained.

Forced activity-region partitioning/padding research uses pinned Apache-2.0 GATK sources in docs/activity-regions-source.json. Rust, synthetic profiles and original-JAR adapter are independently authored; original notices remain retained.

HQ-soft-clip activity propagation references pinned Apache-2.0 GATK sources in docs/activity-hq-source.json. Rust, synthetic state inputs and the original-JAR adapter are independently authored; original notices remain retained.


SNP reference-vs-any evidence research targets pinned Apache-2.0 GATK sources in docs/activity-evidence-source.json. Rust, synthetic BAM/reference fixtures and the original-JAR adapter are independently authored; original license and notices remain retained.


Single-sample activity posterior research references pinned Apache-2.0 GATK and MIT HTSJDK sources in docs/activity-posterior-source.json. The HTSJDK GenotypeBuilder and GenotypeLikelihoods 2012 Broad Institute MIT header is retained in docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt. Rust recurrence, test adapters and synthetic inputs are independently authored; no new upstream implementation is copied or linked into Rust.


Unique-kmer read-threading research references pinned Apache-2.0 GATK graph sources in docs/threading-source.json. Rust graph construction/reference recovery, synthetic fixtures and original-JAR adapter are independently authored; upstream license and notices remain retained.


Fixed-chain graph pruning and candidate path research references pinned Apache-2.0 GATK sources in docs/graph-pruning-source.json. Rust, synthetic fixtures and the original-JAR adapter are independently authored; existing upstream license and notices remain retained.


Candidate/read likelihood matrix integration reuses pinned Apache-2.0 GATK graph and PairHMM research sources recorded in docs/candidate-likelihoods-source.json. Rust integration and synthetic tests are independently authored; upstream license and notices remain retained.


Likelihood flooring and fixed-error filtering research references pinned Apache-2.0 GATK sources in docs/likelihood-normalization-source.json. Rust integration, synthetic fixtures and the original-method adapter are independently authored; existing upstream license and notices remain retained.


Haplotype/reference alignment research references pinned Apache-2.0 GATK sources recorded in docs/haplotype-alignment-source.json. The Rust bounded alignment, synthetic fixtures and thin original-method adapter are authored for this project; existing original license and notices remain retained. No original Java implementation is linked into Rust.


Candidate-event extraction research references pinned Apache-2.0 GATK sources recorded in docs/candidate-events-source.json and the existing alignment sources. New Rust code, synthetic fixtures and the thin original-method adapter are authored for this project; existing original license and notices remain retained. No original Java implementation is linked into Rust.


Diploid genotype marginalization/GL/PL/assignment research references pinned Apache-2.0 GATK and MIT HTSJDK sources in docs/diploid-genotyping-source.json. Existing Broad Institute notices remain retained, including the HTSJDK 2012 MIT header at docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt. New Rust code, synthetic tests and thin original-method adapter are authored for this project; no Java implementation is linked into Rust.


Experimental VCF serialization/interoperability research references pinned MIT HTSJDK sources in docs/experimental-vcf-source.json. The 2013 Broad Institute VCFFileReader MIT header is retained at docs/third-party-notices/HTSJDK-5.0.0-VCFFileReader-LICENSE.txt alongside existing notices. New Rust serialization, original-reader adapter and synthetic fixtures are authored for this project; original Java implementation is not linked into Rust.


Experimental BAM/FASTA bridge research reuses pinned GATK Apache-2.0 and HTSJDK MIT sources/format readers, with provenance in docs/bam-experimental-vcf-source.json and referenced existing records. Original notices remain retained. New bridge, thin original-decoder/default-quality adapter and synthetic tests are project-authored; no original Java implementation is linked into Rust.


Milestone 77 reuses existing native BAI/CSI and BAM/VCF modules without new runtime dependencies or copied upstream source. Provenance and retained notices are referenced in docs/bam-indexed-vcf-source.json. New fixtures are synthetic; the existing CSI regression also reads an ignored upstream human HG18 BAM fixture whose separate data license remains unresolved. No upstream dataset or Java binary is redistributed.


Milestone 78 partial-read clipping research reuses pinned GATK Apache-2.0 ReadClipper, ClippingOp and AssemblyRegion sources; hashes and existing notice references are recorded in docs/bam-partial-vcf-source.json. New bounded Rust logic and synthetic fixtures are project-authored; no Java implementation is linked and no runtime dependency added. Existing human alignment regression inputs are ignored and not redistributed.


Milestone 79 retained-indel clipping reuses pinned Apache-2.0 GATK ReadClipper/ClippingOp/CigarUtils provenance and existing notices. New Rust logic and synthetic tests are authored for this project; no new runtime dependency or copied upstream implementation. See docs/bam-indel-vcf-source.json.


Milestone 80 overlap quality adjustment references Broad Institute GATK FragmentUtils.java at pinned commit 0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8, under the retained Apache-2.0 GATK license. Attribution and source hash are in docs/fragment-quality-source.json. The bounded Rust module and synthetic adapter/tests add no runtime dependency; the original Java source/JAR are not redistributed or linked into Rust.


Milestone 81 fragment identification references pinned Broad Institute GATK FragmentCollection.java under the retained Apache-2.0 license. Source hash and explicit strict-policy differences are recorded in docs/bam-fragments-source.json. New Rust orchestration and synthetic tests add no runtime dependency; original Java source/JAR are not distributed or linked into Rust.


Milestone 82 paired VCF integration reuses the pinned GATK Apache-2.0 fragment collection/quality/capping provenance and existing notices. New orchestration and synthetic tests add no runtime dependency or external dataset. See docs/bam-paired-vcf-source.json; original Java sources/JAR remain excluded from redistribution.


Milestone 83 ordering research references pinned GATK AssemblyBasedCallerUtils.java and ReadCoordinateComparator.java under the retained Apache-2.0 license, alongside previous clipping/fragment provenance. Source hashes and bounded-policy differences are in docs/bam-partial-paired-vcf-source.json. New orchestration/synthetic fixtures add no runtime dependency; original sources/JAR remain excluded from redistribution.


Milestone 84 multi-region orchestration reuses pinned GATK Apache-2.0 and HTSJDK MIT components/provenance listed in docs/bam-multi-region-source.json. Existing upstream licenses, attribution and notices remain retained. New Rust orchestration, coverage guards, thin oracle extension and synthetic tests are project-authored; no runtime dependency, copied upstream implementation or external dataset is added. Original Java sources/JAR are not redistributed or linked into Rust.


Milestone 85 regional SNP mapping references pinned Broad Institute GATK AssemblyBasedCallerUtils and HaplotypeCallerGenotypingEngine under the retained Apache-2.0 license. Exact hashes and existing component provenance are in docs/regional-snps-source.json; HTSJDK MIT notices remain retained. New Rust mapping/orchestration, thin original-method adapter and synthetic tests are project-authored. No new runtime dependency or upstream implementation is copied or linked into Rust; original sources/JAR are not redistributed.


Milestone 86 full-command baseline and fixed-likelihood policy reuse pinned Apache-2.0 GATK likelihood/default definitions; source hashes are in docs/haplotypecaller-e2e-source.json and referenced existing provenance. Existing Broad Institute and dependency notices remain retained. New orchestration, policy wrapper and synthetic fixtures are project-authored; no runtime dependency or upstream implementation is added. Original Java source/JAR and generated BAM/VCF remain excluded from redistribution.


Milestone 87 PCR quality research references pinned Broad Institute GATK PairHMMLikelihoodCalculationEngine, ReadLikelihoodCalculationEngine and GATKVariantContextUtils under the retained Apache-2.0 license. Source hashes and prior notices are listed in docs/pcr-error-source.json. New bounded Rust implementation, thin original-method probe and synthetic tests are project-authored; PairHMM recursion is unchanged. No new runtime dependency, copied upstream implementation or external dataset is added; upstream Java/JAR remain excluded from redistribution.

Milestone 88 acceptance research additionally consults pinned GATK AssemblyRegionWalker.java and IGVUtils.java (Broad Institute, Apache-2.0) to interpret original active-region diagnostics. See docs/mixed-event-source.json; existing GATK license/notices are retained. Test runners and synthetic inputs are newly authored; no upstream implementation or biological dataset is redistributed.

Milestone 89 mixed-event normalization and allele-mapping research reuses pinned GATK CigarUtils, EventMap and AssemblyBasedCallerUtils APIs (Broad Institute, Apache-2.0); existing license/notices and file hashes are retained via docs/mixed-event-mapping-source.json. Newly authored Rust logic, Java oracle glue and synthetic tests add no runtime dependency or redistributed upstream implementation.

Milestone 90 trace/annotation research consults pinned GATK PairHMM, likelihood engine and DepthPerAlleleBySample (Apache-2.0) and HTSJDK GenotypeLikelihoods, GenotypeBuilder, VCFEncoder and IntGenotypeFieldAccessors (MIT; Broad Institute attribution retained). See docs/mixed-pl-trace-source.json. Original methods are invoked only by independently authored test adapters; no upstream implementation or biological dataset is redistributed and no dependency is added.

Milestone 91 independently authored BAM candidate audit reuses existing native components and their retained GATK Apache-2.0/HTSJDK MIT provenance. No dependency, copied upstream implementation or biological dataset is added. See docs/independent-mixed-audit-source.json.

Milestone 92 numerical investigation reuses pinned GATK Log10PairHMM (Apache-2.0) and HTSJDK GenotypeLikelihoods (MIT) with existing notices. Independently authored test diagnostics invoke original methods; no upstream implementation, dependency or biological dataset is added. See docs/mixed-rounding-source.json.

Milestone 93 bounded event-window implementation adapts the default AssemblyRegionTrimmer and GATKVariantContextUtils tandem-repeat semantics from Broad Institute GATK 4.7.0.0 (Apache-2.0). It is a modified Rust implementation with stricter supported-input checks. Source hashes, upstream paths and reused semantics are recorded in docs/event-window-source.json. Existing license and attribution are retained; no runtime dependency, upstream Java/JAR or external biological dataset is redistributed.

Milestone 94 repeated-clipping and activity-attachment integration follows pinned Broad Institute GATK AssemblyRegion, AssemblyBasedCallerUtils, ReadClipper, ClippingOp, ReadCoordinateComparator and PairHMMLikelihoodCalculationEngine semantics (Apache-2.0). This is a modified, bounded Rust implementation with explicit stricter exclusions. Existing GATK and dependency notices remain retained; exact sources and hashes are in docs/activity-attachment-source.json. No new dependency, upstream Java/JAR or external biological dataset is redistributed.

Milestone 95 pre-assembly indel observations and repeated short-indel clipping are modified bounded Rust implementations following pinned Broad Institute GATK ReferenceConfidenceModel, HaplotypeCallerEngine, ReadClipper and ClippingOp semantics (Apache-2.0). Existing attribution and licenses are retained; hashes and original test-only APIs are recorded in docs/indel-activity-source.json. No new runtime dependency, upstream Java/JAR or biological dataset is redistributed.

Milestone 96 bounded overlapping-padding ownership follows pinned Broad Institute GATK HaplotypeCallerGenotypingEngine, AssemblyRegionTrimmer, AssemblyResultSet and Haplotype semantics (Apache-2.0). The test-only Rust adaptation is stricter about whole-event ownership and allows only verified SNP-overlap projection/deduplication. Source hashes and previous provenance are in docs/overlap-ownership-source.json; existing attribution and licenses remain retained. No dependency or upstream implementation/data is redistributed.

Milestone 97: test-only retained-event projection checks and local short-indel
ownership validation follow the pinned GATK 4.7.0.0 event/trimming semantics.
Broad Institute Apache-2.0 attribution retained; see docs/indel-ownership-source.json.

Milestone 98: disjoint-gap clipping follows pinned GATK ReadClipper/ClippingOp
and caller/trimmer semantics. Broad Institute Apache-2.0 attribution retained;
see docs/boundary-ownership-source.json.

Milestone 99: combined caller index/interval test orchestration reuses native
BAI/CSI traversal and pinned GATK compatibility semantics; attribution retained.
Test-only pysam/HTSlib notices rechecked; see docs/caller-index-source.json.

Milestone 100: test-only quiet-domain traversal follows pinned GATK interval
union, activity-locus and padded read-shard semantics. Broad Institute Apache-2.0
attribution retained; see docs/quiet-interval-source.json. No new dependency.

Milestone 101: test-only padded evidence orchestration follows pinned GATK
read-shard, region-attachment and genotyping-window semantics. Broad Institute
Apache-2.0 attribution retained; see docs/padded-reads-source.json. No new dependency.

Milestone 102: test-only disconnected-domain traversal follows pinned GATK
activity-profile discontinuity, padded read-union and genotyping-window semantics.
Broad Institute Apache-2.0 attribution retained; see docs/disconnected-source.json.

Milestone 103: test-only shared-domain evidence follows pinned GATK read-shard
and region-attachment semantics, reusing native physical BAM chunk traversal.
Broad Institute Apache-2.0 and existing BAI/CSI/pysam notices retained;
see docs/shared-domains-source.json. No new runtime dependency.

Milestone 104: test-only shared-SNP admission follows pinned GATK region sharing
and pre-assembly hard-clipping semantics. Broad Institute Apache-2.0 attribution
and existing BAI/CSI/pysam notices retained; see docs/shared-snp-source.json.
No new runtime dependency or upstream source/binary redistribution.

Milestone 105: test-only shared one-base indel admission follows pinned GATK
region sharing and hard-clipping semantics, reusing existing Rust components.
Broad Institute Apache-2.0 and existing BAI/CSI/pysam attribution retained;
see docs/shared-indel-source.json. No new runtime dependency or upstream
source/binary redistribution.

Milestone 106: output_pair and its failure/publication tests are original project
code using standard libraries and existing synthetic fixture helpers. No new
runtime dependency or third-party source is added. Existing upstream and
component attribution remains unchanged.

Milestone 107: the existing bounded caller orchestration and event ownership/window
helpers were moved from test adapters into a shared Rust library API. Their existing
upstream references, license records and limitations remain in docs. New typed
configuration, adapter and synthetic verification code are original project work.
No new third-party implementation, runtime dependency or dataset was added.

Milestone 108: a bounded opt-in inactive-domain admission guard and synthetic
verification were authored for this project. Existing source/license records
remain; no third-party implementation, runtime dependency or real dataset added.

Milestone 109 adds original synthetic interval acceptance tests and documentation
only. Existing runtime code, dependencies, license and provenance records are
unchanged; no real dataset or third-party implementation was added.

Native joint developer milestone: bounded FS/SOR behavior targets Broad Institute GATK 4.7.0.0 (Apache-2.0), with pinned source references in native-gvcf-oracle/JOINT.md. Rust code and synthetic tests are newly authored; existing AF/projection components are reused. Existing HTSJDK MIT GQ-writer notice is retained. No new runtime dependency, Java implementation or biological dataset is redistributed.

Native QD/MQ milestone: behavior targets Broad Institute GATK 4.7.0.0 QualByDepth and RMSMappingQuality (Apache-2.0), with pinned references in native-gvcf-oracle/DEPTH-ANNOTATIONS.md. Rust math/formatting and synthetic tests are newly authored; Java standard-library formatting was studied as a contract and tested independently. No new runtime dependency or redistributed upstream implementation.

Native MLE annotation milestone exposes converged counts from the existing AF model. Pinned Broad Institute GATK4.7.0.0 AlleleFrequencyCalculator/GenotypingEngine sources (Apache-2.0) are recorded in native-gvcf-oracle/MLE.md. New diagnostic/glue/test code is independently authored; existing licenses remain and no runtime dependency or upstream implementation is added.

Native final INFO milestone: independently authored bounded RankSum serialization, ExcessHet and called AF behavior targets pinned GATK4.7.0.0 (Apache-2.0) and HTSJDK5.0.0 (MIT). Exact source references and retained MIT notice are linked in native-gvcf-oracle/FINAL-INFO.md. No new dependency, copied upstream implementation or real biological dataset is added.

Native two-contributor milestone: original project glue and synthetic tests extend the bounded same-ALT SNP path using pinned GATK4.7.0.0 ReferenceConfidenceVariantContextMerger and Utils.getMedianValue behavior (Apache-2.0). Prior annotation/HTSJDK notices remain. Source and evidence links are in native-gvcf-oracle/TWO-CONTRIBUTORS.md; no upstream implementation or new dependency is redistributed.

Native two-site milestone adds original bounded orchestration and synthetic validation using the existing licensed merge/annotation components. Pinned source and license records remain; see native-gvcf-oracle/MULTI-SNP.md. No new runtime dependency, upstream implementation or real biological dataset is redistributed.

Different-ALT diagnostic milestone: original isolated Rust AD/PL remapping and synthetic oracle harnesses target pinned GATK4.7.0.0 merger semantics (Apache-2.0). Sources, limits and evidence are recorded in native-gvcf-oracle/DISTINCT-ALT.md. Existing notices remain; no runtime admission, new dependency, upstream implementation or real biological dataset is added.

Four-allele core milestone adapts existing project AF structure and adds original bounded genotype projection and synthetic API probes targeting GATK4.7.0.0 (Apache-2.0). References, component-only scope and evidence are in native-gvcf-oracle/FOUR-ALLELE.md. Prior notices remain; no new dependency, copied upstream implementation or real biological data is added.

Automatic retention bridge: independently authored component glue and synthetic full-command comparisons target pinned GATK4.7.0.0 GenotypingEngine behavior (Apache-2.0). Existing core notices remain; see native-gvcf-oracle/RETAINED-CALL.md. No native runtime admission, dependency or upstream implementation is added.

Native different-ALT merge milestone: independently authored two-source traversal and AD/PL integration target GATK4.7.0.0 (Apache-2.0) and HTSJDK5.0.0 MergingIterator (MIT). Sources, bounded contract and full-command evidence are in native-gvcf-oracle/DISTINCT-MERGE.md. Existing upstream licenses remain; no Java implementation, new dependency or real biological dataset is redistributed.

Native full-retention different-ALT final-output milestone connects previously verified Rust AF/projection/annotation components. Best-ALT heterozygosity selection follows pinned GATK4.7.0.0 GenotypeUtils semantics (Apache-2.0); source links and exact bounded contract are in native-gvcf-oracle/DISTINCT-JOINT.md. New orchestration and synthetic tests are independently authored. Existing licenses/notices remain; no Java implementation, dependency or biological dataset is added.

Native single-ALT trimming milestone reuses the existing Apache-2.0-referenced AF, projection and annotation semantics, with independently authored bounded orchestration and synthetic producer/diagnostic tests. Native and edited evidence are explicitly separated in native-gvcf-oracle/TRIM-JOINT.md. Existing source/license notices remain; no new dependency, upstream implementation or biological dataset is added.

Native low-confidence no-call milestone independently handles the already verified GATK4.7.0.0 default retention outcome and reuses the staged publisher. Untouched synthetic producer evidence, diagnostics and refusal boundaries are recorded in native-gvcf-oracle/LOWCONF-JOINT.md. Existing Apache-2.0/MIT source and license notices remain; no new dependency, copied upstream implementation or real biological data is added.

Isolated QD random-stream milestone targets pinned GATK4.7.0.0 QualByDepth/Utils behavior (Apache-2.0, existing notices retained). The independently authored RNG follows the mathematical Java21 Random API contract, not copied OpenJDK implementation source. Sources, floating-point differences and non-admission scope are in native-gvcf-oracle/QD-RNG.md. No new dependency, redistributed Java implementation or biological dataset is added.

Native bounded two-site high-QD integration connects the existing original Rust inference, depth and documented Java-Random-contract components. Untouched synthetic producer evidence, strict entry scope and retained one-ULP disclosure are in native-gvcf-oracle/HIGHQD-NATIVE.md. Existing GATK Apache-2.0/HTSJDK MIT source notices remain. No new dependency, upstream implementation or biological dataset is added.

Bounded mixed multi-SNP development entry reuses existing GATK4.7.0.0/HTSJDK-referenced merge, remapping, inference and annotations with original Rust orchestration. Native versus modified diagnostic evidence, five-site cap and retained floating-point limits are documented in native-gvcf-oracle/MANY-SNP.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or biological dataset is added.

Native high-QD single-contributor and full-retention distinct-ALT integration reuses existing independently authored inference, depth and documented Java Random contract components with one command-owned stream. Untouched synthetic evidence, retained trimming guard and precision caveat are in native-gvcf-oracle/HIGHQD-SHAPES.md. Existing GATK Apache-2.0/HTSJDK MIT notices remain; no new dependency, upstream/OpenJDK source or real biological dataset is added.

Native high-QD one-ALT trimming validation reuses the existing original Rust retention, projected-depth, pooled-SB and shared random-stream implementations. Untouched synthetic producers, sample-strength exchange and precision limitations are documented in native-gvcf-oracle/TRIM-HIGHQD.md. Existing Apache-2.0/MIT notices remain; no new dependency, upstream/OpenJDK source or real biological dataset is added.

Isolated single-base insertion development entry reuses original Rust native merge, projection and annotations, with a separately selected indel pseudocount following pinned GATK4.7.0.0 AlleleFrequencyCalculator semantics (Apache-2.0). Untouched synthetic producer evidence and the intentionally unsupported deletion/star behavior are recorded in native-gvcf-oracle/SIMPLE-INDEL.md. Existing HTSJDK MIT and other notices remain; no new dependency, copied upstream source or biological dataset is added.

Isolated single-base deletion development entry implements the pinned original canonical anchor/interior-star behavior with original Rust orchestration and reuses existing merge annotations and indel-prior genotyping. Untouched synthetic inputs, reference-block diagnostics and narrow star association are documented in native-gvcf-oracle/SIMPLE-DELETION.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Single-base deletion/SNP overlap merge-only development entry reuses original Rust native annotation and allele-remapping code, validated against pinned GATK4.7.0.0 merger behavior. Untouched synthetic evidence, exact intermediate/Java-downstream comparisons and remaining Rust joint limitation are documented in native-gvcf-oracle/OVERLAP-MERGE.md. Existing Apache-2.0/MIT notices remain; no dependency, copied upstream implementation or real biological dataset is added.

Bounded native deletion/SNP overlap joint entry implements an explicit star-aware nonvariant posterior following pinned GATK4.7.0.0 AlleleFrequencyCalculator (Apache-2.0), with original Rust orchestration and reused projection/annotation components. Independent API and untouched native command evidence, narrow retention/quality limits and source links are recorded in native-gvcf-oracle/OVERLAP-JOINT.md. Existing Apache-2.0/MIT notices remain; no new dependency, upstream implementation or real biological dataset is added.

Unified native joint development entry adds only explicit profile dispatch and shared orchestration over the already attributed Rust merge/inference/annotation components. Profile contracts, unchanged native producer tests and output protection are documented in native-gvcf-oracle/NATIVE-JOINT-DEV.md. Existing source and license notices remain; no new dependency, upstream implementation or biological dataset is added.

First bounded three-sample native merge extends original Rust track orchestration while reusing the already attributed strict GATK4.7.0.0 producer/schema and merge semantics. Untouched synthetic producers, all source permutations, Java-only downstream inference and remaining Rust sample-count limitations are documented in native-gvcf-oracle/THREE-SAMPLE-MERGE.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded three-sample native joint entry adds explicit sample-count interfaces over the existing original Rust AF, QD and ExcessHet implementations, validated against pinned GATK4.7.0.0 APIs (Apache-2.0) and unchanged synthetic native producers. Independent components, complete-row evidence and strict scope are documented in native-gvcf-oracle/THREE-SAMPLE-JOINT.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded four/five-sample SNP workflow reuses original Rust slice-based AF, QD, ExcessHet and native merge semantics referenced to pinned GATK4.7.0.0 (Apache-2.0). The new-entry QUAL decimal spelling follows the embedded HTSJDK VCFEncoder behavior (MIT), independently implemented and directly tested. Selected native input permutations, component evidence and bounds are documented in native-gvcf-oracle/COHORT-JOINT.md. No new dependency, copied upstream implementation or real biological dataset is added; existing notices remain.

Bounded three-to-five-sample multi-site developer workflow adds per-site orchestration over the existing attributed native merge and joint implementations. Unmodified synthetic GATK4.7.0.0 producer evidence and scope are documented in native-gvcf-oracle/COHORT-MANY.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded three-to-five-sample distinct-ALT merge independently models multi-source ordering against GATK4.7.0.0 MultiVariantDataSource/CombineGVCFs (Apache-2.0) and HTSJDK5.0.0 MergingIterator/VariantContextComparator (MIT), reusing existing attributed allele remapping and annotation code. Exact native/component evidence and the still-closed final inference scope are documented in native-gvcf-oracle/COHORT-DISTINCT-MERGE.md. Existing notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded distinct-ALT cohort final genotyping reuses existing original Rust AF/projection/annotation components and independently follows GATK4.7.0.0 GenotypeGVCFsEngine/ReferenceConfidenceVariantContextMerger NON_REF exclusion before posterior inference (Apache-2.0). Native and diagnostic evidence, confidence restrictions and source links are recorded in native-gvcf-oracle/COHORT-DISTINCT-JOINT.md. Existing MIT/Apache notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded three-to-five-sample ALT trimming adds explicit retained-index orchestration over existing original Rust posterior, allele projection and annotation implementations attributed to GATK4.7.0.0 (Apache-2.0) and HTSJDK (MIT). Untouched native producer evidence and fail-closed scope are documented in native-gvcf-oracle/COHORT-TRIM-JOINT.md. Existing notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Mixed three-site cohort modes compose the existing attributed native merger, posterior, allele projection and annotation implementations for single/full/trim retention, with per-site validation and one final publication. Native multi-site evidence and unchanged strict contracts are documented in native-gvcf-oracle/COHORT-MIXED.md. Existing Apache-2.0/MIT notices remain; no new dependency, copied upstream implementation or real biological dataset is added.

Bounded reference-confidence module independently implements exact-reference prepared-read indel informativeness, diploid SNP/indel likelihood selection and default reference-block aggregation using GATK4.7.0.0 ReferenceConfidenceModel, HomRefBlock, GVCFBlock and GVCFBlockCombiner semantics (Apache-2.0). Existing attributed Rust SNP arithmetic is reused. Pinned source hashes, native per-base/block evidence and unsupported integration boundaries are documented in docs/REFERENCE-CONFIDENCE.md. Existing Apache-2.0/MIT notices remain; no new runtime dependency or upstream Java source/JAR is redistributed.

Reference-only BAM development adapter is original project glue over the existing attributed native BAM/FASTA readers, bounded reference-confidence model and staged publisher. Original GATK4.7.0.0 BP_RESOLUTION/GVCF complete-row evidence and the still-closed variant boundary are recorded in docs/REFERENCE-ONLY-BAM.md. Existing Apache-2.0/MIT source attribution remains; no new dependency or upstream source/JAR redistribution is introduced.

Isolated biallelic NON_REF likelihood component independently follows pinned GATK4.7.0.0 AlleleLikelihoods.addNonReferenceAllele/updateNonRefAlleleLikelihoods (Apache-2.0), reusing the existing attributed Rust diploid log-sum and PL conventions. Optional caller evidence capture adds original project glue without changing ordinary output. Original API and unchanged synthetic GVCF genotype-field comparisons, source hashes, and incomplete annotation/block boundaries are documented in docs/NONREF-LIKELIHOODS.md. Existing Apache-2.0/MIT notices remain; no new runtime dependency or upstream Java/JAR redistribution is added.

Isolated SNP gVCF development producer uses original Rust orchestration over the existing attributed caller, NON_REF, AF/ExcessHet and reference-confidence components. Bounded normal RankSum and mismatch-cost suffix semantics target GATK4.7.0.0 (Apache-2.0); new pinned references and full same-input results are in docs/ISOLATED-SNP-GVCF.md and docs/isolated-snp-gvcf-sources.json. Headers identify the Rust producer truthfully. No Java implementation/JAR, new runtime dependency or biological dataset is redistributed; existing notices remain.

Bounded pure Rust BAM-to-joint development workflow adds original explicit Rust-header validation and orchestration over existing attributed caller, reference-confidence, merge, AF/projection and annotation components. The short terminal flat-reference block preserves GATK4.7.0.0 (Apache-2.0) observed evidence semantics; schemas describe original project-produced metadata and do not spoof upstream provenance. Same-input full-row evidence and scope are in docs/RUST-JOINT.md. Existing Apache-2.0/MIT notices remain; no new dependency, upstream implementation/JAR or biological dataset is redistributed.

The bounded 3–5-sample Rust producer workflow extends only original project orchestration and explicit role/cardinality validation over the existing attributed GATK4.7.0.0 AF/merge/projection/annotation semantics (Apache-2.0) and retained HTSJDK references (MIT). Same-input synthetic evidence and retained limits are in docs/RUST-COHORT.md. No new runtime dependency, upstream implementation, JAR or biological dataset is redistributed.

Whole-interval two-SNP producer diagnostic generalizes original Rust event attribution and reference-block orchestration over existing GATK4.7.0.0 (Apache-2.0) referenced calling, NON_REF and reference-confidence components. Complete same-input producer evidence, retained restrictions and closed joint integration are in docs/TWO-SNP-PRODUCER.md. Existing attribution/licenses remain; no new dependency, upstream implementation/JAR or biological dataset is redistributed.

Restricted dangling-tail recovery references GATK 4.7.0.0 AbstractReadThreadingGraph and SmithWatermanJavaAligner (Apache-2.0), pinned in docs/threading-source.json and docs/haplotype-alignment-source.json. Independently authored Rust and synthetic original-JAR adapter; existing upstream copyright/license notices retained. See docs/DANGLING-TAIL-RECOVERY.md for the deliberately narrower support boundary.

Paired annotation identity research reuses the pinned Apache-2.0 GATK annotation sources in docs/isolated-snp-gvcf-sources.json. Independently authored typed identity integration and ordinary synthetic comparisons; existing source, license and copyright notices retained. See docs/PAIRED-ANNOTATIONS.md.

Cross-RG QNAME cleanup diagnosis calls pinned GATK 4.7.0.0 FragmentCollection, AssemblyBasedCallerUtils and ReferenceConfidenceModel as test oracles only. The adapter and synthetic counterfactuals are independently authored; existing Apache-2.0 notices retained. See docs/CROSS-RG-CLEANUP.md.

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

The independent bounded InbreedingCoeff component is behaviorally derived from GATK 4.7.0.0 InbreedingCoeff.java and GenotypeUtils.java, Apache-2.0, Copyright 2021 Broad Institute, Inc. Immutable source and license hashes are in docs/inbreeding-coeff-source.json; the Rust implementation and numerical oracle adapter were newly written. Original license and notices remain retained; no Java implementation is redistributed or linked.

Standalone region metadata verification uses an independently built official bcftools 1.21/HTSlib 1.21 oracle, with GSL disabled and the MIT/Expat licensing option. bcftools Copyright (C) 2012-2024 Genome Research Ltd.; its upstream license is retained in docs/third-party-notices/BCFTOOLS-1.21-LICENSE.txt. Build provenance is in docs/standalone-bcftools-source.json. No bcftools binary or code is linked into the Rust runtime.

Diploid Number=G recoding research consulted pinned Apache-2.0 GATK GenotypeIndexCalculator; independently authored implementation and numerical API validation are documented in docs/NUMBER-G.md. Existing upstream notices are retained.

Ploidy 2/4/6 Number=G numerical research also targets the pinned Apache-2.0 GenotypeIndexCalculator API; independent implementation, bounds and numerical-only validation are described in docs/POLY-NUMBER-G.md.

Numerical higher-ploidy subsetting research consults pinned Apache-2.0 AlleleSubsettingUtils and GATKVariantContextUtils; independently authored API probes and deliberately limited compatibility are documented in docs/POLY-SUBSET.md.

Bounded ploidy 4/6 AF numerical research consults pinned Apache-2.0 GATK AlleleFrequencyCalculator and Dirichlet (Broad Institute). Independently authored implementation and in-memory original API comparisons, including explicit prior and limits, are documented in docs/POLY-AF.md. Existing upstream attribution and licensing remain retained.

Bounded nominal NON_REF mapping research uses the pinned Apache-2.0 GATK AlleleSubsettingUtils, GenotypeIndexCalculator and ReferenceConfidenceVariantContextMerger APIs (Broad Institute). Independently authored adapter and numerical-only evidence are documented in docs/POLY-NONREF.md; prior attribution remains retained.
