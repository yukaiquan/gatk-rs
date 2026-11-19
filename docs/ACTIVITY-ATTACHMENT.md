# Independent activity and varied-span read attachment (milestone 94)

A new **test-only**, SNP-only BAM/FASTA integration removes the shared-read-span requirement within an explicitly bounded domain. It infers activity from admitted reads, partitions whole-contig activity, attaches and clips reads to padded assembly regions, assembles candidates, derives event-aware genotyping windows, clips reads again, and computes regional haplotype likelihoods and genotypes. No original intermediate data or supplied candidate positions enter the native path. The existing mixed-indel audit and public/default commands are unchanged.

## Domain and refusal policy

The integration accepts one matching ACGT contig of at most 2,000 bases, one declared sample, unique primary read names and coordinate-sorted unpaired single-M reads with MAPQ60 and Q40. It retains the existing bounded native DAG assembly and k=15. At most two active cores and 128 reads per region are admitted; the global retained-read limit is 256. Read lengths are 16–512 before attachment. A scoring read must retain more than 15 bases and cover every candidate SNP in its region. Partial-site evidence, indels, ambiguous/multiallelic events, candidate merging, out-of-core events, unsupported graphs, rejected likelihood evidence and insufficient heterozygous support fail explicitly.

The admitted fixture set covers two or more read spans, partial overlap with a genotyping window, clipping at both assembly and genotyping boundaries, two separated active regions, a single long read attached independently to two active regions, both contig ends and two cis SNPs in one region. Activity probabilities come from the existing native SNP posterior and smoothing modules; the bounded whole-contig profile is finalized with the pinned threshold/min/max/padding defaults. This does not establish arbitrary streaming traversal, indel activity, paired-read, flow-read or multi-sample compatibility.

The observed mismatch map is used only as a final coverage/ownership audit: candidates come from the assembled graph. Every emitted site must belong to exactly one active core, and all admitted mismatches must be accounted for. Overlapping padded regions that expose an event outside its core are currently refused rather than silently assigned or dropped. A read crossing two sufficiently separated regions can contribute to both after independent clipping; the same site cannot be emitted twice.

## Two clipping steps and the discovered gap

Pinned original `AssemblyBasedCallerUtils` clips finalized reads to the padded assembly region. After event-aware trimming, `AssemblyRegion.trim` clips those reads again to the genotyping window, discards empty reads and applies `ReadCoordinateComparator`. PCR quality adjustment and quality caps happen after this second clipping, before PairHMM.

The first integration attempt exposed a real missing contract: the existing single-M clipping API refused the `H-M-H` CIGAR produced by the first clip. `activity-attachment-initial-gap.json` retains those two failing cases. The new explicit library API `hard_clip_aligned_region_preserving_hard_clips` accepts `H?-M-H?`, accumulates existing hard-clip lengths with overflow checks, and slices all quality arrays consistently. The old `hard_clip_aligned_region` keeps its historical single-M admission policy; default command behavior is not broadened.

The new test adapter uses this API twice. It infers candidate windows from native assembled events, verifies unchanged reference flanks and requires reassembly on the trimmed window to preserve exactly the projected candidate set. Reads outside the final window are excluded explicitly. All other unvalidated transitions fail. Output VCF and trace strings are buffered until the whole contig succeeds, so malformed late BAM/BGZF input leaves neither output artifact.

## Verification

`activity-attachment-results.json` records eight positive scenarios under both original configurations: default and EXACT/NONE/k15/JAVA. For all 16 complete original HaplotypeCaller runs, active-core geometry, actual PairHMM reference windows, candidate sets and prepared-read multisets match. CHROM/POS/REF/ALT/GT/PL/GQ/AD match strictly: 11 records per configuration, with no final-field tolerance.

`activity-attachment-clipping-results.json` separately compares both clipping steps to original `ReadClipper.hardClipToRegion`, at windows already checked against the complete command. It checks read membership, coordinates, CIGAR, bases and final read order. This is labeled component-level evidence; the candidate/read quality and VCF checks above come from complete original runs. Native executions precede original executions and run with empty PATH. No known SNP list is passed to Rust.

Eight negative classes, each in both configurations, verify explicit rejection and absent VCF/trace: paired primary reads, low quality, duplicate names, partial-site evidence, overlapping-core ambiguity, three active regions, late CRC corruption and truncation. These stricter refusals are not claims that original GATK rejects the same inputs.

The previous 26-case/two-configuration mixed-window suite is rerun and compared to the fixed baseline, including every compared field and admission decision. `activity-attachment-prior26-results.json` records the unchanged results; the historical report is restored byte-for-byte rather than overwritten by volatile diagnostic PIDs.

Reproduce with the pinned GATK JAR and local Rust toolchain:

```sh
python scripts/activity_attachment_audit.py
python scripts/activity_attachment_clipping.py
python scripts/activity_attachment_prior26.py
python scripts/read_clipping_differential.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --all-targets --locked -- -D warnings
```

The native entry is the ignored integration test `bam_activity_candidate_audit::audit`, using BAM/FASTA/model/output/trace environment variables set by the runner. It is not a public GATK command or a general caller opt-in. QUAL, FILTER, INFO, DP, phasing and reference-confidence output remain unavailable. BAI/CSI support elsewhere is unchanged; this small-contig audit scans its BAM independently of indexes. The next concrete gap is safe ownership and evidence handling when neighboring active regions have overlapping variant-bearing padding, followed separately by indel activity and clipping.

Final verification: 143 default checks, 65 example checks, the existing read-clipping differential, formatting and all-target Clippy passed. The 20 original two-stage clipping checks compared 400 attached and 400 twice-clipped read records. Counts and file hashes are recorded in `activity-attachment-verification.json`.

## Provenance

`activity-attachment-source.json` records pinned upstream source hashes and reused component provenance. This is a modified bounded Rust implementation studied against Broad Institute GATK's Apache-2.0 sources. Existing license and notices are retained in `LICENSE` and `NOTICE`. No runtime dependency, upstream Java/JAR or external biological dataset is added to the repository; fixtures are independently generated synthetic nonpathogen sequences.
