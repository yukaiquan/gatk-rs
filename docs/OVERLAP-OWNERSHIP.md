# Overlapping padded regions and event ownership (milestone 96)

This stage extends only a separate **test-only SNP-overlap path**. Two independently inferred active cores may share padded reference regions, assembled candidates and reads. Each normalized SNP is emitted once by its owning core; read sharing does not imply duplicate output. No original candidate, site or intermediate file is supplied to Rust. Production defaults and existing native BAI/CSI behavior remain unchanged.

## Original rules and the bounded implementation

Pinned GATK 4.7.0.0 `AssemblyRegionTrimmer` selects events overlapping the active core to determine its genotyping window. `HaplotypeCallerGenotypingEngine` subsequently restricts event starts to the inclusive active genotyping interval. `AssemblyResultSet` trims candidate haplotypes and merges sequences that become identical, preserving reference identity.

The native subset is intentionally stricter: the entire normalized event must fit one unique active core. An event outside every core, crossing a core boundary, or having multiple core owners is refused. When the assembly contains foreign events, the set must be SNP-only; mixed/indel overlapping ownership is not enabled. Owned events determine the event-aware window, while foreign SNPs may be removed only if they lie wholly outside that window. Every retained event must survive.

Trimming foreign SNPs can project several broad candidate paths to the same regional sequence. The initial attempt refused these (`overlap-ownership-initial-gap.json`). The new path deduplicates only identical projected sequences in the presence of verified foreign SNPs, then requires independent reassembly to reproduce exactly that set, including the reference. Different retained alleles are never merged. This is not general indel-aware haplotype merging or a change to the earlier audit paths.

Read attachment and two-stage clipping remain independent per region. Every final site is checked against the admitted-read completeness manifest, its unique core owner and the existing biallelic genotype rules. The whole contig is buffered: a failure in a later region cannot leave an earlier partial VCF or trace.

## Complete-command comparisons

Four positive synthetic nonpathogen BAM/FASTA scenarios cover two overlapping padded regions, shared long reads, differing read spans, partial window coverage and positions near both contig ends. Both original default and controlled EXACT/NONE/k15/JAVA configurations are run. Native activity cores, actual scoring windows, candidate sets, prepared-read multisets and per-event core ownership match. CHROM/POS/REF/ALT/GT/PL/GQ/AD match strictly with no duplicate positions or missing manifest events. Each configuration emits eight records across the four scenarios.

`overlap-ownership-results.json` retains the command-level comparisons and native `OWN` trace attribution checked against original active cores. The separate component report `overlap-ownership-clipping-results.json` checks original two-stage clipping and whole-contig activity probabilities. Exact per-site values and 4-to-2 candidate projection counts are in `overlap-ownership-call-matrix.json`, with validation hashes in `overlap-ownership-verification.json`.

## Boundary and ambiguity refusals

These cases are retained as restrictions, not counted as compatible calling results:

- **Exact inclusive core endpoint:** a SNP at position 1000 belongs to the original core 963–1000. Original full HaplotypeCaller emits no variant in this fixture; native candidate recovery yields no owned event and explicitly refuses. This is an end-to-end negative case, not evidence of positive endpoint calling support. Unit tests additionally verify inclusive start/end ownership and rejection of a deletion crossing adjacent cores.
- **Normalization changes ownership:** a repeat insertion with raw CIGAR anchor 449 normalizes to chr1:399 T→TA in both native and original event-extraction components. The full original active core is 407–492; original full calling emits no variant. Native refuses before assembly rather than silently losing the event. `overlap-ownership-normalization.json` records the component normalization proof separately from the full-command negative result.
- **Foreign indel or mixed overlapping events:** original GATK emits the insertion and SNP in the recorded example; native refuses the unsupported overlap policy and writes no partial result.
- **Other negative cases:** paired evidence, partial-site reads and late BGZF CRC/truncation errors remain explicit failures without VCF or trace output.

Candidate deduplication is newly verified only for the SNP projection described above. Crossing indels, normalized-owner transfers, ambiguous cores and unexplained candidate collapse are not relaxed. Further work must establish correct ownership and reference-coordinate trimming for overlapping indel-bearing candidates before broadening the domain.

## Reproduction and regression

```sh
python scripts/overlap_ownership_audit.py
python scripts/overlap_ownership_clipping.py
python scripts/overlap_ownership_normalization.py
python scripts/overlap_ownership_evidence.py
python scripts/overlap_ownership_prior_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --all-targets --locked -- -D warnings
```

The original three stages comprise 26, eight and nine profiles, each in two full-command configurations. Their field comparisons, admission decisions, refusal reasons and artifact protection are compared with retained reports. The stage-93 direct trimmer (34 cases), six full-command window traces and two corruption guards also rerun, with results in `overlap-ownership-window-regression.json`. Historical reports are restored byte-for-byte. See `overlap-ownership-prior-results.json` and `overlap-ownership-verification.json` for final counts and file hashes.

The ignored native integration entry is `bam_ownership_audit::audit`, driven only by BAM/FASTA/model/output/trace paths. It is not a released command. QUAL, FILTER, INFO annotations, DP, phasing, reference confidence and general caller compatibility remain unavailable. Exact equality in this bounded set is not a claim of complete HaplotypeCaller equivalence.

## Provenance

`overlap-ownership-source.json` records fixed upstream source hashes and reused provenance. The test-only Rust adaptation follows Broad Institute GATK Apache-2.0 semantics with stricter stated policies; retained attribution is in `LICENSE` and `NOTICE`. No runtime dependency, upstream Java/JAR or external biological dataset is redistributed.
