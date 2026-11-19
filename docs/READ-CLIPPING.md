# Terminal soft-clip removal foundation

`gatk_rust::read_clipping::hard_clip_soft_ends(MappedReadSlice)` implements a bounded subset of GATK 4.7.0.0 `ReadClipper.hardClipSoftClippedBases` with zero extra clipping. It removes terminal soft-clipped sequence/quality positions and adds their lengths to terminal hard clips. The retained alignment start is unchanged in this supported domain. Inputs are borrowed; output arrays are independent copies. Clipping an already clipped supported result is idempotent.

This is a reusable mapped-read slice operation, not a SAM/BAM rewriting command or complete HaplotypeCaller. Bases must already be in alignment orientation; negative-strand reads are not reverse-complemented again. The API returns only start, CIGAR, bases and explicitly supplied base/insertion/deletion qualities. It does not carry flags, mates, contig identifiers or arbitrary auxiliary tags. Callers must not treat its output as a fully rewritten BAM record: tag slicing/recalculation and full record metadata integration remain unimplemented.

## Supported and rejected structures

The accepted CIGAR shape is optional H, optional S, retained core, optional S, optional H. Core operators are M, =, X, I, D and N; the core must begin and end with M/=/X. Adjacent gap operators and adjacent identical operators are rejected. These restrictions avoid upstream CigarBuilder reordering, deletion removal at clipping boundaries and coordinate shifts outside this implemented stage. Internal H/S, P, all-soft-clipped reads, empty/unmapped reads, terminal insertion/deletion/skip cores, extra-base clipping, arbitrary coordinate clipping and low-quality/adaptor clipping are unsupported and explicitly rejected. This does not claim full CIGAR/ReadClipper parity.

Limits: read length 1–4096, uppercase A/C/G/T/N, exactly matching base/insertion/deletion quality arrays with values 0–254, CIGAR text 1–8192 bytes, at most 1024 elements, positive canonical decimal counts no larger than signed 32-bit maximum. One-based mapped start and the retained reference end must fit signed 32-bit coordinates; combined terminal hard clips are checked for overflow. CIGAR read-consuming length must exactly equal sequence length. Missing quality 255 is refused; BI/BD defaults/imputation are not supplied.

## Developer integration probe

```sh
./scripts/cargo-local build --release --example read_clipping
printf '1S2M1S\t10\tACGT\t10,30,30,10\t40,40,40,40\t40,40,40,40\t60\tCG\n' | ./target/release/examples/read_clipping
python scripts/read_clipping_differential.py
```

Input TSV fields: CIGAR, one-based start, bases, BQ, IQ, DQ, MAPQ, candidate haplotype. Quality fields contain comma-separated integer scores. Output: retained start/CIGAR/bases, three clipped quality arrays, three capped quality arrays, then exact-log PairHMM likelihood. The fixed quality policy is threshold 18, MAPQ capping enabled, GCP 10; no PCR/DRAGstr adjustment is applied. This is a developer probe and not a GATK command. It buffers all output until every pair succeeds, rejects invalid input with exit 2 and writes no files. Limits are 8 MiB input, 10000 pairs, 20 million aggregate likelihood cells plus per-stage limits.

## Validation and provenance

The independent Java adapter calls the original `ReadClipper`, original private quality-capping method and original EXACT PairHMM directly from the hash-checked GATK JAR. It evaluates every supported case on both forward and reverse strand flags and checks identical geometry/array/numerical results. No oracle clipping logic is recreated in the adapter.

628 supported read cases pass: 256 terminal clip combinations, 32 internal-CIGAR/length boundaries, 300 seeded structures, 20 original mapped reads, and 20 explicitly synthetic soft-flank derivatives of those reads. Start, CIGAR, bases and all clipped/capped quality arrays match exactly. Downstream maximum absolute log10 error is 3.552713678800501e-15 (tolerance 1e-10). Original BAM CIGAR, sequence, BQ, start and MAPQ are unchanged in the original-read group; IQ/DQ and haplotypes are synthetic. This is not a biological truth or assembly benchmark. Twenty-eight failure/resource/no-partial-output cases pass, and unit tests check idempotence and unchanged input arrays.

All 50 unit tests, formatting, strict Clippy and release builds pass. The existing quality-capping and PairHMM differentials are rerun and source/runner hashes recorded in `read-clipping-verification.json`. Existing binary command sources are unchanged; this is targeted regression rather than a new full-command audit.

Pinned ReadClipper, ClippingOp, ClippingRepresentation and CigarUtils provenance is in `read-clipping-source.json`. They are Apache-2.0 references; existing upstream license/notices are retained. Rust code and adapters are independently authored, no dependency was added, and original implementation/classes/datasets remain ignored. The original BAM fixture's separate data-license limitation is retained; it is not redistributed.

Remaining calling steps include full record-aware clipping/tag handling, PCR/DRAGstr adjustments, active-region detection, local assembly, realignment, normalized allele likelihoods, genotyping and reference-confidence output. HaplotypeCaller remains unavailable.

## Explicit repeated region clipping

Milestone 94 adds `hard_clip_aligned_region_preserving_hard_clips` for `H?-M-H?` reads, preserving accumulated terminal hard clips across repeated region cuts. Quality arrays are sliced with bases and overflow is rejected. The existing single-M API keeps its previous input policy. See ACTIVITY-ATTACHMENT.md for original two-stage differential coverage; this does not enable arbitrary indel/soft-clip chaining or broaden default commands.

Milestone 95 additionally provides `hard_clip_internal_indel_region_preserving_hard_clips` for one retained short gap with optional existing H, plus `retained_indel_reference_span`. Cuts touching/removing indel flanks are rejected; original APIs retain their previous admission policies. See INDEL-ACTIVITY-ATTACHMENT.md for insertion/deletion chaining and original differential scope.
