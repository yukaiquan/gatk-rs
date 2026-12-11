# Artificial high-coordinate SNP: measured input layers and Caller blocker

Current result is **not an end-to-end Rust call**. No default limit was changed.
The new artificial input retains the existing 30-read SNP geometry within a
2000-base deterministic local context, but its actual BAM positions and reference
coordinates are above 2^29. The generated FASTA has 536872912 bases and 543583840
bytes, no sparse holes, streamed ACGT padding, complete FAI and dictionary M5
`db4f705090a7e73577e9d9f328eeb092`. Generation uses small repeated chunks, not a
whole-reference string. More than 2 GB free disk is required before generation;
the observed starting free space was about 13 GB. No peak-RSS claim is made.

Pinned Broad 4.7.0.0 independently called this actual BAM/reference with CSI and
`-OVI false`. It produced 22 data rows including T>A at absolute POS 536872081,
GT 0/1, AD 15,15,0, PL 566,0,566,611,611,1223 and QUAL 558.64.
No low-coordinate VCF was shifted or used as the oracle. Broad final/header
serialization is retained unmodified; the report's pysam rendering is only a
summary, not a byte-exact row representation.

## Measured Rust boundaries

| Layer | Actual result |
|---|---|
| BAM CSI indexed visit | Absolute coordinates supported by the existing API |
| Record-set verification | Full Rust record equality with bounded scan; read-name sets also equal HTSlib |
| Query counts at seven boundaries | 0, 0, 3, 30, 3, 0, 0 |
| Missing/truncated CSI, beyond-contig interval | Reject; no fallback |
| Reference Session | One full streaming audit of 543583840 bytes; all 22 REF/END checks pass |
| Cross-window END | All 22 artificially out-of-window END checks reject |
| Public HaplotypeCaller | `bounded interval required` (END must be <=2000) |
| Replay producer | `replay input byte budget` (1 MiB snapshot) |
| Shared Caller core diagnostic | `input must be a regular file <=64 MiB` before assembly |
| Next core guard, source inspection only | Whole contig 1..2000, then whole-contig fetch |

The first selected `bam_fragments` diagnostic rejected unpaired reads by design.
It is a paired-read diagnostic, not evidence of CSI failure. A new small
`check_bam_csi_records_dev` example instead reuses the same existing index visitor
without imposing pair semantics. It verifies <=128 records against a full scan;
this full scan is a test oracle, not a hidden query fallback. It prints original
record names only after all checks pass. No real BAM or pairing was introduced.

The core failure was observed via the existing numeric diagnostic reaching the
shared caller before event-specific validation. No assembly or genotype output
was obtained: **Rust called rows = 0**. No combination/genotyping at high
coordinates was attempted after this blocker. The reference and BAM layers being
usable does not establish Caller support.

## Reproduction

```sh
cargo build --offline --locked --examples --bin gatkrs
python scripts/high_coordinate_mixed/check_high_snp_port.py \
 --fixture "$FIXTURE" --jar "$GATK_JAR" --bin-dir target/debug/examples \
 --binary target/debug/gatkrs --output "$NEW_WORK"
# Continue validation of the same stored artifact, after verifying all hashes:
python scripts/high_coordinate_mixed/check_high_snp_port.py \
 --fixture "$FIXTURE" --jar "$GATK_JAR" --bin-dir target/debug/examples \
 --binary target/debug/gatkrs --output "$NEW_WORK" --resume
```

The completed original Broad run is preserved in Broad.log and broad.g.vcf.
input-sha256.json binds the generated inputs and original oracle; results.json
contains the actual three rejection messages and commands.json the validation
commands. Data stay outside Git/recovery patches. No BAM/FASTA upload or push.

Next actual code boundary: introduce a separately audited, absolute-coordinate
Caller working window which consumes bounded CSI records and Session access,
then migrate candidate discovery/assembly/reference confidence away from the
whole-contig arrays. The replay strategy must audit the reference rather than
snapshot its entire text. Raising either byte or contig constants alone would
not address these dependencies and was deliberately not done.

Existing synthetic deletion three-step and mixed-ploidy SNP regressions remain
passing, along with strict all-target Clippy and formatting. Their low-coordinate
results are not evidence of high-coordinate Caller compatibility.
