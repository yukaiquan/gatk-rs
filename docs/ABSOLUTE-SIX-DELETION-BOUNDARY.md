# Six-ploid absolute deletion: measured unsupported boundary

Base: `016f16453ffe06f6468257648b6ffcb6fb2d0fd0`.
This is a negative Caller acceptance and a real independent Broad oracle,
not a new supported producer. Public CLI and scientific code are unchanged.

The existing hash-locked artificial high-coordinate reference is reused.
A new independent BAM contains 30 single reads derived from that reference,
15 with one internal deletion and 15 full-reference reads, staggered starts,
BQ40/MQ60. Coordinates remain absolute, above 2^29. The deleted base differs
from both neighbors. A real BAM CSI is generated and independently queried.
Neither the old SNP BAM sequence nor any Broad gVCF is used to form new reads.
Broad 4.7.0.0 (pinned JAR checksum in the script) runs from this new BAM.
All raw artifacts remain in local evidence; none is included in the patch.

## Actual result

Broad emitted 29 records: 28 reference blocks and one TG -> T,<NON_REF>
record at 536872081. The variant has GT 0/0/0/1/1/1, AD 15,15,0, DP30,
GQ8, QUAL511.04, and 28 PL values. Reference-block PL arrays have seven
entries. The complete row and file hashes are in the result JSON.
These numbers are measured oracle evidence, never runtime constants.

The existing `check_absolute_hexaploid_dev` was run on the same new BAM and
FASTA with empty PATH. It failed before publishing any gVCF:

```
absolute window supports validated SNPs only
```

The first concrete blocker is `Bases::event_window` in
`src/bounded_caller/absolute_window.rs`: nonzero-origin reference windows
reject any event with REF/ALT lengths other than one. Thus there is no Rust
QUAL, PL, GT, annotation or reference-block comparison for this deletion.
The low-coordinate indel window uses full-contig context for repeat padding;
that cannot be assumed equivalent to a truncated absolute reference window.
Subsequent independent limitations remain: `run_count` requires SNP events,
and the current deletion annotation/emission implementation is diploid and
uses small whole-reference indexing. Merely deleting the first check would
not implement a six-ploid absolute deletion Caller.

The new unit regression locks the first refusal on abstract high coordinates.
No partial output, coordinate lowering, oracle templating, or guard relaxation
was added. A next implementation must prove bounded indel context/padding first,
then six-ploid deletion likelihood/annotation and reference-block emission;
complete data-row comparison is still required before producer admission.

## Reproduce

With the original `high-snp-port-v1` reference/input hash manifest and installed
local tools (explicit external prerequisites, not bundled):

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/check_absolute_six_deletion_boundary.py \
  --fixture "$HIGH_SNP_FIXTURE" --jar "$GATK_4700_JAR" \
  --bin-dir target/debug/examples --output "$NEW_EVIDENCE_DIRECTORY"
cargo test --offline --locked --lib absolute_window
cargo clippy --offline --locked --all-targets -- -D warnings
```

`commands.json`, Broad/Rust logs, generated BAM/CSI, Broad gVCF and result hashes
are retained in the new evidence directory. Existing evidence is not overwritten.
The script requires the measured rejection and absence of Rust output.
HTSlib confirms BAM interval access; no Rust deletion gVCF/CSI was produced.
Combine and Genotype are outside this acceptance. Local-only; no push/upload.
