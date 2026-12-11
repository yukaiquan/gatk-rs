# Unique-context absolute two-SNP Caller development proof

This stage changes only the separate Rust development example, not the default
HaplotypeCaller CLI or downstream Combine/Genotype admission.

The new deterministic artificial fixture uses seed 87405, a real streamed
2^29-base prefix and a 2,000-base random local suffix. All suffix 15-mers are
unique. It contains no real sample or species data. Two read groups are separated
by 469 bases; no read covers both events. Each group has 30 staggered 110M reads,
MQ60/BQ40 and 15 ALT observations in the variant sample. The reference sample
has the same geometry with no ALT. The request is one continuous 1,001-base
absolute window, not two concatenated calls.

## Reproduction

From repository root, with offline dependencies and a pinned Broad 4.7.0.0 JAR:

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/make_unique_high_two_snp_oracle.py \
  --jar "$GATK_JAR" --output "$NEW_ORACLE_DIR"
python scripts/high_coordinate_mixed/check_unique_high_two_snp_caller.py \
  --baseline "$NEW_ORACLE_DIR" --oracle "$NEW_ORACLE_DIR" \
  --bin-dir target/debug/examples --output "$NEW_CHECK_DIR"
```

Python needs pysam; fixture construction needs Java. The Rust executable runs
with empty PATH and does not invoke Java. The generator verifies the pinned JAR
SHA-256 and emits commands, input hashes, and an actual two-SNP gate. The gate
must succeed before Rust evaluation. New directories are required; allow at
least 2 GB free space. The large FASTA is actually stored, not a sparse surrogate.

Rust executable invocation:

```sh
PATH='' target/debug/examples/check_absolute_hexaploid_two_dev \
  "$NEW_ORACLE_DIR/ref.fa" "$NEW_ORACLE_DIR/TWO.bam" \
  artificialHigh:536871312-536872312 "$NEW_GVCF"
```

The adapter calls the existing assembly engine once with one audited reference
session. It collects real event evidence, reuses separated-SNP annotations and
six-ploid reference-confidence blocks over the entire request, and preserves
absolute POS/END. No frozen output enters Rust computation. Existing single-SNP
entry points keep their count/type guard and error. Shared-read events, repeated
assembly k-mers, non-SNP events, unbalanced dosage and unsupported geometry remain
outside this entry's verified contract. The producer has its own development
source marker and is not silently accepted by downstream replay paths.

## Evidence and limits

Broad full-window Caller emits two SNPs at 536871612 and 536872081. Rust's variant
sample has 41 byte-identical data rows, including both 28-entry NON_REF PL arrays;
each variant also matches the independent single-site Broad run. Header producer
metadata intentionally differs. The reference sample and HTSlib CSI checks are
recorded in the accompanying JSON results. HTSlib generates these CSI sidecars;
this is not Rust-native CSI publication or full index/content identity proof.

The first acceptance script run found a comparison bug: HTSlib normalizes float
text (0.000 to 0). Raw-row equality had already passed; the corrected check compares
raw variant lines before HTSlib query verification. Earlier failed artifacts are
retained. The old repeated-context fixture remains a rejected negative, not an
oracle for two called SNPs. Out-of-window reads fail before publication.

Regression scope: existing low-coordinate mixed-ploid SNP and diploid deletion
three-step checks, unchanged high-coordinate single six-ploid SNP bytes, relevant
assembly/reference-window/reference-confidence unit tests, strict all-target
Clippy and formatting. No default CLI, downstream two-site chain, nearby/shared
read events, indels in this window or real-cohort support is claimed.
