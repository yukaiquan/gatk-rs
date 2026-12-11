# Restricted absolute-coordinate Caller → merge

This increment is an offline development entry, not a public CLI or a general
cohort/long-chromosome claim. Exactly two diploid samples are supported: one
isolated SNP contributor and one exact-reference contributor covered at that SNP.
The existing single-contig quiet interval, at most 2000 requested bases, strict
unpaired single-M geometry, quality, record and assembly budgets remain. No indel,
multi-event or mixed-ploidy admission is added.

The reference contributor is computed from actual BAM bases and qualities using
the existing reference-confidence and block aggregation kernel, including zero
coverage flanks. Every read must fit the request and match the audited reference;
an unrecognized mismatch never becomes a reference call. The actual CSI query
must agree with complete validated BAM records. This still includes a bounded
scan; it is not an unbounded production BAM query implementation.

The independent merge reopens the two real gVCFs and recomputes each Caller output
from its supplied BAM/CSI under the same reference/interval. Exact full-text
replay is required, including the distinct truthful Rust producer labels. It then
validates sample ploidy, reference spans, continuous coverage/END, FORMAT, PL and
AD through the existing shared parser and merge projection. Reference MIN_DP at
the SNP must be positive. The reference session is reused by both replays and the
merge: the entry asserts one full FASTA/FAI/dictionary/M5 audit. BAM, CSI and gVCF
are byte-compared before/after; each small replay file remains limited to 1 MiB.
The large FASTA is not snapshotted or loaded as a whole string.

Replay is input consistency evidence, not an authenticated author signature.
An external CSI with indistinguishable valid query layout cannot be identified
as belonging to another identical-layout file. No claim of cryptographic index
identity or protection against hostile change-and-restore is made.

## Reproduction

```sh
cargo build --offline --locked --examples --bin gatkrs
python scripts/high_coordinate_mixed/build_high_snp_pair.py \
 --baseline "$HIGH_SNP_BASELINE" --jar "$GATK_4700_JAR" --output "$NEW_ORACLE"
python scripts/high_coordinate_mixed/check_high_pair.py \
 --baseline "$HIGH_SNP_BASELINE" --oracle "$NEW_ORACLE" \
 --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

The oracle builder verifies the previous artificial reference/BAM manifest and
pinned jar hash. It generates a new artificial reference-only BAM by fetching the
same actual absolute alignment spans; qualities and geometry are retained. Broad
4.7.0.0 independently runs Caller on both original BAM inputs and Combine in both
orders. Broad gVCFs are read only by the comparison script, never Rust calling or
merging. The `--reuse` checker option requires already generated Rust files and
performs the same full-record/negative checks; it does not claim another cold run.

Individual compiled entries:

```sh
check_absolute_snp_dev REF A.bam CONTIG:START-END NEW_A.g.vcf
check_absolute_reference_dev REF R.bam CONTIG:START-END NEW_R.g.vcf
check_absolute_pair_merge_dev REF CONTIG START END \
 snp A.bam NEW_A.g.vcf reference R.bam NEW_R.g.vcf NEW_MERGED.g.vcf
```

At POS 536872081, the new actual Broad and Rust outputs have 22 SNP Caller rows,
20 reference Caller rows, and 22 merged rows in each order. All complete data rows
match byte-for-byte; producer headers intentionally differ. The verifier reads
all products with HTSlib 1.21 and independently uses HTSlib BGZF/CSI to query the
left boundary, SNP and adjacent positions, right boundary and outside positions.
Those index/query checks are external HTSlib interoperability, not Rust-native
VCF indexing or query evidence.

The checker tests late END mutation, wrong BAM, truncated CSI, and unchanged
existing outputs. Only successful complete computations use the existing new-file
publisher. The old low-coordinate mixed-ploidy SNP and deletion Caller/merge/final
regressions and strict all-target Clippy remain applicable. The default APIs and
public CLI are unchanged; final high-coordinate Genotype is not tested here.
