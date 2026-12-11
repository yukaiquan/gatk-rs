# Two intended high-coordinate SNPs: blocked, not admitted

Starting from the verified six/six single-SNP pair, this experiment generated new
nonpathogenic artificial BAMs on the existing actual 536872912-base reference.
One sample has 15 alternate + 15 reference observations at each of two positions
536871612 and 536872081; the second sample is exact reference at both. Each sample
has 60 single 110M reads, BQ40/MQ60, in one continuous request
artificialHigh:536871312-536872312. No read covers both positions. Inputs and
fresh Broad 4.7.0.0 outputs are hash-recorded outside Git.

**This is not a successful two-called-SNP baseline.** Broad's full-window variant
sample has 40 rows but only one variant (536872081). Independent per-locus Broad
calls emit zero and one variant respectively; the emitted variant matches the
full-window record. The original assumption that two BAM substitutions would
produce two called SNPs was false. No alternate fixture was substituted to hide
this result, and no threshold or coordinate was changed.

Rust fails in assembly before SNP annotation/reference-block emission. Its
reference-first threading rejects within-sequence repeated k-mers. The observed
failure is core 536871575-536871649, padded reference 536871475-536871749, k=15,
reference offsets 0 and 4. An independent reference lookup confirms those words
are identical. This identifies the Rust rejection; it does not prove Broad's
internal reason for not emitting that locus. The exact-reference sample alone
matches all 36 Broad rows and passes 11 external HTSlib CSI boundary queries.

The speculative two-site adapter was withdrawn. The only runtime change retained
adds context to this existing error on the audited absolute-window path: active
core, padded interval, whether the repeat is in reference or an attached read,
k and offsets. It reports no read names or sequence bytes, does not change the
rejection order, and does not change normal/low-coordinate messages. A pure unit
test checks reference-first/read offset ordering and continued rejection.

## Reproduce (expected failure)

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/make_high_two_snp_oracle.py \
  --baseline "$LOCKED_HIGH_SNP_FIXTURE" --jar "$GATK_4700_JAR" --output "$NEW_ORACLE"
python scripts/high_coordinate_mixed/check_high_two_snp_caller.py \
  --baseline "$LOCKED_HIGH_SNP_FIXTURE" --oracle "$NEW_ORACLE" \
  --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

The second script intentionally exits nonzero while the variant sample fails. It
writes its exact failure report; do not interpret the reference sample's success
as two-site Caller success. Broad outputs are comparison targets only. The Rust
SNP target does not exist on failure; existing targets remain protected. Rust runs
with empty PATH. CSI compression/indexing/querying is external pysam/HTSlib 1.21.

A direct reproduction uses `check_absolute_hexaploid_dev REF TWO.bam REGION NEW`.
The next algorithmic requirement is independently validated support for repeated
reference k-mers in the bounded assembly graph, or an upstream-equivalent assembly
strategy with explicit evidence. Raising budgets, changing k to fit this fixture,
or concatenating single-site calls is not established by this work. Public CLI,
single-site 6/6, 6/2, 2/2 and downstream admission remain unchanged.
