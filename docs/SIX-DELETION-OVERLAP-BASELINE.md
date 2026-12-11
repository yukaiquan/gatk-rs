# Artificial six-ploid cross-sample deletion/SNP overlap

Parent: e877654f34e5570a434895bd36f1347df7eeb90e. This stage adds reproducible
oracle/Caller/boundary regression scripts, not algorithm or public admission changes.

The previous artificial reference and SIXDEL BAM are hash-locked and unchanged.
A separate SPAN_SNP BAM is generated directly from the reference: thirty 110M
reads at fifteen staggered starts, MQ60/BQ40, fifteen carrying a G→C substitution
at the deleted reference base and fifteen matching reference. It is independently
CSI-indexed. No gVCF is edited and no Broad intermediate is used for Rust inference.
This is a cross-sample overlap, not two compound events supported by shared reads
within one sample.

## Actual results

Broad 4.7.0.0 ran Caller on both original BAMs, Combine in both input orders, and
independent Genotype on both Broad merges. Both existing isolated Rust Callers
also ran from original BAM/CSI with an empty PATH. Each Rust Caller has 29 data
rows byte-identical to its Broad counterpart, including all reference blocks.

The deletion is TG→T at 536872081; the other sample's actual SNP is G→C at
536872082. In both orders Broad produces 30 merged rows and two final rows.
At the overlap the merge alleles are G / C,*,<NON_REF>, with 84 PL entries per
six-ploid sample. Final alleles are G / C,* with 28 PL entries; NON_REF is removed,
but the star remains alongside the SNP. Final GTs are 0/0/0/2/2/2 for SIXDEL and
0/0/0/1/1/1 for SPAN_SNP. AC=3,3, AN=12, QUAL=571.99. These are observed oracle
values, never inputs to Rust computation. All exact raw fields and hashes are
retained in local evidence and the tracked result summary.

## First actual Rust boundary

The existing deletion merge example has only `deletion` and `reference` roles.
Supplying the genuine SNP BAM/product in its reference slot fails in actual BAM
replay with `reference-only input has mismatch`, in both orders, without output.
The scripts do not relabel the gVCF or suppress that guard. Thus no Rust merged or
final overlap result is claimed. The numeric merge and final AF path have not yet
been exercised for this new pair; a rejection before them is not evidence of a
numeric discrepancy.

The next minimal implementation needs an explicit genuine SNP product role,
exact replay against the existing six-ploid SNP Caller and a checked two-event
merge contract. The current merger also requires one deletion plus reference and
one concrete event. Merely removing the first mismatch check would not implement
or validate the needed four-allele star/NON_REF projection. No such relaxation is
included here.

## Reproduce locally

Use the existing pinned jar, offline binaries, Python/pysam and preserved locked
artificial reference/deletion fixture. Each output directory must be new.

```sh
"$PYTHON" scripts/high_coordinate_mixed/build_six_deletion_overlap.py \
 --fixture "$HIGH_FIXTURE" --deletion "$DELETION_FIXTURE" \
 --jar "$GATK_4700_JAR" --bin-dir target/debug/examples --output "$NEW_BASELINE"
"$PYTHON" scripts/high_coordinate_mixed/check_six_deletion_overlap_boundary.py \
 --fixture "$HIGH_FIXTURE" --deletion "$DELETION_FIXTURE" \
 --baseline "$NEW_BASELINE" \
 --binary target/debug/examples/check_absolute_six_deletion_merge_dev \
 --output "$NEW_BOUNDARY_RESULTS"
```

The generator stops if Broad does not actually emit the intended deletion and
SNP overlap. Rust failure is recorded rather than converted into a passing record.
Raw FASTA/BAM/VCF artifacts stay local and are not included in the patch. Existing
public CLI, source checks, probabilities and thresholds are unchanged.
