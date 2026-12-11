# Whole-request separated-window kernel evidence

Continues `3beeead9` on the exact same artificial reference and original BAM.
The production/experimental installed Caller route remains unchanged and still
rejects this shape. This increment validates an existing internal capability
and fixes one independently observed development annotation boundary.

## Original assembly boundaries and retained evidence

Broad 4.7.0.0 was rerun with `--assembly-region-out`, `--debug-assembly true`
and DEBUG logging. Both active regions have 30 retained reads:

| Stage | First region | Second region |
|---|---|---|
| Active span, 1-based inclusive | 563–637 | 1363–1437 |
| Initial padded span | 463–737 | 1263–1537 |
| Trimmed assembly span | 580–620 | 1380–1420 |
| SNP | 600 | 1400 |

The Rust single whole-request trace produces the same active/padded spans and
trimmed windows. At each SNP the diagnostic exposes the actual likelihood-matrix
read identities. They exactly equal the original BAM reads overlapping the
corresponding Broad padded span, with 30 names in each set and no intersection.
Broad's log independently reports 30 reads per active region and zero filtered
reads. This is a membership check for this simple geometry, not proof of general
clipping/filter equivalence for arbitrary reads.

The fixed [AssemblyRegion source](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/engine/AssemblyRegion.java)
distinguishes active from padded spans, requires added reads to overlap the
padded span, and clips/re-filters reads when trimming. Initial padding and final
assembly context need not match. The IGV region file uses zero-based starts;
the debug and Rust spans above are one-based inclusive. Inactive regions also
carry padded-overlap reads; they must not be confused with variant evidence.

## Actual first blocker and bounded fix

`call_with_allele_evidence` already returned two distinct local evidence sets in
one invocation. Both computed SNPs matched Broad in REF/ALT, GT, all six NON_REF
PL values, AD and GQ. The existing `call_separated` development adapter failed
later at its Q40-only annotation check. This fixture contains uniform Q39
qualities, already accepted by the underlying bounded evidence engine.

Only the diploid, unpaired, unprepared, scan-based separated development adapter
now accepts per-read uniform Q39 as well as its previous uniform Q40. Numerical
inference, annotations, thresholds, active-region computation, shared profiles,
prepared absolute-window/polyploid paths and public CLI routing are unchanged.
The helper explicitly rejects empty, Q38, Q41 and within-read mixed qualities.
No coordinate, allele, sample name, expected PL or output constant is added.

The existing whole-request `call_separated` implementation computes variants
from one complete calling request and computes reference confidence across the
entire requested interval before one reference-block aggregation. It is not a
concatenation of independently called local gVCFs. The resulting 41 data lines
are byte-identical to fresh Broad, including both complete variant records,
QUAL/INFO, reference confidence, and the single zero-coverage 641–1331 block.
HTSlib reads all 41 rows. This supersedes the earlier speculation that a new
continuous emitter would necessarily need to be written: the internal emitter
already exists, but public admission remains unverified and closed.

## Reproduce

`ROOT` is the existing task directory, `SRC` this checkout. Input hashes are
checked against the previous differential manifest; no fixture is regenerated
or modified by the acceptance driver. Use a fresh output directory.

```sh
cd "$SRC"
export CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup"
"$CARGO_HOME/bin/cargo" build --offline --locked --bin gatkrs \
 --example isolated_snp_annotations_probe --example separated_window_evidence_probe
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_kernel.py \
 --fixture "$ROOT/evidence/separated-windows-v2" \
 --probe target/debug/examples/separated_window_evidence_probe \
 --records-probe target/debug/examples/isolated_snp_annotations_probe \
 --binary target/debug/gatkrs --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --shared-bam "$ROOT/evidence/public-shared-snps-v1/shared.bam" \
 --shared-reference "$ROOT/same-alt-low/ref.fa" \
 --output "$ROOT/evidence/separated-kernel-NEW"
"$CARGO_HOME/bin/cargo" test --offline --locked --lib \
 isolated_snp_annotations::tests::separated_quality_boundary
"$CARGO_HOME/bin/cargo" clippy --offline --locked --all-targets -- -D warnings
```

Actual commands/logs and original assembly tracks are retained under
`evidence/separated-kernel-v1` and `evidence/separated-kernel-acceptance-v1`.
The latter run took about 4.2 seconds. `separated-kernel-results.json` contains
portable results. Only the test comparator reads Broad output; Rust receives
BAM/reference/interval only. The trace probe independently checks two disjoint
sets and buffers its output until all checks pass.

Q38, mixed-quality and shared-read negative developer calls exit 2 without
emitting stdout records. The current built public binary still rejects whole
and local requests at the previously recorded guards, with no output files.
Strict Clippy and the helper boundary unit test pass. No default, public output
contract, downstream producer admission, compression, complex-event or general
multi-region support is claimed. Previous commits and recovery artifacts remain.
