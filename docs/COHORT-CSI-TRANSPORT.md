# Associated CSI transport for the checked remote multi-contributor cohort

The subsequent [native Caller chain](COHORT-NATIVE-CALLER-CHAIN.md) removes the
fixture compression step for the same checked roles using `--native-callers`.
The preparation description below records this original transport milestone.

This change wires existing transport into the already validated explicit
six/twelve-sample diploid, two-distant-biallelic-SNP, same-ALT contributor profile.
It changes neither Caller nor merger/genotyper arithmetic, variant admission,
sample-count limits, reference budgets, or the default opt-in requirement.

The initial installed command rejected valid CSI inputs before decoding:
`associated Combine input requires explicit rust-pair CSI, two BGZF inputs and plain or bundle output`.
The earlier reader closure applied association checking only to inputs one and
two. All remaining inputs now use the same closure. Every input is fully decoded
and layout-checked, including the final sample; no interval-only shortcut or
header-only success is used. Existing compressed/decompressed and index budgets
remain unchanged.

The transport requires all of:

- `--rust-experimental true --rust-input-mode rust-pair`
- `--rust-cohort-size 6` or `12`, matching actual validated sample columns
- BGZF `.g.vcf.gz` inputs with CSI only, selected by `--rust-index-format CSI`
- `--rust-check-csi-association true`

Combine still validates every producer and actual per-site evidence through its
existing native cohort parser. Before publishing this transport's result, it
requires the validated `gatk-rust-native-combine-remote-multicontributor-dev-v1`
output contract. Genotype independently validates that source, reference, every
sample, PL width, coverage/no-call semantics and all existing event constraints.
Unknown, contradictory, non-multicontributor or other cohort profiles are not
admitted by this transport. No-coverage samples retain their existing flat
likelihood and no-call/AN semantics; they are not converted into covered reference.

Output is ordinary plain text with the existing
`--create-output-variant-index false`, or a new directory selected by
`--rust-output-bundle CSI` (omit the create-index flag):

- Combine: `merged.g.vcf.gz` and `merged.g.vcf.gz.csi`
- Genotype: `final.vcf.gz` and `final.vcf.gz.csi`

Plain-input remote cohorts still cannot request a bundle. Direct `.gz` output
without this directory publication contract is not enabled for remote cohorts.
Input and output index flags remain separate. A new same-filesystem directory is
the atomic visibility unit; this is not a new power-loss durability guarantee.
Existing targets/sidecars fail, staged failures are cleaned, and concurrent
publication has one winner. The shared native BGZF writer and CSI builder are
unchanged and execute with empty PATH.

## Independent validation and reproduction

Only retained, artificial nonpathogen BAM/FASTA fixtures are used. Run the existing
full cold differential into a new directory (do not add `--fast-callers` for final
acceptance), then run the transport comparison:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
 --sample-count 6 --weak-high-quality --multi-contributor-joint --both-sites-multiple \
 --case ../evidence/multisample-separated-v2 \
 --geometry ../evidence/separated-admission-replay-v2 \
 --binary ../install-cohort-csi/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/cohort-csi-cold-6-new
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_cohort_csi_transport.py \
 --plain-results ../evidence/cohort-csi-cold-6-new/results.json \
 --binary ../install-cohort-csi/bin/gatkrs \
 --output ../evidence/cohort-csi-cold-6-new-transport
```

Repeat with twelve samples. The binary SHA must match the completed plain run.
Each engine starts at its own raw BAM Caller outputs; no Broad intermediate is
used to compute Rust results. Caller remote-reference native bundle output is
NOT added here: the test harness losslessly BGZF-encodes each engine's own plain
Caller gVCF with pysam. Rust IndexFeatureFile then builds CSI for Rust inputs;
Broad IndexFeatureFile builds TBI for Broad inputs. These explicit fixture
preparation steps are not represented as native Caller compression.

Both engines actually execute compressed Combine and Genotype in two orders.
Scientific data rows and exact sample headers are compared against each other
and each engine's fresh plain results. Decompressed Rust whole files equal Rust
plain outputs; Broad runtime metadata, compression bytes and index bytes need
not match. Java uses TBI; Rust uses CSI. Independent HTSlib queries compare actual
overlap against each record's REF/END span at starts, ends, adjacent positions and
reference-block interiors. This is independent index readback, not native Rust
random-interval cohort merging.

The driver preserves input/CSI hashes and tests missing, corrupt, wrong-contig
indexes; CRC and EOF damage; late END; validly indexed wrong source and truncated
PL; missing explicit flags; sidecar/parent failures; existing output and concurrent
single-winner publication. Existing plain scientific negatives remain in the
preceding cold driver. Publisher unit tests inject partial index and invalid index
failures. A first race-test version wrongly required rejection code 1; the real
existing-target CLI can reject with code 2. The corrected test requires exactly
one zero exit and an unchanged complete published pair, without changing runtime.

See [measured acceptance](cohort-csi-transport-results.json) for actual counts and
local evidence directories. Fixtures, binaries and Broad jar are prerequisites,
not included in this patch. Missing inputs fail rather than skip.

## Boundaries

CSI association proves checked layout compatibility, not content identity:
external same-layout substitutions can still pass. No file identity guarantee,
TBI acceptance for this new profile, indexed interval merge, new sample counts,
other ploidies/events, production readiness, or general GATK parity is claimed.
Old default/ordinary text and separated two-sample native paths retain their
existing contracts. Only the private experimental branch is synchronized; this
change does not update main or deploy anything.
