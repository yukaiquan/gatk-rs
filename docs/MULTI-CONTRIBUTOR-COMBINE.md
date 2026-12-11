# Same-ALT multi-contributor experimental Combine

Base `746bcedd1aae6a00ccb9d791e58f48eca980046a`. Only the explicitly enabled
plain remote-reference Combine profile changes. Caller, Genotype, AF/statistical
formulas, default entry, resources and compression are unchanged. All inputs are
artificial, nonpathogen; no real data, push, upload or deployment.

## Contract and implementation

Existing `--rust-experimental true --rust-input-mode rust-pair --rust-cohort-size`
arguments remain mandatory. Multiple contributors are admitted only for six or
twelve actual inputs. Each checked SNP producer must contain exactly one SNP;
there must be exactly two distinct sites separated by at least250 bases. At each
site all contributors must carry the same ALT, with covered reference evidence
also present. Reference-only tracks and canonical uncovered evidence remain
required; a reference-only track uncovered at both sites remains unsupported.
Different ALTs, multi-allelic records, phase, indels, extra events, wrong reference,
noncanonical zero-depth PL, duplicate samples and other old guard failures remain
rejected. No sample name, fixture position or expected numerical result selects a
runtime branch. Existing single-contributor 3–12 contracts remain unchanged.

The three count guards (CLI events, validated source producers, per-site evidence)
now agree on this bound. The existing boundary-union merger retains each sample's
AD/PL/SB, projects actual reference blocks, sums depth and RAW_MQandDP, and uses
its existing median annotation reduction. No new scientific arithmetic was needed.
Source labels describe validated formats, not cryptographic producer identity.

Multi-contributor results use the separate source
`gatk-rust-native-combine-remote-multicontributor-dev-v1`; independent Genotype is
intentionally not enabled for them. This is a merge milestone, not full calling.

## Actual independent CLI evidence

Fresh Broad4.7.0.0 and installed Rust each ran Caller then Combine from the same
locked raw artificial BAM/FASTA, in two different sample permutations, for6 and12.
No Broad intermediate was supplied to Rust Combine. At the first SNP, the original
strong contributor and two Q40 weak contributors (12REF/2ALT and16REF/2ALT) share
one ALT; the second SNP retains its separate contributor. Covered reference and
true no-read tracks remain distinct. Weak Caller GQ47/35 and six-entry PL are
preserved, not recomputed by Combine.

All12/24 Caller comparisons match complete data rows. Each of the four Combine
runs matches all33 Broad data rows byte-for-byte, including INFO ordering,
reference blocks, END, every sample GT/AD/DP/GQ/PL/SB and missing fields.
HTSlib/pysam reads both plain outputs and verifies sample order. No compressed or
indexed output is newly tested. Cold driver elapsed times were27.65s and52.75s;
these are shared-environment verification durations, not performance benchmarks.

Each cohort passes18 negative/no-clobber checks, including different ALT,
multi-allelic record, unsupported cohort size, source loss/change, duplicate
sample, reference mismatch, truncated PL, malformed zero-depth evidence, late END,
compression/bundle refusal, existing output unchanged and Genotype rejection.
The first pre-fix failure (source layer still requiring at most two producers)
is retained under `evidence/multi-contributor-combine-{6,12}`; no output was created.

After the help-only final rebuild, the installed binary replays32 positive outputs
with full-file byte equality: old3/5/8 and6/12 single-contributor chains, the weak
single-contributor chains, and the new merges. It also replays34 negative commands
and four separate Broad-input Genotype probes. Project tests:437 passed,9 ignored,
zero failures; strict all-target Clippy and diff whitespace checks pass.

## First downstream blocker

The unchanged installed Genotype rejects both new Rust merged output and each
actual unmodified Broad merged file under the existing rust-pair experiment:

```
ERROR: extended cohort requires the checked remote-reference merged source
```

There is no final VCF. No provenance is relabelled to bypass this check. Therefore
this run provides no new file-level Genotype, QUAL, MLEAF or InbreedingCoeff
compatibility claim. Earlier isolated numeric evidence is separate and does not
replace admission and complete annotation validation.

## Reproduce

With retained local prerequisites (not distributed in the patch), from source:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
 ../tools/cargo/bin/cargo build --locked --offline --release --bin gatkrs
# Install by copying target/release/gatkrs into a new local bin directory.
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
 --sample-count 6 --weak-high-quality --combine-only \
 --case ../evidence/multisample-separated-v2 \
 --geometry ../evidence/separated-admission-replay-v2 \
 --binary ../install-multi-contributor-combine/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/multi-contributor-six-replay
```

Repeat with12 and a new directory. Input reference/BAM/jar hashes are checked;
new synthetic BAM hashes, actual commands and all compared rows are recorded.
Rust commands use empty PATH. Missing fixtures fail, no silent pass. `--combine-only`
skips both implementations' final calling; negative Genotype probes only assert
rejection/no output. To repeat the retained old/new acceptance replay:

```sh
python3 scripts/high_coordinate_mixed/replay_multi_combine.py --root .. \
 --binary ../install-multi-contributor-combine/bin/gatkrs \
 --output ../evidence/multi-combine-another-replay
```

Reports: [six](multi-contributor-combine-six.json),
[twelve](multi-contributor-combine-twelve.json),
[final-binary replay](multi-contributor-combine-replay.json),
[hash manifest](multi-contributor-combine-manifest.json).
Raw BAMs, large tools and previous recovery materials stay local and unchanged.
