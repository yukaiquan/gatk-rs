# Coverage-driven bounded remote-reference Combine

Historical Combine-only acceptance at `1e874126`; independent Genotype is now covered by
[the bounded Genotype follow-up](BOUNDED-REMOTE-GENOTYPE.md). Statements below about
Genotype rejection describe that earlier frozen stage.

Base: `fd41de7b045af1fe04dfdcfc2529d106d957820f`.
Only Combine is generalized here. Genotype, merged-input validation for Genotype,
AF and annotations remain byte-for-byte unchanged from the base.

## Bounded contract

The remote-reference experimental plain profile accepts 3–12 checked diploid
sources: use the existing three-sample flag for three, or `--rust-cohort-size N`
for 4–12, together with `--rust-experimental true --rust-input-mode rust-pair`.
The actual number of `-V` inputs must match the parameter; argument collection is
bounded at 12. Counts above five require the remote-reference profile, and the
formerly unsupported four-sample rust-pair route also requires that profile.
Legacy nonremote four/five modes retain their own original contracts.

Exactly two remote-reference single-SNP producers remain required, one at each of
two separated sites (minimum distance 250). Other tracks must be reference-only.
Per site, the algorithm finds each track's actual covering record, requires exactly
one SNP contributor, checks the other SNP producer's positive reference evidence,
and validates all covered or zero-information reference records. At least one
covered reference observation is required at each SNP. At least one canonical
uncovered reference track is required overall, and the existing restriction against
one reference track being uncovered at both SNPs remains. Coverage is no longer
predicted from the total sample count; the two sites may have different numbers of
covered and uncovered samples. There is no 6- or 12-specific runtime branch.

Source schema, distinct sample identity, same reference, contiguous blocks, REF,
FORMAT/AD/PL cardinality, positive-depth nonflat evidence, canonical zero-depth
values, one contributor per SNP, no phase or extra events, and per-input resource
budgets remain checked. Source labels denote checked formats, not cryptographic
origin proof. Neither names nor fixture positions select runtime behavior.

The existing boundary-union merge, allele projection and annotation construction
are reused. No new annotation, AF or final-calling behavior is introduced.

## Independent installed-command acceptance

Six samples are completed first, using the previously frozen Broad oracle and a
fresh independent Broad 4.7.0.0 Caller/Combine run. Both input orders have exactly
33 Rust merged rows identical to Broad, including all fields and INFO key order.
Rust uses its own Caller products; no Broad intermediate is a Rust input.

The identical implementation then handles twelve artificial samples, again freshly
running Caller and Combine for both implementations in two orders. Both orders
also have 33 exactly matching merged rows. HTSlib verifies sample headers and file
readability. Runtime-only header metadata is excluded from row comparison.

The six-sample case has one uncovered reference sample at the left site and two at
the right; the twelve-sample case has three and four respectively. Both use a mix
of full, left-only and right-only covered reference tracks, plus the two existing
variant contributors. Test mode selects reference-only Caller behavior by comparing
actual artificial BAM reads to FASTA, not by labels or expected oracle values.
Raw fixtures are local and are not included in this patch.

Each case has fourteen rejection checks: duplicate sample, absent/unknown source,
late invalid END, REF mismatch, truncated PL, nonflat zero-depth evidence, malformed
replacement coverage, count mismatch, missing mode, compressed output, CSI bundle,
existing output and independently invoked Genotype for the new cohort size.
Errors create no output and existing output hashes remain unchanged. Genotype
refuses six and twelve; it is not fed a manually substituted oracle.

A previous negative treated duplicated but otherwise valid reference coverage as
invalid because it violated the fixed coverage matrix. That matrix restriction is
intentionally removed. Its replacement tests malformed zero-depth PL; it does not
assert that valid identical coverage is corrupt. All earlier evidence is retained.
The Genotype coverage-matrix guards remain unchanged, including old rejection tests.

Evidence:

* [Six-sample rows/commands/hashes](bounded-combine-six-results.json)
* [Twelve-sample rows/commands/hashes](bounded-combine-twelve-results.json)
* [Run manifest](bounded-combine-manifest.json)

Fresh three/five/eight full-chain regressions pass with their previous data rows and
13/15/15 negative tests. After the final uniform four-to-twelve mode-check adjustment,
the final installed binary replays 14 downstream outputs (six-sample Combine plus
three/five/eight Combine and Genotype, each in two orders), all matching those fresh
Broad-validated outputs. Project tests pass 422 with eight existing ignored tests;
strict all-target Clippy passes.

## Reproduce

From the original source directory with the retained locked artificial prerequisites:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  ../tools/cargo/bin/cargo install --locked --offline --path . \
  --root ../install-bounded-combine-replay
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --combine-only \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-bounded-combine-replay/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/bounded-combine-six-replay
```

Repeat with `--sample-count 12` and a different new output directory. Original
BAM/reference/jar hashes are checked before execution; added synthetic BAM hashes
are recorded. Missing inputs fail. The driver accepts a diagnostic count through
16, but runtime Combine stops at 12; this is not 16-sample support.

## Remaining boundary

Only this two-separated-SNP, one-contributor-per-site plain merge contract is
broadened. No multi-contributor, multi-allelic, indel, phase, mixed-ploidy, compressed,
large-reference or production extension is claimed. New coverage patterns can be
valid Combine output while still being rejected by independent Genotype, including
at an old sample count. Old three/five/eight end-to-end support applies only to its
previously verified coverage contracts. Six/twelve final calling is a separate task.
All work is local, using artificial nonpathogen inputs; no push, upload or deployment.
