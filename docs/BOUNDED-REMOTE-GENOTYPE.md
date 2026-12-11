# Bounded coverage-driven remote-reference joint genotyping

Base: `1e874126e6d8fdc3d31565d8f8daae857e79598f`.
This increment extends only the explicit experimental **plain diploid two-separated-SNP**
Genotype profile. Caller and Combine algorithms, ordinary defaults, compression,
reference/file budgets, and all other scientific profiles remain unchanged.

## Contract and implementation

The independently validated merged source uses 3–12 sample columns and the matching
existing `--rust-three-sample true` or `--rust-cohort-size N` flag, together with
`--rust-experimental true --rust-input-mode rust-pair`. Counts above five and the
four-sample rust-pair route must use the checked remote-reference merged schema.
There is no six/twelve-specific runtime branch. End-to-end evidence here is for
three/five/six/eight/twelve, not an assertion that every conceivable layout in the
bound has been compared.

Exactly two distant biallelic SNPs, different single contributors, and covered
reference evidence from the other SNP producer remain required. Each other sample
is a validated reference track. Canonical DP0/flat PL is allowed at a site; at least
one uncovered reference sample is required somewhere, and the same reference
track may not be uncovered at both SNPs. Reference sequence, contiguous blocks,
sorted unique sample columns, complete source schema, REF, END, diploid AD/PL,
DP/GQ/MIN_DP and per-site contributions are checked before computation. A source
label is a validated format declaration, not cryptographic proof of provenance.
Unknown sources, phase, additional events and other shapes remain rejected.

The fixed per-count coverage matrix is removed only for this profile. The actual
sample list drives AF after NON_REF removal. A zero-information PL is retained in
the posterior and prior calculation; it is not treated as absent evidence. No-call
samples are excluded from AN and projected annotation evidence. The unchanged AF
implementation uses a separately bounded diploid biallelic wrapper (3–12 samples,
three likelihoods each, existing priors/convergence budget); old AF APIs retain
all their previous bounds. Existing exact QD and ExcessHet implementations receive
the actual called-sample vectors, rather than dispatching on the total count.
High-QD random truncation remains rejected. No probabilities or thresholds changed.

## First real difference and fix

Six samples passed immediately after integration. The first twelve-sample run
matched Caller, Combine and all final fields except the second SNP's MLEAF:
Rust emitted `0.062`, Broad `0.063` from the same `1/16` frequency. The old Rust
fixed-precision formatter used a different decimal tie rule. Only the remote
profile now reuses the project's existing VCF double formatter (also used for AF).
There is no special case for 1/16 or a fixture coordinate. Independent unit checks
cover another tie, non-ties, endpoints, retained flat versus missing likelihoods,
sample-order invariance, malformed likelihoods/ploidy, budget overflow and old API
limits. The failed run is retained, not overwritten:
[exact first difference](bounded-genotype-first-difference.json).

## Fresh installed CLI evidence

Each implementation independently re-runs HaplotypeCaller from the same locked
artificial BAM/FASTA, Combine from its own Caller products, and Genotype from its
own persisted merge. Broad GATK **4.7.0.0** is only the independent comparison;
Rust receives no Broad intermediate or expected output. Each cohort uses two
input permutations. Installed Rust commands run with empty PATH; HTSlib only
reads plain outputs to check sample headers and records. This is not CSI coverage.

All Caller data rows match, both merges contain **33 exactly matching data rows**,
and both finals contain **2 exactly matching data rows** in each permutation.
This comparison includes every column, INFO spelling/order, and all sample fields;
run metadata/provenance headers are not claimed byte-identical.

| Cohort | Site | No-calls | AC | AN | AF / MLEAF | QUAL |
|---|---:|---:|---:|---:|---|---|
| Six | 675 | 1 | 1 | 10 | 0.100 | 455.75 |
| Six | 1475 | 2 | 1 | 8 | 0.125 | 456.80 |
| Twelve | 675 | 3 | 1 | 18 | 0.056 | 454.76 |
| Twelve | 1475 | 4 | 1 | 16 | 0.063 | 455.50 |

These are observed output values, not constants used by runtime or test generation.
Covered reference is `0/0:24,0:24:72:0,72,1074`; no coverage remains `./.`.
Each new cohort passes 18 rejection/preservation checks: missing/wrong source,
duplicate sample, late END, REF mismatch, truncated/nonflat PL, phase, contributor
or coverage contradictions, mismatched count, count 13, compressed/bundle output,
missing explicit mode, missing experimental flag and existing target. Rejections
publish no file; an existing output's hash is preserved.

Three/five/eight full cold chains also pass in two orders, with 13/15/15 negatives.
Project tests: **426 passed, 8 existing ignored**; strict all-target Clippy passes.
No suppression was added. Run durations and hashes are in the manifest; concurrently
run timings are diagnostic wall times, not a performance benchmark.

- [Six-sample complete rows, commands and hashes](bounded-genotype-six-final-results.json)
- [Twelve-sample complete rows, commands and hashes](bounded-genotype-twelve-final-results.json)
- [Run/check manifest](bounded-genotype-manifest.json)

## Reproduce locally

From this source checkout with the preserved locked synthetic prerequisites:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  ../tools/cargo/bin/cargo install --locked --offline --path . \
  --root ../install-bounded-genotype-replay
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-bounded-genotype-replay/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/bounded-genotype-six-replay
```

Repeat with `--sample-count 12` and a different new output directory. Use no count
flag / `--five-sample` / `--eight-sample` for old regressions. Each report records
exact underlying CLI commands. Missing/hash-mismatched prerequisites fail; synthetic
BAMs and reference data are deliberately not bundled in the source patch.

Remaining limits: no multiple contributors at one SNP, arbitrary multisite events,
indels, mixed ploidy, phase, compressed inputs/outputs, CSI, expanded reference
budget or production claim. No real or pathogen data; no push, upload or deployment.
