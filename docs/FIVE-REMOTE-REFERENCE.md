# Five samples, two separated SNPs (experimental plain input/output)

This local increment extends the existing explicit three-sample remote-reference
profile to a separately validated five-sample shape. It does not add a switch,
change default admission, or change likelihood, AF, annotation or Caller formulas.

## Contract

Use `--rust-experimental true --rust-cohort-size 5 --rust-input-mode rust-pair`
for both CombineGVCFs and independent GenotypeGVCFs. All inputs are plain.
Exactly two checked remote-reference producers each contribute one heterozygous,
biallelic SNP; the positions are separated by at least 250 bases, and both
contributors have covered reference evidence at the other site. Three additional
reference-only tracks are required. At each SNP exactly one of these reference
tracks is canonically uncovered; different reference tracks are uncovered at the
two sites. The remaining reference track covers both. Source schema, full reference,
contiguous blocks, REF, genotype/vector cardinalities, depth/raw-MQ consistency,
phase absence, sample uniqueness and existing resource budgets remain checked.
Names, input order and fixture coordinates do not select runtime behavior.

Combine validates these roles from complete input tracks. Genotype independently
reopens and validates the persisted merge, derives its contributor and uncovered
sample sets from both sites, then uses the existing three/five-sample AF and
zero-information likelihood handling per site. No sample is called reference
merely because it has no coverage. Producer labels identify schemas; they are not
cryptographic proof of origin.

## Observed differential

Base: `9e32b375b6eb3ef8f437d329621635cc44adc949`.
The unmodified installed binary produced all five Caller files matching Broad,
but rejected Combine in both orders with `three-sample Rust input requires
overlapping SNP and reference producers`; it published no merged output.
The initial report is retained in `$ROOT/evidence/five-separated-before`.

The final installation cold-ran Broad GATK 4.7.0.0 and Rust independently from
synthetic BAM/FASTA, in orders A-B-C-D-E and E-C-B-D-A. No intermediate crossed
between implementations. Rust ran with an empty PATH. Rows were compared literally,
including INFO order, rather than merely checking successful exit; run metadata in
headers was excluded, and HTSlib checked sample headers/readability.

| Sample | Left SNP | Right SNP | Caller rows |
|---|---|---|---:|
| A | heterozygous | covered reference | 31 |
| B | covered reference | heterozygous | 31 |
| C | covered reference | uncovered | 15 |
| D | covered reference | covered reference | 29 |
| E | uncovered | covered reference | 15 |

Both orders match every Caller row, all 33 merged rows and both final rows.
At both final sites: AC=1, AN=8, AF=0.125, MLEAC=1, MLEAF=0.125,
QUAL=456.29, DP=96. The variant sample has
`0/1:12,12:24:99:465,0,465`; covered reference samples have
`0/0:24,0:24:72:0,72,1074`; the uncovered sample has `./.`.
These are observed results, not constants supplied to the implementation.
The complete commands, input/binary hashes, all rows and negative diagnostics are in
[five-remote-reference-results.json](five-remote-reference-results.json).

Fifteen CLI negatives reject without publishing output, including missing/wrong
source, duplicate sample, late invalid END, wrong REF, truncated/nonflat zero PL,
phase field, repeated contributor, uncovered contributor, one reference track
uncovered at both sites, duplicated reference coverage, missing explicit options,
and an existing output. The existing output is verified unchanged.

## Reproduce locally

From the original source directory, with the retained synthetic fixtures and tools:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  ../tools/cargo/bin/cargo install --locked --offline --path . \
  --root ../install-five-separated-replay
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --five-sample --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-five-separated-replay/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/five-separated-replay
```

The output directory must be new. The driver checks original A/B/C BAM, reference
and pinned jar hashes before executing; it deterministically creates D/E from
locked geometry with exact-reference sequence, records their hashes, and independently
runs Broad Caller for them. Missing fixtures fail; no fallback or reused oracle is
used. Generated synthetic BAMs, FASTA and the jar are not included in the patch.
`--record-blocker` records a diagnostic run only and is not an acceptance flag.
Omit `--five-sample` to rerun the original three-sample contract.

## Boundaries and regressions

This proves one five-diploid-sample, two-separated-SNP shape with asymmetric
reference coverage. It does not prove arbitrary five-sample multi-site cohorts,
shared phase, indels, higher ploidy, compressed inputs/outputs or large references.
Previously supported three-sample remote input remains unchanged. No performance
or compression work was included; no real samples, remote writes or deployment.

Fresh regressions cover original three-sample two-SNP and two/three/five-sample
single-SNP chains. `cargo test --locked --offline` passes 421 tests, with 8 existing
ignored tests; strict `cargo clippy --locked --offline --all-targets -- -D warnings`
passes. See the local evidence manifest for measured run times.
