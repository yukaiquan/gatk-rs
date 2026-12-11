# First conditional final-field calculation on real mixed-ploidy merged files

Parent: `a91ceec69b4c89d61c1a6fbc432b627f360858bf`.
This is offline internal evidence, not a complete joint genotyper or a CLI change.

The existing `poly_af::calculate` accepts only equal ploidy 4 or 6, biallelic
arrays and strictly positive bounded PLs with explicit priors. Those assumptions
do not cover our actual mixed 2/4/6 merged likelihoods, zeros, NON_REF or deletion
star. Its restrictions were not removed and its priors were not guessed.

Instead `retained_mixed_calls::calculate` computes a minimal set of final fields
from the independently validated combined records. The caller must explicitly
supply the retained original allele indices. The development entry point chooses
all existing ALT except NON_REF, including supported deletion star. This is a
CONDITION on the calculation, not a proven AF/automatic retention decision.

The existing Number=G kernel projects each sample at its own ploidy. PLs are
normalized; a unique best likelihood selects the genotype and the next best gap
provides GQ, capped at 99. Covered ties and GQ<2 boundaries remain rejected.
Explicitly validated uncovered samples retain their ploidy as no-call and have
no final GQ/PL. AC and AN are counted from these computed calls, not MLE counts.
The combined parser now retains the actual REF/ALT labels for this step.
No Broad final file is passed to the Rust calculation executable.

## Actual comparison

The four existing all-ACGT small-reference Broad files cover two role sets,
ABC/CBA input orders, a deletion and an SNP with star, and covered/uncovered
samples. All 24 per-sample GT/GQ/PL comparisons plus AC/AN for eight repeated
site records match the actual Broad 4.7.0.0 final rows exactly. Tolerance is zero
for integer fields, allele indices and missingness. There are two variant loci
per role set, not eight independent biological scenarios. A later valid-width
covered PL tie rejects with no partial success report after a prior good file.

Not computed or validated: QUAL, MLEAC, MLEAF, AF posterior, automatic ALT
selection, AD, other INFO fields, phasing, the complete final VCF or CLI chain.
In particular matching AC does not validate MLEAC. These likelihood-based calls
must not be described as posterior-based genotype inference.

## Reproduce

`$WORK` is the already generated `low-mixed-acgt` directory; `$NEW_REPORT` must
not exist. The Python comparison uses pysam and reads final oracle files only
AFTER obtaining the Rust executable's independent result.

```sh
cargo build --offline --locked --example check_retained_calls_dev
python scripts/high_coordinate_mixed/check_calls.py --workdir "$WORK" \
  --checker target/debug/examples/check_retained_calls_dev --output "$NEW_REPORT"
cargo test --offline --locked --lib retained_mixed_calls
cargo test --offline --locked --lib number_g
cargo test --offline --locked --lib poly_subset
cargo test --offline --locked --bin gatkrs combine_gvcfs::native::block::tests
cargo clippy --offline --locked --lib --tests \
  --example check_retained_calls_dev -- -D warnings
```

The selected 14 numeric/reference-block tests and strict Clippy passed. Production
parser and command guards are unchanged. The next substantive step is a bounded
mixed-ploidy AF model with independently established input qualification and
NON_REF/star treatment; only then can automatic retention, QUAL and MLE fields
be compared without conditioning on an externally chosen allele set.
