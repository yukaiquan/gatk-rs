# Independent InbreedingCoeff kernel

`gatk_rust::inbreeding_coeff::annotate` is a new bounded Rust library component,
not an enabled annotation in a caller or joint CLI. It consumes an already
selected list of at most 32 diploid samples at one concrete biallelic variant.
There is no pedigree parsing, founder selection, multi-allelic projection,
NON_REF interpretation, BAM input or Java runtime dependency. Public cohort
limits and all existing command output remain unchanged.

The newly written implementation follows fixed GATK 4.7.0.0 InbreedingCoeff and
GenotypeUtils behavior. [Immutable source URLs and hashes](inbreeding-coeff-source.json)
include the upstream license, Apache-2.0, Copyright 2021 Broad Institute, Inc.
The repository retains the original license and notices; NOTICE records this
component's derivation. No upstream Java implementation is shipped or linked.

## Input and output

A `Sample` carries a diploid call category, optional three-entry RR/RA/AA PL,
and optional GQ. PL values are bounded to 0..10000, GQ to 0..99. Likelihoods,
not hard-genotype counts, determine contributions. Non-normalized PL is accepted
within those bounds. PL takes precedence over GQ. Explicit missing evidence is
not filled from other samples. DP is not an input to this statistic.

Samples with PL count even when uncalled or flat. Without PL, reference calls
with GQ contribute; GQ0 supplies equal likelihoods. Uncalled GQ-only samples and
samples lacking both fields do not contribute. Non-reference called GQ-only
samples are rejected, matching the original failure branch. Input/resource
validation remains strict even below the annotation's sample threshold.

`Annotation` reports the usable sample count and optional formatted value.
Fewer than ten usable selected samples gives `None`, not zero. At ten or more,
the statistic uses unrounded normalized likelihood contributions and four-decimal
Java-style formatting. The API's list is already founder-selected: it does not
choose founders itself. Since usable count cannot exceed list length, both
minimum-size gates are respected. No claim is made for arbitrary pedigree
filtering, ploidy, site types or larger cohorts.

Undefined and numerically saturated original results are retained as `NaN` or
`-Infinity`, rather than fabricated finite statistics. A downstream writer must
explicitly account for these; this component is not automatically wired into
VCF output. Other unsupported numeric/formatting domains return errors.

## Independent validation

[Reproducer](../scripts/inbreeding_coeff_audit.py) executes the pinned original
annotator on hand-authored numeric genotypes. The separately compiled Rust
component runs with empty PATH. Java is only the oracle, not a fallback.
[Saved results](inbreeding-coeff-results.json) contain all inputs and outputs,
JAR/component hashes, and **869 exact count/value/error comparisons**, including
**12 comparisons with previous frozen whole-file VCF annotations**.

The matrix covers 0/1/6/9/10/11/12/32 samples, reference/heterozygous/alternate
likelihoods, input reversal, no calls, absent PL, GQ-only evidence, flat PL,
non-normalized PL, 750 deterministic random cases, and saturated limits. Exact
formatted strings are compared with no numeric tolerance; internal floating
point bit identity is not claimed.

With a fixed twelve-column original VariantContext, the test independently
varies the selected founder set and the usable evidence count:

| Case | Original and Rust result |
|---|---|
| 9 selected founders with usable evidence | absent |
| 10 selected founders, six heterozygous | `-0.4286` |
| 12 selected founders, six heterozygous | `-0.3333` |
| 12 selected, only 9 usable samples | absent |
| 12 selected, 10 usable, four heterozygous | `-0.2500` |
| 9 usable plus uncalled flat PL | 10 usable, `-0.1556` |
| 9 usable plus reference GQ0 without PL | 10 usable, `-0.1556` |
| 9 usable plus reference GQ20 without PL | 10 usable, `-0.2508` |
| 9 usable plus uncalled GQ20 without PL | 9 usable, absent |
| 9 usable plus called het/alt GQ20 without PL | explicit error |

The Java oracle selects founder IDs; Rust receives that same selected list.
The test does not implement a new pedigree feature. Extremely confident
all-reference `[0,200,400]` gives `-Infinity`, and all `[0,10000,10000]` gives
`NaN` in both implementations. These are numerical edge semantics, not claims
about biological data quality or meaningful estimates.

All-target Rust regression: **564 passed, 6 ignored**, including two new component
unit tests. Clippy with warnings denied and formatting checks pass. This change
adds no command registration or annotation wiring. Therefore it does not open
12/32-sample complete gVCF processing; provenance and other annotations remain
separate integration requirements.

```sh
python3 scripts/inbreeding_coeff_audit.py --out tests/work/NEW-inbreeding
cargo test --locked --lib inbreeding_coeff
```

The audit needs the local pinned JAR, Java compiler module and repository Rust
toolchain. Output directory must be new. No BAM, HaplotypeCaller, new reference
sequence, previous rejected integration or other repository is accessed.

[Annotation-stage follow-up](GENOTYPE-ANNOTATION-STAGE.md) traces the actual original GenotypeGVCFs engine callback on the existing 6/12/32 artificial fixtures. It confirms the projected evidence and founder counts for those cases without wiring this kernel into any public command.
