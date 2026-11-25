# Six, twelve and thirty-two samples: diagnostic boundary

This milestone does **not** widen CombineGVCFs or GenotypeGVCFs admission.
It tests the sample-count axis independently of BAM, HaplotypeCaller and native
producer schemas. All input is newly authored artificial gVCF with honest
`source=gatkrs-artificial-cohort-diagnostic`, a 100-base `ACGT` repeat reference,
one A>C site at position 49, and positive-depth non-flat reference blocks.
No real sequence, BAM, caller, multi-site, paired-read or flat-terminal experiment
is used. The fixtures do not claim HaplotypeCaller provenance.

## What actually ran

[Reproducer](../scripts/cohort_scale_diagnostic.py) checks the fixed GATK 4.7.0.0
JAR SHA-256 and runs original CombineGVCFs followed by original GenotypeGVCFs.
Each of 6, 12 and 32 samples has one or half of the samples contributing the same
ALT; depths rotate through 10, 12, 14, 16 and 18. Forward and reversed input order
produce **12 original CLI pairs**. Full merged and final data rows are retained in
[the machine-readable report](cohort-scale-diagnostic-results.json), with input
hashes, commands and component source hashes. Rows match exactly between the two
input orders; sample columns are sorted S00…S31. Every merged six-entry PL and DP,
and every final GT/GQ/AD/DP/three-entry PL, is checked against the independent
artificial evidence. AC, AN, DP and the MLE fields are checked too.

This is **not** full-row Rust-versus-GATK equivalence. Rust does not merge or emit
these larger cohorts. Instead, a scratch probe compiles the current AF,
ExcessHet and QD source bodies verbatim, with diagnostic wrappers around private
kernels. It does not edit source or remove guards from installed commands. The
original public component APIs are explicitly checked to continue rejecting
these sample counts. Only the diagnostic probe accepts 6, 12 or 32.

There are **294 matching component comparisons**:

- 126 AF comparisons: both Phred probabilities equal at nine decimal places and
  integer MLE count exact, including deterministic random normalized PL vectors,
  changed contributor counts and reversed order. This is not bit-exact floating
  point certification.
- 132 ExcessHet comparisons: formatted values exact, with reference, heterozygous,
  homozygous ALT, weak/tied and flat likelihood component cases. These component
  cases do not establish corresponding whole-file admission.
- 36 QD comparisons: depth denominator and formatted result exact, including the
  alternate-depth-one versus greater-than-one rule and CLI-derived QUAL. The
  harness uses the existing Java-compatible decimal function. Its first draft
  mistakenly used Rust fixed formatting at 0.625 (0.62 instead of 0.63); this was
  a diagnostic formatting error, not a production bug, and was corrected before
  the saved complete rerun. No rounding tolerance was introduced.

Actual CLI QUAL decimal strings and QD are checked against component results;
MLEAC and ExcessHet are checked against independent original component calls.
The report retains the difference between the two-decimal CLI QUAL and the
nine-decimal AF probability for transparency; this difference is not used as a
pass tolerance.

## Concrete blockers to opening the entry

The original 12/32-sample final VCFs contain **InbreedingCoeff**, which the current
bounded native joint workflow does not generate. For example, twelve samples
with six heterozygotes emit `InbreedingCoeff=-0.3333`; thirty-two samples with one
heterozygote emit `-0.0159`. The six-sample output omits it. This experiment does
not establish the exact onset threshold or pedigree/missing-evidence semantics.
A future implementation must compare those branches independently.

There are additional, separate barriers:

1. The input schema requires the pinned producer envelope and full schema. These
   artificial files deliberately lack it. Accepting them as original caller
   outputs would misrepresent their provenance. A separately specified diagnostic
   producer profile or genuinely matched producer evidence is needed first.
2. Current joint processing allows only one or two native SB contributors and
   bounded strand-count totals. These artificial records omit SB, MQ and RankSum;
   passing AF/QD/ExcessHet cannot establish these annotation semantics at scale.
3. CLI, merged-input validation and component APIs each enforce four/five samples.
   Increasing a constant in any one place is not a safe integration. Existing
   byte, record, reference and publication budgets remain unchanged.
4. This matrix does not validate missing/zero-depth whole-file samples, low-call
   emission, high-QD random state, multiple ALTs, multiple sites, or arbitrary
   larger cohorts. No scalability or throughput claim follows from 32 samples.

The smallest useful next step is an independent InbreedingCoeff component
comparison, with called-count, likelihood and missing-evidence boundaries,
followed by an honestly identified whole-file input contract. Neither is enabled
by this commit.

## Regression and reproduction

Twelve actual installed-command refusal checks (both tools, all six artificial
cohorts) reject unsupported counts without output. Existing four/five-sample
plain regression passes **16 merges, 32 independent final comparisons and 88
protection checks**. Formatting and diff checks pass. No production Rust code,
CLI, old defaults, dependency, license or attribution changed; the original GATK
JAR is only an independent verification dependency.

```sh
python3 scripts/cohort_scale_diagnostic.py --out tests/work/NEW-scale-diagnostic
python3 scripts/core_cohort_cli_audit.py --out tests/work/NEW-scale-old-regression
```

The reproducer needs the pinned local JAR, Java compiler module, repository Rust
toolchain and previously built `target/debug/gatkrs`. Each output directory must
be new. The compiled Rust probe runs with empty PATH and does not invoke Java;
Python orchestrates independent reference and Rust runs.

Follow-up: the [independent InbreedingCoeff kernel](INBREEDING-COEFF.md) now has numerical and frozen-result evidence. It is not wired into any CLI and does not remove the whole-file annotation or producer-contract blockers above.
