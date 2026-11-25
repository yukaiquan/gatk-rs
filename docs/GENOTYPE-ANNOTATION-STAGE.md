# GenotypeGVCFs annotation-stage evidence

Subsequent work: [internal full-row generation](ARTIFICIAL-JOINT-FINAL.md) now validates the narrow artificial profile end to end in Rust. The account below records the earlier stage-only experiment.

This diagnostic connects the independent InbreedingCoeff kernel to observed
original engine inputs. It changes no Rust production code, sample-count limit,
producer admission or CLI output. No larger-cohort end-to-end claim follows.

## Method and provenance

The [reproducer](../scripts/genotype_annotation_stage_audit.py) reads only the
12 saved artificial merged gVCFs from the 6/12/32-sample diagnostic. Before use,
every merged data row must equal the frozen report. It invokes the pinned
4.7.0.0 JAR's private `GenotypeGVCFsEngine.regenotypeVC` through reflection, with
an annotation callback that records evidence and delegates IC computation to
the real, unmodified `InbreedingCoeff`. Actual founder selection is read from
that annotator, not guessed from column count. The other installed diagnostic
annotations are ExcessHet, QualByDepth and ChromosomeCounts. Input/output header
state is supplied explicitly, with empty reference/feature contexts.

This is an instrumented **engine experiment**, not a rerun of full CLI traversal,
reference-backed processing or the entire default annotation collection. However,
each engine's complete encoded final row matches the independently frozen
original CLI row byte for byte in all 12 cases. These fixtures require no missing
reference/feature-backed annotation. The original JAR is SHA-256 checked and is
only an oracle. Rust's separately compiled IC probe runs with empty PATH.

[Results](genotype-annotation-stage-results.json) preserve the merged,
annotation-callback and final GT/GQ/PL/DP per sample, actual selected founder names,
usable count, complete final rows, input hashes and Rust IC output. The callback
records actual values rather than inferring its stage from a matching final value.
[Source provenance](genotype-annotation-stage-source.json) fixes engine and
pedigree source to the repository's upstream commit. Apache-2.0 and existing
Broad Institute license/NOTICE attribution remain retained. No upstream Java
implementation is copied or linked into Rust.

## Observed phase and values

All twelve merged sites enter with uncalled `./.` GT and six-entry likelihoods
for REF, C and NON_REF. At the annotation callback, NON_REF is gone, GT has been
assigned and PL has three entries. The trace's GT, GQ, PL and DP match the final
encoded evidence for these particular positive-depth cases. GQ is 80 for the
heterozygous contributors and 60 for reference samples. Actual founder selection
contains all named samples, and every one has usable diploid likelihood evidence.

| Samples | Same-ALT het contributors | Usable founders | IC at callback / final / Rust |
|---|---:|---:|---|
| 6 | 1 | 6 | absent |
| 6 | 3 | 6 | absent |
| 12 | 1 | 12 | -0.0435 |
| 12 | 6 | 12 | -0.3333 |
| 32 | 1 | 32 | -0.0159 |
| 32 | 16 | 32 | -0.3333 |

Both forward/reversed source-input cases are traced separately. The Rust IC
probe consumes the observed callback evidence, not the final IC value. It checks
both usable count and exact annotation text. No new production adapter is added:
that would need evidence for the annotation-exclusion and cleanup branches too.

Source inspection identifies the order as genotype calculation, annotation
finalization, trimming/FORMAT subsetting, no-call assignment for annotation
exclusion, annotation callback, then genotype cleanup. The observed evidence
verifies the callback position for these fixtures. It does not prove callback
and final evidence are interchangeable in general: other branches can alter
DP/AD, remove fields or exclude evidence. Neither zero-depth nor missing-evidence
behavior is newly admitted by this test.

## Complete INFO accounting and remaining gap

The complete INFO key set is exactly AC, AF, AN, DP, ExcessHet, MLEAC, MLEAF and
QD for six samples; twelve/thirty-two add only InbreedingCoeff. No extra original
INFO key is unaccounted for in this fixture set. All original engine values and
ordering equal the frozen full CLI row. Previous scale diagnostics independently
checked the other fields' AF/MLE, likelihood/depth and QD/ExcessHet calculations;
this run does not present those stored checks as a new full Rust joint run.

The input fixtures carry no raw MQ, SB or RankSum evidence, so their absence in
output is not proof these annotations work for larger native cohorts. Existing
Rust native paths still require narrower producer schemas, strand/contributor
contracts and sample counts. The current experiment neither reads those inputs
through a widened Rust CLI nor produces a complete Rust final VCF. Thus there is
no newly claimed full-row Rust-versus-original equivalence.

Next acceptance should separately validate an internal adapter's annotation
exclusion/cleanup ordering with supported evidence, then establish an honest
whole-file producer contract and the remaining native annotations. The existing
larger-cohort source/schema and full-output blockers remain in force.

## Checks and reproduction

- 12 exact original engine/frozen CLI full-row comparisons.
- 12 observed-stage Rust IC/count comparisons, including six-sample omission.
- 12 founder lists and phase evidence comparisons.
- Existing four/five CLI regression: 16 merges, 32 final comparisons, 88 guards.
- No production Rust changed; formatting and diff checks pass.

```sh
python3 scripts/genotype_annotation_stage_audit.py --out tests/work/NEW-stage
```

Requires the approved frozen files under `tests/work/cohort-scale-verified`,
local pinned JAR/compiler module and repository Rust toolchain. Output directory
must be new. No BAM is created, HaplotypeCaller is not called, no input is rewritten,
and no previous blocked integration or other repository is accessed.
