# Bounded cohort generalization: new six-sample oracle, guards retained

Base: `9f120c39f2d3f66a1a0ad011f5620374dbc7d891`.
This step does not add another runtime sample-count branch. Runtime and accepted
three/five/eight-sample contracts are unchanged. It adds a parameterized diagnostic
driver and an independent six-sample Broad baseline exposing unequal per-site
coverage. General 6–16-sample Rust compatibility has not been established.

## Actual new differential

Six artificial diploid samples use the same locked reference and two distant SNPs.
The original two variant contributors and left-only reference source are retained;
three independently labelled reference BAMs cover both sites, right only and left
only. The added sample generator uses a bounded coverage schedule, not name-based
role inference. In the new diagnostic mode the Rust reference-only option is chosen
by inspecting each actual BAM's single-M reads against the actual reference. Neither
labels nor Broad output determine the option. No expected QUAL is embedded in tests.

Both input orders independently run Broad 4.7.0.0 from BAM through Caller, Combine
and Genotype. Rust receives only its own raw BAM/reference and Caller products.
All twelve Caller data-row comparisons match exactly, with per-sample row counts
31,31,15,29,15,15. Broad has 33 merged rows and two final rows in each order.

| Field | Left site | Right site |
|---|---:|---:|
| Called samples | 5 | 4 |
| Uncovered samples | 1 | 2 |
| AC / AN | 1 / 10 | 1 / 8 |
| AF / MLEAF | 0.100 | 0.125 |
| QUAL | 455.75 | 456.80 |
| DP | 120 | 96 |
| QD | 18.99 | 19.03 |

These are observed Broad values, not Rust calculations or test constants. Both
orders agree. Covered reference and no-coverage states remain distinguishable in
the saved complete sample fields. All rows, commands and input/binary hashes are in
[generic-cohort-six-baseline.json](generic-cohort-six-baseline.json).

Rust Combine exits 2 at `--rust-cohort-size 6` with
`duplicate, excess or unsupported option value`, publishing neither merge nor final
VCF. Independent Rust Genotype is therefore not run. `complete=true` records a
finished differential, while `acceptance_complete=false` expressly prevents a
claim of six-sample joint acceptance. No approximate file is emitted.

## Distinct obstacles to a data-driven bounded implementation

The CLI rejection is measured. The remaining observations below are code analysis,
not claims that the blocked six-sample chain executed these stages:

* `merge_access` permits remote cohorts of 3/5/8, exactly two SNP producers and
  exactly one contributor per site. Uncovered counts are selected by total cohort
  size, and the same reference track cannot be uncovered at both sites. The new
  asymmetric one/two uncovered pattern does not fit the current fixed contracts.
* `merged_input` independently repeats those contributor and coverage restrictions.
  Both sides must be generalized consistently from actual per-site evidence, while
  retaining complete coverage, source, reference and PL/AD validation.
* `native_remote_reference_joint` and `joint_count` select count-specific admission
  and annotation paths. In particular QD/ExcessHet dispatch does not yet uniformly
  follow the actual called-sample count. Five called samples at the first new site
  cannot be treated as the existing eight-total/six-called case.
* The diploid biallelic AF component already computes from a sample list up to eight,
  but its use is still count-specific in the workflow. It has not been validated
  here with 12/16 inputs. General mixed-ploidy admission remains separately bounded.
* Multiple ALT contributors per site require independent validation of aggregated
  source annotations and record admission; this baseline retains one contributor
  per site and makes no multi-contributor claim.

Consequently this increment does not remove a guard or simply raise a global cap.
The next useful change is a shared per-site evidence summary driving both merge
and reopened-input validation, followed by annotation dispatch by actual called
samples and the already list-based AF. It needs exact clean-chain tests at two new
cohort sizes before a wider public experimental contract can be claimed. This turn
uses the requested fallback: only a new real oracle and precise boundary are saved.
No 12/16-sample or multiple-contributor run was performed.

## Reproduce

From the original source checkout with the retained locked synthetic prerequisites:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --record-blocker \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-eight-joint-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/general-cohort-six-replay
```

The directory must be new. The diagnostic parameter accepts a bounded 6–16 input
count but requires `--record-blocker`; this is fixture-driver capability, not Rust
support. Missing or hash-mismatched inputs fail. Existing dedicated three/five/eight
modes are unchanged. No raw fixture or external jar is bundled in the patch.

The existing eight-sample full-chain/negative regression is rerun with the amended
driver. The installed runtime binary and all Rust sources are unchanged, preserving
prior three/five and unrelated branch code and evidence. Strict all-target Clippy
passes. Only artificial nonpathogen inputs are used; no compression, deployment,
production data, upload or push.

Follow-up: [BOUNDED-REMOTE-COMBINE.md](BOUNDED-REMOTE-COMBINE.md) records the coverage-driven Combine-only implementation and six/twelve-sample acceptance. Genotype/AF obstacles above remain; historical evidence is preserved.
