# Milestone 110: bounded shared-API resource acceptance

Validation only. No calling code, budgets, defaults, reference formats, M5 handling or CLI changed. The same shared Rust API is exercised through its existing ignored-test harness, not a newly accepted user command.

Run `python scripts/resource_boundary_audit.py`. It builds the fixed milestone-109 source tree twice in separate clean targets, offline with the lockfile. Each executable runs with an empty PATH and a poisoned legacy adapter variable. Successful VCF and trace bytes, or explicit refusal reasons, must match across builds. The harness itself checks repeat calls. Synthetic inputs are generated locally; successful header-only VCFs are independently decoded with pysam. No actual sample or external reference data is used.

| Boundary | Accepted fixture | Refused fixture |
| --- | --- | --- |
| Reference length | 2000 bases | 2001 bases |
| Retained read length | 512 bases | 513 bases |
| Retained records | 256 | 257 |
| Indexed records, native BAI and CSI | 1024 including filtered duplicates | 1025 |
| Scanned records before filtering | 100000 | 100001 |
| BAM/FASTA file size | No valid maximum-size fixture claimed | 64 MiB + 1 byte |

There are 15 cases and two executable builds: six accepted reference-only cases and nine refusals per build. Successful cases use the existing explicit CoveredReference policy. All refusals leave neither VCF nor trace nor staging files, and input hashes remain unchanged. A separate sparse, invalid BAM of exactly 64 MiB proves only that the size guard permits the boundary before format validation; it does not demonstrate acceptance of a valid maximum-size BAM.

Native child runs have a 512 MiB address-space limit, 30 CPU-second limit and 240-second wall timeout. No run was killed by those limits. Recorded elapsed times are observations on this machine, not portable performance guarantees. These external test limits do not change production budgets. Builds and fixture generation are outside these caps.

[Resource results](resource-boundary-results.json) record source tree, input hashes, refusal reasons and individual runs. [Selected regressions](resource-boundary-regression.json) record fresh interval/edge, active/inactive, rejection and output-safety checks. Run `python scripts/resource_boundary_regression.py` to repeat those checks while preserving historical JSON evidence. This is not a rerun of every historical milestone.

## Remaining release gates

This narrows resource evidence; it does not clear all resource or entry gates. The 8 MiB indexed-record byte budget, assembly/path complexity, adversarial allocations and wider platform behavior still need targeted acceptance. General disconnected/ambiguous interval semantics and unsupported inputs remain rejected. Existing selected rejection and interval regression checks are retained, not bypassed to create an entry.

A standalone argument parser and independently packaged user command have not been accepted. Existing two-output publication provides ordinary-error rollback where cleanup is possible, not crash-atomic publication. The remaining input/reference contract and combined release-gate assessment still apply. No experimental CLI is enabled.

The new scripts and synthetic fixtures are original project validation work. No code or data was copied from the optional external Rust project, no dependencies were added, and existing upstream source/license records remain in force.
