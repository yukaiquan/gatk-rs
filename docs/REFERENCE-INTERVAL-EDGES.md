# Formal reference-only interval edges

No product code changed. Previous whole-window tests already compared both zero
and nonzero reference depth, but did not separately query a wholly uncovered
interval or clip the coverage edges. This increment uses the same hash-locked
artificial D2 BAM and reference, default diploid parameters, and independently
runs Broad 4.7.0.0 and the installed formal Rust HaplotypeCaller. Rust requires
existing `--rust-experimental true --rust-reference-only true`; no new mode.

| Requested closed interval | Data rows | Observed result in both implementations |
|---|---:|---|
| artificialHigh:900-1000 | 1 | END=1000, GT=0/0, DP=GQ=MIN_DP=0, PL=0,0,0 |
| artificialHigh:1098-1104 | 5 | Zero block through 1100, then depth 3,6,9,12; END stops exactly at 1104 |
| artificialHigh:1207-1213 | 4 | Three depth-30 rows, then 1210-1213 block with DP=26, MIN_DP=21, GQ=0, PL=0,0,0 |

All data lines match exactly, including REF, ALT, INFO, FORMAT, order and closed
END. The final edge block demonstrates why zero PL or zero GQ alone cannot be
used to infer absence of reads. Conversely Broad's GT=0/0 in the uncovered gVCF
block is not evidence of a confident reference genotype. Neither implementation
emits a `./.` no-call in these particular ERC outputs. No final joint-genotype
claim follows from this test.

The wholly uncovered request publishes a valid one-record gVCF, not a missing
file or header-only empty result. Every tested request is covered without gaps
or overshoot. HTSlib reads all results; existing Rust targets are rejected and
remain byte-identical. Runtime headers/command strings are deliberately excluded
from equality, sample/contig identities are checked. The initial run took 4.64s.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_reference_interval_edges.py \
  --fixture ../same-alt-low \
  --reference-bam ../evidence/reference-contributor-v1/D2.bam \
  --binary ../install-low-depth-merge-v1/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/reference-edges-NEW
```

The script locks raw input and jar hashes, creates only a fresh result directory,
runs Rust with empty PATH, and retains executed commands/logs locally. Evidence
is in `../evidence/reference-interval-edges-v1` and its accompanying sanitized
JSON. The patch contains no raw fixtures. Previous low-depth positive chain
and all product guards remain unchanged; they were not redundantly rerun for
this test-only change. No two-SNP feature, indel/polyploid support, or species
customization was added. Only completely artificial nonpathogenic inputs were
used; no remote writes.
