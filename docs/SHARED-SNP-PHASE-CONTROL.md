# Shared SNP cis/trans control and independent reference blocks

The same artificial diploid BAM geometry now has two independently executed
Broad 4.7.0.0 controls. No sample names or read IDs select phase in Rust:

| Evidence at the two sites | Broad GT/PGT | PL at each site | QUAL |
|---|---|---|---|
| 15 REF/REF + 15 ALT/ALT | 0\|1, 0\|1 | 585,0,585,630,630,1260 | 577.64 |
| 15 ALT/REF + 15 REF/ALT | 0\|1, 1\|0 | 566,0,585,611,630,1241 | 558.64 |

All reads span both sites (1169 and 1179) within the single request 900-1400.
The second control has no read supporting both ALTs. It is negative for cis,
not negative for all phasing: Broad assigns a shared PID=1169_T_A/PS=1169 with
opposite direction at the second site. Both have 24 complete rows. The second
control also changes the second ReadPosRankSum to 0.333. Both frozen complete
row hashes are checked by the script; actual logs and raw artificial inputs
remain local. These are independent actual Broad executions, not edited VCFs.

## Three separate mechanisms

Pinned [genotyping engine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine.java)
builds allele-to-haplotype mappings at each event, marginalizes read likelihoods,
adds NON_REF for ERC and computes genotype likelihoods. Thus shared haplotypes
can change PL even when per-site read counts are unchanged.

Pinned [phasing utilities](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java)
use called-haplotype event membership, not distance or read identifiers. Equal
ALT-support sets can phase together; disjoint exhaustive sets can phase in
opposite directions. PID/PS derive from the first event of a phase group. More
complex or contradictory set relationships need their own verification.

Local `bounded_caller` assembles/scores candidates, postprocesses likelihoods,
and `genotype_mixed_sites` produces per-site allele matrices. `AlleleEvidence`
retains those matrices and read identities but not the called-haplotype/event
membership needed by the output phaser. `isolated_snp_annotations::variant_rows`
rejects multiple/nearby sites; no safe phase output is yet attached there.
Neither guard is removed and no numerical output is fabricated.

## Small independently verified stage

The existing `reference_confidence_probe` now optionally accepts observed SNP
positions/alleles. Its old four-argument exact-reference behavior is unchanged.
`check_shared_blocks.py` extracts aligned bases, qualities and mismatch events
from the raw artificial BAM/FASTA, then invokes `snps_flanking_sites` and
`reference_blocks`. Broad VCF is opened only afterward for comparison.
Both cis and trans produce 22 reference blocks identical in start/END, DP,
MIN_DP, GQ and PL, including 1170-1178 between SNPs. Omitting an observed event
is explicitly rejected with no stdout. This is only block computation given
observed events, not independent candidate calling or a complete gVCF producer.

Formal Rust CLI still rejects both cases with `one isolated SNP required` and
no output. Full 24-row Rust Caller equivalence, phase fields and variant PL are
not established. No downstream run or public expansion is justified yet.

## Reproduction

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --example reference_confidence_probe
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_shared_snps.py \
 --fixture ../same-alt-low --binary ../install-low-depth-merge-v1/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --trans-control \
 --output ../evidence/trans-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_blocks.py \
 --fixture ../same-alt-low --case ../evidence/trans-NEW \
 --probe target/debug/examples/reference_confidence_probe --output ../evidence/blocks-NEW
```

Omit `--trans-control` for cis and choose fresh output directories. Strict
all-target Clippy passed. The previous cis full oracle was rerun unchanged;
no production source changed, so old unrelated full chains were not rerun.
Existing scientific guards and prior evidence are preserved. All inputs are
artificial/nonpathogenic; no push/upload. The next implementation gate is an
explicit, independently tested called-haplotype/event mapping retained through
the local likelihood path, then cis/trans/ambiguous phasing and complete rows.
