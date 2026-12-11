# Two SNPs in one sample and one requested interval

Test-only increment from 5ce62d8f; no product code, guard or default changed.
The driver verifies the original artificial FASTA/BAM hashes, discovers the
existing single mismatch, and adds another mismatch ten bases later to the
same ALT-bearing reads. It retains alignment, quality, strand and read names;
optional stale MD/NM tags are removed. No Broad output constructs Rust input.
All 30 reads span both positions: 15 REF/REF and 15 ALT/ALT. This is shared-read
cis evidence, not separate windows or disjoint per-site observations.

Both actual formal commands use the same raw BAM, FASTA, interval 900-1400,
default diploid parameters and ERC GVCF. Rust additionally uses its existing
experimental opt-in; it runs with empty PATH. Broad 4.7.0.0 independently reports:

- Two separate T>A SNPs, at 1169 and 1179, not an MNP.
- Both GT=0|1, PGT=0|1, PID=1169_T_A, PS=1169.
- Both QUAL=577.64, AD=15,15,0, DP=30, GQ=99,
  PL=585,0,585,630,630,1260, SB=8,7,8,7.
- 24 complete data rows, including the reference block 1170-1178 between SNPs.

The full output, including all INFO and reference blocks, is stored in
`public-shared-snps-results.json`; the driver freezes its complete data-row hash.
HTSlib reads all 24 records. Runtime metadata is not included in the frozen row
hash. The read overlap and common phase block are observed evidence of coupled
local events. Internal Broad assembly-region boundaries were not instrumented;
we do not infer independent assembly from the ten-base separation.

Installed Rust exits 2 with `one isolated SNP required` before publishing any
file. The boundary is in `isolated_snp_annotations::variant_rows`, invoked by
the formal single-SNP path. No numerical mismatch after that guard was measured.
In particular neither Rust phase fields nor two-site likelihoods/reference blocks
are validated by this test. Compare the old isolated SNP's PL=566,0,566,611,611,1223
and QUAL=558.64: shared-event output cannot be obtained by relabeling or concatenating
those older single-site rows. Combine/Genotype were not run on a nonexistent
Rust Caller product. No bypass or new option is added.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_shared_snps.py \
  --fixture ../same-alt-low \
  --binary ../install-low-depth-merge-v1/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/public-shared-snps-NEW
```

Use a new output directory. Inputs, exact commands, stdout/stderr and complete
oracle output remain local under `../evidence/public-shared-snps-v1`; the initial
run took 1.73 seconds. The patch contains no raw input or machine-specific command
log. It is a reproducible known-incompatibility regression, not two-SNP support.
Previous single-SNP, low-depth and interval-edge evidence remains untouched;
no product behavior changed, so those full chains were not redundantly rerun.
Only artificial nonpathogenic inputs were used, with no species customization
or remote writes. A future implementation must independently validate shared
haplotype likelihoods, physical phasing and reference-block emission before
changing the formal single-site guard.
