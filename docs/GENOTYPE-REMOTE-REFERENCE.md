# Three-sample, two-contributor separated SNP joint calling

Base `3c37173624421d8a38c7573a3b9d6cc710442ec1`. The installed explicit plain `--rust-three-sample true --rust-input-mode rust-pair` path now validates and genotypes the previously accepted remote-reference merged source. Defaults, compression, sample count, ploidy and event classes are not expanded.

## Implementation

The independent merged-file parser checks the exact new source/schema, full reference, distinct sorted sample columns, every reference block and SNP, contiguous coverage, REF bases, INFO and all genotype vector dimensions before inference. Exactly two separated unphased biallelic SNPs must have distinct diploid heterozygous contributors. Each contributor has covered-reference evidence at the other SNP. The third reference-only sample is covered at one SNP and canonically uncovered at exactly the other (DP/GQ/MIN_DP zero, six zero PL values). The source label alone does not authorize records or authenticate original BAM identity.

Whole-file validation precedes a fresh invocation of the existing three-sample calculation for each actual variant row. The fully covered site uses the existing three-sample calculation. The uncovered site uses the already validated NON_REF removal/PL mapping and AF calculation that retains the flat zero-information sample, while excluding its no-call from AN and called-sample annotations. This is not independent local Caller output concatenation: Caller and Combine each process the full requested interval, and Genotype independently reopens the actual persistent merge. The final file is published only after all sites succeed. No probability, threshold, convergence, QUAL correction, sample-name or coordinate rule is introduced.

The earliest prior failure was source admission. Once the validated parser and per-site dispatch were connected, the first complete cold run matched all science fields; there was no remaining numerical first difference to fit.

## Actual cold acceptance

[Final evidence](remote-joint-final.json) runs **both complete implementations anew for each input order**, A-B-C and C-B-A. All Caller intermediates, merges and finals are created in one fresh acceptance directory, separated by implementation and order. Broad GATK 4.7.0.0 uses the same original artificial BAMs, reference, region and scientific parameters as Rust. Rust runs with empty PATH and never receives Broad intermediate or final records as inference input.

| Stage per order | Exact matching data rows |
| --- | --- |
| Caller A | 31 |
| Caller B | 31 |
| Caller C | 15 |
| Combine | 33 |
| Genotype | 2 |

Every data line matches byte-for-byte, including INFO order and all FORMAT values; only file-level execution/provenance metadata is excluded. HTSlib independently reads outputs and checks header sample identity. The whole region is 400–1750 on the synthetic contig; SNPs are at 675 and 1475, with disjoint read clusters.

- Left: A=0/1, B=0/0, C=0/0; AC=1, AN=6, AF=0.167, MLEAC=1, MLEAF=0.167, QUAL=456.29, DP=72.
- Right: A=0/0, B=0/1, C=./.; AC=1, AN=4, AF=0.250, MLEAC=1, MLEAF=0.250, QUAL=457.63, DP=48.
- Heterozygotes: AD=12,12, DP=24, GQ=99, PL=465,0,465. Covered reference: AD=24,0, DP=24, GQ=72, PL=0,72,1074. The uncovered final sample has only ./., not a fabricated reference call.

These are observations from independent outputs, never implementation constants. All remaining INFO annotations and complete rows are in the evidence. Jar SHA-256: `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.

Thirteen negative checks cover missing/wrong source, duplicate sample, late END error, wrong REF, truncated PL, nonflat zero-depth PL, phase fields, changing both sites to one contributor, assigning uncovered evidence to a contributor, missing explicit modes and existing output. Rejections leave no result; an existing output remains byte-identical. The parser validates late records before writing any final output.

Regressions pass with the same installed scientific implementation: [two-sample cold chains](remote-joint-old-two.json), [three-sample single SNP](remote-joint-old-three.json), [five-sample single SNP](remote-joint-old-five.json), [separated two-SNP pair](remote-joint-old-separated.json). Full tests: 421 passed, 0 failed, 8 existing ignored. Strict all-target Clippy passed. The final separately installed package updates only the earlier Caller/Combine help text after these runs; its scientific code is unchanged.

## Reproduce

From the source checkout, with the retained synthetic fixtures and local tools:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-remote-joint-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/remote-joint-rerun
```

Use a new directory. The driver checks raw input hashes and fails on missing/changed material, any unsuccessful required command, row mismatch or unsafe negative result. The complete command lines and original hashes are in the evidence (`$ROOT` denotes the local parent directory). Raw synthetic BAM/FASTA and jar are retained locally, not included in the recovery patch.

Still unverified: other coverage layouts, more samples/sites, different ALT contributors at one site, phase, indels, mixed ploidy, arbitrary real inputs, high coordinates in this profile and compressed transport. This is a narrow plain low-coordinate synthetic three-step match, not general GATK compatibility. No real samples, species customization, push or deployment.

A separately validated five-sample extension is documented in [FIVE-REMOTE-REFERENCE.md](FIVE-REMOTE-REFERENCE.md); the original three-sample acceptance above remains unchanged.
