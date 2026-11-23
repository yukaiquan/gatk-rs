# Mixed-strand extension of the native merge slice

The sole runtime change removes the requirement that SB[1] and SB[3] be zero. All four counts remain present, nonnegative, bounded, and validated: REF-forward + REF-reverse must equal AD[0], ALT-forward + ALT-reverse must equal AD[1], and both allelic depths must sum to DP. The merger already preserves the four counts verbatim; their order is unchanged. No new INFO fields, annotations, schema, variant types, CLI or resource limits were admitted. This is still a synthetic-only, two-sample, single-heterozygous-SNP development slice.

## Independent inputs and exact comparisons

`verify_strands.py` independently constructs deterministic abstract FASTA plus two 24-read BAMs for each configuration. Reverse reads use BAM flag16 with sequence stored in aligned orientation, as required by SAM/BAM. Planned strand counts are accumulated from the actual construction choices and checked against original HaplotypeCaller SB; the test does not inject SB into producer gVCFs or hardcode FS/SOR. Both unmodified producer files then pass through the Rust and original CombineGVCFs paths. Original GenotypeGVCFs consumes each respective intermediate. No Java executable is reachable through PATH in either Rust run.

```sh
./scripts/cargo-local build --locked --example native_combine_gvcfs_dev
python3 native-gvcf-oracle/verify_strands.py --out tests/work/strand-new-run
```

Use a fresh output directory. Optional `--prepare-only` generates original oracles and records their hashes; `--verify-prepared` reuses them only after hash checks. The development run prepared three cases then used `--extend-prepared --prepare-only` to add the two requested reversal cases without rerunning the first three; the one-command path above generates and verifies all five. The fixed GATK4.7.0.0 JAR hash is checked. Case selection affects fixture construction only; the Rust executable contains no fixture names, coordinates or expected annotation values.

[Measured results](strand-verification.json), 2026-11-23:

| Configuration | Original producer / Rust merged SB | Final FS | Final SOR |
| --- | --- | --- | --- |
| All forward | 12,0,12,0 | 0.000 | 0.693 |
| Unequal strand mixture | 9,3,2,10 | 19.109 | 2.610 |
| Balanced mixture | 6,6,6,6 | 0.000 | 0.693 |
| Flip all strands in unequal mixture | 3,9,10,2 | 19.109 | 2.610 |
| Flip only reference sample B | 9,3,2,10 | 19.109 | 2.610 |

For **each** case the complete intermediate columns, FORMAT and sample fields are compared directly to the original merger; INFO values are compared as exact decimals to account only for the already documented numeric spelling differences. Four SB fields are explicitly checked against the producer and original merger. The **complete final VCF data row**, including FS/SOR and all other annotations, is byte-identical to the corresponding original pipeline. Both input orders produce byte-identical Rust outputs. Producer/reference/BAM/oracle hashes are checked before and after verification.

The full-strand reversal asserts the exact SB permutation `[REF-reverse,REF-forward,ALT-reverse,ALT-forward]`; its full final SNP row remains identical to the unequal-mixture result. Reversing only B preserves all intermediate and final data rows. B is a reference-only gVCF sample with no SB at the SNP; the harness explicitly verifies that no SB is fabricated for it. These checks would fail if one merely sorted or summed SB counts while looking only at final GT/QUAL.

## Refusals and regression

Seven copied-input negatives reject with exit2, empty output and no staging residue: inconsistent SB/AD totals, missing SB, five counts, a negative count, phased GT, unknown annotation and uncapped/inconsistent GQ. Valid mixed counts replace the old negative named `non_forward_sb`; its replacement has truly inconsistent reverse counts and remains rejected. The other native input/annotation restrictions are unchanged.

The frozen forward native-input regression passed all40 intermediate records and the complete final row, its GQ encoding probe, 12 input refusals and10 publication protection cases. Full Rust regression: 201 standard tests passed (6 ignored), 74 example tests passed. Strict all-target Clippy and fmt passed. There were no field divergences in the five admitted cases. Generated gVCFs were never sanitized or rewritten; generated inputs, logs and intermediate outputs remain under ignored `tests/work`.

FS/SOR are still computed by the original downstream GenotypeGVCFs, not by a new Rust implementation. Broader cohorts, variant types, multiple SNPs, other annotation sets, non-default metadata and a native joint-genotyping CLI remain unsupported. No biotools or OatDB files were touched. New fixtures and harness are independently authored; existing GATK Apache-2.0 and HTSJDK notices/source references in MERGE.md and root LICENSE/NOTICE remain applicable. No new dependency or external biological data was added.

Subsequent milestone: [JOINT.md](JOINT.md) adds a limited pure Rust final-output path, including FS/SOR but explicitly omitting nine other INFO fields. The complete-row parity above still refers to the Java-downstream merge experiment.
