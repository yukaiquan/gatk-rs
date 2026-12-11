# Five-sample single-SNP joint calling with uncovered samples

Base: `9bdb7522b3aab0dfe0208e911c72956f4c31cf3c`. This increment extends the installed experimental plain path with `--rust-cohort-size 5 --rust-input-mode rust-pair`: one checked overlapping-paired diploid SNP producer, covered reference producers, and one or two canonical uncovered tracks. The original-source five-sample path is independently checked too. Default CLI behavior is unchanged. This is not arbitrary five-sample, mixed-ploidy, multi-site, indel or compressed-input support.

## Change and evidence

The [before run](five-zero-before.json) reached explicit source/zero-depth guards, not a numerical disagreement. The implementation shares the bounded merge and AF calculation already used for three samples. It maps away NON_REF before AF, retains each actual flat zero-information PL vector in inference, and excludes final no-calls from AN and called-sample annotations. No QUAL correction, sample-name rule, convergence change or threshold adjustment was added. The mixed-ploidy API retains its previous three-sample limit; a separate exactly-five diploid adapter uses the same numerical implementation.

Schema, source family, sample uniqueness, reference bases, complete coverage, allele and FORMAT dimensions remain checked. Uncovered evidence must explicitly have DP/GQ/MIN_DP zero and six zero PL values; absent likelihoods are not equivalent. Combine validates the complete result before publication; Genotype reopens the persistent merge and validates independently. Source labels describe structural contracts, not cryptographic proof of original BAM provenance.

Actual Broad GATK 4.7.0.0 jar SHA-256: `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.

| Actual synthetic cohort | Merge / final rows per order | QUAL | AC / AN | AF / MLEAF | Elapsed seconds |
| --- | --- | --- | --- | --- | --- |
| One heterozygote, two covered references, two uncovered | 45 / 1 | 468.49 | 1 / 6 | 0.167 | 12.970 |
| One heterozygote, three covered references, one uncovered | 45 / 1 | 467.29 | 1 / 8 | 0.125 | 21.575 |

[Two-uncovered evidence](five-zero-results.json) and [one-uncovered evidence](five-one-zero-results.json) compare complete data rows exactly, without INFO sorting or numerical tolerance, for both argument orders P-R-N-R2-N2 and N2-R2-N-P-R. Covered reference calls stay 0/0; uncovered calls stay ./., with absent other FORMAT fields. HTSlib checks actual header/sample-column identities rather than assuming argument order equals output order. The second experiment gives N2 actual covered-reference reads under the same name: its classification follows evidence.

The pre-existing P/R Caller products come from the verified independent cold chain. This round creates additional artificial BAMs and reruns both Callers for N/R2/N2, then reruns Broad and installed Rust Combine/Genotype. N has 18 matching Caller rows; R2 has 20; N2 has 18 or 20 according to coverage. Rust native inference consumes its own products only. Separately labeled original-input interoperability runs consume Broad gVCFs. Broad final files are comparison targets, never inference inputs. All data are artificial and non-pathogen; no biological or raw fixture files are included in the patch.

Each five-sample experiment passes 19 rejection checks, including malformed/missing zero likelihoods, invalid depth/GQ, too many uncovered samples, duplicate inputs, wrong sources, late END/truncation, omitted experimental mode, existing targets and unsupported compression/CSI output. Rejections publish no new result; existing sentinels survive.

[Three-sample regression](five-zero-old-three.json) passes both orders and 19 negatives (8.900 seconds). [Two-sample cold regression](five-zero-old-two.json) reruns the two prior overlap cases through both complete independent chains (21.718 seconds). Project checks: `cargo test --offline --locked` passes 421 tests, with 8 existing ignored; `cargo clippy --offline --locked --all-targets -- -D warnings` passes.

## Reproduce locally

Run from the source checkout. The parent directory must contain the existing locked synthetic fixtures and tools; missing files fail, never skip. Choose a new output directory. The results JSON records exact installed CLI commands, hashes, exit codes and complete comparisons with the local root represented as `$ROOT`.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_three_uncovered_gate.py \
  --five-sample --require-match \
  --fixture ../same-alt-low \
  --case ../evidence/overlap-cold-chain-v2/conflict-cold \
  --reference-bam ../evidence/public-forward-reference-v1/FWD.bam \
  --binary ../install-five-zero-v2/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/five-zero-rerun
```

Add `--one-uncovered` with a different output directory for the second cohort. Omit `--five-sample` for the existing three-sample regression. The binary was independently installed using locked offline Cargo; command tests run with empty PATH. No remote write, deployment, compression extension or performance claim is part of this increment.

Remaining limits: one real biallelic diploid SNP contributor, tested reference geometries and source contracts, one or two canonical uncovered samples, plain files only for this new profile. Different ALT contributors, arbitrary genotypes, wider cohorts and other missing-evidence forms remain outside this acceptance.
