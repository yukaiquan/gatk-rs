# Restricted overlapping paired SNP Combine

Follow-up: [restricted plain Genotype](GENOTYPE-OVERLAPPING-SNP.md) now accepts this verified merged profile. Genotype rejection and commands below describe the historical Combine-only stage; use that stage binary for its historical rejection assertion.

Base 28cc805b. The existing `CombineGVCFs --rust-experimental true --rust-input-mode rust-pair` now accepts exactly one checked overlapping-paired SNP producer plus one covered reference producer, plain input/output only. Default inputs, scientific calculations, Genotype and compressed output are unchanged.

## Implementation and first difference

The overlapping source has its own immutable schema, shape and merged source:

```
##source=gatk-rust-overlapping-paired-snp-development-v1
##source=gatk-rust-native-combine-overlapping-snp-dev-v1
```

The first is Caller input; the second is Combine output. Existing nonoverlap producers retain their original schema/source. Full declarations, reference bases/contig, samples, one heterozygous SNP, vectors, depths, continuous coverage and covered reference at the site are checked through the shared merger. No BAM, Broad merged output or expected result is used to calculate the merge.

Before implementation, the installed previous binary rejected both orders with the source contract error; [baseline evidence](overlap-combine-before.json) includes independently run Broad results. Initial new dispatch then exposed a genuine additional boundary: the sparse input had AD6,6,0 and DP12, and its correctly serialized small-group RankSum hit an old non-SNP guard (`small-group indel annotation contract unsupported`). [First difference](overlap-combine-first-difference.json) retains that failed attempt. The correction permits this SNP shape to reuse the existing count-derived exact small-group rank bound. Missing/out-of-bound values still fail. No statistical formula or probability threshold changed.

These are structural source contracts, not cryptographic proof of BAM provenance. A VCF alone cannot authenticate whether a caller really observed overlap. Unknown/duplicate/mixed labels are rejected, but a deliberately relabeled otherwise-valid file is not proven authentic. The tests use actual Rust Caller outputs from audited synthetic BAMs, never relabel them to obtain success.

## Fresh installed comparison

All data are artificial and non-pathogen. The sparse agreeing input deterministically retains three REF/REF and three ALT/ALT complete fragments from the prior synthetic BAM (12 observations at the SNP). The conflict input retains the prior 30 fragments with six conflicting pairs. Their BAMs are written and hashed separately; no gVCF record is fabricated. Each has fresh independent Broad 4.7.0.0 Caller and Combine runs. Rust Caller and Combine are executed with empty PATH from a separately installed binary.

| Case | Variant Caller rows | Reference Caller rows | Combine variant-first / reference-first |
| --- | --- | --- | --- |
| Sparse agreeing overlap | 10 | 20 | 25 / 25 |
| Conflict-quality overlap | 20 | 20 | 28 / 28 |

Every Caller and Combine data line matches the corresponding Broad run, including sample order, no-call merged GT, AD/DP/PL, INFO and reference-block END/splitting. HTSlib reads each merged Rust file. [Full evidence and commands](overlap-combine-results.json), 15.74 seconds.

Each case retains existing checks for missing/duplicate source, bad declaration, truncated PL, late invalid END, late truncation, wrong record REF, duplicate sample and existing output. Additional cases reject unknown source, mixed overlap/nonoverlap declarations, an actually changed FASTA base and an out-of-bound RankSum. Every rejected operation leaves no new output; the existing-output sentinel is unchanged. New merged sources remain rejected by installed Genotype, and CSI bundle requests remain rejected. No output or semantic support for those stages is implied.

195 library tests and strict Clippy pass. [Old nonoverlap paired Genotype](overlap-combine-old-genotype.json) still matches both orders (2.80 seconds); [native separated compressed three-step chain](overlap-combine-native.json) passes exact comparisons, 54 Rust CSI/54 Broad TBI queries, negative/publication checks (9.47 seconds). Those regressions used the first build of this stage; the final change only admits the additional small-group bound for the new overlapping SNP shape. Final library tests and Clippy cover the finished code.

## Reproduce

From the source checkout with existing synthetic fixtures and pinned jar:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-overlap-combine-new
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_combine.py \
 --fixture ../same-alt-low --case ../evidence/overlap-quality-differential-v2 \
 --reference-case ../evidence/public-forward-reference-v1 \
 --binary ../install-overlap-combine-new/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/overlap-combine-new
```

Use a new output directory. The wrapper reuses `check_paired_combine.py`, checks the original BAM/jar hashes, and stores all commands/results. `$ROOT` in committed JSON is the checkout parent. `--expect-blocker` records the old binary's admission failure without declaring success. The older Caller-only test no longer asserts that Combine must remain blocked; this new test owns that contract.

Typical installed merge, using actual Caller files:

```sh
../install-overlap-combine-v2/bin/gatkrs CombineGVCFs \
 --rust-experimental true --rust-input-mode rust-pair \
 -R ../same-alt-low/ref.fa -V OVERLAP.g.vcf -V REFERENCE.g.vcf \
 --create-output-variant-index false -O NEW.g.vcf
```

No arbitrary paired shape, mixed event, ploidy, larger resource budget or species-specific behavior is added. Local code/docs and replay-verified patch only; no raw fixture in the patch, push, upload or deployment.
