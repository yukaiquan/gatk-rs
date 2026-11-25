# Independent GenotypeGVCFs slice: explicit zero-depth evidence

Baseline: private main `8cadac0`, pinned GATK 4.7.0.0. This increment uses only already-saved, previously approved abstract synthetic VCF/gVCF files. No new BAMs, HaplotypeCaller runs, CombineGVCFs oracle runs, paired writing, multi-site BAM integration or rejected flat-tail-overlap supplemental test were performed. Java runs only independent GenotypeGVCFs comparisons; Rust executes with empty PATH.

## Observed distinction

Copies of the same saved merged gVCF isolate the second sample's evidence. They are diagnostic edits, explicitly separate from untouched original-producer inputs. The first sample remains unchanged. Whole original output rows and actual Rust projection/model observations are recorded in [results](joint-zero-depth-results.json).

| Second sample evidence | Original final sample | AC / AN | QUAL / QD |
|---|---|---|---|
| Explicit DP=0, GQ=0, six flat PLs | `./.` with no AD/DP/GQ/PL | 1 / 2 | 458.41 / 19.10 |
| Entire sample absent | `./.` with no AD/DP/GQ/PL | 1 / 2 | 457.64 / 19.07 |
| Positive DP=12, flat PLs, GQ=0 | `./.:12,0:12:0:0,0,0` | 1 / 2 | 458.41 / 19.10 |
| Positive DP=12, low-confidence reference PLs | `0/0:12,0:12:1:0,1,40` | 1 / 4 | 458.04 / 19.09 |

Thus missing GT alone is not missing evidence. An untyped `./.` with informative positive-depth PLs can become called; positive-depth flat PLs retain sample fields but no called alleles; explicit flat DP0 remains in AF inference but loses projected fields. Changing only the input zero-depth GT to `0/0` does not change the original final output. Missing PL and inconsistent nonflat DP0 are separate diagnostics: original may discard evidence, but the bounded projector refuses them. Their behavior is not generalized into admission.

The diagnostic INFO/DP is intentionally left unchanged while sample fields vary, so those copies are not evidence that inconsistent native records are supported. Six well-defined diagnostic states match original QUAL and sample projection; two unverified field combinations are explicitly rejected by the projector. No sample borrows another sample's depth, likelihoods or allele counts.

## Minimal implementation and admission

Only `native_joint_profiles_dev snp REF.fa A.g.vcf B.g.vcf NEW.vcf` opts into the new model branch, after the existing strict original-producer merge validator. Routing examines evidence before inference; it never retries another algorithm after failure. The profile requires exactly one biallelic SNP, two diploid samples, exactly one canonical zero-depth reference sample and one called heterozygous contributor. Zero evidence must carry DP=GQ=MIN_DP=0, six zero PLs, no AD/SB contribution, and the merge's untyped GT. Missing/malformed fields are not defaulted to zero.

The existing posterior model consumes the explicit zero PLs unchanged. Projection emits only `./.` for that sample; annotation collection excludes it rather than substituting artificial positive depth. QD reuses the shared depth calculation on the actual called contributor, ExcessHet uses its projected PL, and AC/AN/AF/MLEAF use the actual called alleles. High QD >=35, low-confidence sites, positive-depth flat site evidence, missing samples and wider/multi-site zero-depth shapes remain unsupported.

The default shared model flag is false. Existing caller, Rust-producer, cohort and other example APIs continue to require their previous positive-depth contracts. No public `gatkrs GenotypeGVCFs` CLI was registered, no BAM flow added and no license/dependency changed. Existing model provenance is in `joint-oracle/site-qual/README.md`, `native-gvcf-oracle/DEPTH-ANNOTATIONS.md` and the project attribution files.

## Whole records, regressions and safety

Eight fresh original GenotypeGVCFs comparisons use the four saved native families in both input orders: covered reference, zero reference depth, internal gap and doubled-depth gap. Untouched producer-file hashes match the previous acceptance record. Every final VCF data row, including all INFO and FORMAT fields, is exact; this newly repairs the six DP0 refusals while retaining the two positive-depth results. Headers remain truthfully different, not byte-identical GATK provenance.

Eight state diagnostics and 40 actual-entry protections cover existing destinations and sidecars, missing/uncalled producer states, inconsistent zero PL/GQ, positive-flat long reference blocks, late malformed records, both orders and preexisting outputs. Failures publish no partial result and preserve existing files. The older core acceptance script's expected joint result is updated to the new behavior, but that script was **not rerun**, because this increment deliberately does not regenerate BAM/caller artifacts.

[Regression](joint-zero-depth-regression.json): 24 previous independent SNP/insertion/deletion/deletion-over-SNP file-mode comparisons and 24 no-overwrite checks pass against hash-verified stored pinned-original rows; those older original commands were not rerun. [Rust checks](joint-zero-depth-tests.json): 533 all-target tests passed, 6 ignored, Clippy with warnings denied and formatting passed. One new model-boundary test is compiled in multiple example targets; test-count growth is not a count of independent capabilities. It verifies default rejection is unchanged, explicit zero inference/projection, absent/flat/inconsistent input refusals and high-QD rejection.

## Reproduce without generating caller inputs

```sh
./scripts/cargo-local build --locked --example native_joint_profiles_dev \
  --example site_qual_dev --example joint_genotype_projection_dev
python3 scripts/joint_zero_depth_audit.py \
  --fixture tests/work/core-acceptance-native \
  --saved tests/work/core-tail-final --out tests/work/joint-zero-recheck
```

The audit requires the saved synthetic artifacts and pinned original JAR. It fails if they are missing or hashes differ; it does not silently regenerate them. Ordinary use of the existing file-mode command needs only its compiled Rust binary and accepted files.

Still not implemented: unrestricted joint gVCFs, general missing/untyped producer admission, arbitrary positive-depth flat evidence, high-QD zero-depth combinations, general ploidy/variant types and a production CLI. The previous separately blocked supplementary test remains unexecuted and is not worked around here.
