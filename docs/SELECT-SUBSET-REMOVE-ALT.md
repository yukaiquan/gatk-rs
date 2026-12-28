# SelectVariants: bounded removal of unused ALT alleles

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current update: [FT/no-call/ALT-removal combinations](SELECT-SUBSET-COMBINATIONS.md) supersede the earlier one-ALT, FT-combination and missing-GT removal restrictions below. Historical evidence is retained.

Baseline private main `0065430`. The formal sample-subset command now accepts `--remove-unused-alternates [true|false]`. Default false preserves the released retained-ALT behavior. True is limited to fully called selected diploid genotypes and records without FORMAT/FT; other existing plain-VCF,2–128-sample, one/two-ALT SNP, known-field and proper-subset constraints remain.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn A --remove-unused-alternates \
  --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

The option requires `-sn` in this implementation. Selected no-call/partial-call GT and FT-bearing records explicitly reject when true, even if a particular row would retain all ALT. False continues to support the existing no-call and FT contracts. No no-call conversion or BAM/joint integration is added.

## Verified mapping

Used ALT are determined by selected GT and remain in original ALT order. REF is always kept. Every input sample/record is validated before filtering or publication, including unselected malformed arrays.

When the allele set shrinks:

* GT indices remap to retained indices; phase and allele order are preserved, without reassignment based on PL.
* AD selects retained REF/ALT entries.
* PL selects diploid entries `b*(b+1)/2+a` for retained original allele indices `a<=b`, then subtracts the selected minimum.
* If original GQ and PL both exist and at least one ALT remains, GQ is the difference between the two smallest projected PL values, capped at99. Missing GQ is not fabricated; without PL, GQ is preserved. When only REF remains, original GQ is preserved rather than recomputed.
* AC/AF are recomputed for retained ALT. Requested AC_Orig/AF_Orig are projected in the same order; AN_Orig/DP_Orig are preserved. With only REF, ALT becomes `.`, AC/AF are omitted, and existing requested AC_Orig/AF_Orig become `.`. AD has one entry and PL becomes0 when present. The record is not silently dropped.

If every ALT remains, PL and GQ are not normalized/recomputed: existing values remain unchanged. Type/allele restrictions still act on the original site, verified with SNP inclusion and biallelic restriction on two-ALT inputs.

For original `REF=A,ALT=C,G,AD=3,5,7,PL=60,40,20,30,10,0,GQ=73`:

| Selected GT | ALT | GT | AD | PL | GQ |
|---|---|---|---|---|---|
| 0/0 | . | 0/0 | 3 | 0 | 73 |
| 1/1 | C | 1/1 | 3,5 | 40,20,0 | 20 |
| 2\|0 | G | 1\|0 | 3,7 | 60,30,0 | 30 |

The full differential also exercises0/1,0/2,1/2,2/2,1/0, flat/nonzero-minimum PL and swapped ALT/input/request ordering. This is allele projection, not a new genotype caller.

## Validation

```sh
python3 scripts/select_subset_remove_audit.py --out tests/work/remove-fresh
python3 scripts/select_subset_remove_audit.py \
  --reuse tests/work/remove-fresh --out tests/work/remove-repeat
```

[Recorded complete outputs](select-subset-remove-results.json):30 original GATK4.7.0.0 CLI comparisons match261 data rows, sample headers and complete metadata lines (metadata order ignored). Seven ordinary synthetic inputs cover full fields, swapped ALT/columns, absent PL/GQ, GT-only, absent INFO and biallelic records. Four main configurations cover single/multiple selected samples, original-count flags and explicit false, plus two independent filter interactions. Rust runs with empty PATH; Java is only an independent oracle.

22 fresh/existing-output guards cover selected partial/no-call GT, invalid allele indices, malformed unselected PL (also behind a filter), third ALT, invalid INFO arrays, FT combination, duplicate/invalid option and use without sample selection. Failure preserves old outputs and leaves no partial/temp file. Successful replacement remains the formal command's existing behavior.

All existing regressions pass:27 FT comparisons/26 guards;24 retained-two-ALT comparisons/38 guards and two original diagnostics (their selected partial/no-call rows remain unsupported);17 larger-cohort comparisons/32,832 rows and20 guards;26 FORMAT comparisons/36 guards;43 GT/DP comparisons/37 guards;13 synthetic sample edges;20 safety cases;64 NON_REF comparisons/9 guards;36 indel-size comparisons/12 guards.487 Rust tests pass, six ignored; strict Clippy/fmt pass.

## Limits and provenance

Not supported in true removal mode: selected partial/no-call genotypes, any FORMAT/FT field, no-sample-subset operation, more than two ALT, indels/symbolic alleles, other INFO/FORMAT annotations, or general genotype reassignment. Input ALT=. is still outside the existing SNP-input contract even though removal may produce it. These restrictions fail explicitly instead of returning partially correct results.

Pinned original JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; [source provenance](select-variants-source.json). New Rust code and ordinary synthetic fixtures independently authored; existing Apache-2.0/HTSJDK MIT notices retained. No new dependencies, copied upstream implementation or biological datasets. Both pending BAM/joint integrations and other repositories unchanged.
