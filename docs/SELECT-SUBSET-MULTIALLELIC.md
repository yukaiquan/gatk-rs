# SelectVariants: retain both ALT alleles during sample selection

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current removal extension: [fully called selected GT without FT](SELECT-SUBSET-REMOVE-ALT.md) is now supported. The historical removal diagnostics below still contain partial/no-call selected GT and remain outside that new scope.

Separate current extension: [biallelic FORMAT/FT](SELECT-SUBSET-FT.md). Two-ALT records with FT remain refused; this retained-two-ALT path is unchanged.

Baseline private main `16543fc`. The existing formal sample-selection path now accepts SNP records with one or two distinct single-base A/C/G/T ALT alleles, keeping every original ALT. Two-ALT records require Number=A INFO arrays of length2, AD length3 and diploid PL length6. The 2–128 input-sample, proper-subset, known-field and plain-VCF bounds remain.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn sampleB -sn sampleA --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

Do not add `--remove-unused-alternates`: that option remains unsupported, including its false form. The default retained-ALT path is the delivered feature.

## Verified retained-ALT behavior

* Original ALT order is retained, including when one/both ALT counts become zero. `C,G` and `G,C` have separate original comparisons.
* GT indices and phase stay unchanged, with0/1/2 and partial/complete no-call support. AC and AF are separately recomputed in original ALT order; AN counts all selected called alleles. Zero counts remain explicit array entries, including AF=0.00 for AN=0.
* AD and PL values/order remain unchanged. Six PL entries use the original diploid order00,01,11,02,12,22. No allele projection, likelihood normalization, genotype reassignment or GQ recomputation is introduced. Existing writer GQ99 capping and missing-value handling remain.
* Existing INFO/DP fallback and keep-original-ac/dp behavior continue. Original AC/AF arrays are preserved under the requested original-count keys.
* Single-ALT and double-ALT records can coexist in one input. Every record, selected or not, validates REF/ALT uniqueness, GT index range, INFO array lengths and AD/PL cardinality before filtering/publication.

Three ALT, repeated ALT, ALT equal to REF, indels, symbolic alleles and unsupported INFO/FORMAT are refused. More general multiallelic VCF processing is not claimed.

## Unused-ALT removal: separately observed, not enabled

The same original synthetic input with `REF=A`, `ALT=C,G`, `AD=3,5,7`, `GQ=100`, `PL=60,40,20,30,10,0` demonstrates that removal is not retained-ALT selection followed by column deletion:

| Selected GT | Original output ALT | Original GT | Original AD | Original PL | Original GQ |
|---|---|---|---|---|---|
| 0/0 | . | 0/0 | 3 | 0 | 99 |
| 0/1 | C | 0/1 | 3,5 | 40,20,0 | 20 |
| 0/2 | G | 0/1 | 3,7 | 60,30,0 | 30 |
| 1/2 | C,G | 1/2 | 3,5,7 | 60,40,20,30,10,0 | 99 |
| 2\|0 | G | 1\|0 | 3,7 | 60,30,0 | 30 |

These rows come directly from original4.7.0.0 commands, not expected-value stubs. Removing C remaps allele2 to1; removing G selects PL indices00,01,11 and subtracts20; GQ changes. Removing both ALT also removes AC/AF, changes Number=R/G lengths and yields a nonvariant record. A safe implementation needs separate validation of those projection, no-call, confidence and no-ALT branches before admission. This increment does not implement them. Two original-only diagnostic groups (both ALT orders) retain all exact outputs; Rust refuses before writing and preserves pre-existing output. The report deliberately marks them as diagnostics, not equivalence successes.

## Reproduction and evidence

```sh
python3 scripts/select_subset_multiallelic_audit.py --out tests/work/multi-fresh
python3 scripts/select_subset_multiallelic_audit.py \
  --reuse tests/work/multi-fresh --out tests/work/multi-repeat
```

[Full evidence](select-subset-multiallelic-results.json):24 retained-ALT CLI comparisons match244 complete data rows, sample headers and all metadata lines (ignoring metadata order only); two original-only removal diagnostics are distinct. Six ordinary synthetic VCFs cover2/3/128 samples,127 selected, reversed input/request ordering, ALT ordering, every diploid three-allele genotype, phase, partial/complete no-call, missing fields, original-count options and mixed single/double-ALT rows. Rust runs with empty PATH; Java is only the independent oracle.

38 failure checks run on fresh and existing outputs: out-of-range/haploid GT, short/long/partial/negative arrays, duplicate/REF/third/indel/symbolic ALT, wrong AC/AF cardinality, invalid AF, unknown INFO, hidden bad later rows and closed removal mode. Failure leaves no partial output/temp file and preserves old content; normal successful replacement semantics are unchanged.

All published biallelic regressions pass:17 larger-cohort comparisons/32,832 rows and20 guards (including exhaustive AC/AN),26 FORMAT comparisons/36 guards,43 GT/DP comparisons/37 guards,13 synthetic sample-edge cases,20 safety cases,64 NON_REF comparisons/9 guards and36 indel-size comparisons/12 guards. Existing legacy negative fixtures named multiallelic still reject because they carry scalar AC/AF or biallelic AD/PL inconsistent with their changed ALT; they are not evidence that valid two-ALT records remain unsupported.487 Rust tests pass, six ignored; strict Clippy/fmt pass.

Pinned GATK4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; [upstream source provenance](select-variants-source.json). Existing Apache-2.0/HTSJDK MIT notices preserved. New code and ordinary synthetic fixtures independently authored, no new dependencies or biological datasets. No changes to either pending BAM/joint integration or other repository.
