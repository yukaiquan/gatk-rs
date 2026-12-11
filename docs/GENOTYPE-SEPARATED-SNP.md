# Restricted separated two-SNP joint genotyping

The installed `GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair`
now accepts `gatk-rust-native-combine-separated-dev` through its own producer
profile. This does not alias shared-read phase metadata or change defaults.
The original plain contract (and the subsequent explicitly associated
[BGZF/CSI transport](SEPARATED-COMPRESSED-INPUT.md)) requires two diploid samples,
two biallelic SNPs at least 250 bases
apart, the same heterozygous contributor at both sites and covered reference
projection are accepted. Other mode combinations remain rejected.

Validation reads the complete merged stream before output, checks its exact
header, sorted distinct sample columns, all REF bases and contiguous block
coordinates, reference END/PL/DP/GQ, alleles, AD/DP/SB consistency, PL projection,
site counts and contributor identity by sample column. No PGT/PID/PS fields or
phased genotype are admitted by this profile. Existing joint calculations are
reused unchanged; no frozen answer or Broad final file enters Rust computation.

This is structural and semantic validation, not cryptographic sample identity:
a consistent renaming of sample labels cannot be detected without external
identity evidence. The tests reject duplicate columns and a changed contributor
between sites, not arbitrary coherent relabeling.

## Actual same-input Broad 4.7.0.0 differential

All reads/reference are artificial and non-species-specific. The test regenerates
the covered reference BAM from locked artificial geometry and runs both Callers,
then each program consumes its own actual output. Broad is freshly run for both
sample input orders. Rust executes with an empty PATH.

* Caller: 33 variant-track and 29 reference-track records match Broad.
* Combine: both orders have 33 identical complete data lines.
* Independent Genotype: both orders have two identical complete data lines,
  including coordinates, alleles, QUAL, all INFO, GT/AD/DP/GQ/PL and order.
* Final GT is unphased; PGT/PID/PS are absent, as in actual Broad output.
* Late invalid END, duplicate sample columns, changed contributor, incorrect
  REF, fake phase FORMAT, extra event, missing source and changed reference
  sequence reject with no final file. Existing output is unchanged and omitted
  experimental flag still refuses.
* Strict all-target Clippy passes. Only the new producer enum variant has the
  same narrow dead-code annotation as the installed-only existing variants:
  the older developer example intentionally does not construct it.

Shared-read unphased/trans (24 merged and two final records, both orders) and
single-SNP (22 merged and one final record, both orders) old chains passed
against fresh Broad. They are rerun separately, not counted
as proof for arbitrary multi-site inputs. No compressed output/input expansion,
multiallelic, mixed event or general multi-interval compatibility is claimed.

## Repeat

Use a new result directory; missing/changed fixtures fail their hash checks.
The previous before-change rejection remains saved independently.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-separated-genotype"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_genotype.py \
 --case "$ROOT/evidence/separated-admission-replay-v2" \
 --binary "$ROOT/install-separated-genotype/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/separated-genotype-replay"
```

Exact commands, source and binary hashes, full data comparisons and errors are
saved in results.json. See [merge scope](COMBINE-SEPARATED-SNP.md).
