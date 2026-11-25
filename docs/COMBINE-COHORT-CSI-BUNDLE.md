# Four/five-sample installed Combine → Genotype CSI bundles

The already validated `--rust-cohort-size 4` and `5` Combine profiles can now select `--rust-output-bundle CSI`. This reuses the same merged-file directory publisher as the region profile, without changing merging, likelihoods, annotations or resource limits. Genotype independently opens the actual merged BGZF/CSI in a second process.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-cohort-size 4 \
  -R ref.fa -V A.g.vcf -V B.g.vcf -V C.g.vcf -V D.g.vcf \
  --rust-output-bundle CSI -O merged_bundle

gatkrs GenotypeGVCFs --rust-experimental true --rust-cohort-size 4 \
  --rust-index-format CSI -R ref.fa \
  -V merged_bundle/merged.g.vcf.gz \
  --rust-output-bundle CSI -O final_bundle
```

For five samples use `--rust-cohort-size 5` at both stages and add the fifth `-V` to Combine. Outputs are `merged_bundle/merged.g.vcf.gz{,.csi}` and `final_bundle/final.vcf.gz{,.csi}`. Each directory must be new. Do not supply `--create-output-variant-index` in bundle mode. The existing single-file path still requires `--create-output-variant-index false` and creates no automatic sidecar.

Input and output index choices remain independent: ordinary plain inputs need no input index option; standard BGZF inputs use TBI by default, or explicitly `--rust-index-format CSI` when the inputs have only CSI. The output-bundle option does not silently switch input index interpretation. Input structures are checked and scanned, not randomly queried by Rust; arbitrary index freshness is not certified.

## Scope and publication

Only the existing short-reference, original-producer, positive-depth, single biallelic SNP four/five-sample profiles with one/two same-ALT heterozygous contributors are admitted. No three-sample Combine bundle, compressed three-sample input, rust-pair or mixed region/cohort profile was opened. Unknown producers, invalid counts and duplicate samples remain errors. Previously supported region output and all defaults are unchanged.

The shared publisher creates BGZF and native CSI in a private stage, validates the generated index, and publishes one Linux directory with no-replace rename. Ordinary failure cleans the stage; races have one winner and never replace an existing result. This is atomic visibility, not a power-loss/fsync durability guarantee. Parent directories must be trusted. The previously tested index-write/partial-index/invalid-index failure hooks apply unchanged because this is the same function.

## Installed verification

A fresh locked Cargo installation was run from `/tmp` with empty PATH. Only existing, hashed, approved frozen native gVCFs and original complete rows were used; compressed input variants are lossless physical compression, not data or producer rewrites. No Java, Caller or BAM was run.

Ten complete two-process chains cover four/five samples, one/two contributors, forward/reverse sample input order, plain and explicit CSI input, plus one TBI case per cohort size. Every merged and final data row equals its frozen original counterpart; source metadata stays truthful. All generated input indexes and both output CSI sidecars were queried through HTSlib with explicit index paths: **147 queries**, including whole tracks, SNP overlaps and empty ranges, plus race winners. This does not claim all metadata bytes are identical to the original producer.

**40 guards** cover existing outputs, invalid index flags/profile combinations, counts, duplicates, unknown producer, late malformed input, missing explicit CSI selection, unchanged three-sample compression rejection, damaged/conflicting sidecars, write failure and independent races at each output stage. Four plain default merges remain row-identical and produce no sidecars.

The existing installed region chain also passes both orders, 48 queries and 27 guards. Cargo all-targets passes 675 tests with six ignored; Clippy and formatting pass. [Exact rows, queries and hashes](combine-cohort-bundle-results.json).

```sh
cargo install --path . --locked --root /your/new/install
upstream/csi-oracle-venv/bin/python scripts/combine_cohort_bundle_audit.py \
  --bin /your/new/install/bin/gatkrs --out tests/work/new-cohort-chain-audit
```

Python/HTSlib are test drivers only. No runtime fallback or new biological capability is introduced, and no other repository is modified.
