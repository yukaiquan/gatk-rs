# Installed region merge → genotype CSI bundles

`CombineGVCFs --rust-region-input true --rust-output-bundle CSI` explicitly publishes one new Linux directory containing `merged.g.vcf.gz` and `merged.g.vcf.gz.csi`. It reuses the same staging, index generation/validation and no-replace directory publisher as GenotypeGVCFs. No genotype, merge or annotation algorithm changes are involved.

```sh
cargo install --path . --locked --root /your/new/install
/your/new/install/bin/gatkrs CombineGVCFs \
  --rust-experimental true --rust-region-input true \
  -R ref.fa -V A.gvcf -V B.gvcf \
  --rust-output-bundle CSI -O merged_bundle

/your/new/install/bin/gatkrs GenotypeGVCFs \
  --rust-experimental true --rust-indexed-reference true \
  --rust-index-format CSI -R ref.fa \
  -V merged_bundle/merged.g.vcf.gz \
  --rust-output-bundle CSI -O final_bundle
```

The second independently launched command consumes the actual BGZF/CSI from the first. Its output is `final_bundle/final.vcf.gz` and `final_bundle/final.vcf.gz.csi`. `--rust-index-format CSI` chooses the **input** sidecar; `--rust-output-bundle CSI` chooses the **output** publication contract. Do not supply `--create-output-variant-index` with a bundle. Existing single-file callers, including the `--create-output-variant-index false` path, are unchanged and still do not automatically create an index.

## Exact scope

Combine bundle mode requires the already validated original-producer, plain bcftools single-window two-sample inputs and `--rust-region-input true`. Reference, FAI, dictionary and existing full reference validation remain mandatory; this pipeline is limited to one short contig (Combine's 4,096-base cap), one heterozygous SNP contributor and one reference sample, and the existing bounded region evidence contract. It is not a general gVCF merger or a long-chromosome production claim. Three/four/five-sample, rust-pair, unknown producer, compressed region input, input CSI and other combinations remain rejected in this new Combine mode. Other existing modes are unaffected.

All content is computed/validated before staging. The BGZF file and index are created in a private directory, the generated CSI is checked, and the directory is published with Linux no-replace rename. Ordinary failures remove the unpublished stage. Existing files/directories/symlinks and output-name sidecars are not replaced; concurrent publication has one winner. This gives atomic directory visibility, not crash-durable transactions or guaranteed cleanup after termination/filesystem failure. The parent directory must be trusted. Genotype validates the selected CSI structure and fully scans data; this is not indexed seeking or proof of arbitrary preexisting index freshness.

## Installed evidence

A new standard locked Cargo installation was tested from `/tmp` with empty PATH. Only existing approved frozen natural-producer region gVCFs and original 4.7.0.0 expected rows were used, in both SR and RS orders. No BAM was read, no Caller/Java was run, and no source data was rewritten.

- Two complete installed chains: all five merged rows and the final VCF row match the original in each order.
- Forty-eight HTSlib queries, always with the exact `.csi` path, cover SNP, reference block boundaries and empty intervals, including both race-winning outputs.
- Twenty-seven guards cover invalid combinations/producers, late malformed input, existing targets/sidecars, ordinary write failure, damaged CSI/BGZF, conflicting TBI, and races at both stages.
- Default plain region merge remains identical and produces no index.
- Shared publisher unit tests inject failure after VCF creation, after partial index creation, and invalid generated CSI for **both** merged and final bundles. These are in-process fault-injection tests, not claims that disk failure was forced at the CSI write in the installed command.
- Existing installed three/four/five-sample Genotype bundle regression passes 120 bundles plus three race winners, 246 CSI queries and 154 guards; no sample or statistical scope changes. Cargo all-targets passes 675 tests, six ignored; Clippy and formatting pass.

Reproduce with the repository's saved fixture data and pysam/HTSlib test environment:

```sh
upstream/csi-oracle-venv/bin/python scripts/combine_region_bundle_audit.py \
  --bin /your/new/install/bin/gatkrs --out tests/work/new-region-bundle-audit
```

[Results, input/binary hashes and query rows](combine-region-bundle-results.json). Runtime Rust commands need neither Python nor Java; Python/HTSlib are independent test drivers. Existing licenses and producer attribution remain unchanged.

Later extension: the separately validated [four/five-sample cohort bundle](COMBINE-COHORT-CSI-BUNDLE.md) reuses this publisher. Region restrictions and defaults above remain unchanged.
