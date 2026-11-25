> Current extension: the same explicit flag also accepts the separately validated two-contributor insertion contract. See [current one/two-contributor selection and installed evidence](DUAL-INSERTION-CLI.md). The single-contributor evidence below remains historical and applicable to that branch.

# Explicit single-base insertion GenotypeGVCFs (experimental)

```sh
# Plain saved merged gVCF -> new ordinary VCF
gatkrs GenotypeGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V merged.g.vcf -O new-final.vcf \
  --create-output-variant-index false

# Same input -> one new directory containing final.vcf.gz and final.vcf.gz.csi
gatkrs GenotypeGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V merged.g.vcf -O new-final-bundle --rust-output-bundle CSI
```

The existing independent merged reader and insertion model from [MERGED-INSERTION.md](MERGED-INSERTION.md) are reused; no duplicate inference implementation. This explicit mode accepts the previously checked original CombineGVCFs schema or native Rust merge schema, selected by unambiguous producer metadata and then validated completely. It does not reconstruct or read single-sample producer files. Source identity is not rewritten.

## Exact bounds

* Plain local `.g.vcf` or `.gvcf` input only; no compressed insertion input or input CSI option in this mode. A saved developer artifact ending in `.vcf` may be copied byte-for-byte to `.g.vcf`; this changes only the path, not the schema or evidence.
* Two sorted distinct samples; one heterozygous insertion contributor, one positive-depth reference sample; exactly one real variant and contiguous validated reference blocks.
* One ACGT reference contig, at most 4096 bases, existing small-file budgets. REF is one reference base, concrete ALT is two ACGT bases beginning with REF, inserted base different from the anchor, followed by `<NON_REF>`. This restricted allele-shape test is not a general repeat-context normalization algorithm.
* Existing depth, likelihood cardinality, annotation consistency, producer/header and confidence guards remain. No deletion/star, longer insertion, repeat-anchor insertion, second contributor, extra site or zero-depth admission.
* No combination with indexed-reference, rust-pair, three-sample or cohort modes. Without `--rust-single-insertion true`, existing SNP profiles still reject insertion input. Other existing options and biological limits do not expand.
* Output is plain `.vcf` with explicit automatic-index disabling, or the explicit CSI directory bundle. Standalone compressed output is deliberately not enabled for this new profile. Unknown/duplicate flags and other output extensions fail.

The existing CSI publisher completes and validates BGZF and CSI inside a private sibling directory, then publishes one Linux directory without replacing anything. It is the same publisher used by previously verified SNP modes; no separate two-file atomicity claim is made. Ordinary errors clean private intermediates; abrupt termination can leave a private stage and crash durability is not promised. Existing output files, sidecars and directories are protected. Parent directories should be trusted.

## Installed evidence

A fresh locked Cargo install runs from `/tmp` with empty PATH. Eight complete final-data-row comparisons cover **one frozen native insertion fixture**, two original input orders, original/Rust saved merge schemas, and plain/bundle outputs. They are execution combinations, not eight distinct variants. All fields match frozen GATK 4.7.0.0 rows. Headers retain truthful producer differences and are not claimed byte-identical.

Twenty HTSlib queries explicitly name each generated CSI, including empty ranges and the concurrent winner. Forty guards cover existing output, incompatible profile/transport options, missing explicit experiment/insertion flags, bad allele shapes/REF, malformed AD/PL/SB/MQ, unknown INFO, late corruption, write errors for both publication paths, sidecar protection, concurrent one-winner publication, and an unchanged old SNP result. Existing shared publisher tests retain index-failure rollback coverage. No Java, Python or external tools are runtime dependencies of gatkrs; Python/HTSlib are independent audit drivers.

Only retained approved gVCF/merged/final files and prior rejection copies were read. Their hashes and complete frozen rows are verified. No BAM/Caller, new biological fixture, multiple-site or previously restricted experiment was run. [Exact evidence](genotype-insertion-cli-results.json).

```sh
cargo install --path . --locked --root /your/new/install
upstream/csi-oracle-venv/bin/python scripts/genotype_insertion_cli_audit.py \
  --bin /your/new/install/bin/gatkrs --out tests/work/new-insertion-cli-audit
```

The audit requires retained approved fixtures; it does not regenerate them. General INDEL calling/genotyping, deletion/star handling and additional insertion contexts remain unverified at this entry. Existing licenses and upstream attribution are unchanged.

Validation: Cargo all-targets passed 675 tests (seven fixture-dependent tests ignored); Clippy with warnings denied, formatting and command inventory checks passed.
