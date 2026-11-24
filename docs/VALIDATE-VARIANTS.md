# Bounded local ValidateVariants

This independent CLI checks two named categories after local VCF processing. It is not a full VCF schema validator or a complete GATK replacement. No reference sequence or dbSNP lookup is performed. Explicitly exclude both:

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust ValidateVariants -V selected.vcf -Xtype REF -Xtype IDS
# For standard BGZF: first create its adjacent native TBI, if absent.
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -Xtype REF -Xtype IDS
```

The validator itself writes no files. Success exits 0 with empty stdout and a bounded-scope stderr summary. Tested semantic ALLELES/CHR_COUNTS failures exit 2, identify category and locus. Unsupported CLI exits 1; malformed input can exit 3. Java log wording, timing and full exception parity are not reproduced. REF/IDS validation, `-R`, dbSNP, gVCF, intervals, output, warn mode, and excluding every category are rejected. One of ALLELES/CHR_COUNTS may additionally be excluded. `--do-not-validate-filtered-records [true|false]` skips semantic checks for filtered sites, but not format/scope guards.

## Exact scope

- Local plain VCF 4.0–4.2 or standard BGZF with structurally validated adjacent TBI. Full scan, not random access. No guarantee that a structurally valid index matches its data. No ordinary gzip/BCF/remote input/CSI. Decoded input budget 64 MiB; at most 128 uniquely named samples.
- Concrete uppercase A/C/G/T/N alleles, zero to two ALT, each at most 1000 bases. SNP and simple insertion/deletion cases tested. No star, symbolic allele or gVCF placeholder.
- Sample records require declared GT, GT-first unique fields from GT/FT/DP/AD/GQ/PL, explicit diploid GT, including phased, partial and no-call. FT supports PASS, dot or simple filter identifiers. Site-only and header-only inputs supported.
- ALLELES requires every ALT to occur in some called allele, including partial and FT-filtered genotypes. Site-only records skip this check.
- CHR_COUNTS checks present AC/AF cardinality; present AC and AN values must match called chromosomes in unfiltered genotypes. Partial called alleles count; filtered GT does not. Missing annotations are allowed. Site-only input checks cardinality but has no genotype counts to compare.
- As in the pinned original, AF value consistency with AC/AN is **not checked**. DP/AD/GQ/PL and unrelated INFO values are not semantically validated. Passing this command does not certify those fields, reference correctness, dictionary consistency or all header declarations. Canonical nonnegative integer AC/AN is required where counts are compared.

## Reproducible evidence

```sh
python3 scripts/validate_variants_audit.py --out tests/work/validate-fresh
```

Requires the pinned GATK 4.7.0.0 jar at `upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar`; its SHA256 is asserted. Java is an audit oracle only: Rust subprocesses run with empty PATH. Fixtures are generated ordinary synthetic records, with no biological sample or downloaded dataset. A new output directory is required. `--reuse` may reuse prior original cases only after matching their input hashes/arguments; compressed and pipeline oracle runs are still executed.

[Recorded evidence](validate-variants-results.json): 24 plain cases match original exit, empty stdout and semantic failure category; four compressed cases match exits/stdout. The actual Rust SelectVariants sample selection plus ALT removal → BGZF → native IndexFeatureFile → ValidateVariants chain succeeds; original ValidateVariants accepts that same Rust product. Nineteen rejection guards verify no file changes, including existing output sentinel, missing/bad index and corrupt final compressed block. A late semantic error is separately covered in the 24-case group. Full original stderr is retained as evidence, not claimed identical.

Reference behavior was checked against GATK ValidateVariants and bundled HTSJDK VariantContext. No copied upstream tests/data or new dependency. See NOTICE for Apache-2.0/MIT attribution. Pending BAM/joint integrations are unchanged.

[Regression summary](validate-variants-regression.json): ten existing SelectVariants audits rerun successfully, plus 487 Rust tests (six ignored), strict Clippy and formatting checks.
