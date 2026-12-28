# Bounded genotype filtration in the Linux streaming workflow

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Explicit `--rust-stream-output true` now supports the existing DP/GQ genotype comparisons in VariantFiltration and RustVcfWorkflow. The evaluator and record renderer are shared with the default path; default behavior and its 64 MiB output budget are unchanged.

```sh
cargo build --release --locked
./target/release/gatkrs RustVcfWorkflow \
  -V cohort.vcf.gz -O new-results --sample A --sample C \
  --rust-stream-output true \
  --genotype-filter-expression 'DP < 10' --genotype-filter-name LowDP \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name LowGQ \
  --set-filtered-gt-to-nocall true --show-filtered --include-id
```

Use a proper sample subset and an indexed standard BGZF input, or plain `.vcf`. Direct VariantFiltration accepts the same streaming switch with `-V`, `-O` and the two expression/name pairs above; no-call conversion belongs to the subsequent SelectVariants stage. Reference validation remains optional under the established workflow contract; without a reference REF is explicitly excluded, and IDS is not performed.

## Contract

Only existing scalar DP/GQ comparisons and default genotype policies are enabled. Input genotype filtering remains limited to 1–128 samples, biallelic SNPs and the previously supported anchored 1–20-base indels, and supported GT/AD/DP/FT/GQ/PL fields. This milestone's new whole-chain oracle fixtures are SNPs; it does not extend allele semantics. Existing FILTER labels and FT handling are preserved. Missing fields, phased/partial genotypes and array preservation reuse the existing renderer.

Site filter expressions, isHet (accepted since [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md)), policy inversion, explicit missing-value policies and known-sites are not enabled in this streaming slice. Genotype filtering combined with unused-ALT removal is explicitly rejected; trimming alone retains its earlier contract. This is not full JEXL support. Selection/table-only streaming can accept wider cohorts, but adding genotype filtration retains its independent 128-sample limit, including header-only files.

Stages remain genotype filtration → temporary native index → selection/no-call → final native index → validation → table. Each stage uses protected disk staging and bounded decode/write buffers. Private genotype files and their index are removed before publishing the four result artifacts. Input lines are capped at 1 MiB and accumulated filtration metadata/rendered records at 8 MiB. Existing index, dictionary, field and record budgets still apply; source indexes are not used for random seeking and structural checks cannot detect every stale index.

One Linux no-replace directory rename publishes the complete workflow. Ordinary errors remove temporary results; existing or racing targets are never replaced. Disk capacity is not reserved. This is not a guarantee of crash/power-loss durability or cleanup after SIGKILL.

## Evidence and reproduction

Only abstract, nonpathogenic synthetic VCFs were used. Java is a test oracle, not a runtime dependency. Every native acceptance invocation used an empty PATH. GATK 4.7.0.0 jar identity is recorded in the result report. Complete decoded filtered VCF, final VCF and TSV bytes were compared with the original chain, with command-line metadata disabled in both engines.

```sh
./scripts/cargo-local build --locked
python3 scripts/genotype_arrays_audit.py --out tests/work/genotype-arrays-verified
python3 scripts/stream_genotype_audit.py --baseline tests/work/genotype-arrays-verified --out tests/work/stream-genotype-verified
python3 scripts/stream_genotype_regression.py --baseline tests/work/genotype-arrays-verified --out tests/work/stream-genotype-regression
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Use fresh output directories. Four small chains cover plain/BGZF inputs and no-call off/on, missing DP/GQ, existing FT, multiple site FILTER labels, PASS and unfiltered records. The fifth chain contains 250,000 records: filtered VCF 95,653,417 bytes, final VCF 96,153,862 bytes and TSV 80,402,862 bytes. The measured debug Rust workflow took 43.87 seconds with peak RSS 9,344 KiB on this Linux host. These are one synthetic run's measurements, not general throughput or constant-memory guarantees. Three actual original indexed queries against native TBI output matched original indexed output.

Late malformed PL, terminal BGZF CRC failure, unsupported combinations, existing outputs and concurrent publishers all passed protection checks. Injected 4 MiB file-size failure occurred in VariantsToTable and left no published result or staging files; it does not claim a filtration-specific disk failure was injected. A downstream ALLELES validation failure also removed the private result. Twelve default-mode original comparisons remained byte-identical. The 129-sample header is rejected even without records. Cargo all-target tests: 489 passed, 6 ignored; Clippy passed.

Machine-readable evidence: [full chain](stream-genotype-results.json), [default/guard regressions](stream-genotype-regression.json). Existing upstream attribution and licenses remain applicable; no new dependencies or copied upstream code were introduced. No BAM/gVCF caller entrances are changed.
