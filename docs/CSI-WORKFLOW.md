# CSI-only full scans and atomic streaming workflow

Linux `RustVcfWorkflow --rust-stream-output true --rust-index-format CSI` publishes exactly `selected.vcf.gz`, `selected.vcf.gz.csi`, `alleles.tsv` and `run.txt`. It does not produce a TBI alongside CSI. Default mode and default index format remain TBI. CSI without explicit streaming is rejected.

```sh
./target/debug/gatkrs RustVcfWorkflow -V cohort.vcf.gz -O new-results \
  --sample A --sample C --rust-stream-output true --rust-index-format CSI \
  --show-filtered --include-id
```

Plain VCF input or standard BGZF with exactly one adjacent readable TBI/CSI is accepted within the existing VCF selection contract. A dangling index symlink counts as present and fails if unreadable; both sidecars are an error, even if one is valid. An incorrectly named or encoded sidecar is not reinterpreted as another format. No automatic choice of the newest index is made.

`SelectVariants`, `VariantsToTable`, `VariantFiltration` and `ValidateVariants` opt into CSI-capable full scans through `--rust-stream-output true`. For ValidateVariants this is a reader option: it still writes no file. Default readers retain their earlier TBI behavior. Streamed table/validation now use strict complete BGZF traversal, including terminal EOF and CRC checks. Plain streaming suffixes must be `.vcf`; compressed ones must be `.vcf.gz`.

The workflow uses the chosen CSI format for the optional genotype-filter intermediate as well as the selected output, and removes the temporary genotype VCF and CSI before publishing. Existing DP/GQ genotype policies, optional downstream no-call conversion, interval selection and resource limits remain in effect. Existing streaming exclusions (site expressions, known-sites, genotype filtration combined with ALT removal) remain unchanged. This milestone validates ordinary biallelic synthetic SNP workflows; it adds no allele transformation or caller functionality.

## What structure validation means

The CSI reader accepts BGZF-compressed VCF CSI with min_shift 14 and depth 0–8, the standard VCF auxiliary configuration, unique printable reference names, valid bin identities and nondecreasing valid chunk ranges. It handles the optional statistics pseudo-bin and optional no-coordinate count. Negative/hostile lengths, incomplete CSI structures or BGZF members, invalid auxiliary fields, duplicate bins/names, trailing decoded data and CRC errors reject. A complete CSI may omit the final empty BGZF EOF member, matching the tested HTSlib behavior; this is distinct from streamed source VCFs, which require that terminal member. Sidecar metadata errors other than NotFound are propagated, not treated as absence. Limits: 64 MiB decoded index, 100,000 references, 8 MiB names, 1–1024 bytes/name, 1,000,000 total bins and 2,000,000 chunks.

These readers always scan the source. They do not seek using CSI, compare virtual offsets to source bytes, require source/index dictionary identity or certify freshness. A deliberately stale but structurally valid CSI is accepted and the source data determine output; this is tested and disclosed. The generated output CSI is built from the staged output and retains the earlier exact disk-backed source recheck before publication.

The shared parser still limits POS/END to signed 32-bit positive coordinates (maximum 2,147,483,647). The explicit CSI builder now uses [structure and input-byte budgets](CSI-CAPACITY.md) instead of a fixed record count; default TBI retains its 1,000,000-record limit. Line/header, sample width, field expansion and allele limits remain those of each stage. Arbitrarily large CSI geometry does not expand those contracts.

## Verification

Only abstract synthetic final VCF inputs were used. Two contigs contain records immediately below, at and above 2^29, at 800 million and at 1.5 billion coordinates. The test constructs corresponding low-coordinate inputs with the same alleles/genotypes and independently specified coordinate mapping.

Two complete low-coordinate chains (genotype filtering off/on) match pinned GATK 4.7.0.0 decoded VCF and TSV bytes. Four long-coordinate chains (plain input or HTSlib CSI-only BGZF, filtering off/on) match the independently mapped complete original outputs. These long results are a Rust extension: original CSI rejection was established in [VCF CSI generation](VCF-CSI.md), not hidden by claiming original long-coordinate parity.

72 actual HTSlib hit/empty queries read the generated CSI output. Native CSI output is then read by standalone table/validation and a second workflow. Boundary/empty intervals yield two/zero records. Both ordinary and long-coordinate sidecar ambiguity reject in streaming mode; ordinary default mode still uses TBI. Tests also reject wrong magic/configuration/geometry, truncation and index CRC failures; late malformed records and source terminal CRC errors never publish. An injected file-size error occurs in the late TSV stage and cleans all intermediates; existing directories remain unchanged and competing publishers yield one winner. A valid stale index demonstrates the limited association contract. Default non-streaming output still contains TBI and matches the original low-coordinate VCF.

[Acceptance report](csi-workflow-results.json) and [large default-stream regression](csi-workflow-default-regression.json). The latter reruns the preceding 250,000-record TBI/genotype workflow against the original. Cargo all-target tests: 491 passed, 6 ignored; Clippy and formatting passed. No runtime Java/Python fallback: native test processes use empty PATH.

```sh
./scripts/cargo-local build --locked
upstream/csi-oracle-venv/bin/python scripts/csi_workflow_audit.py --out tests/work/new-csi-workflow
python3 scripts/stream_genotype_audit.py --baseline tests/work/genotype-arrays-verified --out tests/work/new-csi-default-regression
```

Use fresh destinations; the audit reuses the prior purely synthetic genotype fixture and isolated pysam. No new dependencies or copied upstream code were introduced. [Existing CSI provenance and notices](vcf-csi-source.json) apply. Publication remains one Linux no-replace directory rename; ordinary failures clean staging, but power-loss durability, SIGKILL cleanup and concurrent source mutation protection after checks are not promised.
