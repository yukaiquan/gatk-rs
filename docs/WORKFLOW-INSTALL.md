# Install and independently verify RustVcfWorkflow

Current command: `gatkrs`. [Fresh rename-era installation evidence](GATKRS-RENAME.md) verifies this spelling and CSI support; the older evidence linked below retains its historical command name.

Linux is the validated platform. No macOS CI or usable macOS executor was available for this milestone; publication remains Linux-only. No macOS implementation, host configuration changes or overwrite-prone rename fallback were added.

## Standard Cargo installation

From an authenticated checkout of the private repository:

```sh
cargo install --path . --locked --bin gatkrs --root "$HOME/.local/gatkrs"
"$HOME/.local/gatkrs/bin/gatkrs" RustVcfWorkflow --help
```

Use an existing standard Rust toolchain and native linker. The audited toolchain is Rust/Cargo 1.100.0; this is not a minimum-version promise. `--bin` installs only the main executable, not developer caller examples. Cargo's default installation profile is release. `cargo build --release --locked --bin gatkrs` is the build-only alternative. Neither command needs `scripts/cargo-local`, repository `.cargo` or `.rustup`. Empty caches require normal registry access. Do not add `--force` merely to replace an existing install; choose a new installation root when testing.

Runtime has no Python/Java dependency. It still uses the host executable loader/system libraries and requires the Linux filesystem's exclusive directory rename support. This is not a static or universally portable binary claim.

## Small runnable example

The checked-in [cohort](../tests/fixtures/workflow-demo/cohort.vcf) is wholly synthetic, has sorted sample columns, and contains two contigs, three samples and one/two-ALT SNPs. After installation, set `GATK_RS` to the absolute installed binary and `DEMO_SOURCE` to the absolute fixture directory. Run in a new directory of your choice:

```sh
GATK_RS="$HOME/.local/gatkrs/bin/gatkrs"
DEMO_SOURCE="/absolute/path/to/gatk-rs/tests/fixtures/workflow-demo"
mkdir workflow-demo
cd workflow-demo
cp "$DEMO_SOURCE/cohort.vcf" cohort.vcf

# Produce indexed BGZF using only the installed Rust executable.
# This synthetic example has QUAL=30; the filter marks no new records.
"$GATK_RS" VariantFiltration -V cohort.vcf -O cohort.vcf.gz \
  --filter-expression 'QUAL < 0.1' --filter-name BelowThreshold \
  -OVI false --add-output-vcf-command-line false
"$GATK_RS" IndexFeatureFile -I cohort.vcf.gz

PATH= "$GATK_RS" RustVcfWorkflow -V cohort.vcf.gz -O result \
  --sample z --sample a \
  --interval chr2:8-12 --interval chr2:10-21 --interval chr1:9-11
cmp result/alleles.tsv "$DEMO_SOURCE/expected.tsv"
```

The workflow accepts relative input/output paths outside the source checkout. The result contains compressed selected VCF, its TBI, the table and argument trace. Repeating the same output path fails without modifying it, including when the existing directory is empty. Read the [full contract](NATIVE-VCF-WORKFLOW.md): this is a bounded Rust extension, not complete GATK compatibility. Existing source/license notices apply.

## Reproduce the installation acceptance

First produce the pinned-original comparison fixture using the existing audit (Java/Python required only for auditing), then run:

```sh
python3 scripts/vcf_workflow_audit.py --out tests/work/install-original
python3 scripts/workflow_install_audit.py \
  --toolchain-bin /absolute/path/to/standard/rust/toolchain/bin \
  --baseline tests/work/install-original --out tests/work/install-audit
```

The audit uses `git archive HEAD`, so commit intended production changes before auditing them. It creates separate empty dependency/target directories, preserves network settings, rejects inherited Cargo config and compiler wrappers, and installs with standard Cargo. It then removes the exported source, build target and Cargo cache before running the installed binary from another working directory with environment `PATH=""`. Input fixtures are copied there; no runtime data path points into the original checkout. The audit controller still uses Python to compare results, but the executable and its stages never invoke Python/Java.

[Recorded evidence](workflow-install-results.json) includes source commit, compiler version, lockfile/binary hashes, 18 exact ordered original VCF/TSV comparisons, indexed validation and existing-result protection for each, three extra guards (empty directory, missing sample, missing parent), eight concurrent publish races, and the checked-in example. Original GATK was not rerun in this install audit: it uses the prior fresh 4.7.0.0 baseline. [Install log](workflow-install.log) records the actual cold dependency download and build. Existing compiler, OS, linker and network infrastructure were reused; this is not a fresh-toolchain/OS test, offline installation promise or bit-identical binary reproducibility claim.

No production Rust code or pending BAM/joint entry changed in this milestone. Ordinary failure cleanup and atomic visibility are preserved; sudden process termination or power loss is not covered by a durability guarantee.
