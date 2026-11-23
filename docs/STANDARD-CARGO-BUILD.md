# Milestone 112: standard Cargo and isolated cold-build acceptance

The isolated `bounded_caller_dev` example builds using standard Rust/Cargo, without `scripts/cargo-local` or repository-local toolchain/dependency caches:

```sh
# On a machine with rustup and a native linker already installed:
rustup toolchain install 1.100.0 --profile minimal
rustup run 1.100.0 cargo build --release --locked --example bounded_caller_dev
# Equivalently, with that toolchain's bin directory on PATH:
cargo build --release --locked --example bounded_caller_dev
```

Use the resulting `target/release/examples/bounded_caller_dev` directly, following [the frozen developer contract](DEVELOPER-ENTRY.md). No Java/Python is needed by this executable; those tools are used only by validation scripts. It remains a developer example, not a registered main CLI or a supported HaplotypeCaller replacement.

## Reproduce the cold-build audit

`python scripts/cold_build_audit.py` tests the exact milestone-111 source tree. It:

1. Exports tracked source into a new temporary directory outside the repository. It checks that no `.cargo` configuration is inherited from ancestor directories.
2. Creates empty CARGO_HOME and RUSTUP_HOME, downloads fixed Rust 1.100.0 using the existing rustup bootstrap executable, and sets PATH to the newly installed toolchain plus system linker/tool directories. It does not copy the repository's installed toolchain, crate cache or target directory.
3. Runs exactly `cargo build --release --locked --example bounded_caller_dev` with a fresh target directory. Cargo downloads the lockfile dependencies from the normal registry; no source changes, vendoring or alternate registry is used.
4. Passes that compiled executable to `python scripts/developer_entry_audit.py --executable /absolute/path/to/binary`. Runtime subprocesses have an empty PATH and no Java/Python or test-adapter configuration. They operate on locally generated abstract synthetic BAM/FASTA and sidecars.
5. Independently decodes output VCFs and compares CHROM/POS/REF/ALT/GT/PL/GQ/AD with fresh GATK 4.7.0.0 results. Scan, native BAI and CSI runs, no-variant output, refusals and no-clobber checks use the same existing acceptance matrix. Historical acceptance evidence is restored byte for byte.

[Recorded results](cold-build-results.json) include the exact source tree, lockfile hash, compiler and Cargo versions, toolchain/build logs, executable hash and complete acceptance outcomes. The command and dependency downloads succeeded on this Linux x86_64 environment. Twelve valid calls and twenty refusals passed against six original GATK commands. The temporary source, caches and toolchain were removed afterward.

## What this does and does not prove

This is a cold installed-toolchain/dependency/target-cache test. It reuses the rustup bootstrap executable, host OS, native linker, network/proxy infrastructure and validation tools. It is not a clean OS image, a bootstrapped compiler, an air-gapped build, cross-platform certification or a guarantee of byte-identical binaries across paths/toolchains. Rust 1.100.0 is the tested version, not a claim about minimum supported Rust.

This environment permitted official toolchain and registry downloads under the normal approved execution path. An offline machine with empty caches cannot perform the same cold build. The script records nonzero exits or timeouts and does not silently switch to warm caches or alternate download endpoints. A separately prepared and audited offline dependency/toolchain distribution would be separate work.

No runtime source, dependencies, defaults, M5/reference semantics, gVCF support or registered CLI changed in this milestone. The existing source/license records apply; the new audit code is original project validation work. No real samples or external Rust-project source were incorporated.

The next valuable compatibility task is admitting a carefully verified range of read base/mapping qualities through the existing preprocessing components, with full-call comparisons and explicit failure boundaries. Current fixed high-quality admission still excludes ordinary sequencing evidence; passing a build audit does not remove that limitation or any release gate.
