# Command name: gatkrs

The executable is now `gatkrs`, with one explicit Cargo binary target and no installed `gatk-rust` alias. Repository `yukaiquan/gatk-rs` is unchanged. Cargo package identity and lockfile remain `gatk-rust`; changing the command does not require renaming that package or dependencies. VCF producer identifiers and historical evidence keep their original spelling so compatibility/provenance is not rewritten.

```sh
cargo install --path . --locked --bin gatkrs --root "$HOME/.local/gatkrs"
"$HOME/.local/gatkrs/bin/gatkrs" --help
"$HOME/.local/gatkrs/bin/gatkrs" --version
"$HOME/.local/gatkrs/bin/gatkrs" IndexFeatureFile -I long.vcf.gz --rust-index-format CSI
```

Alternatively build `cargo build --release --locked --bin gatkrs`, then run `target/release/gatkrs`. Existing installations/build directories may still contain the old binary; this change does not delete user-installed executables or silently overwrite them. Use the explicit new path or check `command -v gatkrs`. Older milestone documents and stored results refer to the name used at that time; apply the new command spelling when running their instructions today.

Current installation, workflow and streaming guides and executable script paths use `gatkrs`. There were no tracked GitHub Actions files or CARGO_BIN_EXE references requiring conversion. Internal temporary filenames and VCF provenance strings are deliberately unchanged. Caller/algorithm behavior and pending entry permissions are unaffected.

## Cold-install acceptance

`scripts/workflow_install_audit.py` exports the committed source with `git archive`, uses a new empty Cargo dependency cache, target and installation directory, and standard Cargo with the existing Rust compiler and linker. It installs only `gatkrs`, verifies help/version, removes exported source/build/dependency directories, then runs outside the repository with empty PATH. This proves no Java/Python runtime fallback; the audit controller itself uses Python. Normal network access is required for fresh dependencies; no cached/offline fallback is used if fetching fails.

The audit compares 18 complete VCF/TSV outputs with the previously verified pinned GATK baseline, checks indexed validation and no-overwrite, three additional failure cases, eight publication races and the checked-in synthetic example. It additionally runs native CSI generation and a CSI workflow, compares the final TSV and verifies the four published artifacts. This is not a fresh compiler/OS test or a binary reproducibility claim. The executed audit passed all 18 comparisons, three guards and eight races, plus the installed CSI generation/workflow. [Result report](gatkrs-install-results.json) records the tested local source commit/tree, build-input hashes and installed binary hash; [install log](gatkrs-install.log) confirms fresh dependency downloads and the sole installed executable. Only documentation/evidence was added after this audited source snapshot. Cargo all-target tests passed 491 tests with 6 ignored; Clippy, formatting and changed Python script syntax checks passed.

```sh
python3 scripts/workflow_install_audit.py \
  --toolchain-bin /absolute/path/to/standard/rust/toolchain/bin \
  --baseline tests/work/workflow-final --out tests/work/new-gatkrs-install
```

All source licenses/notices remain unchanged. No historical user inputs or other repositories are involved.
