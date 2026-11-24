# Single-SNP joint command: cold-dependency build acceptance

This independent audit verifies the already delivered `rust_joint_dev` at remote `32d2a6b` / source tree `50087d128fa18f94119b72522478ab115ce1fedf` (equivalent local commit `dba5344`). It does not change any runtime source, input contract, dependency or two-site integration.

## Standard Cargo command

```sh
cargo build --release --locked --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 1 ALT.bam REF1.bam REF2.bam REF3.bam REF4.bam
```

For two contributors, use `--contributors 2` and list the two same-ALT heterozygous BAMs first, followed by three reference-only BAMs. Roles are explicit; a failed SNP call is never retried as reference-only. The existing [3–5-sample single-SNP contract](RUST-COHORT.md) still applies: one isolated biallelic SNP, bounded single-contig/quiet interval, Q40/MAPQ40–60 and supported unpaired single-M evidence. The final destination must be new with no index sidecars. This remains a developer example, not general GATK compatibility.

## What was actually isolated

The audit exported only the committed source via `git archive` into a fresh temporary directory outside the repository. It verified there was no `.cargo`/`.rustup`/target in that export and no ancestor Cargo configuration. `CARGO_HOME` and `CARGO_TARGET_DIR` pointed to newly created empty directories. Standard Cargo1.100.0 ran exactly `cargo build --release --locked --example rust_joint_dev`, downloading all seven locked crates through the normal registry; no warm crate cache, vendoring, mirror switch or fallback was used. The lockfile remained unchanged.

The already installed Rust1.100.0 compiler and host linker/OS were reused. This is a cold dependency/target test, **not** a fresh toolchain installation, clean OS image, offline guarantee, minimum-version claim or reproducible-binary certification. Inherited network/proxy/offline settings were preserved. The temporary source, dependency cache and target were removed after the acceptance run.

## Runtime and output evidence

[Raw build/runtime evidence](single-snp-cold-build-results.json) records tool versions, source/lockfile/binary hashes, downloaded crates, build log and every check.

The newly compiled release executable ran in a fresh working directory with runtime environment `PATH=""`. Two ordinary synthetic five-sample cases cover one and two same-ALT heterozygous contributors. Both complete final VCF data rows match the previously pinned original GATK4.7.0.0 commands, including every INFO/FORMAT value and sample order. Java/Python are not runtime dependencies; Python orchestrated validation outside the Rust process. The original Java commands were not rerun in this build-only acceptance. Prepared input hashes were rechecked; its full manifest was separately verified byte-identical to the committed `docs/rust-cohort-results.json` (SHA256 `6b7ae298206042469b0366d2526e74c51584862bedf4d7220cd7f840edb8c99d`).

Sixteen failure/publication checks pass: existing outputs, IDX/TBI/CSI sidecars, missing parent directories, unsupported compressed suffixes, and a truncated last BAM with both absent and pre-existing destinations. File snapshots confirm no partial new output, temporary debris or damage to previous files. Full historical algorithm tests were not repeated because no runtime code changed.

## Reproduce the audit

With a standard Rust toolchain installed and the previously generated ordinary synthetic fixtures available:

```sh
python3 scripts/joint_cold_build_audit.py \
  --toolchain-bin /absolute/path/to/rust-toolchain/bin \
  --prepared tests/work/rust-cohort-v1 \
  --out tests/work/single-joint-cold-new
```

The output directory must be new. The toolchain directory must contain the actual Cargo/rustc binaries, not a repository wrapper. The script preserves network settings and records failures without switching to warm caches or alternative download routes. Its subprocess build has a240-second wall limit. It verifies the current committed HEAD, so future runs record their own source tree rather than claiming to reproduce this source automatically.

Only audit code, evidence and usage documentation are delivered in this change. No two-site joint edit was retried, implemented or bypassed. Existing source/license attribution remains unchanged; no runtime dependency or biological dataset is added.
