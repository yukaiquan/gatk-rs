# Native GenotypeGVCFs CSI output bundle

The existing experimental native single-SNP command can generate
BGZF VCF and native CSI together with explicit `--rust-output-bundle CSI`.
`-O` then names a **new directory**, not a VCF file. Default single-file behavior
and biological input limits remain unchanged.

```sh
/absolute/install/bin/gatkrs GenotypeGVCFs \
  --rust-experimental true --rust-indexed-reference true \
  -R reference.fa -V merged.g.vcf.gz --rust-index-format CSI \
  --rust-output-bundle CSI -O NEW-result-directory
```

After success the directory contains exactly `final.vcf.gz` and
`final.vcf.gz.csi`. No separate IndexFeatureFile invocation is required: the
command calls the existing native BGZF writer and CSI kernel in-process, with
no subprocess or runtime language fallback. It validates the resulting CSI
container before publishing the directory.

Input and output controls are independent:

| Option | Meaning |
|---|---|
| `--rust-index-format CSI` | Select CSI for a BGZF input; default input index remains TBI. Omit for plain input. |
| `--rust-output-bundle CSI` | Generate output BGZF+CSI and publish one new directory. |
| `--create-output-variant-index false` | Still mandatory for the old single-file mode; **must be omitted** for the bundle mode. |

Passing either true or false for the old index option together with the bundle
option is rejected, rather than silently overriding contradictory requests.
The independently validated three/four/five-sample modes are also supported;
see [cohort parameters and unchanged input limits](COHORT-CSI-BUNDLE.md). Rust-pair
remains excluded. Original native merged inputs and the already-validated Rust region
producer are supported. In the two-sample mode, non-region Rust merged inputs remain excluded from the
bundle even without indexed-reference mode; their existing single-file paths
are unchanged. All schema, annotation, reference, sample and site validators
still run before output generation.

## Publication guarantees

The destination parent must already exist and be controlled by the caller.
Existing files, directories (including empty ones), and symbolic links are
rejected. A private mode-0700 sibling directory stages the VCF and CSI. Only
when both are complete does Linux `renameat2(RENAME_NOREPLACE)` publish the
directory once. The implementation reuses RustVcfWorkflow's staging guard and
the shared directory publisher. Unsupported platforms/filesystems reject;
there is no overwriting fallback.

Ordinary errors remove this attempt's staged files, including failure after
VCF completion or partially written CSI. Cleanup failures are reported. Two
concurrent invocations for one target have exactly one winner and never replace
an existing result. This is atomic visibility of the pair, **not crash durability**:
no fsync guarantee is made, and forced termination can leave a private staging
directory. It is not two individual file renames advertised as atomic.

## Installed acceptance

[Recorded evidence](genotype-csi-bundle-results.json) uses a fresh standard Cargo
install prefix, existing dependency/build caches, working directory `/tmp` and
empty runtime PATH. Only approved saved native short-reference files are used;
no BAM, Caller, new variants or relabeled source headers are involved.

Nine fixtures (five original strand/annotation cases, two original region
orders, two Rust region orders) each run with plain, BGZF+TBI and BGZF+CSI input:
**27 complete result bundles**, plus the same-target race winner. Every complete
VCF data row matches the frozen original GenotypeGVCFs output, including SB/MQ/
RankSum-derived fields and genotype statistics. Producer-specific headers are
not claimed byte-identical.

HTSlib makes 56 actual queries using explicit output CSI paths (variant and
empty interval for each bundle). Forty-three guards cover existing bundles,
empty directory/file/symlink, file write limits, corrupt CSI EOF, malformed late
records, unsupported producer profiles, conflicting/duplicate options, and
concurrent publication. A unit test injects index failure after complete VCF
and after partial CSI; neither leaves a result or stage. The old CLI and
indexed-reference/CSI composition audits also pass, as do Rust tests and Clippy.

```sh
cargo install --path . --locked --offline --bin gatkrs --root /absolute/NEW-install
upstream/csi-oracle-venv/bin/python scripts/genotype_csi_bundle_audit.py \
  --bin /absolute/NEW-install/bin/gatkrs --out tests/work/NEW-bundle-audit
```

The audit requires existing frozen fixtures and never regenerates them. This is
not a cold dependency-cache claim. No native long-coordinate production support
is inferred from the separate artificial high-coordinate tests. Input CSI
checking remains structural/full-scan, not a general index/data-association
proof or native random-access promise. Upstream licenses and attribution remain.
