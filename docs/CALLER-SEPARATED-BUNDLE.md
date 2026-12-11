# Experimental native separated-SNP three-stage bundle

The installed HaplotypeCaller now accepts `--rust-output-bundle CSI` for its
already checked separated-SNP and explicit reference-only outputs. Replace
`--create-output-variant-index false` with this option and use `-O NEWDIR`.
It publishes `sample.g.vcf.gz` and `sample.g.vcf.gz.csi` together. The earlier
installed binary rejected this option. No calling formula, reference access,
input geometry, default behavior, or other Caller output profile changed.
Single-SNP and shared-window Caller bundle outputs remain unsupported here.

Only newly computed Caller text reaches the internal publisher. The adapter
checks the generated source profile; it does not accept saved input on the
strength of a source label. It neither relabels output nor reopens the reference
for publication. Existing native BGZF, CSI and private staging implementation
is reused. The publication unit is one new directory on the same filesystem,
not two independently atomic file renames. Power-loss durability is not tested.

## Actual cold-run evidence

Completely artificial diploid reference `admissionSynthetic`, length 2000,
interval 400–1750, separated SNPs 675 and 1475; existing hash-locked BAMs.
Fresh Broad GATK 4.7.0.0 ran Caller, Combine and independent Genotype on those
same inputs. Broad uses TBI in this low-coordinate experiment; Rust uses CSI.
Broad outputs are comparison artifacts only, never Rust computational inputs.

| Stage | Actual data rows | Comparison |
|---|---:|---|
| Variant Caller | 33 | Fresh Broad and old Rust plain |
| Covered-reference Caller | 29 | Fresh Broad and old Rust plain |
| Combine, each of two input orders | 33 | Fresh Broad and old Rust plain |
| Genotype, each of two input orders | 2 | Fresh Broad and old Rust plain |

Rust ran with empty PATH for every command, including compression and indexing.
Each decompressed Rust bundle equals its corresponding Rust plain whole file;
all data lines equal fresh Broad exactly (including INFO order in this case).
Compression bytes, headers with runtime metadata and TBI/CSI bytes are not
required to equal Broad. HTSlib performed 54 independent Rust CSI queries and
54 matching Broad TBI queries, covering both sites, reference-block interior,
END, requested bounds and empty queries. BGZF terminal EOF was checked.

Fifteen installed negative runs cover existing data/index directories, sibling
sidecar, corrupt BAM, unsupported output format, conflicting flags, default
protection, overlapping padded windows, unsupported insertion, downstream CRC
and invalid CSI. Two concurrent Caller processes produce exactly one winner.
The shared publisher's injected partial-index and invalid-index tests also pass
(2 passed, 1 saved-file probe deliberately ignored). Existing plain three-stage
regression, its late-record/source/phase/reference guards, and strict all-target
Clippy pass. No broad ignored test suite was run.

This does not establish arbitrary multiple loci, indels, other ploidies or
long-reference Caller support. Input association remains full sequential BGZF
validation plus CSI layout validation: it is neither random-region merging nor
proof of content identity. Same-layout content replacement is not generally
detectable by standard CSI alone. Source and semantic validators remain active.

## Reproduce locally

Set `ROOT` to the existing recovery workspace containing `source`, `tools`, and
`evidence`. No raw fixtures are included in the code patch. Missing fixtures or
hash mismatches stop the driver; do not replace them with unrelated material.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
  --root "$ROOT/install-caller-bundle-replay"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_native_chain.py \
  --fixture "$ROOT/evidence/separated-admission-replay-v2" \
  --plain-case "$ROOT/evidence/separated-genotype-v2" \
  --binary "$ROOT/install-caller-bundle-replay/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/caller-native-chain-replay"
```

The driver records every exact command, input/binary hash, exit status and query.
Combine consumes both `sample.g.vcf.gz` files with `--rust-input-mode rust-pair
--rust-index-format CSI --rust-check-csi-association true`, and publishes via
`--rust-output-bundle CSI`. Independent Genotype consumes the actual
`merged.g.vcf.gz` with those same explicit input flags and publishes
`final.vcf.gz` plus CSI. All three commands retain `--rust-experimental true`.

Results: [native cold chain](caller-separated-native-chain-results.json),
[plain regression](caller-separated-plain-regression-results.json).
Existing contracts: [Combine bundle](COMBINE-SEPARATED-BUNDLE.md),
[Genotype bundle](GENOTYPE-SEPARATED-BUNDLE.md).
The first run stopped on an incorrect test-only EOF literal; that evidence was
retained, the literal corrected, and the complete chain rerun successfully.
EOF implementation and scientific output were unchanged.
