# Ordinary activity-probability smoothing

`gatk_rust::activity::smooth_none_states(start, contig_len, probabilities, BandPass)` implements the unflushed Gaussian filtering stage of GATK 4.7.0.0 `BandPassActivityProfile` for **Type.NONE only**. Input is a nonempty contiguous vector of already computed activity probabilities on one contig; its first coordinate is one-based `start`. It does not infer activity from BAM, pileups, genotype likelihoods or PairHMM.

The result includes the input start/length, selected radius, normalized Gaussian kernel, accumulated probabilities and strict `probability > threshold` flags. Default parameters match the inspected constants: maximum radius 50, sigma 17, adaptive kernel enabled; the developer default threshold is 0.002. Configurable thresholds are accepted. Flags are per-position comparisons, not assembly regions.

## Preserved behavior

The full Gaussian kernel is normalized before selecting an adaptive radius. Starting at the center, adaptive selection retains neighboring coefficients until the next coefficient is below 1e-5, then rebuilds and normalizes a kernel at the chosen radius. The implementation accumulates contributions in input-position/kernel order.

Contributions before the initial profile start and beyond the contig end are discarded without boundary renormalization. Positive input probabilities create right-tail states, even when their far coefficients underflow to zero. Zero-valued input states do not create an extra tail. The returned vector can therefore extend beyond the last supplied input coordinate. This exactly targets the original unflushed state array; GATK's later forced-region conversion trims excess states. Output is not clamped to one. Treating the tail or flags as final assembly regions would be incorrect.

## Explicit limits and exclusions

Inputs are finite probabilities and threshold within [0,1]; the original low-level class is more permissive about invalid probabilities, so this API deliberately rejects them. Length is 1–100000, start/contig length must define a valid contiguous interval within signed 32-bit genomic coordinates, radius is 0–256, and finite sigma is within 1e-6–1e6. The conservative work budget is input length × (2 × configured maximum radius + 1) <= 20 million, checked before allocation even if adaptive selection would shorten the kernel. Sigma zero, NaN and infinities are rejected explicitly. Empty profiles, discontiguous/multi-contig streams, incremental popping and caller-specific propagation metadata are not represented by this batch API.

HIGH_QUALITY_SOFT_CLIPS propagation is **not implemented** and must not be encoded as ordinary states to imply equivalent handling. No read-derived activity model, original-activity metadata, region min/max-size splitting, local-minimum cuts, padding/extension, readiness tracking, forced conversion, region assembly or genotyping is provided. HaplotypeCaller remains unavailable.

## Developer probe and evidence

```sh
./scripts/cargo-local build --release --example activity
printf '1\t1000\t50\t17\ttrue\t0.002\t0,0.1,1,0\n' | ./target/release/examples/activity
python scripts/activity_differential.py
```

Seven TSV fields: start, contig length, maximum radius, sigma, adaptive (`true`/`false`), threshold and comma-separated probabilities. Output: radius, kernel, unflushed probability vector, and a 0/1 flag string. This is a developer example, not a GATK command. It buffers the whole result batch and returns exit 2 without partial stdout on validation failure. Batch limits are 8 MiB input, 1000 profiles, 40 million conservative work units and 32 MiB formatted output, in addition to library limits. It writes no files.

`ActivityProbe.java` directly uses the original kernel/profile class and protected original array accessors in the hash-checked JAR. The adapter derives flags using the documented strict comparison; it does not call or simulate assembly-region extraction. All data are independently generated synthetic probabilities, using the already pinned original runtime as oracle; no biological data or activity-calling accuracy claim is involved.

369 profiles cover 126 kernel configurations, 36 edge/tail cases, 200 seeded profiles, exact/adjacent floating threshold boundaries and maximum-size/coordinate cases. Radius, array lengths and flags match exactly; maximum absolute kernel/profile difference is 6.617444900424222e-24, within the 1e-12 test bound. Twenty-two invalid/resource/no-partial-output cases pass. Unit tests separately cover radius-zero identity, strict equality at threshold, non-renormalized edge mass and bounded failures.

All 53 unit tests, formatting, strict Clippy and release builds pass. The existing 628-case clipping/capping/PairHMM integration differential is rerun. `activity-verification.json` records frozen source and runner hashes; no full-command audit is claimed. Binary command implementations are unchanged.

Pinned Apache-2.0 GATK ActivityProfile, ActivityProfileState, BandPassActivityProfile and MathUtils references/hashes are in `activity-source.json`. Existing license/notices are retained. Rust and adapters are independently authored; no new Cargo dependency is added. Original Java implementation/JAR and generated classes remain ignored, and no upstream implementation or dataset is redistributed.

## Forced region checkpoint (milestone 64)

The separate `activity_regions` module now consumes this profile after input ends: it trims the excess right tail, partitions active/inactive runs with pinned local-minimum cuts and clips padding to the contig. See ACTIVITY-REGIONS.md. The smoothing API itself still returns unflushed probabilities; streaming readiness and HIGH_QUALITY_SOFT_CLIPS propagation remain absent.

## HQ activity checkpoint (milestone 65)

The separate `smooth_hq_states` entry point now handles supplied numeric HQ-soft-clip metadata, including original repeated-center kernel accumulation. Ordinary calls keep Type.NONE behavior. See ACTIVITY-HQ.md for truncation, bounds and compatibility details; metadata inference and streaming readiness remain absent.
