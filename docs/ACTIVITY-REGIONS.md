# Forced activity-region partitioning and padding

`activity_regions::finalize_profile(&ActivityProfile, contig_len, RegionConfig)` connects the existing ordinary-state smoother to the pinned GATK 4.7.0.0 `popReadyAssemblyRegions(..., forceConversion=true)` behavior. It discards the smoothed tail beyond `input_len` before partitioning. The lower-level `partition_flushed(start, contig_len, probabilities, config)` accepts already finalized probabilities directly.

Both APIs return region geometry: one-based inclusive core start/end, padded start/end and active flag. They borrow rather than consume input, so repeated calls return the same batch; they are not the original mutable popping interface. Input represents one contiguous interval on one contig, identified by its external context and supplied length. Threshold must be passed explicitly and should be the one intended for the originating profile.

## Preserved rules

Activity is strictly probability > threshold; equality is inactive. Runs end at an activity transition or configured maximum size. Reaching maximum size in an active run triggers a search for a local minimum from the rightmost candidate backward, subject to the minimum cut length. A qualifying minimum is lower than its left neighbor and no higher than its right neighbor, and cannot be the first or last remaining state. Lowest-valued qualifying minima win; ties keep the rightmost one. If none qualifies, the cut stays at maximum size. Inactive runs use size boundaries without the local-minimum search.

`min_size` only constrains cuts within long active runs. Short threshold runs and final fragments may be shorter and are not merged. Core intervals partition the supplied input without gaps or overlaps. Padding applies to both active and inactive intervals and is clipped to [1, contig_len]. Padded intervals can overlap and are not merged. Finalization never emits regions for the smoother's excess right-tail states.

## Limits and missing behavior

The interval must be nonempty, at most 100000 states, and fit one-based signed-32-bit contig coordinates. Raw finalized probabilities must be finite and nonnegative; values slightly above one are not clamped. Threshold must be finite in [0,1]. Require 1 <= min_size <= max_size <= 100000. This rejects some permissive/ill-defined upstream parameter combinations. Padding is nonnegative; if the input end plus padding exceeds signed-32-bit range, the API explicitly refuses the upstream integer-overflow domain, even if a mathematical contig clamp would be possible. Region boundary/minimum searches are limited to 20 million examined candidates per call; dense low-valley profiles that exceed this budget fail without returning partial regions. Input arrays are unchanged, including on validation failure.

Only forced completion after the interval ends is implemented. Streaming readiness/propagation-distance checks, partial pops while states are arriving, HIGH_QUALITY_SOFT_CLIPS state propagation, read-derived activity inference, region/read attachment, reference context, assembly, genotyping and gVCF output remain unimplemented. Region geometry alone is not a working HaplotypeCaller. The smoother still supports ordinary Type.NONE states only.

## Developer probe

```sh
./scripts/cargo-local build --release --example activity_regions
printf '1\t1000\t50\t17\ttrue\t0.002\t50\t300\t100\t0,0.1,1,0\n' | ./target/release/examples/activity_regions
python scripts/activity_regions_differential.py
```

Ten TSV fields: start, contig length, maximum filter radius, sigma, adaptive flag, activity threshold, minimum region size, maximum region size, padding, comma-separated raw probabilities. The probe smooths, force-finalizes and prints semicolon-separated regions as `start,end,padded_start,padded_end,active`. It is a developer example, not an upstream CLI command. Output is buffered until all profiles succeed. Invalid input returns exit 2 without partial stdout. Limits are 8 MiB input, 1000 profiles, 40 million conservative smoothing work units, 32 MiB formatted output, and each library's existing bounds.

## Validation and licenses

The Java adapter directly invokes the original BandPassActivityProfile and original forced region extraction/AssemblyRegion padding in the hash-checked GATK JAR; it asserts the original profile is empty after finalization. Synthetic input covers binary activity transitions, all small-run cutoff combinations, repeated minima, plateaus, monotonic profiles, exact and neighboring floating thresholds, overlapping/clipped padding, seeded smoothed profiles, long active/inactive runs, 100000 input states, right-tail trimming and coordinate limits.

939 profiles produce 9599 exactly matching regions: all core/padded coordinates and flags agree. Independent coverage checks verify contiguous cores, correct final input end and enclosing in-contig padding. Twenty malformed/resource/no-partial-output cases pass. Unit tests specifically cover rightmost tied minima, short runs, equality at threshold and invalid geometry. No biological dataset is introduced and no calling-accuracy claim is made.

All 56 unit tests, formatting, strict Clippy and release builds pass. Existing 369-profile smoothing and 628-read clipping/capping/PairHMM integration differentials are rerun; source and runner hashes are in `activity-regions-verification.json`. This is targeted regression, not a new full-command audit. Existing binary command source is unchanged.

Apache-2.0 source provenance is recorded in `activity-regions-source.json` (ActivityProfile and AssemblyRegion), with earlier smoothing provenance retained separately. Rust code, synthetic cases and test adapter are independently authored. No Cargo dependency was added; original Java implementations/JAR, generated adapter classes and test working data remain ignored. Existing upstream licenses and notices are retained.

## HQ activity checkpoint (milestone 65)

The HQ-aware activity smoother can now feed this existing forced-region API. It preserves the pinned repeated-center kernel behavior and may produce values above one. See ACTIVITY-HQ.md. Streaming readiness and read-derived activity/HQ metadata are still not implemented.
