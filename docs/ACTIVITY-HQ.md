# High-quality soft-clip activity states

`activity::smooth_hq_states(start, contig_len, probabilities, clips, max_propagation, config)` extends the existing batch smoother with pinned GATK 4.7.0.0 HIGH_QUALITY_SOFT_CLIPS semantics. `clips` has one entry per probability: None for ordinary Type.NONE, Some(value) for a supplied HQ extent. Finite nonnegative numeric extents through signed-32-bit maximum are supported; fractional parts truncate toward zero like the original Number.intValue(). This module does not measure those extents or infer activity from reads.

## Pinned behavior, including the original kernel center

The selected adaptive filter radius is added to the supplied maximum propagation distance before capping each truncated HQ extent. The resulting symmetric extent is clipped to contig boundaries to count the derived upstream states. The initial profile start does not limit this count.

In the pinned BandPassActivityProfile implementation, each derived state's Gaussian kernel is centered on the **original added locus**, not on the derived state's locus. Rust preserves that observed behavior by repeating the same kernel additions in the same order. It does not replace repetition with multiplication or silently implement spatial re-centering. Contig/profile edge clipping and unflushed-tail rules remain those of the ordinary smoother. Zero probabilities generate no extra positive tail. Accumulated output can exceed one and is not clamped; the existing forced-region module accepts these nonnegative finite values.

This is compatibility with a specific pinned implementation, not a claim that repeated-center propagation is the desired statistical model. Changing that behavior would require a separately named mode and independent validation.

## Bounds and developer integration

All existing activity bounds apply. Extents must be finite in [0,2147483647], metadata length must match the probability vector, and base maximum propagation is 0–1000. The library refuses more than 20 million repeated-kernel work units, even for zero states. Original ordinary-state calls use the same shared accumulation path with one repetition. No mutable input is changed.

```sh
./scripts/cargo-local build --release --example activity_hq
printf '1\t100\t2\t1\ttrue\t0.002\t0.5,0.1\t3\t2.9,.\n' | ./target/release/examples/activity_hq
python scripts/activity_hq_differential.py
```

The probe extends the ordinary seven TSV fields with maximum propagation and comma-separated HQ extents (`.` for ordinary). It prints radius, kernel, unflushed probabilities, threshold flags and forced regions. Regions use minimum 2, maximum 5 and padding 3 for test purposes, not caller defaults. The probe buffers all output and fails with exit 2 without partial stdout. Existing 8 MiB input, 1000-profile and 32 MiB output limits apply; a conservative batch budget limits potential repeated-kernel work to 40 million before smoothing. The upstream-compatible pipeline remains synthetic-state input -> smoothing -> forced geometry, not BAM -> activity -> calling.

## Evidence and unfinished work

The independent Java adapter supplies numeric HQ metadata to original ActivityProfileState, runs original BandPassActivityProfile, and obtains original forced AssemblyRegion results. It does not recreate the propagation algorithm. Tests cover extent truncation, propagation/radius caps, contig edges, mixed ordinary/HQ states, zero states, adaptive kernels, seeded arrays and values above one. Numeric arrays are compared within 1e-11; radii, lengths, flags and core/padded region geometry must match exactly. 378 profiles pass with zero observed parsed numeric difference and exact region/flag agreement; tested outputs reach 61. Ten invalid-input cases pass. Full results are in activity-hq-results.json. Invalid metadata, length mismatch, nonfinite extents and work limits are explicitly tested.

The existing ordinary smoothing and forced-region suites are rerun because they share the refactored accumulator. Unit tests independently verify repeated-center mass, contig-edge counts, fractional truncation, zero behavior and work rejection. Verification hashes and check results are recorded in activity-hq-verification.json. No full-command audit is claimed.

Still missing: activity probability/HQ extent inference from BAM evidence, streaming readiness and incremental state popping, region read/reference attachment, local assembly, realignment, genotyping and complete HaplotypeCaller. Only forced final region completion is available. Existing BAI/CSI support is unchanged and is not newly connected to this module.

No dependency or genomic dataset was added. Apache-2.0 source provenance is retained in activity-hq-source.json, reusing pinned activity references. Rust, synthetic profiles and the original-JAR adapter are independently authored; original source/JAR/generated classes remain ignored. Existing upstream license/notices remain intact.
