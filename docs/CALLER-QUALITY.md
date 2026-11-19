# Post-PCR quality-capping foundation

`gatk_rust::caller_quality::cap_qualities` implements the `capMinimumReadQualities` stage of pinned GATK 4.7.0.0's PairHMMLikelihoodCalculationEngine. It copies input arrays and returns `CappedQualities`; `as_pairhmm()` connects them directly to the verified raw exact-log likelihood core. This is a library stage, not a HaplotypeCaller command or complete read preparation.

Input arrays must already refer to the same clipped/oriented read and must already have any desired PCR adjustments. In GATK, this stage follows optional soft-clip removal and PCR correction. It does not perform either operation. Supplied insertion/deletion arrays are mandatory: BI/BD decoding, absent-tag defaults and missing-quality imputation are not implemented here. DRAGstr, active regions, assembly, likelihood normalization and genotyping remain outstanding. The default capping policy is base threshold 18, MAPQ cap enabled and constant gap continuation 10; this is not a claim to implement the caller's default PCR model.

## Exact supported rules

1. When enabled, base quality is first capped by the numeric mapping quality using unsigned base quality. MAPQ 255 keeps its original numeric treatment; it is not silently replaced by another value.
2. A base quality below the configured threshold is replaced by 6, not by the threshold. Insertion and deletion qualities below 6 are replaced by 6 independently of MAPQ.
3. Threshold comparison reproduces the original Java **signed-byte** behavior. Values 128–254 compare below the threshold and become 6, except when an earlier MAPQ cap moves a base quality below 128. This unusual behavior is deliberate and exhaustively tested.
4. A supplied constant gap-continuation quality is repeated across the read. It is not raised to the minimum usable quality.

The library requires 1–4096 equal-length quality arrays, quality bytes 0–254, threshold 6–127, gap continuation 0–127 and MAPQ 0–255. Missing quality 255 is explicitly rejected, unlike the permissive private upstream method, because this API does not impute missing data. All validation occurs before allocating output arrays; callers' arrays are unchanged on success or failure. Existing PairHMM alphabet/cell limits still apply when computing likelihoods.

## Reproducible developer probe

```sh
./scripts/cargo-local build --release --example caller_quality
printf 'AC\tAC\t17,30\t5,40\t40,5\t20\t18\ttrue\t10\n' | ./target/release/examples/caller_quality
python scripts/caller_quality_differential.py
```

The nine TSV fields are haplotype, read, base/insertion/deletion quality lists, MAPQ, threshold, whether to cap (`true` or `false`), and gap continuation. Output is capped BQ/IQ/DQ/GCP arrays followed by exact-log likelihood. It is not a GATK command. The probe buffers results until the entire batch succeeds; invalid input returns exit 2 without partial stdout. Limits: 8 MiB input, 10000 pairs, 20 million aggregate cells plus the existing per-pair bounds. No files are written by the probe.

## Evidence and remaining work

`CallerQualityProbe.java` is an independently authored test adapter. It reflectively invokes the original private GATK capping method and then calls the original exact-log PairHMM. It does not recreate the capping algorithm as the oracle. The JAR hash is checked before execution.

162333 paired cases include every base quality 0–254 × MAPQ 0–255 × cap switch, every supported base threshold × base quality, all insertion/deletion byte values and continuation scores, seeded positional arrays, and 80 comparisons using 20 original BAM reads with unchanged base qualities/MAPQ. Real-read candidates and IQ/DQ=40 are synthetic; this is not a complete calling or PCR-model validation. All four output arrays match exactly. Maximum observed downstream log10 error is 7.105427357601002e-15 against a 1e-10 bound. Eighteen invalid-input/resource/no-partial-output cases pass. `caller-quality-results.json` contains the measurements.

48 unit tests include the existing binary tests and explicit ordering, signed boundaries, input immutability and rejection checks. The existing 17892-pair exact-log differential is rerun; `caller-quality-verification.json` records frozen source and runner hashes. Binary command sources are unchanged. This targeted regression is not a new full-command audit.

Source provenance is in `caller-quality-source.json`; upstream references are Apache-2.0 and original notices remain retained. No Cargo dependency was added. Rust and test adapters are newly authored; upstream implementation, generated Java classes and original genomic inputs remain ignored. The original fixture's separate data-license restriction remains documented in `pileup-real-source.json`; those data are not redistributed.

## Terminal soft-clipping checkpoint (milestone 62)

A separate `read_clipping` module now removes supported terminal soft clips and slices all three explicit quality arrays before this stage. See READ-CLIPPING.md for restrictions; full record/tag handling and PCR/DRAGstr processing remain absent.
