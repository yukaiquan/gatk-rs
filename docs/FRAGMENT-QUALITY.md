# Known-pair overlap quality adjustment (milestone 80)

The `fragment_quality` library module provides `adjust_overlap` for two **explicitly supplied, already confirmed mates** with single-M mapped alignments. It does not identify pairs from BAM, validate mate flags/read groups/reciprocal mate coordinates, or change any existing calling pipeline. The experimental BAM caller still rejects paired reads. No additional upstream command is implemented.

Inputs include matching nonempty read names, contig, one-based start, exact `lengthM` CIGAR, alignment-oriented uppercase ACGTN bases and three complete quality arrays (base/insertion/deletion). Each read is 1..4096 bases with qualities 0..93 and a reference end <= signed 32-bit maximum. Pair names must match even without overlap; different contigs or disjoint alignments return unchanged qualities. No reverse complement is performed. Equal-position, contained, reversed-argument and one-base-overlap geometries are supported.

For equal bases at overlapping positions, both base qualities are independently capped to the supplied SNV half-quality, default Q20. For unequal bases, `zero_conflicts=true` makes both Q0; false preserves both original qualities. An optional indel half-quality caps **both** insertion/deletion arrays at every overlapping position, including conflicts. With no indel cap those arrays remain unchanged. The API accepts the half-quality directly, not a PCR error probability or an unsplit quality. Both caps are restricted to 0..93. Results preserve argument order, and borrowed inputs are not modified.

This reproduces the stated single-M domain of GATK 4.7.0.0 `FragmentUtils.adjustQualsOfOverlappingPairedFragments`. The upstream implementation explicitly documents unresolved overlap alignment behavior with indels. This module rejects indel/clip/skip/mixed CIGARs instead of extending that assumption. Missing BI/BD arrays/default-tag creation, actual pair discovery, reciprocal-mate checks, duplicate/secondary handling, adapter clipping and downstream evidence grouping remain outside this component. Unlike the original's broad internal API, malformed arrays/coordinates/caps are rejected before output, even for non-overlapping inputs.

## Developer probe

```sh
./scripts/cargo-local build --release --locked --example fragment_quality
python3 scripts/fragment_quality_differential.py
```

The example reads 19 tab-separated fields per row: name, contig, start, CIGAR, bases, comma-separated BQ/IQ/DQ for mate A; the same eight fields for mate B; `true`/`false` zero-conflict policy; SNV cap or `.`; indel cap or `.`. Six output columns are A BQ/IQ/DQ then B BQ/IQ/DQ. Input is bounded to 2 MiB and 10,000 pairs. Output is buffered; invalid or late invalid input exits 2 without partial stdout. There is no file-writing or BAM-output interface.

The deterministic synthetic suite compares 930 profiles to the actual pinned Java FragmentUtils method. The oracle also flips strand flags while retaining alignment-oriented sequence. Every quality array matches exactly; 930 swapped-order profiles check result ordering. Thirteen late-invalid cases test name mismatch, zero/overflow coordinates, unsupported CIGAR, alphabet, missing/invalid qualities, policy and cap bounds with empty stdout. The existing indel BAM-to-VCF differential suite verifies default pipeline behavior, including continued rejection of pairing. See fragment-quality-results.json and fragment-quality-verification.json.

The source URL/hash and Apache-2.0 attribution are retained in fragment-quality-source.json and NOTICE. No new runtime dependency or external biological dataset is introduced; the Java oracle and upstream source stay ignored and are not linked into Rust.


Milestone 81 provides a separate [strict BAM fragment diagnostic](BAM-FRAGMENTS.md): per-RG name grouping, reciprocal metadata guards and interval/index audits. It does not enable paired reads in the caller or invoke overlap-quality adjustment.


Milestone 82 connects the bounded components through an [explicit exact-span paired VCF option](BAM-PAIRED-VCF.md). It requires complete single-M pairs, rejects other paired scenarios and leaves default calling unchanged; this is not complete paired HaplotypeCaller behavior.
