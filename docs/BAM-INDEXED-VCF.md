# Audited native BAI/CSI input for experimental VCF (milestone 77)

Append `--indexed-audit` to the six arguments of `bam_experimental_vcf`:

```sh
./target/release/examples/bam_experimental_vcf reads.bam ref.fa syn 101 125 7 --indexed-audit
python3 scripts/bam_indexed_vcf_differential.py
```

The native BAI/CSI reader requires one unambiguous supported adjacent index, queries the explicit interval, and compares every decoded overlapping record in order against a mandatory full scan before caller filters. Downstream evidence uses the queried record after comparison. Duplicate chunks are deduplicated by virtual position, while physical duplicate records are preserved. Missing, ambiguous, corrupt or inconsistent indexes fail without stdout; there is no silent fallback. Full scanning also checks corruption outside queried chunks.

The audit compares all fields retained by the current BAM Record decoder, including bases, qualities, CIGAR, flags and coordinates. Read names and ignored auxiliary tags are not retained; this is evidence equality for the current unpaired pipeline, not byte identity or a cryptographic BAM/index binding. It establishes query completeness for this interval only, not global index consistency. No I/O speedup is claimed.

Audit buffering is limited to 1,024 overlapping records and 8 MiB of counted sequence/quality/CIGAR/read-group payload (not total process memory). Existing 64 MiB inputs, 100,000 scanned records, 128 selected reads, exact-span unpaired high-quality reads, <=512-base region and single-site constraints remain. Partial/paired reads, calibrated confidence, general assembly and complete HaplotypeCaller remain unsupported. Default mode still ignores sidecars. The indexed output adds explicit index-policy metadata; all other VCF bytes match default mode.

Twelve synthetic SNP/insertion/deletion flows combine normal/cross-block layouts with original GATK-generated BAI and test-only HTSlib-generated CSI. Each compares VCF with full scan, GATK indexed CountReads (three records), and GATK VariantsToTable fields. Two synthetic duplicate/overlapping chunk cases and fourteen failures cover omitted reference/alternate chunks, empty indexes, inside-record chunk ends, truncation, late BAM damage, missing and ambiguous indexes. The original-component BAM-to-VCF suite is rerun separately; these tests do not establish full HaplotypeCaller equivalence. Existing BAI/CSI regressions also pass.

No runtime dependencies or copied source added. Existing BAI/CSI and caller provenance/notices are retained. New tests use independently generated synthetic data. The existing CSI regression also uses the ignored upstream human HG18 alignment fixture recorded in pileup-real-source.json; its separate data license is unresolved and it is not redistributed. See bam-indexed-vcf-source.json, results and verification records.


Milestone 78 adds opt-in [single-M partial-read clipping](BAM-PARTIAL-VCF.md) to the experimental BAM bridge, combinable with audited BAI/CSI. Default exact-span behavior and all general-caller limitations remain; partial indels/pairing and short retained evidence reject explicitly. No new upstream command is counted.

Milestone 81 adds validated QNAME to the shared decoded BAM Record. Current decoded-record index audits therefore compare names too; ignored auxiliary tags are still not byte-identity checks.
