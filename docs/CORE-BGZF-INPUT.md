# Experimental core-command BGZF input

CombineGVCFs and GenotypeGVCFs accept local standard BGZF `.g.vcf.gz` inputs
in their existing explicit experimental profiles, including `rust-pair`. Outputs
remain ordinary text `.g.vcf`/`.gvcf` for Combine and ordinary `.vcf` for Genotype.
No caller, sample, interval, variant or schema contracts were expanded.

A readable structurally valid `.tbi` is required. CSI or IDX sidecars cause
rejection (including ambiguous combinations); metadata errors are not absence.
TBI structure is checked, but all data is scanned: no indexed seeking, stale-index
detection or complete index/data association is promised. Compressed source and
index must each be regular files at most 1 MiB; decoded input remains at most
1 MiB. Reused BGZF framing checks consume every block, validate CRC/ISIZE and
require a complete terminal empty member. Ordinary gzip, plain content disguised
as `.gz`, truncation and absent/corrupt EOF fail before output publication.
The existing complete metadata/record validation follows decoding unchanged.

Original GATK 4.7.0.0 was run on compressed copies of saved approved original
synthetic gVCFs, without modifying the data rows. For both commands, indexed
`.g.vcf.gz` succeeded with exact frozen rows; unindexed BGZF and ordinary gzip
failed (exit2), corrupt TBI failed (exit3). An unindexed `.gvcf.gz` also failed;
this does not establish whether that alternative suffix works with an index.
This Rust slice admits only `.g.vcf.gz` for compressed input. See
[probe results](core-bgzf-probe.json). Rust's stronger complete EOF and size
checks and narrower suffix/sidecar contracts are explicit differences; matching
error text or exit codes is not claimed.

[Native results](core-bgzf-results.json): 14 complete merge/final comparisons
(eight original-source, six Rust-pair) match frozen original data rows, including
both input orders. Compression is checked to decompress byte-for-byte to each
saved source. The index is generated independently by the existing IndexFeatureFile
command. Twelve negative cases cover no/bad index, gzip, no EOF, truncation,
CRC, disguised plain input, decoded budget, CSI/IDX sidecars and write failure.
Existing-output preservation is checked on all positive outputs. Rust commands
run with empty PATH. Ordinary input regressions are run separately; no BAM or
HaplotypeCaller was executed or generated in this milestone.

```sh
cargo build --locked --bin gatkrs
python3 scripts/core_bgzf_probe.py --out tests/work/NEW-probe
python3 scripts/core_bgzf_audit.py --out tests/work/NEW-audit
gatkrs CombineGVCFs --rust-experimental true -R REF.fa \
  -V A.g.vcf.gz -V B.g.vcf.gz -O NEW.g.vcf --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa \
  -V MERGED.g.vcf.gz -O NEW.vcf --create-output-variant-index false
```

Use `--rust-input-mode rust-pair` only for the separately validated truthful
Rust producer schema. This is not general GATK compatibility or a compressed
output pipeline. Existing license and upstream attribution are unchanged;
no new dependencies or changes to other projects.

Later output extension: [native BGZF output and independent indexing](CORE-BGZF-OUTPUT.md) is now verified for the same narrow profiles; preceding plain-only statements describe the earlier milestone.

Explicit later extension: [CSI-only input mode](CORE-CSI-INPUT.md) reuses structural validation with full scans. Default TBI-only admission remains unchanged.
