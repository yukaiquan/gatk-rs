# Explicit reference-only block experiment

```sh
gatkrs HaplotypeCaller --rust-experimental true --rust-reference-only true \
  -R REF.fa -I READS.bam -L chr1:301-750 -ERC GVCF -O NEW.g.vcf \
  --create-output-variant-index false
```

The additional switch chooses `reference_confidence_bam::call(...,
OutputMode::Blocks)` before any SNP computation. It is **never** a fallback after
SNP failure. Omit the switch for the unchanged isolated-SNP profile. A supplied
false/unknown value or duplicate switch is rejected. All seven original required
options, including an explicit single interval, remain mandatory. Ordinary VCF,
BP_RESOLUTION, compressed output and automatic indexes remain unsupported here.

The exact pre-existing reference-only contract is preserved: one ACGT contig of
1–2000 bases, one declared sample, valid unique read groups; sorted unique forward
unflagged/unpaired single-M records, MAPQ60, lengths30–512, BQ20–60, at most200
records and50 at a start. BAM/FASTA and sidecars retain their existing budgets.
This uses `call`, **not** the joint-reference helper with different quality gates.
Full sequences of **all** reads must match reference, including reads/bases outside
the selected interval. ALT evidence is not filtered or rewritten to reference.
The validated empty-BAM case can emit reference blocks; this does not widen the
SNP profile's no-coverage behavior. Inputs must stay stable during execution.

Output is new ordinary uncompressed `.g.vcf`, preserving the genuine
`gatk-rust-reference-only-development` producer identity. It is not relabeled as
original HaplotypeCaller. Public CombineGVCFs still rejects this producer schema;
its sample count and admission are unchanged. No three-command connection, BAM
pairing, multi-site integration or flat-terminal-block overlap support is added.

The wrapper checks output and sidecars with `symlink_metadata`: only NotFound
means absent. Other errors are returned. Existing outputs/aliases/sidecars remain
untouched. Computation finishes before the existing Unix no-replace publisher;
normal write failures clean this attempt's staging, and racing publications do
not replace each other. Crash/power-loss durability is not promised.

## Evidence

[Results](hc-reference-results.json):12 approved saved pure-reference inputs yield
all28 complete gVCF block data rows matching the frozen original4.7.0.0 output;
all source hashes are checked. The source identifier is explicitly checked.
Twenty-one additional tests cover existing allowed SNP/late-SNP, reverse,
low-MAPQ/low-BQ, indel, excess depth and damaged-input negatives; ALT outside the
request; missing interval, missing opt-in, repeated/false profile and default
SNP rejection without fallback; existing sidecars; ENOTDIR and ancestor ELOOP
metadata errors; one-byte output-limit failure and concurrent publication.
Existing destinations are also preserved in all12 positive cases.

No new BAM is generated. Paired write tests, multi-site integrations and the
previously rejected SNP-in-flat-terminal-block test are not run. Java is not
rerun: the oracle is saved original data. Rust runs with empty PATH. Header
identity remains different from original; no broad original equivalence claim.

```sh
cargo build --locked --bin gatkrs
python3 scripts/hc_reference_frozen.py --out tests/work/NEW-hc-reference
```

The script requires saved approved fixtures and fails if absent, without
regeneration. The separate prior SNP audit passes unchanged (12 complete gVCFs and14 guards).
Full regression passes559 Rust tests, with six existing ignored; Clippy with
warnings denied and formatting pass. Licenses,
attribution and dependencies are unchanged. This is still a bounded experiment.
