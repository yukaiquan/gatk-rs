# Milestone 111: isolated developer caller prototype

An independently runnable **Cargo example**, `bounded_caller_dev`, now calls the existing shared Rust API. It is not registered in the main CLI, packaged as a supported tool, or promoted to HaplotypeCaller compatibility. Existing release gates remain in force.

Build and run from the repository:

```sh
./scripts/cargo-local build --release --locked --offline --example bounded_caller_dev
target/release/examples/bounded_caller_dev --bam reads.bam --reference ref.fa --interval chr1:301-750 --access indexed --output new.vcf
```

`--help` must appear alone. All five named parameters are required exactly once. No positional arguments, aliases, unknown parameters or duplicate parameters are accepted. Errors exit 2; successful help/calling exits 0. Input paths must be local existing regular `.bam` and `.fa`/`.fasta` files; reference sidecars must satisfy the existing indexed-reference reader. `--access` is exactly `scan` or `indexed`; the latter uses existing native BAI/CSI with mandatory full-scan integrity auditing. No index is generated. `--interval` is one explicit contiguous `CONTIG:START-END` request, with existing quiet endpoint and evidence checks. Multiple/disconnected requests are not exposed.

The fixed configuration is QuietInterval, DisjointIndel, CONSERVATIVE PCR model, CoveredReference inactive policy. The latter admits header-only output only for the existing fully covered exact-reference subset; it does not admit empty/uncovered or weak-alt data. Existing limits apply: one matching ACGT contig up to 2000 bases, one sample, unpaired evidence with BQ39..41 plus at most one contiguous run of up to five BQ30..38 bases per read, and MAPQ40..60 ([milestone 115 validation](LOCAL-QUALITY.md)), restricted CIGAR/assembly/event semantics, file/read/record/window budgets and explicit rejection of ambiguity. This is a small synthetic research subset, not a general sequencing workflow. The implementation remains the source of exact admission rules; the wrapper never supplies candidate sites or consumes original GATK intermediates.

Output is only a new, ordinary, uncompressed `.vcf` file. `.vcf.gz`, `.g.vcf`, `.gvcf`, `.g.vcf.gz`, unknown suffixes and `-ERC GVCF` are rejected. There is no gVCF, compression, stdout, trace-file or sidecar option. The existing shared VCF bytes and test-only source header are retained; only validated GT/PL/GQ/AD are provided, without invented QUAL/annotations.

All computation finishes before writing. A single-file version of the existing Unix staged publisher synchronizes content and uses an atomic no-clobber hard link. Existing files, directories and dangling symlinks are preserved. Ordinary failures roll back owned output/staging when cleanup remains possible. The destination parent must already exist and be controlled by the caller. This does not promise crash cleanup or safe operation under concurrent directory replacement; termination may leave staging or a fully published file. Unsupported filesystems/platforms fail, with no overwrite fallback. The historical two-file API still uses the same tested machinery.

## Validation and limits

Run `python scripts/developer_entry_audit.py`. A clean temporary source checkout plus the current entry/publisher files builds with locked offline dependencies. The executable runs with an otherwise empty environment, empty PATH and poisoned legacy adapter variables. It does not need Java, Python or a test harness at runtime. Oracle Java and pysam are validation-only tools.

[Acceptance results](developer-entry-results.json) cover synthetic SNP, mixed SNP/short insertion and reference-only fixtures against fixed GATK 4.7.0.0: six original commands, twelve scan/BAI/CSI runs, exact position/REF/ALT/GT/PL/GQ/AD and identical Rust bytes across access modes. Independent VCF decoding is included. Twenty refusals cover formats/arguments, active/out-of-range/disconnected/uncovered intervals, corrupt BAM, missing FAI/index and output conflicts. Refusals create no new VCF; old files are unchanged. Input fixtures use no real samples or pathogen references.

[Regression results](developer-entry-regression.json) record unit/example tests, strict Clippy/format checks and all 13 historical output-publication scenarios. New single-file unit checks inject failures at write, sync, link, cleanup and directory-sync boundaries and check rollback. This is not a rerun of every historical milestone.

No calling algorithm, reference format, M5 handling, dependency or production default changed. New wrapper and synthetic validation code are original project work under the existing project license; existing upstream source/license notices remain applicable. Remaining release gates include broader input/resource contracts, interval semantics, packaging/user acceptance and recovery guarantees. This prototype does not clear them by itself.
