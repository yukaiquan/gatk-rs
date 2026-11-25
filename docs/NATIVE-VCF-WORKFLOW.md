# Native local VCF workflow

Update: [explicit streaming mode](WORKFLOW-STREAM.md) connects large plain VCF selection, BGZF/TBI, validation and wide TSV under one directory publication. Default options and budgets remain unchanged. `--include-id` adds ID after AF when requested.

Update: [bounded stable coordinate reordering](TRIM-COORDINATE-ORDER.md) closes the crossing-record refusal described historically below. Input/dictionary order and resource bounds remain explicit.

Update: [bounded two-ALT indel trimming](TWO-ALT-INDEL-TRIMMING.md) now supports the measured suffix/prefix/POS transformation. Historical trimming refusal below is superseded within that scope; genotype filtration remains unsupported.

Update: [two-ALT short-indel subsets](TWO-ALT-INDEL-SUBSETS.md) now support the documented default ALT-retaining shape. Trimming and genotype filtration of that shape remain rejected.

Update: [bounded short-indel unused-ALT removal](SHORT-INDEL-ALT-REMOVAL.md) is now verified, including FT/no-call and the native workflow. Earlier rejection descriptions below are historical for that operation.

Update: [short-indel FT/no-call support](SHORT-INDEL-GENOTYPES.md) extends the bounded genotype path and native workflow. Historical SNP-only genotype restrictions below are superseded for that exact scope; indel unused-ALT removal remains rejected.

Update: bounded biallelic anchored 1–20-base indels now pass sample selection and the native downstream workflow; [current scope and evidence](SHORT-INDEL-WORKFLOW.md). Genotype filtration and unused-ALT removal on indels remain unsupported.

Optional [genotype filtration and no-call selection](GENOTYPE-ARRAYS-WORKFLOW.md) now precede the original workflow stages; defaults remain unchanged.

Optional [hard-filter stage](WORKFLOW-FILTERING.md) now runs after selection and before indexing; without filter arguments the original path remains unchanged.

See [standard Cargo installation and a complete synthetic example](WORKFLOW-INSTALL.md) for independent installed-binary acceptance.

`RustVcfWorkflow` is a Rust extension, not an upstream GATK command. It calls the existing SelectVariants, IndexFeatureFile, ValidateVariants and VariantsToTable implementations directly. Runtime needs neither Python nor Java. The independent [Python orchestrator](VCF-WORKFLOW.md) remains unchanged.

```sh
cargo build --release --locked
./target/release/gatk-rust RustVcfWorkflow \
  -V cohort.vcf.gz -O new-results \
  --sample A --sample B \
  --interval chr1:100-200 --interval chr1:180-300
```

The output parent must already exist; the destination must not exist. Input is local plain or standard BGZF VCF with the index required by the existing selection contract. Sample selection must be a proper subset of the bounded 2–128 sample input. One/two-ALT SNP and FORMAT/INFO limitations are inherited from [SelectVariants](SELECT-INTERVAL-FILES.md). Interval selection uses the existing bounded scan, not a new random-access implementation or universal stale-index detector. This command does not support arbitrary gVCF, BAM or joint calling.

## Parameters and artifacts

- `-V` / `--variant`: one input; `-O` / `--output-directory`: one new result directory.
- Repeat `--sample` (required) to map to `-sn`, and `--interval` to map to `-L`.
- Optional `--reference` maps to validation `-R`; otherwise REF validation is explicitly excluded.
- Optional `--known-sites` maps to validation `--dbsnp`; otherwise IDS validation is explicitly excluded. Both resource contracts remain bounded; see [validation](VALIDATE-VARIANTS.md).
- `--show-filtered` includes filtered records in the table. Selection itself retains them by default.
- Unknown options and duplicate singleton options fail. `--help` prints usage. There is no external-binary option.

Published directory contents: `selected.vcf.gz`, `selected.vcf.gz.tbi`, `alleles.tsv`, and `run.txt` (escaped argument trace containing temporary execution paths). The fixed table contains CHROM/POS/REF/ALT/FILTER/AC/AN/AF and sample GT/DP/GQ, with split per-ALT AD. Selection disables automatic indexing and the upstream command header; native indexing is a separate linked stage. Only the final published absolute directory is printed to stdout. Diagnostics go to stderr. Success exits 0, argument errors 1, workflow failures 2 with the failing stage where applicable.

The data products match the Python runner in the tested scope, but operational diagnostics differ: native uses `run.txt` and stderr, not Python's `run.json` and per-stage logs. Native direct calls have no separate 300-second stage timeout. Existing input/resource bounds still apply.

## Publication guarantees

Linux only: a private mode-0700 sibling staging directory is reserved atomically. A single `renameat2(RENAME_NOREPLACE)` publishes the complete result directory on the same filesystem. Existing files, directories and dangling symlinks are never replaced, including concurrent publication. Unsupported kernels/filesystems fail rather than falling back to overwriting rename. Ordinary errors clean up staging; cleanup errors are reported. This is atomic visibility, not fsync-backed crash durability: process abort, SIGKILL or power failure may leave staging behind. Input files are not modified.

## Evidence

[Results](native-workflow-results.json) cover 18 native/Python/original chains (three metadata orders, plain/BGZF, three interval/filter profiles). Compressed VCF and TBI bytes match the Python runner; ordered decompressed VCF and TSV match fresh pinned GATK 4.7.0.0 runs. A separate synthetic FASTA/known-sites case validates optional REF+IDS mapping. Ten rejection/protection cases and eight concurrent CLI races pass. Rust invocations run with empty PATH; Python/Java are audit dependencies only. [Regression](native-workflow-regression.json) records Rust checks. No new dependencies or changes to pending BAM/joint integrations.

Reproduce after building the debug binary:

```sh
python3 scripts/vcf_workflow_audit.py --out tests/work/original-new
python3 scripts/native_workflow_audit.py --baseline tests/work/original-new --out tests/work/native-new
```
