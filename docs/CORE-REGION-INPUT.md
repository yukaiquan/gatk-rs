# Standard region-extracted gVCF input: measured incompatibility

Baseline: private main `5108731`. No production code or admission changed.
[Actual results](core-region-input-results.json) preserve commands, hashes,
extracted rows, original merged/final rows and Rust errors.

The saved, unchanged original single-SNP `balanced24` gVCF and pure-reference
`depth3q30` gVCF use the same 1600-base reference. Their hashes match the prior
approved `original-rust-pair-baseline.json`. Reference evidence at SNP500 is
DP=3, GQ=9, PL=0,9,104, not a zero/flat terminal block. Every extracted reference
block also has positive depth/GQ and non-flat PL. No BAM or caller was run.

## Extraction and original behavior

No standalone bcftools executable is installed. This test invokes actual bundled
bcftools 1.21 through pysam 0.23.3, not a Python reimplementation of selection.
Existing inputs were losslessly BGZF-compressed and indexed in a fresh test
directory, then `view -r chr1:450-550 -Ov -o extracted.gvcf source.g.vcf.gz`
was applied to each. Nothing postprocesses the output or rewrites its header,
coordinates, dictionary or evidence. The standard tool itself adds PASS and
bcftools provenance declarations and reserializes floats (e.g. 0.500 to 0.5);
the report records these changes explicitly.

Record overlap retains complete blocks, not clipped blocks:

- SNP producer: 381–499, SNP500, 501–620.
- Reference producer: 301–740, crossing both extraction boundaries.

Pinned GATK 4.7.0.0 CombineGVCFs ran with `-R`, repeated `-V`, no `-L`, and
`--create-output-variant-index false`, followed by GenotypeGVCFs with the same
index prohibition. Both input orders succeed with identical five merged rows:
301–380, 381–499, SNP500, 501–620, 621–740. The SNP sample is missing (`./.`)
on the outer blocks; this is not zero-depth evidence. Final output is one
SNP500 T>A: QUAL457.09, AC1, AN4, reference GT0/0 DP3 and variant GT0/1 DP24.
All complete rows are in the report. This is region-input acceptance, not a
claim of multi-interval stitching or new caller compatibility.

## First actual Rust failures and further static constraints

Default Combine exits2 with `reference identifier`; default Genotype exits2 with
`one simple FASTA contig required`. The unchanged FASTA header is
`>chr1 synthetic`: those default parsers require the entire header after `>`
to be a simple identifier. This predates region extraction.

An independent probe using the already available Genotype
`--rust-indexed-reference true` passes that reference stage but exits2 with
`unexpected/conflicting merged declaration`. Original Combine retains the
bcftools metadata, which the strict merged schema does not admit. All six Rust
invocations leave no output. No headers were removed to bypass this check.

Source inspection (not a dynamically reached algorithm failure) also shows:
`native-gvcf-oracle/schema.rs` rejects extra producer declarations, and
`examples/native_combine_gvcfs_dev.rs` requires equal first/last producer
coordinates. The extracted tracks demonstrably differ. Merely allowing the
reference description or ignoring provenance would therefore not complete this
contract; missing outer-sample evidence must be handled and independently tested.
We retain all rejection boundaries rather than claim a partial fix is support.

## Reproduction and next acceptance

```sh
cargo build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/core_region_input_audit.py \
  --out tests/work/NEW-region-input
```

Requires the saved approved fixtures and pinned JAR; generates no biological
inputs. Initial harness attempts stopped before Java due to version lookup and
a too-strict byte-equality assertion for bcftools float serialization; the final
run records the tool's genuine output. Future implementation needs separate
reference-description, bounded provenance and unequal-coverage contracts, then
complete merged/final-row and failure-protection comparisons. No BioTools files,
other repositories, dependencies, licenses or existing prohibited paths changed.
