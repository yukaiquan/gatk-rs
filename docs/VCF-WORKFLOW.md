# Local VCF select → validate → export workflow

This workflow uses existing bounded Rust commands, not a BAM caller or joint-genotyping entry. Python standard-library code only orchestrates subprocesses, staging and publication; all VCF processing is done by `gatk-rust`. Java is needed only for the optional pinned comparison audit.

```sh
./scripts/cargo-local build --locked
python3 scripts/vcf_workflow.py \
  -V cohort.vcf.gz -O analysis-result \
  --sample a --sample z \
  --interval chr2:8-12 --interval chr2:10-21 --interval chr1:9-11
```

Input requirements are inherited from the existing SelectVariants proper sample-subset path: 2–128 input samples, choose fewer than all of them, supported one/two-ALT ordinary SNPs and known GT/AD/DP/FT/GQ/PL plus supported INFO fields. Repeated intervals use the existing union semantics; overlapping requests do not duplicate rows. Indexed standard BGZF and plain VCF with a supported existing Tribble index work with intervals. The script does not create or modify input indexes. For a Java-free setup, native `IndexFeatureFile -I cohort.vcf.gz` creates the needed TBI before invoking the workflow.

Successful `analysis-result/` contains `selected.vcf.gz`, its native `.tbi`, `alleles.tsv`, per-stage stderr logs and `run.json`. The TSV has CHROM/POS/REF/ALT/FILTER/AC/AN/AF and, for each sorted sample, GT/DP/GQ plus reference/selected-ALT depth pairs. One row is emitted per ALT. GT is not projected. Default table export skips filtered records; `--show-filtered` includes them. Selection retains them, so validation can reject a filtered record too. No missing data or unsupported genotype is silently promoted into a supported call.

Optional `--reference reference.fa` enables the existing REF check, requiring FAI/dictionary. Optional `--known-sites known.vcf.gz` enables the existing bounded indexed sites-only IDS check. Without either, the script explicitly excludes that unavailable category. Default validation therefore checks ALT usage and chromosome counts, not reference or rsID identity. Unused ALT after sample selection is an error: this workflow does not automatically remove ALT. See VALIDATE-VARIANTS.md for missing-overlap IDS semantics and all limits.

`--binary /absolute/path/gatk-rust` selects a built executable. Each command has a 300-second timeout. There is no Java/Python VCF-processing fallback. `run.json` records the actual staging execution paths, not rewritten replay paths; the command above is the supported rerun interface.

## Failure/publication contract

The output directory must not exist. On Linux with `renameat2`, work takes place in a private sibling temporary directory and the whole directory is atomically renamed using RENAME_NOREPLACE only after every command succeeds. A destination created concurrently is not replaced. A failed command/timeout/publication removes this invocation's staging directory; pre-existing output is not touched. Parent directory must already exist. Platforms without the Linux no-replace operation fail explicitly. This is normal-error cleanup and atomic visibility, not crash durability: a process kill, power loss or cleanup failure may leave a hidden staging directory. No filesystem synchronization guarantee is made. Individual underlying commands retain their own existing overwrite/error contracts; use the workflow for this single-directory publication boundary.

## Header correction

The prior discrepancy came from preserving incoming metadata order and appending regenerated counts. HTSJDK sorts metadata text using Java UTF-16 ordering, except contig definitions compare by dictionary position. SelectVariants now applies that rule after assembling the header in sample-subset or interval paths. Fileformat stays first, followed by ordered metadata, then sample columns. Contig order is retained even when it is chr2 followed by chr1. Record order and content are unchanged. Unrelated site-only selection, unknown metadata normalization, duplicate-definition reconciliation, version conversion and engine-option parity are not expanded.

## Exact evidence

`python3 scripts/vcf_workflow_audit.py --out tests/work/workflow-fresh` generates ordinary synthetic three-sample VCFs with one/two-ALT SNPs on two contigs, shuffled metadata and FILTER variants. Both full CLI chains run from identical inputs. The original 4.7.0.0 jar SHA256 is checked. Optional `--reuse previous-audit-directory` reuses saved original outputs only after checking the input bytes; it still reruns the Rust chains and guards. Rust chain execution uses empty PATH (the Python interpreter and Rust binary are addressed explicitly).

[Recorded results](vcf-workflow-results.json): three metadata orderings × plain/BGZF input × three interval/filter profiles. The comparison uses **entire decompressed VCF bytes in their actual order**, not sorted metadata lists, and complete final TSV bytes. Input sample order z/a/m and reversed selection-argument order exercise output sample sorting. The overlapping interval profile checks deduplication. Plain-input indexing in the audit uses the original (native Tribble creation is unsupported); processing and all output indexing in the Rust chain are native.

Six failure cases cover a late malformed record, validation-stage unused ALT, existing result directory, unknown sample, out-of-bounds interval and missing compressed index. They verify unchanged pre-existing files, no result directory for fresh failures and no staging leftovers. This is finite tested coverage, not unrestricted VCF compatibility. [Regression summary](vcf-workflow-regression.json) records existing subset, interval, table and Rust checks. NOTICE retains upstream attribution; no new dependency, real biological data, pending BAM/joint entry or other project changes.

## Native alternative

[ RustVcfWorkflow ](NATIVE-VCF-WORKFLOW.md) provides a single native command using the same implementations. This Python entry remains independently supported; diagnostics and stage timeout behavior differ.
