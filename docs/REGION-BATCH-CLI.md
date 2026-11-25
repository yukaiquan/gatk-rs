# RustRegionBatch (explicit experiment)

This Linux-only Rust extension is not an upstream GATK command and is not a production caller. It reuses the [validated Context](REGION-BATCH.md), merger and independent on-disk genotype reader. Each request is independent: no variants or regions are combined across requests.

Install with `cargo install --locked --path . --root /your/new/install`. Run:

```sh
/your/new/install/bin/gatkrs RustRegionBatch --rust-experimental true \
  -R /absolute/reference.fa --manifest /absolute/requests.tsv
```

The UTF-8 TSV has exactly this header and three literal path columns (actual tabs, no quoting or shell expansion):

```text
first	second	output
/absolute/A.gvcf	/absolute/B.gvcf	/absolute/new-result-1
/absolute/B.gvcf	/absolute/A.gvcf	/absolute/new-result-2
```

Limits: 1–32 requests, manifest <=64 KiB, each path <=4096 bytes. Paths must be absolute and normalized. Input files and existing destination parents must be canonical; symlink aliases, same-file input pairs, duplicate/overlapping destinations, unknown columns/options and extra fields are rejected before reference auditing. Repeating source inputs in separate requests is allowed. Existing destinations fail individually, never overwrite. Parents must be trusted and stable while running; path validation is not a defense against an adversary changing the filesystem concurrently.

Input contract is unchanged: two strict original-producer plain single-window region gVCFs (`.g.vcf`/`.gvcf`, <=1 MiB each), short reference (one ACGT contig <=4096 bases), the already validated single-SNP region profile. Acceptance of arbitrary producers, samples, variants, BAM, Caller, CSI, or multi-site integration is not implied. Verification uses only the previously approved positive-depth fixture.

One complete FASTA/layout/FAI/dictionary/M5 audit occurs per invocation. The same opened session is checked for changes throughout the batch. This is same-process reuse, not a persistent cache or long-chromosome validation. Printed `audits` is measured from the actual audit counter, not estimated; `computations` counts completed session operations, not published requests.

Each successful new directory contains `merged.g.vcf` and `final.vcf`. Genotyping reopens its own staged merged file; Combine's in-memory evidence is not handed over. A directory is published by Linux no-replace rename after both stages succeed. Ordinary errors clean owned staging and processing continues. Successful earlier requests remain; **the whole batch is not atomic**. Process termination/power failure can leave staging; no crash-recovery or durability guarantee is added.

Exit codes: 0 all requests succeed; 1 invalid arguments/manifest/preflight; 2 reference/context failure or at least one per-request failure. A preflight-invalid manifest executes no requests. Per-request failures and the audit summary are printed; failures do not masquerade as success.

## Installed verification

```sh
python3 scripts/region_batch_cli_audit.py \
  --binary /absolute/new/install/bin/gatkrs --out /absolute/new/audit-directory
```

[Recorded results](region-batch-cli-results.json): installed binary, `/tmp` working directory and empty runtime PATH; 37 successful requests and 74 complete intermediate/final data-row comparisons against frozen GATK 4.7.0.0 results. These are repeated/reversed executions of **one fixture**, not 37 independent biological cases. Mixed errors, 32-request maximum, empty/33/oversize manifests, aliases, unknown fields/options, existing outputs and concurrent publication are covered. Headers retain genuine Rust provenance and are not claimed byte-identical to GATK. Python is only the test harness, not a runtime dependency. No BAM/Caller execution, new biological fixtures, BioTools edits or previously denied scripts.
