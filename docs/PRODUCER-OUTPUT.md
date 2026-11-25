# Caller producer output interface, not new caller capability

HaplotypeCaller CLI and both calling paths remain unchanged. This milestone does **not** run HaplotypeCaller, inspect BAM, expand algorithms, or establish a newly executed Caller-to-Combine chain. It reads previously saved Rust producer text whose hashes were recorded by the earlier approved cold-run acceptance.

## Interface gap and implementation

Previously the shared directory publisher only expressed `merged.g.vcf.gz` and `final.vcf.gz`. It relied on callers to validate semantic content; indexing by itself cannot certify GT/PL/AD or producer identity. Reusing the merge wrapper for a single-sample Caller artifact would label the file as merged without providing its own strict validation boundary.

`core_gvcf_output::publish_producer_csi_bundle(target, reference_text, producer_text)` now:

1. Calls `native::validate_rust_producer`, a single-file wrapper around the existing exact Rust schema and record decoder. It verifies the truthful SNP/reference source, sample/header schema, complete contiguous blocks, actual REF, expected event count, NON_REF, PL/GQ/AD/SB and annotation consistency under existing budgets.
2. Passes the unchanged original text to the existing BGZF writer and CSI builder through the same directory staging/publishing implementation.
3. Publishes a new directory containing `sample.g.vcf.gz` and `sample.g.vcf.gz.csi` only after index validation succeeds.

No per-sample reconstruction or statistical recomputation is used to generate output bytes. A pure-reference producer must have no SNP; the SNP producer must have exactly one. The wrapper does not validate one file by merging it with a made-up second sample. FASTA identifiers follow the existing Rust-pair first-token convention: the initial implementation rejected the frozen `>chr1 synthetic` reference, and was corrected to accept its description without rewriting input.

The generic existing merged/final wrappers retain their filenames and behavior. Target and parent metadata errors propagate; existing files/directories/symlinks are not replaced. Ordinary validation/write/index errors clean the private staging directory. Crash durability and cleanup after forced process termination are not promised.

## Evidence actually executed

The audit reads only the reference FASTA and saved `snp.g.vcf`/`reference.g.vcf` listed in `docs/three-stage-cold-results.json`. It does not hash or open the BAM paths present elsewhere in that historical manifest.

* Twelve saved publications: SNP/reference from three reference-depth cases and both historical input orders. They represent **four distinct producer byte contents**, not twelve independent biological scenarios.
* Each BGZF payload decompresses byte-for-byte to the source, including every header line, truthful source, reference-block END, NON_REF and sample field.
* 36 explicit CSI-path HTSlib queries check whole coverage, within-block overlap and beyond-end empty results.
* 24 guards check retained outputs, unknown/mismatched/duplicate producer, missing NON_REF, malformed PL/SB/REF, block INFO error, trailing invalid record, write failure, pre-existing empty directory, dangling symlink and same-target publication race.
* Two shared publisher unit tests cover failed/partial index generation and invalid generated CSI cleanup. The saved-file probe is ignored in ordinary runs and invoked explicitly by the audit.
* Existing pure-gVCF Combine/Genotype regression: 14 chains, 36 regional CSI queries plus two empty-index checks, 39 guards. This checks existing merged/final publishers after the shared refactor.
* All-target strict Clippy and formatting pass. **The full test suite was not executed**, to avoid running tests which might access BAM or Caller. No claim of fresh full-suite acceptance is made.

Rust probes run outside the checkout with empty PATH. Python and HTSlib verify results only. [Recorded hashes, exact source declarations and queries](producer-output-results.json).

## Reproduction and remaining boundary

```sh
cargo test --locked --bin gatkrs --no-run --message-format=json > tests/work/producer-test-build.json
upstream/csi-oracle-venv/bin/python scripts/producer_output_audit.py \
  --out tests/work/new-producer-output-audit
```

This uses the compiled test probe for the reusable production function, not a new CLI or caller example. Approved retained artifacts are required; there is no regeneration fallback. The validator checks reference text <=2000 bases and bounded producer text, not full indexed-FASTA identity/M5. Future Caller integration must preserve the actual caller's reference and interval contract and receive its own authorized end-to-end acceptance. Downstream Rust-pair commands' compressed-input restrictions are not changed by this output interface. The stored bytes and CSI do not by themselves prove those consumers accept the new bundle.

No unknown producer, paired input, new variant scenario, multiple-site calling or prior restricted workflow is enabled. Existing upstream license and attribution records remain unchanged.

Follow-up: [installed rust-pair CSI file handoff](RUST-PAIR-CSI-HANDOFF.md) verifies the existing downstream compressed path using freshly published text bundles. It does not run Caller or add a producer CLI.
