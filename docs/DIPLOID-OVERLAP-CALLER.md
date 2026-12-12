# Diploid deletion overlapping another sample's SNP: Caller checkpoint

Historical Caller checkpoint. The subsequent checked plain downstream integration is documented in [DIPLOID-OVERLAP-JOINT.md](DIPLOID-OVERLAP-JOINT.md); the refusal below records the pre-integration command, without the new explicit downstream selector.

This is a narrow experimental Caller integration, not a completed overlapping-event joint chain. It changes no numerical kernel, default admission, Combine or Genotype code.

`HaplotypeCaller --rust-experimental true --rust-single-deletion true` explicitly selects the existing checked `deletion_annotations_dev::call` implementation. It emits its real `gatk-rust-single-deletion-development` source, never a Broad source. Output is plain gVCF only; reference-only and bundle options cannot be combined with it. Existing reference/dictionary, bounded-input, interval and output/sidecar checks remain. The underlying kernel requires one assembled, heterozygous diploid nonrepeat anchored 1 bp deletion, all retained evidence spanning the event, checked unpaired full-M/internal-1D reads, and bounded qualities/read count. It does not admit arbitrary indels, paired reads, mixed events, large references or other ploidies. The ordinary experimental SNP route still rejects this deletion.

## Independent raw-input differential

The driver reproduces the deterministic `deletion_A` geometry of `native-gvcf-oracle/prepare_overlap_native.py` at experiment commit `e40b385b96b5d5c1fdf8ca6fcebc3f6f274460f1`. It generates a new random-seed-128019 artificial 2000-base `chr1` reference and two independent BAMs, each with 24 Q40/MAPQ40 unpaired reads. A has a heterozygous deletion anchored at 451 (`TC>T`); B has a SNP at the deleted base 452 (`C>A`). Both use `-L chr1:300-610 -ERC GVCF`, default diploidy. No natural, production or pathogen sequence is used. This is low-coordinate evidence, not a long-chromosome claim.

Broad GATK 4.7.0.0 jar SHA-256 is pinned to `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. Each engine runs its own Caller from these raw BAMs. Rust runs with empty PATH, without Java-generated intermediate inputs. Broad runs its own Combine and Genotype from its own freshly generated Caller products. Hashes, commands, exit codes and first differences are retained in `results.json` and logs.

Observed before integration: installed Rust rejects A with `one isolated SNP required`; its existing development deletion kernel matches all 22 Broad rows exactly. Installed Rust already matches all 21 B rows. After integration, both installed Caller commands match the complete column/sample header and all respective data rows byte-for-byte, including QUAL, INFO, FORMAT and reference blocks. Producer/run header metadata is intentionally different and is not claimed byte-identical.

Ten negative checks cover absence of the experimental switch, absence of the deletion switch, conflicting reference-only/bundle modes, truncated BAM, 2 bp deletion, insertion, wrong dictionary M5, existing output and existing CSI sidecar. Rejected commands publish no output; pre-existing sentinels remain intact.

## Reproduce

Use an installed candidate binary, Python with pysam, Java and the pinned jar. Paths below are local layout examples; the output directory must not exist.

```sh
cargo install --locked --offline --path . --root ../install-overlap-caller
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_callers.py \
  --enable-deletion --binary ../install-overlap-caller/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/diploid-overlap-callers-fresh
```

The generated exact installed deletion call is:

```sh
gatkrs HaplotypeCaller --rust-experimental true --rust-single-deletion true \
  -R ref.fa -I A.bam -L chr1:300-610 -ERC GVCF \
  --create-output-variant-index false -O NEW.g.vcf
```

Omit only `--rust-single-deletion true` for B. `--enable-deletion` is a driver selection, not a biological flag or hidden oracle input. The driver never uses Broad records to construct Rust outputs. Without it, the same driver records the original installed rejection; optional `--deletion-example` can isolate the existing kernel.

## First remaining blocker

For both AB and BA input orders, fresh Broad Combine produces 41 records and Genotype produces 2. Installed Rust Combine consuming its own fresh A/B Caller files, with `--rust-input-mode rust-pair`, fails before publication:

```
ERROR: experimental contributor count or heterozygous genotype contract
```

The current default pair branch in `src/combine_gvcfs.rs` expects exactly one event; this pair has two distinct sample events, including a spanning deletion. Removing that check would not prove correct reference spans, star/allele projection or source admission. No guard was removed and no Rust final VCF was generated. The next independently testable implementation is a checked Rust-deletion-plus-overlapping-SNP Combine contract and allele projection, followed by independent Genotype. The frozen/Broad 41/2 rows do not count as Rust downstream acceptance.

## Regression and recovery

The complete locked offline Rust tests passed (459 passed, 10 ignored), as did strict all-target Clippy. The prior separated-SNP native Caller→Combine→Genotype chain was rerun with the candidate: both orders, 15 negative cases, independent Rust CSI and Broad TBI queries, and publication race with exactly one winner. Defaults remain unchanged. Exact local artifacts and recovery patch are preserved outside the source tree; BAMs, FASTA, jar, binaries and bulky logs are not committed or uploaded.

This checkpoint proves the particular raw-BAM Caller differential and preserves the downstream refusal. It does not establish arbitrary deletion, repeat, multiple-event, six-ploidy, long-coordinate or general GATK parity.
