# Installed diploid deletion/interior-SNP plain chain

This extends the [Caller checkpoint](DIPLOID-OVERLAP-CALLER.md) to a narrowly checked Rust Combine and independent Genotype path. Defaults, Caller calculations, old isolated-deletion mode and compressed cohort contracts are unchanged. No new numerical model or fixture-specific dispatch was introduced.

## Accepted experimental contract

Both downstream commands require `--rust-experimental true --rust-single-deletion true --rust-input-mode rust-pair`, plain input and plain output. Combine accepts exactly two different diploid sample columns: one real `gatk-rust-single-deletion-development` producer and one `gatk-rust-isolated-snp-development` producer. Each has exactly one heterozygous event. The nonrepeat anchored 1 bp deletion must cover the other sample's SNP. The existing overlap merge enforces complete REF spans, contiguous equal source coverage, bounded reference/records, genotype likelihood/depth/annotation consistency, allele ordering and star projection. The producer kind must agree with the actual event. No names, coordinates, expected QUAL or expected row counts select an implementation.

The new merged source is `gatk-rust-native-combine-deletion-overlap-dev-v1`. Independent Genotype validates this exact complete header, sorted unique sample columns, every reference block and contiguous position, anchor evidence and interior SNP/star fields. The deletion sample's star AD/PL/DP/GQ/SB must equal the checked projection of its anchor. The SNP sample's four-allele AD/PL must be a reversible NON_REF projection of real three-allele evidence; depths, SB, GQ and INFO/raw MQ are checked. Arbitrary star text is not passed through.

For validation only, the already checked interior row is represented as the canonical deletion-star row to reuse the existing full deletion/reference-block validator. That view is never passed to inference or output. Genotype computes from the original persistent Rust merged file through the existing indel-anchor and star-aware joint kernels. Combine uses the same independent reader to check its output before publication.

Both new branches audit the bounded FASTA, FAI and dictionary (including M5 when present) through the existing reference session and check its stability before publication. The initial negative run exposed that the older text-only reference path did not catch a changed base outside represented records; the new overlap contract now rejects that stale-M5 reference. This change is restricted to the new contract. A producer label and a VCF header are not cryptographic proof of the original BAM or reference identity.

## Actual independent differential

The driver uses the exact artificial low-coordinate fixture and pinned Broad 4.7.0.0 jar described in the Caller document. Fresh raw artificial FASTA/BAM are generated in a new directory. Broad and installed Rust independently run HaplotypeCaller. Each engine passes only its own fresh products into Combine and Genotype. Rust runs with empty PATH. Both AB and BA input orders are executed.

| Stage | Rows compared | Result |
|---|---:|---|
| Deletion Caller A | 22 | Complete data rows and sample header exact |
| SNP Caller B | 21 | Complete data rows and sample header exact |
| Combine AB / BA | 41 each | Complete data rows and sample header exact |
| Genotype AB / BA | 2 each | Complete data rows and sample header exact |

The deletion is `chr1:451 TC>T`; the SNP is at deleted base `chr1:452 C>A`. These are fixture coordinates, not implementation conditions. The actual final anchor has ALT `T`, sample GTs `0/1` and `0/0`, AC=1 and AN=4. The interior has ALT `A,*`, GTs `0/2` and `0/1`, AC=1,1 and AN=4. The merged missing GTs are intermediate Combine semantics, not uncovered final samples. This fixture does not establish general no-coverage behavior for the new overlap contract.

QUAL, all INFO values, GT/AD/DP/GQ/PL, reference-block END/MIN_DP and sample association were compared as full data rows, not just selected values or successful exit. Run/producer metadata intentionally differs; no header rewriting or Broad result input is used to obtain Rust calls. The saved rows are audit evidence only.

## Reproduce through installed commands

Use Python with pysam, Java, the pinned jar and an installed candidate. All result directories must be new.

```sh
cargo install --locked --offline --path . --root ../install-overlap-joint
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_callers.py \
 --enable-deletion --enable-joint --binary ../install-overlap-joint/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/diploid-overlap-joint-new
```

The script records every argument vector, source hashes, binary/jar hashes, logs and full row comparisons. Once Caller has emitted `A.Rust.g.vcf` and `B.Rust.g.vcf`, the installed commands are:

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-single-deletion true \
 --rust-input-mode rust-pair -R ref.fa -V A.Rust.g.vcf -V B.Rust.g.vcf \
 -O NEW.merged.g.vcf --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-single-deletion true \
 --rust-input-mode rust-pair -R ref.fa -V NEW.merged.g.vcf \
 -O NEW.final.vcf --create-output-variant-index false
```

Reverse the two Combine `-V` inputs for the second order. The existing driver without `--enable-joint` still records the old pair-route rejection; it must not be read as a completed joint test.

## Failure protection and retained scope

The final cold run passed 10 Caller negatives and 26 downstream negatives: absent/duplicate/incorrect sources, producer/event disagreement, duplicate sample identity, corrupted AD/PL, altered star evidence, missing star, wrong span/contig/QUAL, damaged last reference record, stale reference M5, old mode, pre-existing output and index sidecar. Rejections leave no new output; existing sentinels are preserved. These are ordinary synthetic format mutations, not biological input expansion.

Locked offline Rust tests and strict all-target Clippy pass. Existing six- and twelve-sample remote-SNP plain/native-BGZF cohort chains are rerun independently with the candidate, including their negative and HTSlib readback checks; details are recorded in `diploid-overlap-joint-results.json`. Those CSI checks establish regression of the old compressed contracts, not compressed support for this new overlap mode.

Still unverified or rejected here: longer/repeated deletions, indels plus additional events, more samples, other ploidies, arbitrary reads, compressed overlap input/output and general high-coordinate overlap. The new public behavior is opt-in experimental only. No natural/production/pathogen input, main-branch update or deployment is part of this milestone.
