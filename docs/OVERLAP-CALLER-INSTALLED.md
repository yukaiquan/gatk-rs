# Installed experimental overlapping paired single-SNP Caller

Follow-up: [restricted plain Combine](COMBINE-OVERLAPPING-SNP.md) now accepts this source with a covered reference producer. The downstream rejection below records the earlier Caller-only stage; [Restricted plain Genotype](GENOTYPE-OVERLAPPING-SNP.md) subsequently passed; compressed overlap output remains closed.


This stage connects the reference-confidence/quality work from a07f1dca to the installed `gatkrs HaplotypeCaller`, under the existing `--rust-experimental true` switch. It adds no new option, default behavior, scientific formula, Combine/Genotype admission or compressed output.

The dispatcher inspects original paired metadata and validates the complete input before selecting a profile; it never catches an unsuccessful single-end/nonoverlap call and retries another algorithm. Existing nonoverlap paired producers keep their previous source and calculation. Overlap produces the truthful distinct marker:

```
##source=gatk-rust-overlapping-paired-snp-development-v1
```

## Admission and evidence

The overlap classification requires all complete fragments to overlap (no mixture of overlapping and disjoint pairs), proper FR flags 99/147, first end starting before the second and ending before its end (no containment). Existing checks remain: reciprocal mate references/positions and signed TLEN, declared identities/read groups, one sample/contig, sorted single-M 30–512-base records, <=128 records, MAPQ40..60/BQ20..40, no indel-quality tags, bounded reference/request and complete ends inside the request. Assembly must independently discover exactly one heterozygous biallelic SNP; every retained likelihood column must span that site. Unsupported shapes fail before output publication. There are no fixture names, coordinates or PL/QUAL constants in this dispatch.

Overlap quality adjustment, PairHMM/annotations and prepared reference-confidence processing are reused unchanged. Output is a new plain `.g.vcf`, with index creation explicitly disabled. Paired BGZF/CSI bundles remain rejected. Broader overlaps, clipping, multiple events and general paired calling are not claimed.

## Actual installed results

Offline `cargo install --offline --locked --path . --root ../install-overlap-caller-v1` produced the tested executable. Rust subprocesses ran with empty PATH. Fresh Broad GATK 4.7.0.0 used exactly the same original artificial BAM, reference, interval and ERC parameters. No Broad file was used as Rust input.

| Synthetic input | Rust/Broad data rows | Result |
| --- | --- | --- |
| Agreeing overlapping mates, Q39/40 | 20/20 | every data line identical |
| Six conflicting fragments | 20/20 | every data line identical |
| Agreeing overlap with variable Q20/25/35/40 | 20/20 | every data line identical |
| Nonoverlap control | 40/40 | every data line identical; old source retained |

This includes all reference blocks, END/DP/MIN_DP/PL/GQ and the SNP QUAL/INFO/FORMAT. HTSlib/pysam independently read each Rust VCF. Full rows, command lines, jar/BAM/binary hashes and failures are in [results](overlap-installed-results.json), total 8.22 seconds. Header provenance intentionally differs; compressed bytes and general biological compatibility are not asserted.

Thirteen negative cases passed: missing opt-in; bundle attempt; existing sidecar; truncated BAM; contradictory mate position; late abnormal flag; orphan; nonstandard CIGAR; mixed overlap geometry; mixed paired/unpaired records; unsupported quality; and both downstream input orders with an existing real covered-reference producer. Those Combine calls reject `Rust pair requires one SNP producer and one reference producer`. Separate no-clobber checks preserve all four existing successful outputs byte-for-byte. No partial file or staging residue was left. Default argument rejection uses existing exit 1; data-contract rejection uses exit 2. The initial test assumed exit 2 for default rejection; that test assumption was corrected, without changing runtime exit behavior.

195 library tests and strict Clippy passed. [Old nonoverlap paired regression](overlap-installed-old-paired.json) retained exact 40/30-row Broad matches and 10 negatives (3.53 seconds). [Old native compressed chain](overlap-installed-native.json) retained both orders, full data comparisons, 54 Rust CSI/54 Broad TBI queries, 15 negatives and concurrent single-winner protection (9.13 seconds).

## Replay

From the source directory with existing locked local artificial fixtures, a new output directory and the pinned jar:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-overlap-caller-new
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_installed.py \
 --case ../evidence/overlap-quality-differential-v2 --fixture ../same-alt-low \
 --binary ../install-overlap-caller-new/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --reference-product ../evidence/paired-combine-v2/R.Rust.g.vcf \
 --output ../evidence/overlap-installed-new
```

A single supported invocation is:

```sh
../install-overlap-caller-v1/bin/gatkrs HaplotypeCaller \
 --rust-experimental true -R ../same-alt-low/ref.fa \
 -I ../evidence/overlap-quality-differential-v2/agree.bam \
 -L artificialHigh:900-1400 -ERC GVCF --create-output-variant-index false \
 -O NEW.g.vcf
```

The source contract deliberately does not identify this output as Broad or as the old nonoverlap producer. Downstream overlap interoperability remains a separate task. Local code/evidence and a replay-verified patch only; no raw inputs in the patch, no push/upload/deployment or species customization.
