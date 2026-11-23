# Bounded CombineGVCFs developer prototype (synthetic only)

This is not main-CLI or general GATK support. The isolated Rust example combines two specific local plain-text gVCF shapes. The subsequent GenotypeGVCFs call is the unmodified Java oracle, not a Rust implementation. No external genomic data is used.

From the workspace root (with the pinned JAR installed):

```sh
j=upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar
python joint-oracle/run.py --jar "$j" --out tests/work/joint-oracle/verified-ab
python joint-oracle/run.py --jar "$j" --out tests/work/joint-oracle/verified-ba --reverse-inputs
CARGO_NET_OFFLINE=true ./scripts/cargo-local build --locked --example combine_gvcfs_dev
CARGO_NET_OFFLINE=true ./scripts/cargo-local test --locked --lib output_pair::unix::tests::single_file_publication_and_failures
python joint-oracle/verify_rust.py --out tests/work/joint-oracle/rust-verified
```

Use fresh output directories. To invoke only the prototype:

```sh
target/debug/examples/combine_gvcfs_dev REF.fa A.g.vcf B.g.vcf NEW.g.vcf
```

The independent Python test reads both original and prototype VCFs and checks byte equality of **data rows**, not headers. It also runs pinned GenotypeGVCFs on the Rust-generated intermediate and requires identical final data rows to the original-CombineGVCFs pipeline. The Rust process runs with empty PATH. Reference block cuts, sample order, likelihood remapping at a heterozygous SNP, positive-depth reference vs. alternate evidence and explicit-zero vs. missing sample state are exercised. The first fixture runs both input orders; a distinct second fixture uses a nonuniform reference, simultaneous/staggered singleton blocks and a single SNP.

Scope: two distinct diploid samples; one simple uppercase ACGT FASTA contig <=4096 bases; <=1 MiB per regular input; sorted, nonoverlapping inputs; identical minimal VCFv4.2 metadata; only the explicit 0–1 and 1–100 GQ bands; all sample GQ values 0..99; explicit END on reference blocks; DP=MIN_DP for reference blocks; only singleton biallelic 0/1 SNPs with NON_REF and no coincident SNPs. Unsupported metadata, INFO/FORMAT, custom GQ bands, mismatched cardinality, indels, multiallelic records, hom-alt or phased SNPs, compressed files and multi-contig/cohort inputs are not implemented. Refusals exit 2 and leave the output path unchanged under ordinary filesystem errors. The destination must have a nonempty stem and exact lowercase `.g.vcf` suffix. An existing entry or adjacent `<output>.idx`, `<output>.tbi`, or `<output>.csi` (including dangling links) is not overwritten; no index or original command-line provenance header is emitted. Publication uses the existing staged no-clobber helper. As with that helper, use an existing caller-controlled Unix directory and exclude concurrent replacement/renaming; there is no crash recovery guarantee or rollback guarantee if the filesystem itself prevents cleanup. Sidecars are prechecked, not concurrently locked.

The narrow records checked here are not sufficient to infer behavior for other admitted combinations or to release the prototype. Before release, independently expand the oracle matrix for exact single-base and boundary behavior, gVCF version/metadata and configurable bands, malformed inputs, coverage patterns, publication on additional filesystems, and any future expanded allelic/ploidy evidence. Original-Known source/license tracking is unchanged; the Rust example and fixtures are independently authored.

## Integration verification (2026-11-23)

Integrated from the reviewed four-file patch (31,048 bytes; SHA256 `71226a4083b5c2a876153d64d6ab62fef98dba7d13cbb2cf0908d03945681daa`).

On the existing pinned local GATK installation, both original input orders passed. Rust with an empty PATH matched all 10 intermediate and 3 downstream data rows for each order; the independent second fixture matched 6 intermediate and 1 downstream rows. All 30 input-refusal and output-protection cases passed. `cargo fmt --check`, strict all-target Clippy, 201 standard tests (6 ignored), and 65 example tests passed. Generated fixtures, Java outputs, logs and verification JSON remain under ignored `tests/work/` and are not committed.

This verifies only the documented developer prototype and tested combinations. It does not implement Rust GenotypeGVCFs, register a main CLI command, or change the existing caller/Q10 path. Existing LICENSE, NOTICE and third-party source tracking remain in force; no dependency or third-party source was added.
