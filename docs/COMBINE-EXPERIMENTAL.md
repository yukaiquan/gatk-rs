# Explicit experimental CombineGVCFs contract

This is a public, opt-in experimental dispatch in `gatkrs`, **not general
CombineGVCFs compatibility**. It wraps the existing validated native merger;
no new inference or BAM integration is introduced.

```sh
cargo build --locked --bin gatkrs
./target/debug/gatkrs CombineGVCFs --rust-experimental true \
  -R REF.fa -V A.g.vcf -V B.g.vcf -O NEW.g.vcf \
  --create-output-variant-index false
```

Only those exact option spellings are supported, with exactly two repeated `-V`
and one of every other required option. `--help` describes
the general mode and points here.
Unknown options, duplicate singleton options, excess/missing values, implicit
opt-in, enabled/omitted index creation and dash-prefixed paths fail. No index is
created. Input and output names must end in `.g.vcf` or `.gvcf`; suffixes do not
replace content validation. Inputs must be local regular UTF-8 plain files.

## Input scope

Exactly two distinct single-sample pinned original HaplotypeCaller 4.7.0.0
producer schemas, one heterozygous biallelic SNP contributor and one wholly
reference track, on the same bounded interval of one simple ACGT contig. The
existing merger validates all header declarations, blocks, sample fields,
reference bases and supported annotations. The reference is at most 4096 bases;
each input/reference is read with the existing 1 MiB budget. All data is
validated before writing. The narrow gate rejects multiple events, two ALT
contributors, indels and other models even if a separate developer example can
handle them. Original covered/explicit-zero-depth/reference-gap tracks are
covered; missing evidence is not guessed. Existing rejection of a SNP overlapping
a positive-depth flat block remains. No new test of that rejected scenario is
introduced here.

Output metadata records the Rust producer truthfully, so headers intentionally
differ from original CombineGVCFs. Sample order follows the existing sorted
canonical order. Existing destination files or index sidecars are refused;
publication uses the existing Unix no-replace staging implementation. Ordinary
write errors clean this attempt's staging, and competing producers cannot
replace each other. No index/VCF pair is published. Process termination,
power-loss durability or hostile replacement of the output directory are not
promised. Non-Unix publication remains unsupported.

The command performs only merging. Its saved output can **separately** be passed
to the prior bounded `merged_genotype_dev rust` entry (see
[its contract](MERGED-GENOTYPE.md)); neither command falls back to Java/Python.
A separate opt-in [GenotypeGVCFs command](GENOTYPE-EXPERIMENTAL.md) now wraps that same bounded model; it has its own admission checks.

## Measured acceptance

[Results](combine-cli-results.json): eight original-file input combinations
(four stored synthetic cases, both orders) match all frozen original merged data
rows, and their outputs independently passed to the existing genotype entry
match all frozen final data rows. Source hashes are checked against
[the prior manifest](core-gvcf-acceptance.json). Twenty-one additional checks
cover the extension alias, CLI rejection, late damage, extra event, bad header,
existing sidecars/source destination, a one-byte file-size failure and concurrent
publication. Rust processes run with empty PATH. No new original Java run,
caller invocation, BAM, real biological data or original input rewriting was
used in this milestone. Old paths also pass: 16 merged-input comparisons and 32
guards, 24 previous profile comparisons, 548 Rust tests (six existing ignored),
all-target Clippy with warnings denied, formatting and inventory drift checks.

```sh
cargo build --locked --bin gatkrs --example merged_genotype_dev
python3 scripts/combine_cli_audit.py --out tests/work/NEW-combine-cli
```

The audit requires previously saved approved synthetic fixtures and fails if
missing. It never regenerates them. Main help and the 312-command matrix identify
this and GenotypeGVCFs as `public_experimental`, separately from 12 `public_partial` commands;
HaplotypeCaller now has a separate [isolated-SNP experiment](HAPLOTYPE-EXPERIMENTAL.md), not an integrated pipeline. Zero commands
are claimed fully implemented. Existing GATK attribution, LICENSE and NOTICE and
all downstream restrictions are unchanged; no new dependencies.

## Explicit Rust-producer pair mode

Add `--rust-input-mode rust-pair` to the command above to merge one truthful
`gatk-rust-isolated-snp-development` source and one
`gatk-rust-reference-only-development` source. Omission retains the original-only
mode; there is no source auto-detection or fallback. Mixed original/Rust sources,
two SNP producers, two reference producers and unknown producer declarations fail.
The existing internal three-to-five-sample entry retains its original threshold.

This pair is limited to a single heterozygous SNP and a pure-reference track with
distinct names and equal coverage bounds, on one ACGT reference of at most 2000
bases. FASTA description text after the sequence identifier is parsed rather
than treated as part of its name. All strict Rust schema, block, allele and
annotation validation still applies. The 1 MiB input limits and publication
protections above remain. Headers are intentionally different from original
GATK: no original GATK command provenance is fabricated.

[Pair results](rust-pair-merge-results.json) compare six complete merged outputs
(three stored reference depths, both input orders) against the independently
frozen [original baseline](ORIGINAL-RUST-PAIR-BASELINE.md). Each has eight exactly
matching data rows. Eighteen additional rejection/publication checks pass, plus
existing-output preservation in each positive case. Source hashes and equality
of each saved Rust producer's rows with its original counterpart are checked.
The Rust processes run with empty PATH; no new BAM, caller invocation or Java
execution is used. The audit requires saved fixtures and never regenerates them:

```sh
cargo build --locked --bin gatkrs
python3 scripts/rust_pair_merge_audit.py --out tests/work/NEW-rust-pair
```

**The ce09878 milestone verified merging only.** Default GenotypeGVCFs still
rejects this header; the later explicit `--rust-input-mode rust-pair` consumer
now verifies the saved products separately (see GENOTYPE-EXPERIMENTAL.md). This
is not a cold three-command pipeline run or general compatibility.
No dependencies, license terms or upstream attribution changed.

A later [independent installed cold-run audit](THREE-STAGE-COLD.md) executes the existing narrow caller→merge→genotype commands on saved approved BAMs; earlier artifact-only evidence above remains distinct.

Later input-only extension: [bounded standard BGZF `.g.vcf.gz` with TBI](CORE-BGZF-INPUT.md) is accepted in these same profiles. Output remains plain text. Earlier plain-only evidence describes its original milestone.

Later output extension: [native BGZF output and independent indexing](CORE-BGZF-OUTPUT.md) is now verified for the same narrow profiles; preceding plain-only statements describe the earlier milestone.

Explicit later extension: [CSI-only input mode](CORE-CSI-INPUT.md) reuses structural validation with full scans. Default TBI-only admission remains unchanged.
