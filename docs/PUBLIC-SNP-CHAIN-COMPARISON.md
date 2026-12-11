# Installed formal CLI: artificial diploid SNP/reference chain

Base: `ef71b322c3dfd66ba48c624239840e0f38ce68da`. This increment adds regression
scripts and evidence only. No Rust implementation, public guard or numeric
formula changes. No species-specific assumptions or real sample input.

## Actual entry points and equivalent parameters

The installed `gatkrs HaplotypeCaller`, `CombineGVCFs` and `GenotypeGVCFs` commands
are used, **not** `target/debug/examples/*`. Each implementation consumes its own
Caller and persisted Combine files. Broad 4.7.0.0 is run independently on the
same raw artificial BAMs and FASTA; none of its gVCFs is a Rust input.

Shared scientific settings: one 2000-base artificial contig, interval
`artificialHigh:900-1400`, diploid default, Caller `-ERC GVCF`, and plain output
with `--create-output-variant-index false`. Combine and Genotype have no additional
interval trimming. Rust-only explicit admission switches are
`--rust-experimental true`, `--rust-reference-only true` for the reference Caller,
and `--rust-input-mode rust-pair` for the downstream native pair. These switches
are not sent to Java. This is scientific parameter equivalence in the verified
subset, not identical argument-list support: Rust does not accept arbitrary
`--sample-ploidy` values on this public Caller.

## First blocker preserved, not silently loosened

The existing locked SNP A input passed formal Caller: 22 rows equal fresh Broad.
The first reference candidate was the earlier development-chain D2 BAM. Broad
accepted it, but formal Rust reference Caller rejected its mix of flags 0/16:
`unsupported record: sorted unique forward unpaired MAPQ60 single-M declared reads required`.
No output was produced. The replay-only reference adapter and public forward-only
profile have distinct contracts. This rejection was frozen on the stated base; see the later strand validation below.

A separately named **FWD** artificial reference sample was generated within the
existing formal contract: same A read starts/lengths, reference bases fetched from
the locked artificial FASTA, flag 0, MQ60/BQ40, one M CIGAR. It is not a relabelled
Broad gVCF or a replacement of the original D2 evidence. The reusable builder
regenerates identical BAM bytes and checks their hash. This fixture is newly
validated; the prior SNP and its geometry were already validated.

## Reproduce

Requires the preserved artificial `same-alt-low` fixture, pinned local jar,
Rust offline dependencies and pysam 0.23.3/HTSlib 1.21. No automatic downloads.
Every output/install directory must be new. Input hashes are checked before work.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --debug \
  --root ../install-public-snp-NEW --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_public_reference.py \
  --fixture ../same-alt-low --output ../evidence/public-forward-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/public-forward-NEW \
  --binary ../install-public-snp-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --flag-negative-source ../evidence/reference-contributor-v1/D2.bam \
  --output ../evidence/public-chain-NEW
```

The checker saves every exact command and stdout/stderr locally. Rust runs with
empty PATH. For example, its Caller arguments are:

```sh
PATH= ../install-public-snp-NEW/bin/gatkrs HaplotypeCaller \
  -R ../same-alt-low/ref.fa -I ../same-alt-low/A.bam \
  -L artificialHigh:900-1400 -ERC GVCF --create-output-variant-index false \
  --rust-experimental true -O A.NEW.g.vcf
```

Reference uses the generated FWD BAM and additionally `--rust-reference-only true`.
Both input orders are exercised for the installed downstream commands:

```sh
PATH= ../install-public-snp-NEW/bin/gatkrs CombineGVCFs \
  -R ../same-alt-low/ref.fa -V A.NEW.g.vcf -V FWD.NEW.g.vcf \
  -O merged.NEW.g.vcf --create-output-variant-index false \
  --rust-experimental true --rust-input-mode rust-pair
PATH= ../install-public-snp-NEW/bin/gatkrs GenotypeGVCFs \
  -R ../same-alt-low/ref.fa -V merged.NEW.g.vcf -O final.NEW.vcf \
  --create-output-variant-index false --rust-experimental true --rust-input-mode rust-pair
```

Broad commands use `java -Xmx512m -jar GATK_4_7_JAR`, the same tool name, inputs,
reference and scientific options, distinct output paths, and omit Rust-only
switches. Its downstream `-V` paths refer only to Broad-produced files.

## Comparison and boundaries

Both orders: Caller A 22 rows (one SNP), Caller FWD 20 reference blocks, merged
22 rows, final one variant. Every ordered data row/column matches, including
POS/REF/ALT/FILTER, GT/AD/DP/GQ/PL, END/MIN_DP and all INFO/QUAL. Only INFO key order
is normalized, with no numeric tolerance. Sample names/order and reference
dictionary names/lengths are checked. Headers' source provenance, timestamps,
commands and descriptive prose are not asserted byte-identical. Whole-file
hashes are recorded separately, not used to claim Java/Rust file equality.

Final position 1169 T→A: QUAL=557.91, AC=1, AN=4, AF=0.250, MLEAC=1,
MLEAF=0.250. A has GT=0/1, AD=15,15, DP=30, GQ=99, PL=566,0,566;
FWD has GT=0/0, AD=30,0, DP=30, GQ=90, PL=0,90,1343. These are observed
comparison results, not runtime constants. All other fields are checked too.

Existing-output checks at all three stages preserve bytes. Truncated late Caller
and merged records reject before publication. The initial negative harness used
an ordinary `.vcf` Combine output and reached only the suffix guard; it was
corrected to `.g.vcf`, with an assertion that the test reaches record validation.
The original evidence remains; the final report records the corrected checks.

This establishes one two-diploid, single-SNP/covered-reference plain chain through
formal explicit experimental CLI. It does not establish arbitrary read geometry,
reverse-reference public Caller, indels, multiallelic sites, larger cohorts,
polyploid or high-coordinate public Caller, or compressed/CSI acceptance here.
Those isolated development results are not inherited by this formal command.

Completed final driver: 10.40 s including fresh Java and Rust runs, both orders
and negatives; this is wall time, not an isolated performance benchmark. The
full evidence is [public-snp-chain-comparison-results.json](public-snp-chain-comparison-results.json).
Exact local argument arrays/logs are retained in
`../evidence/public-snp-chain-complete-v2/commands.json`; the initial D2 rejection
is in `../evidence/public-snp-chain-v1/`. Existing artifacts are not overwritten.
The recovery patch includes code/docs only, not raw reference, BAM or oracle files.

The original reverse-read refusal above is historical. The subsequent
[reference strand validation](PUBLIC-REFERENCE-STRANDS.md) retains its before log
and admits the verified block-only strand case; the current optional negative
argument injects unsupported late flags instead of expecting strand alone to fail.
