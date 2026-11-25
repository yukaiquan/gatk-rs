# Independent merged-gVCF development input

`merged_genotype_dev` reads a saved merged gVCF directly. It validates the whole
file before passing its unchanged text to the existing joint inference model.
It does not split the input into single-sample files, run CombineGVCFs again, or
invoke Java/Python. This is a bounded example, not a public `GenotypeGVCFs` CLI.

```sh
cargo build --locked --example merged_genotype_dev
./target/debug/examples/merged_genotype_dev original REF.fa MERGED.g.vcf NEW.vcf
# For the existing Rust native-combine development producer's header:
./target/debug/examples/merged_genotype_dev rust REF.fa MERGED.g.vcf NEW.vcf
```

Modes are explicit; no fallback or guessed producer. `original` accepts the
pinned 4.7.0.0 merged metadata schema, `rust` the native-combine schema. Both
require their exact declarations and provenance envelope, one matching contig
and two distinct sorted sample columns. Provenance is syntax validation, not
cryptographic authentication. Output retains truthful Rust provenance: final
data-row equality does not mean identical headers or complete-file bytes.

## Supported contract

* Local UTF-8 uncompressed input, at most 1 MiB; one simple ACGT FASTA contig of
  1–4096 bases (FASTA at most 8192 bytes), at most 4096 contiguous records,
  128 metadata lines and 65536 bytes per physical line.
* Exactly one biallelic SNP plus trailing `<NON_REF>`, one heterozygous
  contributor, and one reference sample with positive-depth reference evidence
  or explicit zero depth. Per-sample DP is at most 200. Supported INFO and FORMAT
  sets are exact, with validated cardinalities, normalization and AD/SB totals.
* Explicit DP=0/GQ=0/MIN_DP=0 with six zero PLs remains AF evidence before
  projection to no-call. Missing DP, GQ, MIN_DP or PL is rejected, not converted
  to zero. Positive-depth flat evidence at the variant is rejected. Reference
  block median DP and MIN_DP remain distinct; original values are not rewritten.
* The saved short terminal flat reference-only block is accepted only outside
  the contributor's track and only under the existing <=10-base profile. This
  does not admit a SNP inside such a block.
* Final inference retains the existing model's confidence/annotation guards,
  including unsupported high-QD handling. No new model, genotype heuristic,
  array remapping or missing-evidence imputation is introduced.

Extra samples, multiple SNPs, indels, alternate producer declarations, sparse or
overlapping records, different FORMAT/INFO sets, typed merged GTs, low-evidence
unverified branches and other ploidies remain unsupported. There is no index
query, compressed input, reference-call output, BAM integration or gVCF output.
All validation and calculation finish before the existing no-replace publication
of one ordinary VCF. Existing output/sidecars are refused. Normal errors leave
no new result; this is not a crash/power-loss durability guarantee.

## Verification and reproduction

Build the example above and use the already saved synthetic core acceptance
fixtures (the audit fails if missing; it does not generate new biological inputs):

```sh
python3 scripts/merged_genotype_audit.py --out tests/work/NEW-merged-audit
```

[Audit results](merged-genotype-results.json) contain 16 complete final-data-row
comparisons: four saved covered/zero-depth/gap/depth cases, two original input
orders, and two merged producers. Each merged file's SHA-256 is checked against
[the prior acceptance manifest](core-gvcf-acceptance.json); final rows are checked
against its frozen original GenotypeGVCFs result and the saved original VCF.
Rust runs with empty PATH. Java was **not rerun** in this milestone. The 32
negative cases test whole-file rejection and preservation of existing outputs,
including late malformed rows, missing evidence, inconsistent arrays, headers,
mode, budgets and output paths. No new BAM or caller invocation is performed. Twenty-four old profile full-row
and preservation comparisons pass; 546 Rust tests pass with six existing ignored,
and all-target Clippy (`-D warnings`), formatting and diff checks pass.

The two metadata templates come from the pinned GATK 4.7.0.0 synthetic acceptance
output and the existing Rust native-combine output. Their VCF descriptions retain
upstream wording; existing GATK Apache-2.0 attribution, LICENSE and NOTICE apply.
The parser is original Rust glue around existing reference-block, sample
projection and joint-model components. No new dependencies or licenses added.
