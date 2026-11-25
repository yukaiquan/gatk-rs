> Current extension: the same explicit flag also accepts the separately validated two-contributor insertion contract. See [current one/two-contributor selection and installed evidence](DUAL-INSERTION-CLI.md). The single-contributor evidence below remains historical and applicable to that branch.

# Installed single-base insertion Combine → Genotype chain

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V A.g.vcf -V B.g.vcf -O merged.g.vcf \
  --create-output-variant-index false

gatkrs GenotypeGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V merged.g.vcf -O final-bundle --rust-output-bundle CSI
```

Combine emits a new plain `.g.vcf`/`.gvcf`. A separate Genotype process opens that actual file and emits `final.vcf.gz` plus `.csi` inside one new directory. Genotype can alternatively emit ordinary VCF as documented in [GENOTYPE-INSERTION.md](GENOTYPE-INSERTION.md). This is an explicit experimental contract, not general GATK INDEL support.

## Scope and implementation

Exactly two original-producer plain single-sample gVCFs, one short ACGT reference contig (<=4096 bases), one isolated single-base insertion, one heterozygous contributor and one positive-depth reference sample. The concrete ALT has two bases, begins with the single-base REF and inserts a different base from the anchor. This restricted shape is not a general repeat-context normalizer. Source schemas and reference blocks retain the existing strict native checks and small-file budgets.

The new flag dispatches to the existing `native::merge_insertion` kernel. Before publishing, it invokes the same independent insertion merged-file validator used by Genotype. Thus the public merge is narrower than the older internal merge (which also had dual-contributor experiments), and it cannot quietly emit a file outside this downstream contract. No allele/annotation algorithm is duplicated, no source gVCF is rewritten and no expected output is used in computation.

Combine requires explicit `--create-output-variant-index false`; it does not create a sidecar. It rejects compressed insertion input/output, CSI/region/rust-pair/cohort options, Combine output bundles and unsupported schemas. Deletions, longer/repeat-anchor insertions, additional source events and contributor counts remain errors. No flag means the previous SNP path, which still rejects this insertion. Other public modes and reference limits are unchanged.

Existing no-overwrite publication protects the plain intermediate, including sidecars. Genotype reuses its CSI-directory publisher: ordinary failures leave no published bundle, concurrent publication has one winner. There is no transaction spanning the two independent commands: if Genotype fails, a successfully published Combine intermediate remains available. Atomic visibility of a final directory does not imply cleanup after SIGKILL or crash durability.

## Executed acceptance

Only the retained, untouched, hash-verified `simple-indel/insertion_single` A/B gVCFs and frozen original GATK 4.7.0.0 intermediate/final rows are used. Installation uses a fresh Cargo root. Each Rust process executes outside the checkout with empty PATH; no Java/Python runtime fallback. No BAM, Caller, new biological fixture or multisite experiment is run.

* Two installed chains, AB and BA: all 40 merged records and the complete final data row match their frozen original counterparts. These are two execution orders of **one variant fixture**, not two distinct variants.
* Eight HTSlib queries explicitly name the generated final CSI, including insertion overlap and empty intervals.
* Twenty-eight guards/checks cover existing output, sidecars, write errors, concurrent merge, source/option/profile restrictions, saved long-insertion and malformed-source copies, unknown producer, saved deletion refusal and a positive old SNP merge regression. No multiple-site or previously restricted input is executed; the existing one-event guard is retained.

The final CSI and complete rows validate only this narrow insertion contract. Provenance/header descriptions intentionally differ from original GATK, so header byte equality is not claimed. Existing licenses/attribution remain unchanged. [Exact evidence](combine-insertion-cli-results.json).

```sh
cargo install --path . --locked --root /your/new/install
upstream/csi-oracle-venv/bin/python scripts/combine_insertion_cli_audit.py \
  --bin /your/new/install/bin/gatkrs --out tests/work/new-combine-insertion-audit
```

The audit requires approved saved files and never regenerates them. Further allele contexts, deletions and compressed transport need separate evidence before admission.

Cargo all-targets: 675 passed, seven fixture-dependent tests ignored. Strict Clippy, formatting and inventory checks passed.
