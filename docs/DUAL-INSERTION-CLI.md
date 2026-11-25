# Installed one/two-contributor insertion chain

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V A.g.vcf -V B.g.vcf -O merged.g.vcf \
  --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-single-insertion true \
  -R ref.fa -V merged.g.vcf -O new-final-directory --rust-output-bundle CSI
```

The bundle contains `final.vcf.gz` and `final.vcf.gz.csi`. Ordinary final `.vcf` with explicit index disabling also remains supported. All destinations must be new. Combine output is plain only; inputs to both commands are plain `.g.vcf`/`.gvcf`. Index input selection, other profiles and compressed input remain disallowed for insertion.

## Selection without fallback

The existing insertion flag now covers one or two heterozygous contributors to the **same** isolated nonrepeat-anchor single-base insertion, with two samples and the existing short-reference/schema/resource bounds. Combine permits one/two input events only in its insertion mode; the existing native merger validates their site/allele identity and source records. It then validates the whole merged file with the same independent reader used by Genotype before publishing.

The reader requires exactly one concrete variant record, selects `GT:AD:DP:GQ:MIN_DP:PL:SB` for the single-contributor contract or `GT:AD:DP:GQ:PL:SB` for the two-contributor contract, and performs the selected complete validation. FORMAT alone never authorizes input: both AD/PL/SB arrays, projected heterozygous calls, positive depths, reference blocks, raw-MQ consistency and provenance must pass. Errors never trigger a retry in the other branch. Missing MIN_DP remains missing. No statistical kernel or new flag was added.

Default SNP mode remains unchanged. Explicit deletion and the narrower internal single-contributor developer mode remain unchanged. Longer/repeated-anchor insertions, additional sites/samples, incompatible FORMAT and unknown producers remain unsupported.

## Actual evidence

One frozen dual-contributor insertion fixture, in AB/BA order: two freshly installed Combine processes write new complete files; independent Genotype processes read those files and create CSI bundles. Every intermediate and final data row matches the earlier frozen GATK 4.7.0.0 comparison. Eight explicit CSI-path HTSlib queries include the insertion anchor and empty intervals. Four additional independent reads cover saved original/native merged files in both orders. Saved native files named `.merged.vcf` are copied byte-for-byte to `.g.vcf` names, hash-checked; no data/header content is altered and the CLI suffix contract is not relaxed.

The audit passes 45 checks, including malformed second-sample AD/PL/SB, added MIN_DP, wrong total MQ, late/truncated records, default refusal, existing sidecars/outputs, write failures and concurrent merge publication. The initial audit stopped at the intentionally unsupported `.merged.vcf` suffix; the final audit uses a matching verified filename, not a parser bypass.

Old installed single insertion passes two chains/eight CSI queries/28 guards; deletion passes two chains/eight queries/55 checks. These audits also exercise the old positive SNP merge. Cargo all-targets: 675 passed, seven ignored; strict Clippy, formatting and inventory checks pass. Rust subprocesses run from `/tmp` with empty PATH. Python/HTSlib are verification tools, not runtime dependencies.

```sh
cargo install --path . --locked --root /new/install
upstream/csi-oracle-venv/bin/python scripts/dual_insertion_cli_audit.py \
  --bin /new/install/bin/gatkrs --out tests/work/new-dual-cli-audit
```

[Exact rows, hashes, queries and errors](dual-insertion-cli-results.json). Retained approved fixtures are required. This is one dual fixture plus existing single-fixture regressions, not broad biological validation. No BAM/Caller, Java regeneration, new multi-site or restricted experiment was run. Original metadata identities and licensing remain intact; full header-byte identity is not claimed. Publication retains existing no-overwrite and ordinary-failure cleanup; separate Combine/Genotype invocations are not a single transaction.
