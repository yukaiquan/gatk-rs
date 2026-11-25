# Installed two-sample different-ALT SNP chain

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-distinct-snp true \
  -R ref.fa -V A.g.vcf -V B.g.vcf -O merged.g.vcf \
  --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-distinct-snp true \
  -R ref.fa -V merged.g.vcf -O final.vcf --create-output-variant-index false
# Optional final BGZF + CSI publication instead of the preceding output options:
# -O new-final-directory --rust-output-bundle CSI
```

Both commands are opt-in experiments. This mode accepts exactly two original single-sample plain gVCFs, each contributing a different real ALT to the same isolated SNP. Genotype independently reopens either the original or validated native merged schema; it never reads the original per-sample inputs or in-memory Combine state. The mode is separate from the default SNP, insertion/deletion, cohort, region and rust-pair modes. Plain `.g.vcf`/`.gvcf` input only; Combine output plain only; Genotype ordinary `.vcf` or its existing Linux CSI bundle. Existing short-reference (<=4096 bases), byte/record, schema and resource contracts remain.

## Validation and computation

The shared whole-file reader checks metadata/provenance, sample identity/order, complete contiguous reference coverage, actual REF, one concrete SNP and two distinct nonreference single-base ALTs followed by NON_REF. Variant FORMAT must be `GT:AD:DP:GQ:PL:SB`. Both positive-depth samples must map to different source heterozygotes; AD has four values, PL ten, and SB four. Noncontributing real ALT and NON_REF PL entries must follow the exact native Number=G remapping. Invalid duplicate entries cannot silently influence the model. AD/DP/SB totals, raw MQ depth, finite annotations, cardinalities and trailing records are validated before inference, even for an eventual empty result.

The existing `distinct_joint` / `retained_call` kernels calculate the AF posterior and retained alleles, project GT/PL/AD, recompute frequencies/QUAL/ExcessHet/QD, and retain strand evidence under their existing rules. No frozen expected records enter Rust computation. No new statistical kernel or error-based fallback was introduced. Module-relative imports permit reuse in the installed command without code duplication.

Three outcomes are supported only within this contract: retain both ALT alleles, retain one, or no confident ALT at the established default threshold. The last produces a valid VCF with both sample columns and no data rows. It does not turn malformed input into success. Existing high-QD/unsupported genotype guards remain; no general multiallelic, indel, extra-site, zero-depth or arbitrary producer support is claimed.

## Installed evidence

Existing committed manifests `distinct-joint-verification.json`, `trim-joint-verification.json` and `lowconf-joint-verification.json` pin GATK 4.7.0.0 and source hashes. The audit checks only saved reference/gVCF/VCF bytes, never BAMs. Seven native frozen cases (`distinct_alt`, `swapped_alt`, `q20`, `q21`, `q20-20`, `q20-21`, `q21-21`) each run in AB/BA order:

* 14 installed Combine -> independently started Genotype chains compare **every intermediate and final data row**. Both `C,A` and `A,C`, retention of either one ALT, and empty output are covered.
* 28 additional independent Genotype runs read saved original/native merged files and compare the complete final records.
* 36 real regional CSI queries cover nonempty outputs. Two empty-index checks verify no indexed contigs and empty whole-index iteration. Empty VCF headers retain contig and sample definitions, but their CSI has no populated contig entry: HTSlib named-contig iteration can raise instead of returning an iterator. This is documented, not hidden as a successful regional query.
* Independent VariantFile reads check sample headers and Number=A/R/G projection cardinalities, including empty files.
* 39 guards/checks cover malformed PL remapping/AD/SB/GQ/raw MQ, wrong REF/source, missing/duplicate INFO, late bad rows, FORMAT/sample columns, mode conflicts, unchanged default refusal, existing destinations, ordinary write failures and concurrent empty bundle publication. Rejections preserve snapshots and leave no private stage.

One initial audit incorrectly requested a named-contig iterator from an empty CSI and stopped. The final audit checks its actual empty-index contract explicitly. No index implementation or output semantics were relaxed.

Old installed dual-insertion and deletion audits pass, including their default positive SNP checks. Cargo all-targets: 675 passed, seven ignored; strict Clippy and formatting pass. Rust runs outside the repository with empty PATH. Verification uses Python/HTSlib, but the installed commands require neither Java nor Python.

```sh
cargo install --path . --locked --root /new/install
upstream/csi-oracle-venv/bin/python scripts/core_distinct_cli_audit.py \
  --bin /new/install/bin/gatkrs --out tests/work/new-distinct-audit
```

[Complete records, source hashes and checks](core-distinct-cli-results.json). Retained approved fixtures are required; no regeneration fallback. Full original header-byte identity is not claimed; source attribution remains truthful. A successful intermediate remains if the separate final invocation fails. CSI directory publication keeps the existing no-overwrite/ordinary-failure guarantees, not a crash-durable transaction across both commands. No BAM, Caller, new multiple-site or previously restricted workflow was executed. Existing upstream license/attribution records remain unchanged.
