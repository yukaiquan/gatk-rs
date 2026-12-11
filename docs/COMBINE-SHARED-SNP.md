# Restricted cis shared-SNP Combine

Continues d2588cad. The existing explicit `CombineGVCFs --rust-experimental true
--rust-input-mode rust-pair` now recognizes a narrow plain-input pair: one real
Rust joint two-SNP producer and one real Rust reference-only producer. Caller,
at that increment Genotype and default/no-opt-in behavior were unchanged. No new named-case flag.

## Contract and implementation

The new source version has an exact header schema, including phase declarations.
Only this explicit shape enables it; existing schema validation still rejects
this source elsewhere. Inputs must have different sample names, the same contig
and reference length, REF bases matching the supplied reference, contiguous
coverage and identical start/end. Existing byte/row/numeric budgets, allele,
AD/PL cardinality, GQ/depth/SB and QUAL consistency checks remain. Exactly one
track has two biallelic diploid heterozygous SNPs; the other is reference-only.
Both variants must have GT=PGT=0|1 and complete PGT/PID/PS. PID and PS must identify
the first actual event's position and REF/ALT, identically at both sites. No
fixed sample name, position, allele or likelihood is used to generate a result.

Phase is stored as explicit per-record data. At variant rows, the merger clears
GT to .|., retains validated PGT/PID/PS, and uses the unchanged AD/PL and reference
block projection. Reference samples receive correctly placed missing phase
values; they do not inherit the contributor's phase. All reference blocks and
INFO calculations use the previous merge traversal. Shared output has separate
truthful source `gatk-rust-native-combine-shared-dev`; it is not presented as an
old single-SNP merge. Genotype admission was added subsequently as documented below.

The fixed [Broad 4.7.0.0 merger source](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java)
constructs a genotype builder from the original genotype, remaps AD/PL, and uses
SET_TO_NO_CALL for this merge. Original extended attributes and phasing survive;
the actual executions confirm .|. and retained PGT/PID/PS. This is a germline
path, not an inference from the separate somatic attribute allow-list.

Producer recognition is structural validation, not cryptographic authentication
of arbitrary user files. The acceptance test separately locks raw artificial
BAM/reference hashes and generates both Rust inputs from those original BAMs.
No Broad intermediate is supplied to Rust, no provenance is rewritten to obtain
acceptance. Proving a claimed phase from arbitrary gVCF alone is not promised.

## Installed differential

Using only existing artificial nonpathogenic cis and covered-reference inputs,
the newly installed binary runs both Callers and Combine. Broad 4.7.0.0 runs
independently from the same BAMs. Caller data rows match (24 and 20); both input
orders merge to 24 data rows byte-identical to Broad, including all FORMAT,
INFO order, positions and reference blocks. Header/source metadata intentionally
differs. HTSlib reads 24 records. Rust runs in empty PATH. The new suite took
8.72 seconds on this environment.

Seven negative cases reject without output: missing PGT, contradictory PGT,
wrong PS anchor, missing phase declaration, unknown source, short PL and trans
orientation. Existing outputs remain byte-identical. The old single-SNP
Caller/Combine/Genotype two-order suite still matches newly executed Broad
(22/22/1 rows), including late bad rows and no-clobber failures. Strict all-target
Clippy passes. Genotype was run only for this old regression, not for new shared
output; no new final-genotyping compatibility is claimed.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-shared-merge-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_merge.py \
 --fixture ../same-alt-low --shared-case ../evidence/public-shared-snps-v1 \
 --reference-sample ../evidence/public-forward-reference-v1 \
 --binary ../install-shared-merge-NEW/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/shared-merge-NEW
../install-shared-merge-NEW/bin/gatkrs CombineGVCFs \
 --rust-experimental true --rust-input-mode rust-pair \
 -R ../same-alt-low/ref.fa \
 -V ../evidence/shared-merge-NEW/A.Rust.g.vcf \
 -V ../evidence/shared-merge-NEW/R.Rust.g.vcf \
 --create-output-variant-index false -O NEW.g.vcf
```

Use new output paths. Actual commands/logs are in the evidence directory; the
driver fails on missing/hash-mismatched fixtures. Saved verification is
`../evidence/shared-merge-installed-v1` and `shared-merge-old-chain-v1`.
`combine-shared-snp-results.json` contains sanitized measured results.

Still rejected/unverified: trans or unphased shared merges, arbitrary multi-site
or mixed events, more contributors/samples, shared compressed input/output, and
other shared Genotype shapes. No species-specific claim, real input, push or
upload. Recovery patch and exact replay tree are local at
`../recovery/combine-shared-snp`; previous commits and artifacts are retained.

Independent final genotyping of this cis profile is now documented in
[GENOTYPE-SHARED-SNP.md](GENOTYPE-SHARED-SNP.md); other phase shapes remain rejected.

The subsequent bounded trans extension is documented in
[TRANS-SHARED-DOWNSTREAM.md](TRANS-SHARED-DOWNSTREAM.md); earlier cis-only
statements above describe the original increment, not the current admission.

For the subsequently validated wholly unphased two-site profile, see
[UNPHASED-SHARED-DOWNSTREAM.md](UNPHASED-SHARED-DOWNSTREAM.md). Partial or mixed
phase metadata remains rejected; earlier scope statements describe their increment.
