# Explicit four/five-sample single-SNP core commands

Both independent commands accept `--rust-cohort-size 4` or `5`. The count must
match the input samples; it is not an inferred unlimited cohort mode. The
existing `--rust-three-sample true` and all default profiles remain separate.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-cohort-size 4 \
 -R reference.fa -V A.g.vcf -V B.g.vcf -V C.g.vcf -V D.g.vcf \
 -O NEW.g.vcf --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-cohort-size 4 \
 -R reference.fa -V NEW.g.vcf -O FINAL.vcf \
 --create-output-variant-index false
```

For five samples, use size 5 and five `-V` inputs in Combine. Genotype still takes
one merged file. It validates the complete header and every record, then calls
the existing sample-count-parameterized cohort model with that unchanged text.
It never reads single-sample inputs or remerges. Combine reuses the existing
bounded cohort merger. No new AF/annotation algorithm was introduced here.

## Support boundary

Original single-sample producer schemas for Combine; original or truthful native
merged producer schemas for Genotype, each with its appropriate caller/merger
provenance. Four or five distinct samples, sorted output names, one contiguous
short interval, one isolated shared biallelic SNP, one/two heterozygous ALT
contributors and remaining reference-only samples. Same first/last coverage is
required by Combine. Positive DP is required at the SNP for every sample; missing
required evidence is refused, not borrowed or interpreted as zero. Merged missing
reference AD is preserved until the existing validated projection handles it.
Only validated field layouts/cardinalities and existing confidence/QD branches
are allowed; other variants, ploidies, low-confidence/high-QD branches remain
outside this profile.

Plain local gVCF input/output for Combine and plain merged gVCF to ordinary VCF
for Genotype. No compression, CSI, indexed-reference, rust-pair, region or mixed
profile options. Existing reference budgets remain: simple-header ACGT, <=4096
bases (Genotype reference text <=8192 bytes); merged input <=1 MiB, <=4096 records
and existing line/schema limits. No automatic indexing or overwriting is enabled.
Metadata validation is not cryptographic authentication. Native merged outputs
keep Rust source attribution; no original Combine invocation is fabricated.

## Actual independent verification

[Results](core-cohort-cli-results.json) use four pre-existing untouched original
cohorts: four_single, four_dual, five_single, five_dual. Input reference/gVCF and
original output hashes match the saved preparation and frozen verification
manifests. BAM files listed in historical manifests are not accessed. No Java,
caller, new reference/BAM generation or input rewriting is performed.

Four previously frozen input permutations per cohort provide 16 complete
Combine intermediate-row matches. Each corresponding original merged file and
new Rust merge is separately consumed by the actual Genotype command: **32
complete final-row matches**. Output samples, PL/AD, GT, AC/AN/AF, QUAL and all
emitted INFO are compared through the full rows. Original input ordering and
field distinctions are not replaced by artificial standalone record projections.
Headers retain truthful provenance rather than claiming Java byte equality.

Eighty-eight guard checks cover overwrite, count values outside 4/5, actual count
mismatches, duplicate samples, mixed/duplicate modes, unknown/mismatched headers,
FORMAT column counts and PL cardinalities, missing DP, AD alignment, typed input
GT, internal gaps, late corruption in each command, sidecars and concurrent
publication. Failures publish no new result; each race has one complete winner.
The explicit three-sample, default two-sample, region and rust-pair regressions
pass. All-target Rust tests: 562 passed, 6 ignored; Clippy denies warnings cleanly.

```sh
cargo build --locked --bin gatkrs
python3 scripts/core_cohort_cli_audit.py --out tests/work/NEW-core-cohort
```

This is a sample-axis extension of the independent single-SNP tools, not a new
BAM-to-cohort pipeline, arbitrary sample count, region cohort or multi-site mode.
Existing licenses, attribution, BioTools and all other repositories are unchanged.

Later transport extension: [cohort BGZF/TBI/CSI handoff](CORE-COHORT-BGZF.md) supersedes the plain-only transport restriction above for explicit four/five modes; other restrictions remain.

The [6/12/32-sample diagnostic](COHORT-SCALE-DIAGNOSTIC.md) tests private kernels and independent artificial original-tool inputs without widening this producer contract. InbreedingCoeff and whole-file annotation/source semantics remain specific blockers beyond five samples.
