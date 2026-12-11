# Formal CLI SNP with asymmetric strand evidence

Base: `3feee3b5661568c8ead7dbcc75f56ab6218be734`. No product code, guard, formula,
or public CLI change. This stage adds a meaningful independent regression to the
existing opt-in diploid single-SNP path, not new scope by removing validation.

The previous artificial A BAM already had reverse ALT reads. Its strand counts
were symmetric between alleles: REF forward/reverse=8/7 and ALT=8/7. The new
fixture preserves every aligned base, quality, name, start, CIGAR, mapping quality
and header, but assigns REF=3/12 and ALT=10/5. Five ALT supports therefore come
from reverse reads and ten remain forward. No base sequence is reverse-complemented
again: BAM SEQ/QUAL already use alignment orientation. The fixture builder derives
the single mismatch/alleles from the locked artificial reference and reads, then
changes strand bits only. It never reads a Broad VCF. Original BAMs are untouched.

## Actual results

An installed formal `gatkrs HaplotypeCaller --rust-experimental true` processes the
new BAM, with the same reference, `-L artificialHigh:900-1400`, diploid default,
`-ERC GVCF`, and disabled output indexing as independently executed Broad 4.7.0.0.
The covered D2 reference sample uses the separately verified
`--rust-reference-only true`. Only after both Caller outputs match does the driver
run formal CombineGVCFs/GenotypeGVCFs with `--rust-input-mode rust-pair`, consuming
actual Rust products rather than Java intermediates. Both sample orders are tested.
Rust runs with empty PATH; the pinned Java jar is comparison-only.

| Stage | Rows, all ordered scientific fields equal Broad |
| --- | --- |
| New asymmetric SNP Caller | 22 (one SNP, 21 reference blocks) |
| Covered reference Caller | 20 |
| Combine, each order | 22 |
| Genotype, each order | 1 |

At the actual synthetic T→A SNP at 1169, Caller GT=0/1, AD=15,15,0, DP=30,
GQ=99, PL=566,0,566,611,611,1223 and QUAL=558.64 remain unchanged; SB becomes
3,12,10,5. Final QUAL=557.91, AC=1, AN=4, AF=0.250; final FS changes from
0.000 to 15.964 and SOR from 0.693 to 1.240. These are observed results, not constants
used to generate calls. Every remaining INFO value, sample GT/AD/DP/GQ/PL,
reference-block END/MIN_DP and row order is compared too. Only INFO key order is
normalized, with no numerical tolerance. Sample identity/order and contig lengths
are checked. Run metadata/provenance headers are not asserted byte-identical.

New-case total wall time: 9.86 s including fresh Java commands and negatives.
The original balanced-strand three-step chain was also freshly rerun; all its Rust
whole-file hashes equal the previous accepted outputs. This is not a benchmark.
Existing-target checks at all three stages preserve bytes. Late truncated Caller
and merged records reject with no output. Existing reference negative controls
remain: pairing/secondary/QC/duplicate/supplementary bits, reverse reference mismatch,
MQ59 and BQ19. Strict all-target Clippy and formatting pass; no scientific source
was modified. Full rows, counts, hashes and negative results are retained in
[public-asymmetric-snp-results.json](public-asymmetric-snp-results.json).

## Reproduce

Use the preserved artificial low-coordinate fixtures and local dependencies only.
The builder and checker verify input hashes and refuse an existing output directory.
The extra asymmetric option belongs to the test script, not the product CLI.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --debug \
  --root ../install-asymmetric-NEW --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_asymmetric_snp.py \
  --fixture ../same-alt-low --output ../evidence/asymmetric-input-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/reference-contributor-v1 \
  --binary ../install-asymmetric-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --asymmetric-snp-bam ../evidence/asymmetric-input-NEW/A.bam \
  --flag-negative-source ../evidence/reference-contributor-v1/D2.bam \
  --output ../evidence/asymmetric-chain-NEW
```

Omit `--asymmetric-snp-bam` and choose another fresh output directory to repeat the
original balanced-strand regression. Exact executed arguments and stdout/stderr
are saved in each result directory. Current evidence directories are
`../evidence/public-asymmetric-snp-input-v1/`, `public-asymmetric-snp-chain-v1/`
and `public-asymmetric-snp-old-regression-v1/`. The patch does not contain raw
BAM/FASTA/oracle fixtures or machine-specific absolute paths.

Scope remains the verified artificial, low-coordinate, two-diploid, single-SNP
and covered-reference model. No all-reverse ALT, different dosage/quality regime,
complex alignment, paired input, polyploid or high-coordinate public Caller,
compressed transport, general cohort or species-specific compatibility is inferred.
