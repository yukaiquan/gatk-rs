# SelectVariants: bounded sample subsetting

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current cohort extension: [2–128 input samples and arbitrary input/request order](SELECT-SUBSET-COHORT.md) supersedes the historical 2–3/sorted-input bounds below; other field/allele limits remain.

Baseline private main: `d4b20a1`. The formal Rust SelectVariants command now accepts repeated `-sn` / `--sample-name` for a verified proper subset, with original-compatible count/depth rewriting. This does not enable any caller integration.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn a -sn c --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

For the example above the input has sorted samples `a,b,c`; output is `a,c`. Passing `-sn c -sn a` produces the same sorted output. Selecting all samples is deliberately outside this first proper-subset contract; omitting `-sn` retains the existing unchanged-column path.

Current FORMAT extension: [AD/GQ/PL re-encoding and evidence](SELECT-SUBSET-FORMAT.md) supersedes the original GT/DP-only restriction below. All other bounds remain.

## Accepted contract

* Local plain `.vcf` input and output; two or three sorted, unique ASCII sample names, using letters, digits, underscore or hyphen. Select at least one but fewer than all samples.
* Biallelic single-base A/C/G/T SNPs only. ALT remains present even when selected genotypes are all reference or no-call. No removal or allele remapping.
* Explicit diploid `0`, `1`, `.` allele pairs with `/` or `|`, including partial no-calls; FORMAT is GT or GT:DP. Missing trailing DP and `.` DP are supported. GT must be declared; DP must be declared if used.
* INFO declarations/values only AC, AF, AN and DP, with standard Number/Type. Header definitions must begin with ID, Number, Type in that order. Unknown INFO/FORMAT declarations are rejected even when no row uses them: this slice cannot safely rewrite other annotations. QUAL is `.` or a canonical nonnegative integer; integer counts/depth are canonical nonnegative signed-32-bit values, depth sums checked for overflow. AF must be finite in [0,1].
* Ordinary type/ID/FILTER restrictions retain their existing behavior; all records and all samples are validated before filtering. Combining sample selection with sites-only output, nonvariant exclusion or alternate-removal is not enabled.

## Original semantics verified

AC counts selected alternate alleles; AN counts called alleles, so `0/.` contributes one AN and zero AC. AF is AC/AN with pinned VCF formatting; AN=0 emits AF=0.00. GT spelling and phase are retained. The small proper-subset bound limits recomputed AN to 0–4.

INFO/DP sums available selected FORMAT/DP values, including depth attached to no-call genotypes. If no selected sample has DP, original INFO/DP is retained when present, rather than overwritten with zero. Zero DP counts as present. FORMAT/DP is omitted from the row when all selected depths are absent; individual missing trailing DP values are trimmed when other selected samples do have DP.

`--keep-original-ac` copies existing AC/AF/AN to AC_Orig/AF_Orig/AN_Orig before recomputation; `--keep-original-dp` copies existing INFO/DP to DP_Orig. Missing original attributes are not fabricated. Bare, true and false forms are supported; these flags require `-sn` in this slice. Standard output INFO declarations are regenerated, with declarations for requested original fields. Other supported metadata is retained; metadata line order need not match the original writer.

All samples, including those not selected, are decoded. A bad later record or an unsupported allele/annotation causes failure before publication, even if type filtering would hide that record. Normal failure preserves any old output and leaves no partial output/temp file. Successful replacement of an existing output remains the existing formal-tool behavior, not the caller examples' no-overwrite contract.

## Verification and reproduction

```sh
python3 scripts/select_subset_audit.py --out tests/work/subset-fresh
python3 scripts/select_subset_audit.py \
  --reuse tests/work/subset-fresh --out tests/work/subset-repeat
python3 scripts/select_samples_edges.py --synthetic-only
```

Five newly authored ordinary synthetic VCF inputs cover two/three samples, full/absent/partial INFO, GT-only and GT:DP, heterozygous/homozygous/phased/partial and complete no-call records, missing/zero depth and both requested orders. 43 real CLI comparisons against unmodified GATK 4.7.0.0 match complete data rows, sample header and sorted metadata lines, including one-flag-only original-count tests and empty selection results. Rust runs with empty PATH; no runtime Java/Python fallback. [Full records and failures](select-subset-results.json).

37 guard executions cover unsupported multiallelic/indel/NON_REF rows, invalid unselected GT/DP, unknown/duplicate/invalid INFO, FORMAT and ploidy, bad later rows that filters would exclude, unknown/malformed headers, unknown/all samples and unsupported combinations; fresh and pre-existing outputs are checked, plus input/output alias protection.

Regressions: 13 synthetic sample-edge cases (including unchanged lazy payload behavior without `-sn`), 20 selection safety cases, 64 NON_REF CLI comparisons/9 guards, 36 indel-size comparisons/12 guards, 487 Rust tests passed and six ignored; strict Clippy/fmt pass. [Sample-edge report](select-subset-samples-edge-regression.json). The historical edge script now has a synthetic-only switch and updates the formerly unsupported `-sn` case to exact output comparison; its real-data branch was not executed.

## Provenance and remaining work

Pinned original JAR SHA256: `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. Original SelectVariants source is recorded in [select-variants-source.json](select-variants-source.json); GATK Apache-2.0 and existing HTSJDK MIT notices retained. Rust implementation and fixtures independently authored; no new dependencies or upstream data/code redistribution.

Not supported here: AD/PL/GQ/FT and other FORMAT, other INFO annotations, more samples, all-sample requests, indels/multiallelic/symbolic sites, alternate removal, general sample expressions/files, unsorted names, compressed I/O in subset mode, or complete GATK compatibility. These are explicit refusals, not silent field drops. Existing no-subset tools keep their prior contracts; both pending caller integrations and other repositories are untouched.
