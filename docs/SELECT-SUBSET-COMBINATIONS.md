# SelectVariants: FT, no-call and ALT-removal combinations

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

I/O update: [indexed BGZF input and BGZF output](SELECT-SUBSET-BGZF.md) are now verified, superseding the plain-only restriction below; allele/schema limits remain.

From private main `14ef193`, the formal VCF sample-subset command supports FORMAT/FT and filtered-GT conversion with one or two ALT SNP alleles, including their combination with unused-ALT removal. Partial and completely missing diploid GT are supported when removing ALT. This supersedes the earlier combination refusals; existing default behavior remains.

```sh
./scripts/cargo-local build --locked --bin gatk-rust
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn A -sn B --set-filtered-gt-to-nocall --remove-unused-alternates \
  --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

## Order matters

The implementation keeps two distinct sets of evidence:

1. ALT retention uses **original selected GT**, including filtered GT and called alleles in partial GT. It precedes no-call conversion. REF is always retained; retained ALT remain in original order.
2. Counts and depth exclude filtered genotypes. Filtered GT conversion preserves its phase separator and FT. AD/PL are projected onto retained alleles, PL renormalized when the allele set changes, and GQ recalculated under the existing verified rules. Missing GT alleles remain missing during remapping.

For example, selected filtered `0/1` and passing `0/2` at `A -> C,G` retain both ALT even with both flags true. Output GT becomes `./.` and `0/2`, and AC becomes `0,1`. Removing C simply because its final AC is zero would disagree with GATK. Selecting only the filtered `0/1` retains C and projects its AD/PL before outputting `./.`. Selecting only reference/no-call genotypes can leave REF alone: ALT is `.`, AD/PL retain only the reference entry, PL is zero, and original-count arrays become `.`. The existing GQ remains when only REF survives.

All selected genotypes being filtered does not itself mean ALT should disappear. Conditional INFO cleanup remains significant: after an actual selected GT conversion with no called alleles left, AC/AF/AN are omitted. Already no-call GT without conversion preserve the zero-count behavior (REF-only omits AC/AF but retains AN). Filtered genotypes do not supply INFO/DP; missing eligible DP preserves original INFO/DP, while explicit zero remains zero. Unfiltered no-call DP still contributes.

## Exact bounded contract

Plain VCF; 2–128 input samples and a proper selected subset; explicit diploid GT; distinct A/C/G/T REF and one/two ALT; existing declared AC/AF/AN/DP INFO and GT/AD/DP/FT/GQ/PL FORMAT only; existing 64 MiB limits. Whole-field missing FORMAT values remain supported; partly missing numeric arrays remain rejected. Stars, symbolic alleles, indels, input ALT `.`, third ALT, unknown annotations, non-diploid GT and subset plus sites-only/nonvariant-exclusion remain rejected. This does not add general SelectVariants compatibility or change pending BAM/joint integrations.

Every input sample and row is validated, including unselected records and records hidden by filters. Failure preserves existing output, creates no partial output or temporary file. Successful output retains the established atomic replacement semantics; this is not a no-overwrite command.

## Reproduction and evidence

```sh
python3 scripts/select_subset_combinations_audit.py --out tests/work/combinations-new
```

Uses ordinary synthetic VCF and pinned GATK 4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. Both original and actual Rust CLI execute. Rust has empty PATH and cannot use Java/Python fallback. Complete metadata lines are compared as a sorted multiset; exact column header and every data line remain ordered. Command provenance/output indexes are disabled in both commands. No tolerance or field omission is used.

72 comparisons / 936 complete data rows match across keep, convert, remove and combined modes; 34 error/output guards pass. Covers swapped sample and ALT ordering, original counts, all selected filtered, partial/no-call/phased GT, one/two/no retained ALT, missing INFO and FORMAT evidence, no FT and GT-only inputs. Evidence: [first 36 comparisons](select-subset-combinations-results-1.json), [remaining 36 and guards](select-subset-combinations-results-2.json).

[Prior-path regression summary](select-subset-combinations-regression.json): all retained-ALT, FT, no-call, removal, cohort, FORMAT, GT/DP and selection filter comparisons pass. Two earlier original-only partial/no-call removal diagnostics now match the actual Rust command as positive comparisons. Obsolete refusal assertions were retired, not counted as passing error guards; invalid input/output guards remain. 487 Rust tests passed, six ignored; strict Clippy and fmt passed. Synthetic sample edges and selection safety passed. No new dependencies or license changes.
