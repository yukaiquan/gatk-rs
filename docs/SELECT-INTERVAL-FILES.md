# SelectVariants interval files and coordinate subtraction

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: bounded biallelic anchored 1–20-base indels now pass sample selection and the native downstream workflow; [current scope and evidence](SHORT-INDEL-WORKFLOW.md). Genotype filtration and unused-ALT removal on indels remain unsupported.

From private main `78d2170`, `-L`/`--intervals` and `-XL`/`--exclude-intervals` accept local uncompressed `.bed` and `.interval_list` files in addition to literal contigs/closed ranges. Includes are unioned, exclusions are unioned, then exclusion coordinates are subtracted. With exclusions only, the declared VCF dictionary supplies the included territory. Existing plain/BGZF input and output, sample selection and FT/no-call/ALT-removal combinations remain available.

```sh
./scripts/cargo-local build --locked --bin gatk-rust
./target/debug/gatk-rust SelectVariants \
  -V cohort.vcf.gz -O selected.vcf.gz \
  -L targets.bed -L extra.interval_list -XL excluded.bed \
  -sn A -sn B --set-filtered-gt-to-nocall --remove-unused-alternates \
  -OVI false --add-output-vcf-command-line false
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
```

## Coordinate semantics

BED uses zero-based half-open coordinates: `chr1 9 12` selects VCF positions 10–12. interval_list uses one-based inclusive coordinates: `chr1 10 12 + name` selects the same territory. Strand/name fields do not change position selection. Repeated/overlapping inclusions do not duplicate a record; distinct input records sharing a coordinate remain distinct.

Exclusion subtracts coordinates, not entire intersecting records. A deletion spanning 10–12 remains if position 10 alone is excluded but 11–12 remain. Removing the whole span removes it. A record with END=30 can survive a cut through 20–29 when position 30 remains. The tests distinguish these cases, including reference blocks and mixed file/literal requests. Removing all included territory is explicitly rejected by the existing shared interval resolver, rather than publishing a misleading result.

## Header correction

For a nonempty effective interval mode without sample subsetting, standard AC/AF/AN/DP INFO definitions are now emitted using the same canonical definitions as the sample writer. Existing ID-first declarations for these fields are replaced, including custom descriptions; unrelated definitions and record values remain unchanged. This fixes the prior four-definition header difference for the tested inputs. The existing non-interval writer behavior remains unchanged. Unusual reordered/duplicate/malformed metadata schemas are not certified by this milestone.

The new 60-case matrix and the previous 40-case literal matrix now match complete comparable metadata, column headers and data rows. The old report with 20 header differences remains historical; [current literal evidence](select-intervals-current-results.json) supersedes that result for interval mode.

## Boundaries

The existing shared parser supports BED3–BED6 and bounded interval_list with sequence headers; files must be local, UTF-8 and uncompressed. Maximum 8 MiB and 100,000 intervals per file; interval_list sequence headers have the same bounded dictionary limit. Invalid coordinates, unknown requested contigs, out-of-range requests and unsupported extra columns fail. BED coordinates are converted before VCF-dictionary validation. interval_list rows are also checked against their own sequence dictionary; tests use matching dictionaries, not differing assemblies. Empty files use the existing parser's no-added-interval behavior; empty-only requests and dictionary-identity mismatches are not certified here.

Padding and intersection remain unsupported in SelectVariants. Existing sample-subset one/two-ALT SNP/schema/resource restrictions remain. Site filtering can select supported REF spans and END records, but this does not enable arbitrary gVCF sample rewriting.

Traversal remains a **sequential full-file scan**, never random access. BGZF requires structural TBI validation; plain VCF requires a supported `.idx`. Index offsets are not used or certified against data, so not every stale index is detected. All rows are validated before interval selection, including malformed unselected sample fields outside the requested territory. Failures preserve a previous output and leave no partial or temporary output. Successful publication retains atomic replacement semantics, with existing sidecars/aliases protected. Pending BAM/joint integrations are untouched.

## Reproduce and inspect

```sh
python3 scripts/select_interval_files_audit.py --out tests/work/interval-files-new
python3 scripts/select_intervals_audit.py --out tests/work/literal-intervals-new
```

Only ordinary synthetic VCF, BED and interval_list are used, against pinned GATK 4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. The actual Rust CLI runs with empty PATH; Java is only the independent oracle. Metadata ordering alone is normalized; every data value and row order is compared. Output provenance/index emission are explicitly disabled in both engines. All compressed results are natively indexed and read back with original CountVariants without recompression.

New matrix: **60 full comparisons / 186 data rows**, all headers match; **30 failure checks**. Ten request profiles cover BED3/BED6, equivalent interval_list, BED/list exclusion, exclusion-only, mixed union, partial/full deletion cuts and END-boundary cuts. Each covers plain/BGZF and sample, site, or custom-standard-header inputs. Thirty compressed outputs pass indexed readback. Negative cases include malformed/empty BED ranges, unknown contigs, overrun, extra columns, invalid interval_list coordinates, missing files, unsupported padding and a late malformed genotype outside the selected intervals, with present/absent output checks.

Prior literal matrix: **40 full comparisons / 82 rows**, now all headers match, **25 guards**. Existing VCF audits, 17-case compressed pipeline/21 guards, synthetic sample edges and selection safety pass. Rust: **487 passed, six ignored**; strict Clippy/fmt pass. [New matrix](select-interval-files-results.json), [current literal results](select-intervals-current-results.json), [regression summary](select-interval-files-regression.json). No new dependencies, upstream fixture copies or license changes.
