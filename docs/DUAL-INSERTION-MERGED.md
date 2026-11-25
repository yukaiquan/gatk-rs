# Independent two-contributor insertion validation

This is an internal validation increment, not an expansion of installed `gatkrs` modes. The frozen `simple-indel/insertion_dual` fixture contains two heterozygous contributors to the same single-base insertion. Reference, original single-sample files, original merged file and final file match the existing SHA256 manifest. No BAM is opened, no Caller/Java runs, and no source content or provenance is changed.

## First difference and fix

The prior independent reader rejected the actual merged variant FORMAT `GT:AD:DP:GQ:PL:SB`, expecting `GT:AD:DP:GQ:MIN_DP:PL:SB` and one contributor plus a reference sample. Both variant samples lack MIN_DP legitimately. A separate `validate_dual_insertion` contract now validates exactly two positive-depth heterozygous contributors, their six PL values, three AD values, four SB values and total/raw-MQ depths. It passes missing MIN_DP to the shared projection as missing, never as zero or a copied DP. The original merged text is passed unchanged to the existing indel-prior model after whole-file validation; no single-sample files are reconstructed.

The statistical implementation already handles these two contributors correctly. No algorithm values or fixture coordinates were added. It independently calculates QUAL=744.46, AC=2, AF=0.500, QD=15.51 and ExcessHet=1.7609, versus the separately regressed single-contributor fixture's QUAL=368.88, AC=1, QD=15.37 and ExcessHet=0.0000. Input ExcessHet=0.00 is not copied into the final result. Both original PL triplets project to 377,0,377; both AD pairs to 12,12. The merged RAW_MQandDP denominator is 48, not the single-contributor 24. RankSum is consumed from the actual merged input; this work does not re-evaluate or broaden native merge annotation rules.

## Reproduction and measured coverage

```sh
cargo build --locked --example merged_genotype_dev
python3 scripts/merged_dual_insertion_audit.py --out tests/work/new-dual-insertion-check
# Or reopen a saved complete merged file directly:
target/debug/examples/merged_genotype_dev dual-insertion-original ref.fa original.g.vcf NEW.vcf
# Separate native merged schema:
target/debug/examples/merged_genotype_dev dual-insertion-rust ref.fa native.g.vcf NEW.vcf
```

The audit requires retained approved files; it never regenerates them. Runtime PATH is empty and cwd is outside the checkout. Expected frozen original rows are read only by the external comparison script, never by Rust inference.

* Five full final-row comparisons: AB/BA × original/native independently reopened merged files, plus the hash-locked original file. This is **one variant fixture**, not five independent variants.
* 27 guards/checks: malformed AD/PL/SB/MQ/REF, second contributor evidence, added MIN_DP, unknown INFO/producer, unsupported allele shapes, trailing malformed/truncated input, old-mode refusal and existing-output preservation. Rejection checks verify no new or changed files. No new zero-depth, flat-tail or multiple-site probe.
* Old single-insertion audit: five row comparisons, 21 guards. Old deletion audit: five row comparisons, 25 guards.
* Cargo all-targets: 675 passed, seven ignored; strict Clippy and formatting passed.

[Exact rows, hashes and rejection results](dual-insertion-merged-results.json). No original header-byte identity or new merger execution is claimed. Original and saved native intermediate rows are verified against the prior manifest before use.

## Boundaries

Public Combine/Genotype single-contributor options remain unchanged and reject this dual input. Only the existing developer reader gains explicit dual-insertion modes. The strict small-reference, two-sample, one nonrepeat-anchor single-base insertion, complete schema/coverage, DP <=200 and confidence checks remain. Longer insertions, dual-contributor deletion, alternate interior evidence, more samples/sites, unknown annotations and general gVCF support are not established. Broader asymmetric-depth/strand and confidence evidence remains necessary before public expansion. Existing GATK/HTSJDK source attribution and licenses are unchanged.

Later installed integration: [DUAL-INSERTION-CLI.md](DUAL-INSERTION-CLI.md) exposes this validated branch through the existing insertion flag, without changing the narrow internal modes above.
