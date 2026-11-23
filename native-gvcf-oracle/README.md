# Native Java gVCF producer / consumer acceptance

One deterministic synthetic reference and two 24-read ordinary alignment sets. No external or biological sequence data. The JAR is SHA256-pinned to GATK 4.7.0.0; existing repository BAM/FASTA helpers and the isolated pysam environment are test prerequisites. From the repository root:

```sh
CARGO_NET_OFFLINE=true ./scripts/cargo-local build --locked --example combine_gvcfs_dev
python native-gvcf-oracle/run.py --out tests/work/native-gvcf-oracle \
  --rust-example target/debug/examples/combine_gvcfs_dev
```

Choose a fresh output directory. Java HaplotypeCaller runs for each sample in default-band `-ERC GVCF` mode. Its emitted gVCFs are not changed before Java CombineGVCFs, Java GenotypeGVCFs, or the optional Rust Combine refusal check.

Expected: 22 A input records, 19 B input records, 40 combined records and one called T>A SNP at chr1:451 (A 0/1, B 0/0). The Rust prototype is expected to reject the unchanged native gVCFs with unsupported metadata and publish no output; update this assertion only when interoperability is intentionally added and independently verified. The first incompatible native line is the LowQual FILTER declaration; default 65 GQ bands and FORMAT/INFO differences are separate requirements. The two producer gVCFs retain END on singleton reference intervals, whereas the merged gVCF uses implicit end on 24 singleton records. Four native blocks have unequal DP/MIN_DP. The SNP input includes numeric QUAL, INFO evidence and FORMAT SB; the combined gVCF retains reduced INFO and SB evidence, while the final call exposes selected annotations instead. The generated JSON records these details and raw output hashes; raw files may contain provenance/timestamps, so hashes are per-run provenance, not fixed global expectations.

This is a deliberate refusal regression for Rust, not an implementation expansion or approval to claim caller-to-merge parity.

## Integration and isolated block slice (2026-11-23)

The two-file attachment was verified as 7,200 bytes, SHA256 `e82dcdfa748a5f4997846dbc9ed8d94a4f17de9773514046de95881e0b00dd41`, and applied without conflicts on the verified private main baseline `35a7b073dbc17a9c5aaea2929c7b79cd1d22f068`. The native chain was executed locally with the original, unchanged producer files. Its 22/19 input records, 40 merged records, 1 final SNP, 65 bands and initial Rust refusal were reproduced.

A specific reusable slice is now implemented in `block.rs`, with the diagnostic `native_reference_block_dev`: reference-block decoding and cutting preserve **both** DP and MIN_DP. Neither replacing DP by MIN_DP nor interpreting positive DP as necessarily positive minimum evidence is valid. The native fixture includes DP21/MIN_DP20, DP24/MIN_DP22 and DP8/MIN_DP0. The last has GQ0 and flat PL; it remains a present block with its original DP, not absence. The original merger preserves these fields across cuts. Producer mode requires explicit END; combined mode permits `INFO=.` only as a singleton. Input genotype conventions are separately validated (`0/0` producer, `./.` combined).

This component is **not connected to whole-file admission**, and cannot merge a native file. It intentionally only accepts the measured reference-block FORMAT, three normalized PL values, coordinates <=4096, DP/PL <=1,000,000, MIN_DP<=DP, GQ<=99, and the measured zero-minimum/positive-minimum likelihood shapes. Cuts must stay within the source interval. Unsupported values, shapes and cut coordinates fail with exit 2 and no stdout. It does not parse native headers, validate contig identity/reference bases, process SNPs, remap SNP likelihoods or decide site confidence. Those validations remain required in any future caller.

```sh
./scripts/cargo-local build --locked --example native_reference_block_dev
python3 native-gvcf-oracle/verify_blocks.py \
  --fixture tests/work/native-gvcf-oracle --out tests/work/native-block-check
```

Use fresh output directories. Run the producer/consumer command above first; `--fixture` names that exact output directory. The harness invokes the Rust component with empty PATH and compares it directly with the untouched original producer and original CombineGVCFs records, not independent fixed expectations. [Recorded verification](verification.json): 40 producer blocks, 78 original cut sample comparisons, 24 implicit singleton records, 8 malformed/boundary refusals. Before/after hashes establish that all producer/oracle gVCFs and final VCF stayed unchanged. The original whole-file Rust refusal and absence of output are rechecked. Per-run original files/logs remain ignored under `tests/work`; the checked-in report retains hashes and small diagnostic evidence.

Regression: 201 standard tests passed (6 ignored), 72 example tests passed, fmt and strict all-target Clippy passed. Existing merge, joint, projection, Q10 and main-CLI source files were not changed; no admission was broadened.

### Remaining gates, in order

1. A typed native metadata profile must validate default bands and native schema, distinguishing harmless declaration/provenance lines from record-level semantic fields. Merely ignoring LowQual would expose the next rejection, not provide interoperability.
2. The native SNP carries numeric QUAL, INFO likelihood/annotation evidence and SB. Supported evidence must be decoded and propagated according to the original behavior; anything deliberately omitted must be named and downstream checked. No native field was deleted or rewritten in this work.
3. Wire the independently tested block semantics into that explicit profile, then prove complete 40-record merge and downstream original GenotypeGVCFs supported-field parity using both unchanged producer inputs. This gate has **not** passed.
4. A later native joint-loop step additionally needs GQ capping: this producer SNP has GQ99 and retained PL465,0,465, while the current bounded projection rejects that combination. The prior one-SNP loop must not be advertised as consuming this input.

The useful change in this round is a verified internal reference-block component and a permanent native-input acceptance test, not native-HaplotypeCaller compatibility. It avoids blanket parser expansion while isolating a concrete semantic requirement.

### Attribution

The new component and fixtures are newly authored against the fixed original GATK 4.7.0.0 behavior (Broad Institute, Apache-2.0; commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`). Existing root LICENSE/NOTICE and retained upstream and test-dependency notices remain applicable. No upstream source or binaries, external sequence data, or new dependency are redistributed. All sequence and reads in this validation are deterministic abstract, non-pathogenic synthetic data. No biotools files or formal CLI were changed.

## Strict producer schema preflight (next increment)

`schema.rs` adds an independent whole-file **preflight**, not merge admission. It validates the pinned default producer metadata profile, all 65 default GQ bands (0–60 unit bands, then 60–70, 70–80, 80–90, 90–99 and 99–100), the exact INFO/FORMAT Number/Type/description declarations, LowQual, source, one contig matching the supplied reference, a single sample, and quoted HaplotypeCaller 4.7.0.0 provenance. Description changes and other profiles are deliberately rejected. Duplicate/conflicting, missing or unknown declarations fail; metadata order after fileformat is immaterial. Quoted provenance commas and escaped quotes are parsed without executing or interpreting the command. Version/date/command fields are retained verbatim along with all original header lines, not normalized into a replacement input.

```sh
./scripts/cargo-local build --locked --example native_gvcf_schema_dev
./target/debug/examples/native_gvcf_schema_dev REF.fa A.g.vcf B.g.vcf
python3 native-gvcf-oracle/verify_schema.py --out tests/work/native-schema-new-run
```

The preflight requires the existing <=1 MiB regular-file limits and a single uppercase ACGT reference <=4096 bases. Headers are limited to 128 lines and 64 KiB per line. Both headers must validate before records are inspected; sample names must differ. Reference records use the already tested decoder, with order and reference checks. Variant records are **always rejected** at this stage, with original position, QUAL, INFO keys, FORMAT and sample evidence in the diagnostic. No SNP annotation, SB, GQ or likelihood value is silently discarded or converted. Even a reference-only pair is refused because native merge wiring remains disabled. Exit 2 and empty stdout are intentional; there is no VCF destination argument or output file. A “producer schema validated” diagnostic is not a claim of record semantics or merge success. Provenance is schema-checked text, not cryptographic proof of origin.

[New evidence](schema-verification.json) uses the two exact original files identified by the previous committed hashes. Both headers validate; the first unresolved record is A chr1:451 with QUAL457.64, INFO rank-sum/raw-MQ evidence, FORMAT SB and GQ99 / retained PL465,0,465. Those values need correct propagation and capped-GQ projection in a later step. B's DP/MIN_DP reference blocks are inspected with the existing decoder; no new block differential or Java run was repeated. Original hashes are unchanged.

Seventeen malformed header profiles fail before the validated-schema checkpoint: missing/duplicate LowQual, altered description or SB type, unknown INFO, missing/changed/duplicate band, wrong version, broken/inner provenance quotes, absent/duplicate provenance, contig mismatch, extra sample, wrong source and wrong fileformat. Reordered declarations and quoted commas preserve the expected next blocker; duplicate sample names fail. Existing standard regression passed (201 tests, 6 ignored), examples passed (73 tests), fmt and strict all-target Clippy passed. The former merge and joint entry points are unchanged and continue to reject native input under their original contracts.

`default-schema.txt` retains only the observed GATK 4.7.0.0 default metadata declarations from the frozen synthetic producer output; Broad Institute Apache-2.0 attribution and root LICENSE/NOTICE apply to this text. Parser, adapter and test mutations are newly authored. Generated input copies and logs stay ignored; `schema-verification.json` is compact evidence. No biological data, dependencies, formal CLI or biotools changes are introduced. This increment advances from an opaque LowQual-header refusal to strict producer-profile recognition and a precise next record-level blocker. No downstream original GenotypeGVCFs replay was claimed because no Rust native merge artifact exists yet.

## Current whole-file development entry

The later [native merge increment](MERGE.md) now admits the frozen synthetic one-SNP producer slice through the separate `native_combine_gvcfs_dev` example. Its 40-record intermediate and original downstream final row have been validated. The earlier commands in this document remain intentional refusal/preflight regressions for the **old** bounded merger and schema diagnostic; their behavior was not changed. Consult MERGE.md for the new strict limits, annotation preservation, GQ investigation, header differences and measured evidence. This does not enable the main CLI or general native input support.
