# Core command handoff audit at 082c68c

Current update: the separately selected [reference-only block experiment](HAPLOTYPE-REFERENCE-EXPERIMENTAL.md) is now exposed. Public Combine admission remains unchanged, so the three-command gap below is not closed. The following is the recorded audit, not a claim of current reference-mode absence.

**There is no directly usable intersection across all three public experiments.**
This audit changes no runtime or admission rule. It reads existing approved
synthetic files and code; no caller, original Java, new BAM, paired writer,
multi-site integration or flat-terminal-block supplemental test is run.

## Actual boundaries

| Producer or component | Actual contract | Consumer boundary |
|---|---|---|
| Public HaplotypeCaller | One unpaired heterozygous SNP plus reference blocks; source `gatk-rust-isolated-snp-development` | Public Combine rejects this schema. It does not produce the required reference-only second sample. |
| Separate `reference_confidence_bam::call` / `reference_only_bam_dev` | Pure-reference blocks or per-base records; source `gatk-rust-reference-only-development`; all complete reads must match reference | Not exposed by public HaplotypeCaller; not accepted by public original-producer Combine. |
| Public CombineGVCFs / internal `merge` | Exactly two original HaplotypeCaller schemas, one SNP contributor plus one reference track; same bounded interval | Its merged output is accepted by the narrow public Genotype experiment, already independently validated. |
| Internal `merge_rust_cohort` | Exact Rust SNP/reference schemas; **3–5** samples; one or two SNP producers | Not a two-sample function or public Combine mode. Do not change its sample count to claim compatibility. |
| Public GenotypeGVCFs | Exactly two sorted samples, one SNP and one contributor; strict original or Rust merged metadata and evidence | Does not accept raw single-sample producers or arbitrary Rust-cohort merged output. |

The known nonempty public intersection is **approved original single-sample
gVCFs → public Combine → public Genotype**. The installed command acceptance is
recorded in [Genotype evidence](genotype-cli-results.json). It begins with
original-produced files, not the output of public Rust HaplotypeCaller.

## Field and provenance differences

* SNP producer variant records use `GT:AD:DP:GQ:PL:SB`, with three alleles including
  NON_REF and six PLs. Reference blocks use `GT:DP:GQ:MIN_DP:PL`, GT0/0 and three
  PLs. The reference-only producer supplies only the latter (in block mode).
* Merge converts uncalled combined GTs to `./.`, aligns/splits reference blocks
  and expands the reference sample's likelihoods at a concrete SNP. The combined
  variant FORMAT is `GT:AD:DP:GQ:MIN_DP:PL:SB`; absent trailing reference SB is
  distinct from invented zero SB. AD/DP/PL/annotations cannot be copied across
  samples to fill gaps.
* Block median DP is not MIN_DP. Explicit zero-depth flat evidence remains
  posterior evidence; missing fields do not mean zero. Positive-depth flat
  terminal blocks have separate narrow original/Rust decoder conditions:
  existing Rust block admission requires DP=MIN_DP, whereas the original terminal
  profile permits a measured unequal pair. These are existing restrictions,
  **not a new overlap experiment or a proposal to relax them**.
* Rust SNP/reference metadata declarations, descriptions and provenance differ
  from the original producer's exact schema. Source labels must stay truthful.
  Replacing a source line does not establish allele likelihood, annotation,
  block or schema compatibility.
* Both internal merger families write `gatk-rust-native-combine-dev`, but that
  string alone is insufficient. Original-input merging retains original schema
  and per-sample HaplotypeCaller provenance. Rust-cohort merging uses Rust
  metadata and omits those original command declarations. The public Genotype
  reader validates the entire selected schema and exactly two columns; it does
  not admit every file sharing the merger's source label.

## Independent saved-artifact verification

[Machine-readable results](core-handoff-results.json) record source-code hashes,
file hashes, source declarations, FORMAT sets and sample columns. The read-only
script checks12 saved reference-block cases against both their saved original
files and prior evidence:28 block records. It separately checks12 saved public
SNP-producer outputs (82 records) against the frozen original rows and input
hashes. Eight saved merge cases in both producer forms match frozen intermediate
rows and their recorded file hashes. No metadata or input was rewritten, and no
new biological execution is claimed.

```sh
python3 scripts/core_handoff_audit.py > /NEW/report.json
```

The script requires the previously approved local artifacts and fails if absent;
it does not regenerate them. This verifies recorded evidence consistency, not a
new original run or a fresh algorithm acceptance test. Prior runtime tests remain
historical. No Rust tests were rerun for this documentation-only milestone.

## Smallest independent next deliverable

The existing pure-reference path has full historical original comparisons in
both modes (24 comparisons), and this audit rechecks all12 saved block outputs.
Its fixed `call(..., OutputMode::Blocks)` route is independent of paired writing
and multi-site integration. It is therefore a candidate for a **separate,
explicitly selected reference-only contract**, submitted through normal review;
this milestone does not implement or approve its public exposure.

Before exposing that contract:

1. Preserve the distinct MAPQ60, forward/unflagged/unpaired, single-M, BQ20–60,
   <=200-record and matching-reference restrictions of `call`, rather than
   silently using the joint-reference helper's MAPQ40–60/BQ20–40 profile.
2. Freeze reference-only selection explicitly; never fall back to it after a
   failed SNP call. Check all reads, including those outside the requested region,
   so real ALT evidence cannot become a false reference call.
3. Reuse the saved block baselines for full-command comparison and existing
   allowed negative fixtures. Do not generate new BAMs or retry any denied test.
4. Fix the example's `symlink_metadata(...).is_ok()` admission in any new public
   wrapper: only NotFound means absent. Validate suffix, aliases, sidecars and
   no-replace publication; verify metadata errors and normal write cleanup.
5. Keep its Rust source identity and document that producing this second sample
   still does **not** resolve public Combine's original-only schema or the
   internal Rust merger's3–5-sample contract.

A later two-sample Rust-producer merge would need its own explicit schema,
reference-block, evidence and whole-file acceptance contract, including both
sample orders and downstream merged-reader compatibility. This audit does not
request or attempt that integration. Existing paired, multi-site and flat-tail
restrictions remain unchanged; no user datasets or other projects were accessed.
