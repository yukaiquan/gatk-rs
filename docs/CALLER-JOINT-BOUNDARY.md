# Rust caller → gVCF → joint-mixed: measured boundary

Based on private main `49b6cc3`. **A pure Rust BAM-to-joint-VCF pipeline is not available.** This milestone adds a reproducible same-input regression, not a new output mode or a relaxation of either entry's checks.

The subsequent [reference-confidence module](REFERENCE-CONFIDENCE.md) now verifies prepared reference-only likelihoods and block aggregation. The historical boundary audit below still applies to the existing caller and merger entries: the ordinary variant caller still has no gVCF producer. A separate [reference-only BAM entry](REFERENCE-ONLY-BAM.md) now exists, but rejects variant evidence.

## Run the audit

```sh
./scripts/cargo-local build --locked --example bounded_caller_dev --example native_cohort_many_dev
python3 scripts/caller_joint_boundary_audit.py --reference-span edge --out tests/work/bridge-edge-new
python3 scripts/caller_joint_boundary_audit.py --reference-span padded --out tests/work/bridge-padded-new
```

Use fresh output directories. Prerequisites are the pinned GATK 4.7.0.0 JAR in `docs/upstream-lock.json`, the existing pysam oracle environment, and repository-local Cargo toolchain (or build the same examples using standard Cargo). Python generates fixtures and compares results; Java supplies independent oracles only. Both Rust executables run with empty PATH, and no Java output is substituted for a missing Rust caller result. Source BAM/gVCF hashes are verified unchanged.

The deterministic, nonpathogenic synthetic reference is 1600 bases (seed710701), with one T>A SNP at chr1:500. A and B are heterozygous with24 and20 reads at the site; C is reference-only with8. Reads are unpaired, BQ40/MAPQ40. The same reference, BAMs and interval chr1:301-750 feed original HaplotypeCaller normal VCF and default `-ERC GVCF`, and the existing Rust caller. Two reference-read spans distinguish independent boundaries; neither changes original gVCF bytes.

## First missing stage: reference confidence

`bounded_caller_dev` and `src/bounded_caller/mod.rs` currently emit ordinary variant records containing GT/PL/GQ/AD. They do not emit `<NON_REF>` likelihoods, reference-confidence records, GQ-banded blocks/MIN_DP, or the raw annotations required by the native merger. The CLI explicitly refuses `.g.vcf`, `.gvcf` and `-ERC GVCF`. Changing the filename or adding an ALT label would not compute the missing values.

For A, the Rust SNP is `ALT=A`, `PL=465,0,465`, `AD=12,12`. The original gVCF is `ALT=A,<NON_REF>`, `PL=465,0,465,501,501,1002`, `AD=12,12,0`, DP24 and SB12,0,12,0, with RAW_MQandDP38400,24 and other annotations. Original A/B gVCFs each contain seven records, whereas the Rust ordinary VCF has one. Rust C can emit a valid header-only ordinary VCF, which carries no reference confidence for joint calling. These are different information products, even when ordinary variant fields match.

## Two actual boundary cases

| Case | Rust BAM → ordinary VCF | Untouched original gVCF → Rust joint-mixed |
| --- | --- | --- |
| C read span301–750 (`edge`) | All three samples pass scan/BAI comparisons against original CHROM/POS/REF/ALT/GT/PL/GQ/AD, six checks | Refuses C's positive-depth flat-PL tail block in both input orders and both modes |
| C read span291–780 (`padded`) | A/B pass, four checks; C refuses in scan and indexed modes because quiet interval requires every retained read fully inside it | Both ABC and CBA orders match **every intermediate and final data row**, using the original gVCFs |

The first case's original C block at741–750 is `DP=8,GQ=0,MIN_DP=8,PL=0,0,0`; the earlier301–740 block has `GQ=24,PL=0,24,358`. `native-gvcf-oracle/block.rs` explicitly rejects positive minimum depth with zero likelihood information. This is a genuine unmodified producer counterexample, not an invalid hand-edited file. No interpretation of that block or guard is changed here.

Extending the C reads avoids that tail shape within the requested interval and allows the existing downstream native path to match, but does not make the Rust caller accept those reads. The original final VCF is the same for both cases, including QUAL841.17, AC2/AN6 and QD19.12. This does **not** justify dropping the tail block, changing interval semantics, or bypassing either guard. The padded case is a validated **Java-produced gVCF → Rust merge/joint** path, not end-to-end Rust calling.

## Acceptance and limits

[Machine-readable evidence](caller-joint-boundary-results.json) contains the original gVCF rows, caller/oracle rows, exact downstream rows or refusal, hashes, commands and protection checks. Across both cases:16 original commands;10 successful ordinary-caller field comparisons;2 complete downstream comparisons;37 refusal/publication checks. The latter cover unsupported gVCF requests, ordinary VCF rejection by the native input contract, the two measured boundaries, and existing output preservation. Snapshots require no new partial or staging files and unchanged prior files. BAI is exercised here; this audit does not claim a fresh CSI regression, full caller annotation equivalence or byte-identical provenance headers.

466 all-target Rust tests pass, six existing ignored; fmt passes. Only the audit and documentation/evidence change. No caller, reference-block, posterior, annotation or admission logic is modified. Existing BAI/CSI capability and previous modes retain their contracts. No new dependency, production CLI, real sample, pathogenic reference or other repository is involved. Original project validation code follows the existing license; existing GATK Apache-2.0 and HTSJDK MIT attribution remains.

The next substantive implementation step is independently verified reference-confidence likelihood generation (including non-variant and indel-confidence behavior), then validated `<NON_REF>` variant likelihoods and GQ-band aggregation/raw annotations. Ordinary variant PL values cannot simply be padded to obtain these. The positive-depth flat reference block and quiet-interval evidence boundary remain separate acceptance gates. Until these are verified, the two existing developer workflows stay separate.
