# Independent mixed BAM candidate audit — release gate blocked

Milestone 91 starts from private commit 770ad07. A complete **test-only** adapter now goes from BAM/FASTA to candidate VCF artifacts without original-derived candidate sequences, read sequences, quality arrays, event lists or site hints. No public mixed-calling command/example/opt-in is enabled because the admitted differential set still contains PL mismatches. Existing production defaults and modules are unchanged.

## Independent path and scope checks

`tests/bam_mixed_candidate_audit.rs` is an ignored integration test driven by the audit script, not an installed CLI. It decodes native BAM and FASTA, scans all records, derives the common primary-read reference span, adds a fixed 100-base reference flank at each side (clipped at contig ends), assembles local candidates, applies existing native PCR/capping, PairHMM, Q45 normalization, mixed-site mapping and GQ/AD computation. The test process runs with an empty PATH and only BAM/FASTA/model/output/test-padding settings. It performs no subprocess calls and reads no original trace, VCF or oracle preparation output. Both native model attempts occur before original commands when running the reproducer.

The adapter accepts only one matching small contig (up to 2,000 bases), one sample, distinct declared read groups and unique primary read names. All admitted primary reads must be unpaired MAPQ60/Q40 uppercase ACGT, share one complete reference span, and have either one M operation or a single internal gap of at most 32 bases. There must be 4–128 reads and a padded assembly span at most 512 bases. Standard unmapped/secondary/supplementary/QC-fail/duplicate flags are filtered; unsupported remaining primary evidence rejects the entire artifact. BI/BD tags, partial/multiple spans and other CIGARs reject.

Every complete read sequence, extended only with the inferred reference flanks, must occur among assembled candidates. This prevents silent loss of retained evidence. Likelihood filtering must discard no read. The complete site set must contain exactly one indel plus at least one SNP, remain disjoint/biallelic, and have heterozygous GQ at least 30 and at least two informative reads per allele at every site. All calls are constructed before writing an artifact. This deliberately narrow audit domain does not implement general caller emission/confidence policy. QUAL/FILTER/INFO/DP/phasing/reference confidence are unavailable and labeled accordingly.

The adapter scans BAM; it neither depends on nor claims to use BAI/CSI. Existing native index implementations are unchanged.

## Complete original comparisons

22 synthetic nonpathogen input profiles run original GATK 4.7.0.0 HaplotypeCaller in default and controlled configurations (EXACT, PCR NONE, k15, JAVA SW): 44 full commands. Native CONSERVATIVE is compared with default; native NONE with controlled. Fourteen prior fixture definitions are retained, with additional cis/trans four-read input at a new reference location, two-read low coverage, partial span, true spanning-deletion/SNP overlap, leading insertion, duplicate names and late unsupported N evidence. No variant positions are passed to the native process.

Fifteen profiles are admitted and seven are explicitly refused in each configuration. On the 30 admitted record comparisons per configuration:

| Configuration | CHROM/POS/REF/ALT/GT/GQ/AD | PL |
| --- | --- | --- |
| Default | 30/30 each | 30/30 |
| Controlled | 30/30 each | 28/30 |

Both remaining differences are the repeat-insertion cis/trans fixtures at chr1:263 G→GA: native `290,0,290`, original `290,0,291`. They are admitted input failures, not removed from denominators. The multiallelic normalization-boundary case, low coverage, partial span, spanning overlap, leading gap, duplicate names and N-containing evidence reject without a candidate artifact. Original records for refused inputs remain in the full report, separately identified.

A zero-padding ablation produced eight admitted field mismatches. Fixed 100-base flanks remove those but expose two controlled repeat-insertion PL mismatches. This demonstrates window sensitivity; it does not prove that changing a padding constant can reproduce original adaptive activity/assembly windows. Do not tune a constant or round PL to hide the residual. Original calls were executed on the same hashed BAM/FASTA once; the final padded native adapter was rerun against those unchanged inputs and recorded full-command outputs. The reproducer performs fresh original commands for the selected padding policy.

The next concrete gap is a native indel-aware activity/assembly-window policy, followed by likelihood comparison for these repeated insertion contexts. The current fixed-span adapter is not equivalent to the original adaptive region engine. It must remain test-only until the entire admitted scope passes, including new boundary and ambiguous inputs.

## Reproduction and verification

1. `python3 scripts/independent_mixed_audit.py` — regenerate inputs, run the independent adapter and full original commands.
2. `python3 scripts/independent_mixed_summary.py` — compute admitted/refused counts and the release gate.
3. `python3 scripts/independent_mixed_guards.py` — verify late BGZF CRC/truncation failures leave no artifact.
4. Optional: `python3 scripts/independent_mixed_audit.py --unpadded` — regenerate the zero-padding ablation report without replacing the main padded result.

An audit command finishing successfully means the comparisons were recorded. **`compatibility_gate_passed: false` is the release result.** The gate also rejects unexpected refusals and an empty admitted set, preventing vacuous success. No public example is present. Audit VCF artifacts are independently readable by original VariantsToTable; per-field original/native values, commands, hashes and errors are retained in independent-mixed-audit-results.json and its summary.

93 existing default tests plus 22 shared-adapter checks pass; the input-driven audit test is ignored in a plain cargo test and run explicitly by the scripts. 65 example test executions, formatting and strict Clippy pass. Existing mixed-event guards, annotation differentials and retained-indel BAM/index differential suites pass. Two late corruption checks and the unsupported evidence cases suppress partial artifacts. No dependency, upstream implementation or biological dataset is added. Existing GATK Apache-2.0 and HTSJDK MIT notices remain; provenance and final verification are recorded in the corresponding source/verification JSON files.
