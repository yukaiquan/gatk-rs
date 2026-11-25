# Native merged annotations with session-based reference access

The native merged-file parser now has `genotype_session`: it validates all
records against the audited reference session using true absolute FAI positions,
then sends the **unchanged merged text** to the existing native joint inference
and annotation kernel. It neither reconstructs producer files nor routes native
records through the reduced artificial schema. SB, RAW_MQandDP and RankSum
inputs are not stripped, guessed or replaced with synthetic annotations.

The adapter performs inference inside a session request, so source-change checks
bracket validation and inference. The existing experimental GenotypeGVCFs
`--rust-indexed-reference true` branch now uses it, with a final source check
before ordinary output publication. The previous producer, sample, site, file
and reference-size restrictions remain: one contig <=16384 bases, <=1 MiB
reference, two samples, one supported SNP. The public indexed Rust producer
still requires the already-validated region profile. Normal native Rust merged
files are exercised internally at <=4096 bases, and remain accepted by their
existing plain-reference CLI path. No new command, example or admission flag
is added.

This bridges the reusable session/absolute-reference infrastructure to the real
native annotation model. It does not make the artificial high-coordinate parser
accept native annotations or prove native long-chromosome compatibility.

## Frozen native evidence

[Results](native-session-annotations-results.json) use only the saved original
`native-strands` files and their recorded hashes. Reference, source gVCFs and
original merge/final files are checked against their existing evidence. BAM
files are never opened; no HaplotypeCaller or Java command is run this round.

Five cases are forward, mixed, balanced, all strands flipped and reference-only
strands flipped. Each runs the actual original merged file and both existing
Rust input-order outputs through one session: **15 complete final-row matches**.
The standalone test driver receives only reference and merged-file paths. It
never reads expected outputs, original single-sample gVCFs or retained Combine
state for inference. Its PATH is empty and it runs from outside the repository.

Whole-row comparisons include CHROM/POS/REF/ALT/QUAL, GT/AD/DP/GQ/PL and all 14
INFO fields: AC, AF, AN, DP, ExcessHet, FS, MLEAC, MLEAF, MQ, QD, SOR,
BaseQRankSum, MQRankSum and ReadPosRankSum. Producer-specific headers remain
honest; header byte identity is not claimed. The strand asymmetry/flip cases
exercise SB ordering and the derived FS/SOR; the nonzero ReadPosRankSum is
preserved by the existing formatting kernel.

The same frozen cases pass 20 real CLI whole-row comparisons (plain mode on all
15, existing indexed mode on the five original merged files). Ten non-region
Rust indexed calls still refuse, intentionally preserving the public contract.
The 33 guards also include 15 existing-output checks and eight malformed
annotation/schema/reference or late-record cases. Original region regression
passes two rows/17 guards; original core CLI regression passes 16 rows/30 checks.
Rust all-target tests and Clippy pass, including the independently compiled
adapter. Counts are test invocations, not unique compatibility features.

```sh
./scripts/cargo-local build --locked --bin gatkrs
python3 scripts/native_session_annotations_audit.py \
  --out tests/work/NEW-native-session-annotations
```

The audit requires existing frozen fixtures and fails if absent; it does not
regenerate or relabel any producer. An initial audit had an output-name collision;
that harness bug was corrected before the recorded successful run.

## Evidence still required for native long coordinates

- A legitimately sourced, unchanged native single-SNP gVCF pair whose declared
  full reference and absolute high coordinate naturally agree. Current native
  fixtures have short references; changing their coordinates or producer strings
  would not establish that contract.
- Original full merge and independent genotype results at those coordinates,
  retaining native SB, RAW_MQandDP and RankSum, plus reference block split starts
  and outer missing-sample semantics. The artificial high-coordinate whole-row
  results do not contain all of these native annotations.
- Verification of source-schema/dictionary rules and every remaining record
  integer/length bound, independently of FAI file offsets and CSI bin support.
- Per-stage evidence for native long-reference merge as well as independent
  genotype, including CSI-only transport and failure/publication checks.

Existing session metadata mutation-detection limits and publication check gaps
remain documented; this is not a concurrent hostile-source snapshot guarantee.
No production limits, cohort modes, BAM/Caller paths, prior refused experiments,
other repositories or upstream license/attribution are changed.
