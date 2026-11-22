# Quiet single-interval acceptance — milestone 109

This is validation of the existing shared Rust API, not an implementation expansion or a CLI release. The baseline is private main `5fd7e98`. All source, Rust tests, defaults, reference formats, M5 handling, dependencies and output publication logic remain unchanged.

## Accepted subset and same-input comparisons

The subset is a single sample on one small synthetic contig, unpaired eligible reads obeying the existing strict quality/CIGAR/resource contract, and `EvidenceProfile::QuietInterval` with `InactivePolicy::Reject`. The requested union is contiguous, its endpoints have the existing quiet guards, and every retained read fits completely inside it. This is a common request shape, not a claim to support general real-world interval calling.

Two independently generated fixtures contain an isolated SNP or a SNP plus one nonoverlapping one-base insertion, using 1600-base random nonpathogen reference strings and newly encoded synthetic BAMs. Original GATK 4.7.0.0 receives the same BAM/FASTA and the same interval requests. Both default PCR and the documented controlled configuration are tested with BAI and CSI. Rust uses its native scan and indexed modes; no original intermediate data or variant positions enter Rust configuration.

Five equivalent forms all denote exactly `chr1:301-750`:

- one interval;
- the same interval twice;
- overlapping `301-560` and `500-750`;
- those overlapping members in reverse order;
- adjacent `301-550` and `551-750` (the tested original default merging semantics).

Across these forms, VCF bytes are identical within each model and fixture in scan/BAI/CSI; diagnostic traces are identical after excluding the expected indexed-audit marker. There are no duplicate output records. CHROM/POS/REF/ALT and GT/PL/GQ/AD match the full original command, and all active/inactive core boundaries match its assembly-region diagnostics.

The trace contains activity positions **only 301 through 750**, showing request-domain computation rather than whole-contig calling followed by output filtering. A separate check requests `chr1:361-650`, exactly touching the earliest read's first base and latest read's last base. It is compared to its own original command and across access modes; it is not presumed equivalent to the wider interval. Its activity coordinates are exactly 361 through 650.

Results: 80 positive wider-union checks and 16 exact-read-edge checks; 80 complete original commands total, including the negative observations below. Evidence is in [union results](interval-acceptance-results.json) and [edge results](interval-edge-results.json). All temporary fixtures are removed after input hashes and staging absence are checked.

## Boundaries and distinct original behavior

Eight negative request classes are tested across two models, two index formats and two access modes (64 Rust refusals). Every Rust failure leaves no VCF or trace, including a whole-contig member combined with an invalid out-of-range member.

| Request class | Observed GATK result on these fixtures | Current Rust result |
|---|---|---|
| Start inside a retained read (`401-750`) | Success, one variant record | Refused: retained read not wholly contained |
| Start at the SNP (`500-750`) | Success, one variant record | Refused under the same quiet-domain evidence restriction |
| Two disconnected requests | Success, one variant record | Refused by the single-contiguous-union profile |
| Zero start | Exit 2 | Refused |
| End beyond contig | Exit 2 | Refused |
| Entire interval beyond contig | Exit 2 | Refused |
| Unknown contig | Exit 2 | Refused |
| Whole contig plus invalid out-of-range member | Exit 2 | Refused; the invalid member is not hidden by union simplification |

The three successful original cases remain explicitly outside this Rust profile. They do not justify widening admission or treating whole-contig filtering as equivalent. Rust test-harness failure statuses are not advertised as a public CLI exit-code contract.

## Existing behavior and reproduction

The selected regression reruns the prior 18 active scan/index comparisons, seven profile checks and six default refusals; all 112 inactive-policy checks and seven extra guards; and 13 output-safety scenarios. Reports are compared semantically to their historical versions, then restored byte-for-byte. Regular tests report 200 passed/6 ignored, examples 65 passed; strict Clippy and formatting pass. This stage does not rerun or claim the entire long historical chain.

```sh
python scripts/interval_acceptance_audit.py
python scripts/interval_acceptance_audit.py --edges
python scripts/interval_acceptance_regression.py
python scripts/interval_acceptance_verify.py
```

Use the existing isolated Rust installation, hash-locked original JAR and test-only pysam 0.23.3 described in SHARED-CALLER.md. The baseline executable used by the selected prior regression is built with `shared_caller_baseline.py`. The direct typed-API harness executes with an empty PATH and repeats successful computations for determinism.

## Release decision and provenance

No implementation change was necessary. No command is enabled. This accepts only the above existing quiet contiguous-union subset. General cut-read/active endpoint semantics, arbitrary disconnected/padded/shared requests, larger or more varied inputs/resource behavior, and final user-command parser/header/output acceptance remain incomplete. M5 stays in its separate input-contract workstream, unchanged. All existing release gates must still pass together before a caller entry is released.

The new audit and documentation are original project work using existing synthetic fixture helpers; no real sample, biological reference dataset, third-party implementation or runtime dependency was introduced. Existing LICENSE, NOTICE and upstream source records are preserved.
