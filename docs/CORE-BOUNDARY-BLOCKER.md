# Caller slice 117: exact core-boundary blocker

This small diagnostic slice starts from verified milestone 116. It does not change production behavior or admission, and does not touch CombineGVCFs, global status documents, or other projects. No full quality matrix was repeated.

Four synthetic mixed SNP-plus-insertion fixtures at MAPQ60, with Q10 locally around the SNP, were run against GATK 4.7.0.0. An isolated copy of the existing Rust caller bypassed quality admission only for diagnosis; the production executable refused all four without output.

| SNP coordinate | Original complete-call result | Isolated Rust result |
| --- | --- | --- |
| 500 | insertion550 | no unique active-core owner for SNP500 |
| 507, immediately outside core508–593 | insertion550 | no unique active-core owner for SNP507 |
| 508, inclusive core start | SNP508 and insertion550 | exact CHROM/POS/REF/ALT/GT/PL/GQ/AD match |
| 550, coincident with insertion anchor | no calls | no-active-region rejection; this is a separate overlap witness, not an ownership proof |

The original trimmer was then directly invoked on the same synthetic reference with input core508–593, padded408–693 and explicit event sets:

- SNP500 or SNP507 plus insertion550 produces variant span550–550 and scoring/padded span475–625.
- SNP508 plus insertion550 produces variant span508–550 and the same padded span475–625.

Thus output/variant ownership and the scoring context are distinct. The core-external SNP remains *inside the returned scoring interval*. These component observations do not by themselves prove the identity of every haplotype retained by the original complete command.

## Why there is no safe one-check fix here

Current Rust code requires every extracted event to have an active-core owner, and later rejects foreign events that remain inside the genotyping window. Removing only the initial check is insufficient. Simply dropping the SNP from the sequence or projected candidate would change scoring evidence. Simply dropping it from the output-event list while leaving it in haplotypes requires separately verifying projection, candidate merges and likelihood marginalization. Those conditions have not yet been proved for this witness.

The 507/508 pair is an explicit counterexample to a broad discard rule: the inclusive boundary event at508 is genuinely called by the original and must not be swallowed. Three existing ownership tests passed, including genuinely overlapping active cores, crossing events, and foreign-indel refusal. The overlapping-core test is a direct ambiguity model, not claimed to have arisen from an ordinary GATK region partition. No ambiguity guard was loosened.

The next precise implementation target is separating **events eligible for output** from **events retained in scoring haplotypes**, while preserving event identity through projection. First capture original post-trim haplotypes for this four-read-pattern synthetic witness; then test retaining the external SNP in scoring while selecting only the insertion for output. General low-BQ admission, empty VCF policy and all release gates remain unchanged.

## Reproduce

- `python scripts/core_boundary_audit.py`: four original full calls, isolated candidate traces and three original trimmer probes. Inputs are independently generated, nonpathogen synthetic sequences; no real samples are used.
- `./scripts/cargo-local test --locked bounded_caller::event_ownership::tests > tests/work/core-boundary-guards.log 2>&1`: three existing refusal/ownership tests.
- `python scripts/core_boundary_verify.py`: validates recorded boundary behavior and unchanged production source/dependencies and milestone-116 evidence.

[Complete observations](core-boundary-calls.json), [verification](core-boundary-verification.json). The independent Java adapter invokes the pinned original method; existing Apache-2.0 source/license notices apply. No dependencies, external Rust source, main CLI or gVCF support were added. This round stops at the concrete blocker rather than admitting an unverified fix.

## One-command original assembly witness

The requested follow-up ran exactly one additional stock GATK command on the original SNP500 + insertion550 fixture, adding `--debug-assembly-variants-out` to a fresh scratch VCF. The original assembly candidate VCF contains **500 G>T and 550 C>CA**; final VCF contains only insertion550, while the active core remains508–593. Thus SNP500 is assembled and excluded later, rather than absent from assembly. This still does not expose every post-trim haplotype or prove that deleting its bases is safe.

[Single-command evidence and fixture hashes](core-boundary-assembly-witness.json); reproduce with `python scripts/core_boundary_assembly_witness.py`. No matrix was repeated, no runtime/admission changes were made, and CombineGVCFs work remains untouched.
