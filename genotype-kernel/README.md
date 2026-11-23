# Synthetic joint biallelic SNP checkpoint

Run the first fixture setup from joint-oracle/README.md, then:
```sh
python genotype-kernel/probe.py --out tests/work/genotype-kernel-replay
CARGO_NET_OFFLINE=true ./scripts/cargo-local test --locked --example joint_genotype_projection_dev
CARGO_NET_OFFLINE=true ./scripts/cargo-local clippy --locked --example joint_genotype_projection_dev -- -D warnings
```

The Java oracle executes eight single-site cases against hash-pinned GATK 4.7.0.0. The JSON snapshot freezes exact observed fields via a small independent parser, including annotations, but does **not** license reproducing these annotations in Rust. In this fixture: six sites were emitted; weak ALT support and a symbolic NON_REF likelihood winner produced no output. For retained sites, original GATK removes NON_REF, projects PL/AD onto REF+ALT, and differentiates positive-depth flat likelihoods (no-call with attributes retained) from explicit zero depth and absent evidence (both no-call without those attributes). Homozygous alternate and weak/reference likelihood contrasts are included.

The Rust sample-level kernel is a preconditioned experiment: another component must independently decide that the site and the concrete ALT are retained. It accepts only normalized diploid REF/ALT/NON_REF PL vectors (or absent/zero coverage), handles the observed projected unique-best and complete-flat states, and rejects unverified ties, AD shapes, GQ ranges and symbolic winners. It has no VCF/parser/command wiring and cannot model emitted-site confidence, population inference, allele retention/thresholding, annotations, other depths or allele/ploidy configurations. Unit checks compare measured expected genotype/field shapes; no whole-command Rust parity is implied.

## Integrated executable differential (2026-11-23)

The imported patch was 15,831 bytes, SHA256 `2cf17a8efb0b3c586ffa0908948087e364af81c05bc79e1b3ca1087399a058ea`. Integration adds a strict developer adapter and a direct parsed-field harness; it does not connect this component to the main CLI or merge implementation. The original statement above about no command wiring describes the supplied kernel; the new standalone diagnostic is invoked as follows:

```sh
./scripts/cargo-local build --locked --example joint_genotype_projection_dev --example site_qual_dev
# Positional DP GQ MIN_DP PL AD; use '.' only where the contract permits absence.
target/debug/examples/joint_genotype_projection_dev 12 30 . 0,30,300,30,300,300 .
python3 genotype-kernel/verify.py --out tests/work/projection-new-run
```

The oracle requires the first fixture under `tests/work/joint-oracle/verified-ab`; create it with the joint-oracle README first. Use a fresh output directory. Diagnostic output columns are GT, DP, GQ, PL, AD, with `.` for absent attributes. Exit 2 and empty stdout indicate refusal. The executable writes no VCF or other output file. It must only be used after independent site/real-ALT retention. It neither calculates annotations nor supplies any site decision.

Admission is deliberately narrower than GATK: DP and all integer vectors fit u16 (0..65535). Covered evidence requires explicit GQ 0..99 matching the second-smallest normalized retained PL, six PLs, and positive DP; MIN_DP must be absent or equal DP. A unique retained winner or complete six-way-flat PL is required. Supplied AD must be three values with symbolic depth zero and REF+ALT depth equal DP; absent AD is accepted only for the verified reference-shaped likelihoods. Positive-depth fully flat PL with supplied AD retains its projected AD, including mixed REF/ALT depths. An absent sample is five absent input fields. Explicit zero-depth requires explicit GQ0, all-zero PL, absent/zero AD, and absent/zero MIN_DP. Neither absence nor zero-depth can be substituted for the other upstream of site inference.

[Verification record](verification.json) contains actual parsed original and Rust fields. The harness first regenerates eight original cases, then directly compares 12 retained sample outputs to Rust. It runs a separate 22-case boundary batch, directly compares both samples for admitted inputs, and requires empty-output refusal for nine out-of-scope cases. It exercises GQ99/100, missing/inconsistent GQ, DP65535/65536, equal/lower/zero MIN_DP, non-normalized PL, ties, partial flatness, and complete flatness with/without AD. This is stronger than independent assertions against fixed expected values; the pre-existing snapshot is retained as additional regression evidence.

Original observations for rejected inputs are recorded rather than misrepresented as original errors: GATK caps GQ100 at 99, can infer GQ from PL, supports DP65536, uses lower MIN_DP for output DP, normalizes PL, and retains no-call attributes for tested ties. Those behaviors remain outside this adapter's admitted scope. This refusal contract is not general GATK compatibility.

Four small site-model handoffs pass the original six-PL evidence into the already verified QUAL component **before** projection, and compare QUAL strings and default emission to original GenotypeGVCFs. For these inputs, zero-depth and missing produce the same projected no-call but different site confidence; positive-depth flat evidence keeps attributes. The reference-evidence case is withheld at default confidence and is compared for projection only in the explicitly retained confidence-zero original run. No sample projection is used to infer AF evidence.

Validation: 201 standard tests passed (6 ignored), 68 example tests passed, strict all-target Clippy and fmt passed. Original full VCFs, class files and logs remain under ignored `tests/work`; only compact measured JSON is retained. The merge example and Q10 runtime were untouched.

## Attribution

Newly authored narrowed Rust projection and synthetic test adapters target GATK 4.7.0.0, commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, Broad Institute, Apache-2.0. Existing root LICENSE/NOTICE and retained upstream notices apply. The fixed JAR hash is checked before every oracle run; no Java implementation, binary, external genomic dataset or new runtime dependency is redistributed here. Site posterior provenance is recorded separately in `joint-oracle/site-qual/README.md`. This integration does not claim a Rust GenotypeGVCFs implementation or general joint-genotyping compatibility.
