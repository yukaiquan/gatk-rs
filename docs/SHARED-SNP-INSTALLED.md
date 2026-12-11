# Installed experimental shared-SNP Caller

This increment follows 2926bfd6. `HaplotypeCaller --rust-experimental true` now
selects either its previous isolated-SNP model or the restricted joint two-SNP
model from discovered events. It does not catch a failed isolated call and retry.
One assembly supplies the per-event likelihood matrices and candidate haplotype
sets; all annotation and reference-block calculations remain the previous code.
The default without explicit opt-in still exits with CLI error 1 and no output.

The new route requires exactly two diploid heterozygous biallelic substitutions,
one equal-length joint assembly window, only represented candidate events, and
every retained unpaired single-M read spanning both sites. Existing bounds on
input, reference, explicit interval (END <= 2000), read count/quality and new
plain output remain. Proper-subset candidate phase sets, mixed events, extra
sites and unsupported input shapes are rejected. Equal ALT candidate sets give
cis; disjoint sets give trans; the tested four-combination ambiguity remains
unphased. Candidate membership comes from actual jointly scored haplotypes, not
read identifiers, fixed distance, sample names or expected output fields.

Only plain gVCF is exposed here; no new parameter, index format, default behavior
or downstream source contract was added. Two-site output retains truthful Rust
`gatk-rust-joint-snps-diagnostic-v1` provenance. This is a tested experimental
subset, not arbitrary two-SNP support, general phasing or full GATK compatibility.
Its internal candidate extraction still uses the bounded caller's trace schema;
no user-supplied trace is accepted. A future typed representation would reduce
that internal coupling.

## Actual rerun

Broad 4.7.0.0 was executed again from each original locked artificial BAM and
reference, before admission and again against the installed release binary.
Rust never consumes Broad gVCF as input. The three cases (cis, trans, unresolved)
produce 24 rows each, all byte-identical to this run's Broad rows, and also to
previous frozen rows. This includes QUAL, INFO order, all FORMAT values, phase
field absence, reference blocks and record order. Header metadata/provenance
is deliberately different and not claimed byte-identical. HTSlib reads all
outputs. Installed Rust runs with empty PATH; Java runs only the oracle.

Six raw-input negatives reject without publication: third SNP, proper-subset
candidate membership, mixed CIGAR, partial site coverage, low-quality evidence
and corrupt BAM. Existing target bytes remain untouched. The partial-coverage
control first hits the existing assembly coverage guard; the new annotation
check additionally enforces the same all-reads-span rule. These are not claims
that every possible invalid input has been exhaustively tested.

The installed positive/negative suite took 6.55 seconds. The old isolated SNP
matches the previous installed binary's whole file; the 2 REF + 2 ALT low-depth
Caller matches freshly run Broad in all 7 rows. Four annotation/phase tests and
strict all-target Clippy pass. No Combine/Genotype run or admission changed.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-shared-cli-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_installed.py \
  --fixture ../same-alt-low --evidence ../evidence \
  --binary ../install-shared-cli-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/shared-installed-NEW
../install-shared-cli-NEW/bin/gatkrs HaplotypeCaller \
  --rust-experimental true -R ../same-alt-low/ref.fa \
  -I ../evidence/public-shared-snps-v1/shared.bam \
  -L artificialHigh:900-1400 -ERC GVCF \
  --create-output-variant-index false -O NEW.g.vcf
../tools/cargo/bin/cargo test --offline --locked --lib isolated_snp_annotations::
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
```

The driver verifies fixture/BAM hashes and the fixed Java jar, records actual
commands and logs, and errors for absent inputs or existing evidence directory.
Local evidence: `shared-installed-preflight-v1`, `shared-admission-dev-v1`,
`shared-admission-installed-v2`, `shared-admission-low-v1`, and
`shared-installed-single-v1` under `../evidence`. The first installed driver
mistakenly expected data-error code 2 for absent opt-in; actual CLI code 1 was
retained and only that test assertion was corrected. Its intermediate report
is preserved in `shared-admission-installed-v1`.

Recovery is local under `../recovery/shared-snp-installed`. To undo this increment,
use its reviewed reverse patch on a clean descendant or rebuild parent 2926bfd6
in an isolated checkout; do not reset unrelated work. Prior binaries and all
recovery patches remain. No raw fixtures are packaged, no remote writes occur.
See `shared-snp-installed-results.json` for the measured scope. Historical
`check_public_shared_snps.py` remains a rejection test for the older binary;
use the new driver for the new installed admission.
