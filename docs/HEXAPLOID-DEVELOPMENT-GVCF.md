# Bounded six-ploid development Caller

The original four-ploid wrappers now share bounded 4/6-ploid likelihood,
reference-confidence, AF annotation and gVCF serialization code. Number=G is
computed from ploidy, not duplicated arrays. No default CLI admission changes.

## Actual independent evidence

The same hash-locked artificial A BAM and 2,000-base ACGT reference were run
through pinned Broad GATK 4.7.0.0 HaplotypeCaller with ploidy 6 and interval
artificialHigh:900-1400. Rust independently discovers and scores the SNP from
BAM; no oracle is a Rust argument or runtime dependency. All 22 data rows match
byte-for-byte: one variant (28 PL entries) and 21 reference blocks (7 PL entries,
inclusive END, DP, MIN_DP and GQ). The SNP has GT 0/0/0/1/1/1, GQ 8,
QUAL 560.09, MLEAC 3,0 and MLEAF 0.500,0.00, calculated from read evidence and
Caller AF retaining NON_REF. These are measured results, not runtime constants.
Reference blocks cover low, zero and covered depth. Rust metadata remains honest:
`gatk-rust-hexaploid-snp-development`; headers are not Broad-identical.

HTSlib 1.21 reads and rewrites the file. The verifier runs Rust with empty PATH.
Truncated BAM, unsupported geometry, unsupported ploidy and missing parent fail
without publishing a target; an existing output stays unchanged. Four-ploid and
diploid comparisons still match 22 rows each. Eight focused tests (4 ploidy/block,
3 AF, 1 rank annotation) pass, as do formatting and strict all-target Clippy.
The diploid command still rejects public sample-ploidy 4 and 6.

## Reproduce

External artificial fixture/oracle bytes are not bundled. Existing input hashes
and the newly executed six-ploid oracle hash are locked in
`scripts/high_coordinate_mixed/hexaploid-caller-sha256.json`. A fresh Broad run
has different producer timestamp metadata; compare its data rows independently,
not by silently replacing the frozen whole-file hash.

```sh
java -Xmx512m -jar "$PINNED_GATK_4_7_JAR" HaplotypeCaller -R "$FIXTURE/ref.fa" -I "$FIXTURE/A.bam" -L artificialHigh:900-1400 --sample-ploidy 6 -ERC GVCF -O "$NEW_ORACLE.g.vcf" -OVI false
cargo build --offline --locked --example check_polyploid_gvcf_dev
# CHECKER is the absolute built executable; output must not exist.
env PATH= "$CHECKER" "$FIXTURE/ref.fa" "$FIXTURE/A.bam" artificialHigh:900-1400 "$NEW_OUTPUT.g.vcf" 6
python3 scripts/high_coordinate_mixed/check_hexaploid_gvcf.py --fixture "$FIXTURE" --oracle "$SAVED_SIX_PLOID_ORACLE" --checker "$CHECKER" --output "$NEW_REPORT"
cargo test --offline --locked --lib tetraploid
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib isolated_snp_annotations
cargo clippy --offline --locked --all-targets -- -D warnings
```

## Actual downstream stop

The existing `check_mixed_merge_dev` was invoked with independently produced
Rust 2/4/6 files, the actual reference and interval 900-1400. It rejected
`offline Caller source required`, before any output. No provenance was renamed,
no records cropped and no final Genotype output claimed. These three calibration
files also share the original sample identity A: even after deliberate producer
admission work they must not masquerade as three distinct samples. A proper
next gate requires distinct real artificial input sample identities, independently
verified multi-contributor annotation/coverage semantics, honest Rust-source
validation, and the matching guarded interval in the offline genotyper. Current
merger permits Broad source only; its existing narrow genotyper was audited at
1145-1190. Those are separate contracts, not transport-only differences.

## Remaining limits

One artificial low-coordinate balanced SNP BAM. Other dosages, ambiguous/no-call
or NON_REF-winning genotypes remain rejected. Candidate discovery still uses
existing diploid preliminary machinery: this is not general six-ploid assembly
validation. No indel, long-coordinate, CSI bundle or mixed-ploidy full pipeline
claim. BAM stability is still an assumption; multiple evidence passes remain.
Default CLI and resource guards are unchanged. Local-only, no push/upload.
