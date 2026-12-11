# One independently calibrated non-balanced dose chain

This extends the explicit development replay chain, not the default CLI.
The only new admitted Caller dosages are one ALT copy at ploidy four and two
ALT copies at ploidy six. Previously proved balanced calls remain admitted.
Other dosages still reject; no likelihood, GQ, AF or retention threshold changed.
The call is selected from actual Number=G likelihoods, never fixture identities
or a required coordinate.

## Independent input and result

`build_unbalanced_chain.py` checks the original artificial reference/BAM hashes
and the pinned Broad 4.7.0.0 jar, then writes new synthetic BAMs. It preserves the
30-read single-M geometry and qualities, gives each sample an independent RG/SM,
and creates 15, 8 and 10 ALT-supporting reads in D2, T4 and H6 respectively. These
are synthetic non-organism reads; no saved gVCF is edited to create a call.
It runs actual Broad Caller for each ploidy, then Combine and Genotype for DTH
and HTD order. Exact invocations and logs stay beside the external oracle files.

Before the code change T4 and H6 both rejected with `development balanced
heterozygote only`, leaving no target. The existing general numerical kernels
already calculate the new dosages correctly. After bounded admission:

| Sample | GT | AD (REF,ALT,NON_REF) | GQ | SNP PL width |
| --- | --- | --- | --- | --- |
| D2 | 0/1 | 15,15,0 | 99 | 6 |
| T4 | 0/0/0/1 | 22,8,0 | 15 | 15 |
| H6 | 0/0/0/0/1/1 | 20,10,0 | 7 | 28 |

Each Rust Caller independently reads its BAM and emits 22 data rows exactly
matching Broad, including QUAL/INFO and all 21 reference blocks: 66 exact rows.
Both input orders independently produce 22 byte-exact merged rows and one final
record with all INFO and GT/AD/DP/GQ/PL fields matching via HTSlib 1.21. The final
record has QUAL 1191.23, AC=4, AN=12, MLEAC=4, AF=MLEAF=0.333. These values are
observations, not implementation constants. Final text is still not byte-exact
because INFO ordering and some textual number formatting differ.

The first downstream mismatch was real output formatting: the existing example
wrote AF/MLEAF as 0.333333333 instead of Broad's 0.333. It now reuses the existing
VCF numeric formatter. The underlying AF value and diagnostic numeric report
are unchanged, and the checker retained its original 1e-5 tolerance. The failed
pre-fix output/report remains saved; no fixture or threshold was adjusted.

## Reproduce

```sh
# These require the already locked external artificial fixture and local jar.
python3 scripts/high_coordinate_mixed/build_unbalanced_chain.py --fixture "$ORIGINAL_FIXTURE" --jar "$PINNED_GATK_4_7_JAR" --output "$NEW_BASELINE"
cargo build --offline --locked --example check_rust_caller_product_dev --example check_rust_chain_merge_dev --example check_mixed_fields_dev
# For the saved baseline, use the committed manifest. A newly generated Broad
# file can have different metadata timestamps; its output sha256.json belongs
# to that new run and must not silently replace the saved manifest.
python3 scripts/high_coordinate_mixed/check_rust_chain_v1.py --fixture "$ORIGINAL_FIXTURE" --baseline "$SAVED_BASELINE" --baseline-manifest scripts/high_coordinate_mixed/unbalanced-chain-v1-sha256.json --bin-dir "$ABSOLUTE_EXAMPLE_BIN_DIR" --output "$NEW_REPORT"
```

The same checker accepts an explicit baseline manifest so it is reused, not
forked into a second algorithm/oracle. It hashes inputs before running Rust;
Broad outputs are only read afterwards for comparison. Rust uses empty PATH.
See [the v1 contract](RUST-CALLER-REPLAY-CHAIN.md) for individual three-stage
commands, full-reference/BAM binding, replay cost and authentication limitations.
No raw fixture/oracle bytes are in the source patch.

## Protections and remaining scope

The new case and old balanced chain both pass missing/altered contract, source,
version, sample identity, missing product, wrong reference outside the window,
late END/truncation, independent merged late error, and no-clobber tests. Old
Broad-input four-case merge/final-field comparisons pass; original diploid,
four-ploid and six-ploid Caller fixtures remain 22 byte-identical rows each.
Ten focused ploidy/block, AF and annotation tests, formatting and strict
all-target Clippy pass. Public HaplotypeCaller still rejects ploidy 4/6.

This is one low-coordinate, single-SNP, three-sample synthetic geometry with
non-balanced minor ALT doses, not arbitrary doses, high coordinates, indels,
CSI publication or a production GATK replacement. Provenance remains real Rust;
matching producer strings alone are not sufficient. No real data, push or
upload. Previous commits, failed comparison evidence and restore materials are
retained. Next evidence should concern a distinct contributor/reference model,
not a blanket removal of dosage guards.

The subsequent covered diploid reference-contributor case is recorded in
[REFERENCE-CONTRIBUTOR-CHAIN.md](REFERENCE-CONTRIBUTOR-CHAIN.md).
