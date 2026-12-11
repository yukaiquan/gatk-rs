# Formal paired-end SNP boundary (Broad 4.7.0.0)

This is a new entirely artificial low-coordinate diploid differential, not a
paired Caller support claim. Runtime Rust code and all admission guards are
unchanged from `9acaef3d`. Both installed commands consume the same paired BAM,
reference and interval with ERC GVCF and output indexing disabled. Rust also
requires its existing explicit experimental switch.

## Fixture and actual outcome

The generator verifies the existing artificial reference/input hashes. It makes
30 proper FR pairs (60 records), 110 bases per end, left positions 1101–1110,
right positions 1271–1280, template length 280 and a 60-base unsequenced gap
within each fragment. First ends retain the original synthetic SNP sequence;
second ends are exact artificial reference. Both mate identities, reciprocal
coordinates, signed TLEN, RG, flags 99/147 and coordinate ordering are checked
after reopening BAM. Reverse-end sequence uses SAM aligned orientation.
No gVCF is edited, no pairing flags are stripped, and no Broad output is an
input to Rust. The request is `artificialHigh:900-1400` on a 2000-base reference.

Fresh Broad 4.7.0.0 processed 60 reads and reported zero reads removed by its
listed read filters. It emitted 40 data rows. The one SNP at 1169 is T→A:

| Field | Broad actual result | Rust formal result |
|---|---|---|
| GT | 0/1 | not computed |
| AD | 15,15,0 | not computed |
| DP / GQ | 30 / 99 | not computed |
| PL | 566,0,566,611,611,1223 | not computed |
| QUAL | 558.64 | not computed |
| SB | 15,0,15,0 | not computed |

All 40 Broad rows, INFO, FORMAT and exact commands are retained in the
[results](public-paired-boundary-results.json), along with input hashes and
geometry. HTSlib reopened all 40 rows. The Broad zero-depth block between
clusters is 1210–1270; record END is an actual reference-confidence result,
not a direct copy of the raw alignment-end geometry.

Rust exits 2, leaves no gVCF, and reports:
`unsupported primary evidence: require unpaired high-quality declared single-M or one internal short-gap reads`.
The earliest rejection is in `bounded_caller/mod.rs`: ordinary filtered flags
are skipped first, then `paired.is_none() && r.flags & !16 != 0` rejects these
otherwise proper paired records. `isolated_snp_annotations::experimental_call`
selects the non-paired profile. This occurs before paired fragment correction,
site likelihoods and gVCF emission. There is no numerical Rust-vs-Broad DP/PL
mismatch to report yet; the difference is unsupported input admission.

## Scope and next implementation boundary

The two mates do not overlap, so this experiment cannot establish overlapping
fragment quality adjustment, duplicate evidence treatment or conflicting mates.
The existing independent `PairedEvidence` development component retains complete
pairs and checks mate reciprocity/orientation/TLEN; it explicitly rejects mate
overlap and is not proof of formal Caller equivalence. It was not substituted
for the requested installed command or used to bypass its rejection here.

A future integration must preserve fragment identities through preparation,
assembly, likelihoods, annotations and reference-confidence emission, and compare
all 40 rows before admitting this geometry. Simply deleting the flag guard or
turning mates into two unrelated unpaired reads is not an acceptable fix.
Overlapping mates, partial/orphan pairs and other paired geometries remain
unverified. No Combine/Genotype paired-derived chain is claimed.

The existing separated native three-stage regression was rerun unchanged,
including both input orders, plain whole-file equality, fresh Broad data rows,
54 Rust CSI queries, negative/no-clobber and concurrent publication checks.
[Regression evidence](paired-boundary-native-regression-results.json).
Strict all-target Clippy passes. No scientific implementation was modified.

## Reproduce

`ROOT` is the existing local recovery workspace; `same-alt-low` must match the
committed `caller-cold-sha256.json`. The code patch contains no BAM/reference.
Missing or changed fixtures stop before generation. Output must be a new path.

```sh
cd "$ROOT/source"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_public_paired_boundary.py \
  --fixture "$ROOT/same-alt-low" \
  --binary "$ROOT/install-caller-bundle-v1/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/public-paired-boundary-replay"
```

The script expects the precise formal rejection and writes `complete=true`
only after Broad emits its real SNP and Rust refuses without output. That flag
means boundary reproduction succeeded, not paired calling succeeded. Runtime
logs and the generated synthetic BAM/index remain local. No push or upload.
