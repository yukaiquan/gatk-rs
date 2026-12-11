# Joint haplotype projection and bounded phase diagnostic

This increment builds on 61ee99e7 and does not repeat reference-block validation
or change the formal Caller. `shared_snp_likelihood_probe` calls the existing
`bounded_caller::call_with_allele_evidence` exactly once per BAM. That path
assembles candidate haplotypes jointly, scores reads with PairHMM, applies the
existing postprocessing and max-marginalizes into each site's allele matrix.
`nonref_likelihoods::from_biallelic` supplies NON_REF, six PL, AD and genotype.
No independent single-SNP run or Broad record supplies those matrices.

The diagnostic additionally reads that same run's WINDOW/HAP trace. It requires
one equal-length SNP window and rejects unrepresented candidate events. ALT
membership sets over candidate haplotypes determine equal-set cis or disjoint-set
trans; partial overlap stays unphased. Proper subset cases are explicitly rejected
as not yet verified. Both calls must independently be diploid heterozygotes.
Candidate IDs are local indices, not read names, sample names or fixed positions.
PID and PS derive from the first observed event. This is not a general phase
implementation or a stable production trace API.

Pinned source references for the previously reviewed rules:
[genotyping engine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine.java),
[phase mapping](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java).
In this restricted two-heterozygote setting every scored candidate carries a
called REF or ALT at the sites; extending to allele pruning, other genotypes,
indels or several windows requires tracking actual called-haplotype membership
through a typed internal interface rather than generalizing this diagnostic.

## Actual comparisons

All cases share one artificial raw-reference/BAM geometry, one requested interval,
and positions 1169/1179. The old cis and trans independent Broad outputs are
reused as frozen oracles; the third oracle was newly run using Broad 4.7.0.0.
Each Rust computation starts with its raw BAM and FASTA. The checker opens the
Broad output only after the Rust process finishes.

| Control | Joint windows / haplotypes | Per-site PL | GT orientation |
|---|---|---|---|
| cis (15 RR, 15 AA) | 1 / 2 | both 585,0,585,630,630,1260 | 0\|1, 0\|1 |
| trans (15 AR, 15 RA) | 1 / 3 | both 566,0,585,611,630,1241 | 0\|1, 1\|0 |
| unresolved (7 RR, 8 AA, 7 AR, 8 RA) | 1 / 4 | 566,0,566,611,611,1223; 610,0,522,652,571,1223 | 0/1, 0/1 |

All six sites match REF/ALT, unordered genotype dosage, AD, GQ and every integer
PL exactly. Phase-oriented GT plus PGT/PID/PS separately match, including absent
fields for the unresolved control. AD in its second site is 14,16,0 (not assumed
balanced). GQ is 99. Full details and first-difference checks are in the JSON.
No QUAL/remaining INFO/full-gVCF equivalence is claimed by this increment.
Formal Rust still refuses all three with `one isolated SNP required`, no output;
the new control's Broad has 24 rows. The public guard remains unchanged.

## Reproduction

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --example shared_snp_likelihood_probe
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_shared_snps.py \
 --fixture ../same-alt-low --binary ../install-low-depth-merge-v1/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --unlinked-control \
 --output ../evidence/unlinked-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_shared_likelihoods.py \
 --fixture ../same-alt-low --case ../evidence/unlinked-NEW \
 --probe target/debug/examples/shared_snp_likelihood_probe \
 --output ../evidence/projection-NEW
```

For cis/trans, use the prior locked case directories `public-shared-snps-v1` and
`public-trans-control-v1` with fresh output directories. The Broad generator
supports cis (no option), `--trans-control` and `--unlinked-control`, each with a
frozen full-row oracle hash. Test options are not product CLI flags. Probe runs
with empty PATH; strict all-target Clippy passes. Prior scientific code and
regressions are unchanged. Evidence is local in `joint-projection-*-v1` and
`public-unlinked-control-v1`. No raw fixtures or absolute machine paths are
packaged, no real data or remote writes. Next gate is integrating typed phase
provenance and complete annotation/emission under the same bounded evidence;
this result alone does not authorize opening the formal two-site entry point.
