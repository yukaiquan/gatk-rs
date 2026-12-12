# Asymmetric third-sample reference evidence (diagnostic history)

The SNP-only case is subsequently accepted by the bounded implementation in [DIPLOID-OVERLAP-ASYMMETRIC.md](DIPLOID-OVERLAP-ASYMMETRIC.md). The anchor-only case remains rejected. The following records the original unmodified-runtime differential.

Test-only increment over the accepted fully covered overlap trio. No runtime, admission, numerical formula, default or compression changes. Both new artificial BAM geometries are independently run through pinned Broad GATK4.7.0.0 and Rust; each engine consumes only its own Caller files.

| Third exact-reference BAM | Raw depth at anchor/interior | Exact Caller rows | Broad merge rows per order | Broad final third GT / AN, anchor → interior |
|---|---|---:|---:|---|
| anchor-only, reads end at anchor |16 /0|10|50|`./.` /4 → `./.` /4|
| snp-only, reads start at interior or later |0 /2|9|47|`./.` /4 → `0/0` /6|

Eight staggered starts, two reads per start, BQ40/MAPQ60 and exact-reference single-M reads are used. No gVCF is edited. Both ABC and CBA are actual cold runs. The second geometry supplies genuinely different per-site call status. Broad retains the deletion and SNP/star as two final records. The third sample at the interior has DP2, GQ6, AD2,0,0 and PL0,6,90,6,90,90; at the anchor its merged likelihood vector is flat zero and its final field is `./.`. AN is checked against called genotype cardinality.

The first geometry is a useful control:16 raw reads at the anchor do not imply positive gVCF reference evidence. Both Callers emit a zero-information block starting nine bases before the anchor, through the interval end, with DP/MIN_DP/GQ0 and PL0,0,0. This is observed block behavior, not a claim that the BAM contains no reads there. Raw depth is recorded separately from reference-block confidence.

Broad QUAL is406.58 at the anchor in both geometries; interior QUAL is457.92 for anchor-only and456.92 for snp-only. These are observations, never implementation constants. The old pair QUAL405.88/457.26 differs even from the no-call trio, so excluding a no-call sample from AN does not justify dropping it from joint likelihoods.

## First actual Rust blocker

All Caller data rows and sample headers match. Both new Rust Combine orders reject without output:

```
ERROR: overlap trio requires a reference track covered at both events
```

This is the explicit `merge_access` reference-track contract. Rust Genotype is not invoked without an accepted Rust merge; no Broad intermediate is substituted. `complete=true` means the differential finished, while `full_chain_exact=false` remains explicit.

Removing this guard alone would be incorrect. The independent merged validator also requires a positively covered third track at both sites, and accepted indel-anchor inference requires positive DP. The next bounded change must preserve canonical zero-information evidence separately at each event, verify its participation in the appropriate AF model, and exclude only no-call genotypes from AN and applicable annotations. These are inspected implementation dependencies, not executed inference results or an expanded compatibility claim.

## Reproduce

Use the accepted trio installed binary, Python/pysam and pinned Broad4.7.0.0 jar. Output directories must not exist.

```sh
for shape in anchor-only snp-only; do
 ../tools/oracle/bin/python scripts/high_coordinate_mixed/check_diploid_overlap_trio.py \
  --reference-coverage "$shape" --record-blocker \
  --binary ../install-overlap-trio-joint/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output "../evidence/boundary-$shape-new" || exit
done
```

Omitting the new test option preserves the previous fully covered fixture. Its fresh cold regression still matches56 Combine/2 final rows in both orders and retains10 Combine plus15 Genotype negatives. Every invocation also reruns the old pair from BAM, including36 negatives. Locked Rust tests:460 passed,10 ignored; strict Clippy passes. Each new boundary run took approximately18–20 seconds here, not a performance benchmark.

Reports retain input hashes, stage fields and first rejection. See `diploid-overlap-boundary-results.json`; full local reports retain exact argv. No synthetic raw BAM/FASTA, jar, binary or bulky logs are committed. Only artificial nonpathogen, species-independent data is used; main remains unchanged.
