# Three samples with different contributors at two separated SNPs

Base: `e9bd4a2d15748031c98c9f26d1f1c42fdadac37d`. This is a reproducible admission differential, not new production support. No Rust algorithm, numerical threshold, public guard, compression or performance code changes.

The existing locked artificial reference and separated-read geometry are reused. Three independently named synthetic BAMs are made before calling: A has the left SNP and right covered-reference reads; B has left covered-reference reads and the right SNP; C has left reference reads and no right-cluster reads. Both loci are in one continuous request, with no reads shared between clusters. No gVCF editing or Broad intermediate input is used to generate Rust results.

Broad GATK 4.7.0.0 and installed Rust run independently with the same reference, BAMs, interval 400–1750 and ERC GVCF parameters. Rust alone requires its existing experimental switch and explicit reference-only selection for C. The Broad jar SHA-256 is `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.

## Actual outcome

- Broad Caller emits 31, 31 and 15 rows for A, B and C.
- Broad Combine emits 33 rows for each order A-B-C and C-B-A; independent Genotype emits two identical final data rows in both orders.
- At POS 675: A is 0/1, B and C are 0/0; AC=1, AN=6, AF=0.167, QUAL=456.29.
- At POS 1475: A is 0/0, B is 0/1, C is ./.; AC=1, AN=4, AF=0.250, QUAL=457.63. Called heterozygote PL=465,0,465; covered reference PL=0,72,1074. The complete records, annotations and sample columns are retained in [evidence](multisample-separated-results.json).
- Rust C Caller matches all 15 rows exactly, including the uncovered tail. HTSlib independently reads Broad final sample identities and verifies per-site reference/no-call distinctions.
- Rust A and B both reject before publication with `heterozygous site with all reads selected required`. No native Combine or Genotype input is available; those stages are explicitly blocked, not passed or substituted with Broad products.
- The successful C output survives an attempted overwrite unchanged. Both rejected callers leave no output. The independent second run reproduces the baseline and first rejection.

## First implementation boundary

`isolated_snp_annotations::experimental_call` dispatches from each sample's own discovered event count. A and B each have only one variant, despite two disjoint read clusters. In `variant_rows_profile`, the single-event unpaired contract compares selected likelihood evidence count against **all retained reads**. The distant exact-reference cluster therefore violates its established all-reads-span-the-SNP condition. The existing separated branch validates exactly two variant-bearing active windows; a second reference-only cluster does not satisfy that contract.

Removing the count check would not establish correct reference confidence or event-local evidence membership. The next minimal implementation needs a checked single active SNP window plus a disjoint exact-reference read cluster, retaining full-request reference-block computation and proving the complete 31 rows against these fresh outputs. It must then independently address multi-sample contributors changing between loci; this differential does not imply that downstream support exists.

The old two/three/five single-SNP acceptance and guards remain unchanged: this commit adds only a differential driver, documentation and sanitized evidence. Their results remain in the prior commit; no redundant scientific regression runs are claimed here.

## Reproduce

From the source checkout, with the existing locked synthetic case and local tools present:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_multisample_separated.py \
  --case ../evidence/separated-admission-replay-v2 \
  --binary ../install-five-zero-v2/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/multisample-separated-rerun
```

Use a new directory. Missing or changed fixtures fail the SHA-256 checks. This driver asserts the current first rejection; a future proven fix must update the assertions to full-row comparisons, not silently reinterpret rejection as success. Each run records exact commands, input hashes, return codes and data rows. `$ROOT` in committed evidence denotes the local parent directory. Raw BAMs, reference files and jar are retained locally, not in the patch. No real biological data, remote writes or deployment are involved.
