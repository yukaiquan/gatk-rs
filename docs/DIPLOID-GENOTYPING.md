# Bounded single-sample diploid genotyping foundation (milestone 74)

This stage connects the existing restricted candidate events and haplotype/read likelihood matrices to a single isolated biallelic site. It separates three independently tested operations: max marginalization, diploid genotype likelihood/PL calculation, and explicitly configured genotype assignment. It is not a HaplotypeCaller command or a formal VCF/gVCF calling path.

## Matrix contract

`diploid_genotyping::marginalize_and_genotype(matrix, groups)` accepts candidate-major log10 P(read | haplotype) rows and one exhaustive allele label (0=REF, 1=ALT) per row. Both groups must be present; there are 2..256 rows, 0..128 columns, <=4096 entries. Rows must be rectangular and values nonpositive, either finite in [-1e8,0] or negative infinity. A read with negative infinity for every allele is rejected rather than producing undefined PLs. No read selection, overlap selection, quality preparation, filtering or normalization is implicitly added.

1. Each allele/read entry is the **maximum** over its assigned haplotypes, matching original AlleleLikelihoods.marginalize. It is not a sum over haplotypes, and graph support scores are not priors. Read-column order is retained.
2. Genotypes are ordered 0/0, 0/1, 1/1. Homozygous log10 likelihoods sum the corresponding allele row. Heterozygous likelihood sums original-style approximate log10 sums over each read, then subtracts n*log10(2). The Jacobian correction rounds differences to 0.0001 and omits corrections at differences >=8, matching the Java calculation. Rust/Java transcendental results are compared with a documented numerical tolerance, not claimed universally bit-identical.
3. PL = round(min(-10*(GL-maxGL), Integer.MAX_VALUE)), using positive nearest-integer rounding. The value just below a half integer must not be rounded upward by an intermediate x+0.5 operation. PL is tested exactly, including saturation and near-half boundaries.
4. Assignment matches original `GATKVariantContextUtils.makeGenotypeCall` with `USE_PLS_TO_ASSIGN`, two nonsymbolic alleles, and a fresh original no-call genotype without GQ/DP/other annotations. It selects the first maximum **unrounded GL**. If the selected genotype is 0/0 and best-minus-next-best is less than 0.1 log10 units, it returns `./.`. Other best genotypes follow the original behavior, even when displayed PLs tie. This is an explicit assignment policy, not a claim of complete caller posterior/prior behavior. GQ, site QUAL and annotations are not exposed.

Zero read columns produce GL=[0,0,0], PL=[0,0,0], GT=./., verified against the original methods. Low-confidence alternative assignments are not reinterpreted as a universal callability rule; downstream calling confidence, allele-frequency priors and filters remain missing.

## Candidate-event bridge

`genotype_site(&AssemblyPaths, matrix, contig, reference_start)` requires a reference candidate and exactly one shared isolated candidate event. Every candidate must be reference or carry that same single SNP or anchored pure indel. Multiple sites, multiple alternate alleles, overlapping/complex events, unresolved boundaries, candidate/matrix row mismatch and a reference-only assembly are rejected. The existing <=512-base alignment/event restrictions and graph/candidate budgets apply.

The result retains event coordinates/REF/ALT, each candidate's allele label, max-marginalized allele/read likelihoods, three GLs/PLs and optional diploid GT. Matrices may be the already-verified raw PairHMM output or explicitly selected postprocessed columns. Caller-owned retained-read indices remain the authority for column identities. This layer does not gather nearby events, perform cross-site phasing, remap overlapping alleles, add NON_REF or read-overlap filtering, or combine samples.

## Diagnostic interfaces

```sh
printf '0,1\t-1,-10;-10,-1\n' | ./target/release/examples/diploid_genotype
# Last two columns: 84,0,84 and 0/1
```

The matrix example accepts TSV comma-separated groups/semicolon-separated rows (dot represents an empty row). Output columns are marginalized matrix, GLs, PLs and GT. It buffers output and rejects malformed/resource inputs with exit 2 and no partial stdout; input <=1 MiB and <=10,000 profiles.

`candidate_genotype` accepts a first TSV line of contig/start/k/reference/comma-separated usable assembly segments-or-dot/pruning-threshold. Remaining lines use the existing prepared-read/four-quality-array format from candidate_likelihoods. Optional `--fixed-postprocess CAP INCLUDE_REFERENCE ERROR_RATE` explicitly applies the existing fixed flooring/filtering stage; qualified lengths are the supplied prepared-read lengths. Output lists the site, each candidate/allele/likelihood row and the result. All preparation and scoring bounds are inherited, with <=8 MiB input. These outputs are diagnostics, not VCF records. Reads must already be appropriate for this site; no BAM-to-site evidence qualification is supplied.

## Validation, sources and missing caller steps

Run `python3 scripts/diploid_genotyping_differential.py` with the hash-locked original JAR. The adapter directly invokes original max marginalization, GenotypeLikelihoodCalculator, HTSJDK PL conversion and the configured assignment method. Deterministic synthetic numeric profiles cover max vs sum, group order, no evidence, one-sided zero probability, equal/near-equal likelihoods, quantization boundaries, PL half-integer boundaries and saturation. Independent original graph -> EventMap -> EXACT PairHMM -> genotype compositions cover SNP, insertion and deletion with reference/alternate/balanced evidence; explicit postprocessing includes all evidence being filtered away. Results are in diploid-genotyping-results.json; source/check hashes and targeted regression scope are in diploid-genotyping-verification.json.

No external genomic data or runtime dependency is added. Pinned Apache-2.0 GATK and MIT HTSJDK source hashes are in diploid-genotyping-source.json. The existing 2012 Broad Institute HTSJDK notice is retained at third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt. The new Rust integration, synthetic tests and thin Java adapter are authored for this project; original implementation/JAR remain ignored.

Multiallelic/polyploid/multisample genotyping, full allele marginalization around overlapping events, priors/posteriors, GQ/QUAL, genotype annotations, reference confidence, formal VCF/gVCF output and complete HaplotypeCaller remain absent. This is a bounded genotyping foundation, distinct from the event-only module and from a full caller. The inventory remains 11 partial upstream commands; existing BAI/CSI scope and graph near-tie ordering limitations remain unchanged.


Milestone 75 adds an [experimental one-record VCF export](EXPERIMENTAL-VCF.md) of the verified subset. It does not implement the formal caller/annotation/confidence/VCF-emission semantics listed as missing above.
