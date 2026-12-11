# Clean overlapping paired SNP three-stage regression

Starting code: c674b98a4264ca0aaa05c1def9f506024b88ca3b. This stage changes only the existing regression scripts and documentation, not Rust runtime code, scientific calculations, admission or defaults.

The two existing artificial non-pathogen BAM inputs are sparse agreeing overlap and conflict-quality overlap, each paired with the existing covered reference BAM. The same FASTA, BAM and pinned Broad 4.7.0.0 jar hashes are checked before execution. The installed Rust binary is the c674b98a-stage build. All output is plain text, two diploid samples and one SNP. No real samples or species-specific settings are used.

The fresh directory contains separate `P.Broad.g.vcf`, `R.Broad.g.vcf`, `P.Rust.g.vcf` and `R.Rust.g.vcf`. Each implementation's Combine reads only its own new Caller files, and each Genotype reads only its own newly merged file. No historical VCF or other implementation's output is used as an inference input. Old results only lock the original input identities. Every Rust CLI runs with empty PATH. Broad executes independently with the same reference, input, interval and scientific parameters; Rust additionally uses its explicit experimental/profile switches.

| Case | SNP Caller rows | Reference Caller rows | Combine rows, each order | Genotype rows, each order |
| --- | --- | --- | --- | --- |
| Sparse agreeing | 10 | 20 | 25 | 1 |
| Conflict-quality | 20 | 20 | 28 | 1 |

Both `P-R` and `R-P` are run. All stages match complete data lines byte-for-byte, including ordering, REF/ALT, QUAL, INFO, FORMAT/sample fields and reference-block END. No INFO reordering or numerical tolerance was needed. Runtime metadata and implementation-specific source headers are deliberately outside data-line equality; final sample identities are independently checked through HTSlib.

Final sparse case: QUAL=103.91, AC=1, AN=4, AF=0.250, INFO DP=42; variant GT=0/1, AD=6,6, DP=12, GQ=99, PL=112,0,112. Conflict case: QUAL=467.91, AC=1, AN=4, AF=0.250, INFO DP=90; variant GT=0/1, AD=30,30, DP=60, GQ=99, PL=476,0,476. Both reference samples have GT=0/0, AD=30,0, DP=30, GQ=90, PL=0,90,1343. These are observations only, never constants used by the computation or assertion against Rust alone.

The [full results](overlap-cold-chain-results.json) record every actual command, input/binary hashes, complete rows from both implementations and exit statuses. A comparison failure stores actual/expected lines before stopping. The top-level `complete` and per-case `chain_complete` must both be true; Combine completion alone is not a three-stage pass. Missing fixtures fail rather than skip.

Final script replay took 23.01 seconds. Python syntax and `git diff --check` pass. Rust runtime code is unchanged; the prior 419 passing tests and strict Clippy are recorded in the preceding stage, not claimed as rerun here.

42 negative checks pass (21 per case): bad/missing/duplicate sources or declarations, invalid PL, wrong REF/reference/sample, late END/truncation, missing experimental opt-in, rejected bundle output, and existing-output preservation. New results remain absent on rejection. HTSlib reads the merged and final plain VCFs. No CSI or compressed-output acceptance is implied.

## Reproduce

Use a new output directory and the existing locked synthetic BAM/FASTA fixtures:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_genotype.py \
 --cold-run --reference-case ../evidence/public-forward-reference-v1 \
 --fixture ../same-alt-low --case ../evidence/overlap-combine-v3 \
 --binary ../install-overlap-genotype-v1/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/overlap-cold-chain-new
```

`check_overlap_genotype.py --cold-run` calls the existing `check_paired_combine.py --with-genotype`, which runs fresh Caller/Combine followed by the existing independent Genotype runner. The historical Combine-only mode keeps its earlier closed-Genotype assertion, so its old evidence can still be replayed with the matching historical binary. No new algorithm/test module is introduced.

Only this bounded shape is verified; arbitrary paired input, additional events, compressed paired products, other ploidies and general GATK equivalence remain outside scope. Existing artifacts are retained. Local patch only; no push, upload or deployment.
