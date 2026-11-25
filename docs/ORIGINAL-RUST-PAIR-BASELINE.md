# Independent original baseline for three saved natural pairs

This evidence-only milestone fills part of the missing pair-level oracle noted
in [the natural-pair audit](RUST-PAIR-CONTRACT.md). It does **not** implement a
Rust merge, alter producer identity, change sample admission or open an entry.

Only pinned GATK4.7.0.0 **CombineGVCFs and GenotypeGVCFs** were executed. The SNP
input is the untouched saved original `balanced24` single-sample gVCF; reference
inputs are the untouched `depth1q20`, `depth3q30` and `tail8` original block files.
All use the same hashed reference and chr1:301–750. No HaplotypeCaller was run;
no BAM or original/Rust gVCF input was created or modified. The normal tool review
allowed these original-only calls; no rejection was retried.

## Preconditions and scope

Before invoking either tool, the script checks the pinned JAR hash, original
single-sample rows against earlier manifests, reference hash equality, distinct
sample names, and the reference record covering SNP position500. In every case
that record spans301–740 with positive GQ, positive MIN_DP and non-flat PL. The
SNP is strictly inside that ordinary record, **not** in the later flat terminal
block. The previously denied overlap test is not run.

Each pair is merged in both input orders and independently genotyped. All six
runs complete; each produces eight merged rows and one final SNP row. Complete
intermediate and final data rows are identical across the two orders, with
sorted sample columns `REF`, `sample`. The report retains every data row, both
commands/exit statuses, log hashes, full output-file hashes, and parsed genotype
and INFO fields. Inputs and reference/JAR hashes are unchanged after execution.

| Reference case | Final reference GT:AD:DP:GQ:PL | Final QUAL |
|---|---|---|
| depth1q20 | `0/0:1,0:1:3:0,3,25` |457.62|
| depth3q30 | `0/0:3,0:3:9:0,9,104` |457.09|
| tail8 | `0/0:8,0:8:24:0,24,358` |456.92|

The SNP sample remains `0/1`, AD12,12, DP24, GQ99, PL465,0,465. AC1, AN4 and
AF0.250 are independently asserted. The different QUAL values are observed
results, not constants to encode in a Rust algorithm. Full INFO/FORMAT values
remain available in [the baseline](original-rust-pair-baseline.json).

## Reproduction and limits

```sh
python3 scripts/original_rust_pair_baseline.py \
  --out tests/work/NEW-original-pair-baseline
```

The script needs the approved saved synthetic files and pinned JAR. It fails if
missing or if preconditions fail, never regenerates inputs, only allows the two
named original tools, and writes into a newly created directory. Intermediate
indexes are ordinary original-tool outputs in that directory. Existing inputs
are not copied, rewritten or renamed. The default original confidence settings
are retained. This milestone compares order invariance and explicit genotype
fields, **not Rust-versus-original merged output**.

The earlier Rust producer equality evidence establishes candidate inputs for a
future separately reviewed comparison; it does not automatically certify their
combined likelihoods, annotations or merged schema. Faithful Rust provenance
and current Genotype reader schema remain separate unresolved integration work.
No new flat-block-overlap, paired, multi-site, zero-depth or missing-field branch
is claimed. Original source attribution and project-generated synthetic-data
provenance are unchanged. No dependency or Rust source changed, so Rust algorithm
regression was not rerun; result-file/hash verification and diff checks pass.
