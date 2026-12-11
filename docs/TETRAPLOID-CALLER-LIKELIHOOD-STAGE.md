# BAM-driven tetraploid SNP likelihood stage

A new internal calculation uses the existing bounded assembly/PairHMM evidence
from the locked artificial A.bam on artificialHigh:900-1400. The SNP position
is discovered, not an input. It adds the two-real-allele NON_REF likelihood,
enumerates the 15 four-ploid genotypes through the existing Number=G component,
and sums read likelihoods weighted by allele copy count. Diploid GT/PL are not
used to calculate tetraploid GT/PL. No Java or saved VCF is read by Rust.

The same original BAM and interval were independently run through pinned
Broad 4.7.0.0 HaplotypeCaller with `--sample-ploidy 4`. Exact matched fields:
POS/REF/ALT, GT=0/0/1/1, GQ=19, AD=15,15,0, and every one of 15 NON_REF PL values.
The developer executable runs with empty PATH and reports only these fields as
TSV. It intentionally does not emit a VCF or claim full Caller equivalence.

**Not implemented/verified:** four-ploid QUAL/INFO, reference-confidence PL/GQ,
block END aggregation, producer header and complete gVCF publication. The
existing candidate path still includes diploid-specific preliminary processing;
this demonstrates the discovered evidence for this fixture, not general
four-ploid candidate discovery. Tied/no-call or NON_REF-winning assignments are
rejected. Matrix bounds remain two finite concrete alleles and 1–128 reads.
Default CLI still rejects 4/6 ploidy; nothing is routed into production commands.

Reproduce with the saved hash-locked oracle and a new report directory:

```sh
cargo build --offline --locked --example check_tetraploid_caller_dev
python3 scripts/high_coordinate_mixed/check_tetraploid_caller.py --fixture "$FIXTURE" --oracle "$SAVED_FOUR_PLOID_ORACLE" --checker target/debug/examples/check_tetraploid_caller_dev --output "$NEW_REPORT"
cargo test --offline --locked --lib tetraploid_caller_likelihoods
cargo test --offline --locked --lib nonref_likelihoods
cargo clippy --offline --locked --all-targets -- -D warnings
```

The independently executed Broad command:

```sh
java -Xmx512m -jar "$PINNED_GATK_4_7_JAR" HaplotypeCaller -R "$FIXTURE/ref.fa" -I "$FIXTURE/A.bam" -L artificialHigh:900-1400 --sample-ploidy 4 -ERC GVCF -O "$NEW_ORACLE.g.vcf" -OVI false
```

No fixture/oracle bytes are in this source patch. The new verifier locks original
inputs and full oracle hash. Three focused tests cover likelihood direction,
missing/ambiguous input and the existing diploid NON_REF calculations. The
current binary also repeats the prior 22-row diploid Caller exact comparison,
including no-clobber and geometry/unsupported-ploidy failures.

Next minimum implementation: parameterize per-base reference-confidence mixture
weights and reference-block PL width while keeping the same covered-base evidence
and block boundaries; compare each site and every emitted END with this actual
Broad oracle before constructing a four-ploid gVCF. No push/upload.
