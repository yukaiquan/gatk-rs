# High-coordinate mixed-ploidy CLI baseline

This is an acceptance baseline, not a claim of native mixed-ploidy support.
The fixture is entirely artificial: one generated contig, two loci and
generated reads. It contains no organism reference or biological samples.

| Role | Case 1 ploidy | Case 2 ploidy |
| --- | ---: | ---: |
| Three-base deletion | 6 | 4 |
| Interior SNP | 2 | 6 |
| Uncovered / reference-only at both sites | 4 (uncovered) | 2 (reference-only) |

The Broad 4.7.0.0 CLI runs all three stages on both role assignments. The
deletion starts at 536871168 and the SNP at 536871169, above the 2^29 TBI
coordinate range. The final SNP retains the spanning-deletion allele,
and the full merged/final data rows agree under ABC and CBA input orders.
The Rust `IndexFeatureFile` CLI generates CSI for the combined and genotyped
outputs, which are produced by Broad and compressed independently; 48
independent htslib single-position queries check actual record contents
across both orders and neighboring boundaries. This is not a test of CSI
creation by any Rust core caller.

The pinned Rust main used for the baseline is
`b0d2c3639768a6213bed4c45d477d892507a1fa9`. Four core CLI probes expose the
current admission blockers: the default Caller requires a bounded interval,
the explicit six-ploid Caller rejects `-ploidy`, and the tested plain
three-sample Combine and Genotype routes reject the large reference with
the current 1 MiB input limit. They create no output. The next implementation
step is an explicit indexed-reference window that does not read the whole
FASTA, followed by per-sample ploidy handling under the same fixtures.
Do not remove the existing resource guards globally.

Run with a pinned Broad 4.7.0.0 JAR, Rust binary, Java and Python with pysam.
Choose an existing empty scratch directory with at least 600 MiB free.

```sh
python scripts/high_coordinate_mixed/build_inputs.py --workdir /path/to/scratch
python scripts/high_coordinate_mixed/run_audit.py --workdir /path/to/scratch \
  --jar /path/to/gatk-package-4.7.0.0-local.jar --rust /path/to/gatkrs
```

The JSON report records the fixture and binary checksums, variant rows,
query hits and the exact CLI outcomes. No BAM/FASTA or read sequences are
committed. No default command or production path is modified.
