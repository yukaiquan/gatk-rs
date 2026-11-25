# Region Combine reference access without sequence reconstruction

`CombineGVCFs --rust-region-input true` now passes the audited reference name,
length and absolute-coordinate accessor directly to the existing merge engine.
It no longer loops across the full contig to reconstruct a FASTA string. Input
REF checks, block length bounds, header/region length checks and newly emitted
reference-block bases use the same reference contract. The ordinary text-reference
modes retain their existing parsing and limits and adapt their byte array to the
same merge engine; there is no duplicated merge algorithm or fallback.

The callback is invoked only for input REF bases and generated reference-block
starts. Its errors propagate before publication. A private staged output is not
published on an incomplete merge. `Reference::open` still scans the full file,
checks layout and FAI/dictionary agreement, and verifies M5 when provided. During
that scan it now records whether all bases are ACGT, so the region profile retains
its former rejection of ambiguous bases even outside the queried interval.
This flag is not a partial-query identity substitute.

## Frozen evidence

[Results](region-reference-access-results.json) use only the approved saved
single-window files and pinned GATK 4.7.0.0 frozen outputs. The accessor unit test
checks both input orders against all five merged records. Only positions 301,
381, 500, 501 and 621 may be accessed; eight callback calls occur per merge.
Position 621 is a generated block start beyond the requested 450–550 window,
so looking up only the requested window would give an incomplete result. Each of
the eight callback calls is independently made to fail in both orders: all 16
I/O failures propagate unchanged. The test reads expected rows only for assertions,
never for generating output or reference bases.

The actual CLI regression checks both full merged files and the final Genotype
rows, plus 19 refusal/publication checks. Direct Genotype region regression has
two full-row comparisons and 17 guards; existing four/five-sample modes have
16 merge and 32 final comparisons with 88 guards. Three previous indexed Genotype
rows and nine guards remain unchanged. Full Rust regression: 635 pass, six ignored;
fmt and all-target Clippy pass. The separate accessor harness runs four tests
(one new contract test and three reused module tests). An additional CLI test
places N outside all accessed positions, updates the artificial reference M5,
and confirms ACGT rejection with no output. There is no new BAM, caller run,
coordinate translation, source spoofing or actual user data.

```sh
./scripts/cargo-local build --locked --bin gatkrs
python3 scripts/region_reference_access_audit.py --out tests/work/NEW-region-access
python3 scripts/combine_region_audit.py --out tests/work/NEW-region-combine
python3 scripts/genotype_region_audit.py --out tests/work/NEW-region-genotype
python3 scripts/core_cohort_cli_audit.py --out tests/work/NEW-region-cohort
python3 scripts/core_reference_component_audit.py --out tests/work/NEW-region-reference
```

The accessor harness builds an offline scratch Cargo test crate and needs the
repository toolchain/cache and approved frozen fixtures. Generated artifacts are
not source files. Original baseline rows are reused, not freshly generated Java
results. Existing Apache-2.0 and upstream attribution remain unchanged.

## Limits still in force

Region Combine remains two samples, one isolated SNP, one verified window,
original plain gVCF producers and <=4096 reference bases. General indexed-reference
infrastructure still has its 1 MiB file and 16384-base bounds. Genotype, ordinary
Combine, M5 and dictionary checks, site/sample counts, output sidecar rules and
all previously refused operations are unchanged. The new callback uses absolute
coordinates but does not establish long-chromosome acceptance. Complete reference
validation still incurs a full scan; this change removes the second full sequence
construction/read, not the identity-validation cost.
