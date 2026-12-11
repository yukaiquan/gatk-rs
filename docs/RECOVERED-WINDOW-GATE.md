# Recovered baseline and bounded record-window gate

This is internal metadata validation, not restored mixed-ploidy variant calling.
The starting commit is `bb284067685867b865fc16eef1422aa8931f6840`.
Its installed HaplotypeCaller rejects high-coordinate windows and non-diploid
parameters; three-sample Combine/Genotype reject the large reference under the
unchanged 1 MiB budget. No default or experimental CLI admission is widened.

## Actual new oracle run

The existing `scripts/high_coordinate_mixed/build_inputs.py` and `run_audit.py`
were run, without substituting historical outputs. Broad GATK 4.7.0.0 local JAR
SHA-256: `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.
The artificial reference SHA-256 is
`230423c0648df493df09d7eba47682f3233a517e893cf4018166f218051792a6`.

Two newly generated artificial cohorts rotate deletion/SNP/reference-or-uncovered
roles across ploidies 2/4/6. Broad ran six Caller commands and four each of
Combine and Genotype. For each cohort, ABC/CBA yielded identical complete data
rows: six merged rows and two final rows. Rust IndexFeatureFile generated CSI;
48 explicit HTSlib 1.21 queries matched REF-span/END overlap predictions.
These are Broad variant outputs plus Rust indexing evidence, NOT a passing
Rust three-command calling chain. New files are not the lost historical fixture.

## Code and reproducible gate

`View::record_window` fetches at most 4096 ACGT bases from the fully audited open
reference. `RecordWindow::validate` checks absolute contig/POS, the complete REF,
and optional inclusive END without clipping or coordinate translation. It rejects
REF mismatch, window crossing, END preceding REF span, and integer overflow.
Consume the window inside `Session::request`; its final identity check still runs.
A copied window is not a persistent file-identity certificate. ALT, FORMAT,
provenance, coverage, sorting and biological correctness remain unvalidated here.
The artificial dictionary lacks M5: layout/FAI/dictionary checks ran, while M5
failure protection was verified by the existing independent session unit test.

From the repository, using the existing generated fixture directory `$WORK`:

```sh
cargo test --offline --locked --lib reference::session
cargo clippy --offline --locked --lib --example check_record_window_dev -- -D warnings
cargo run --offline --locked --example check_record_window_dev -- \
  "$WORK/fixture/ref.fa" artificialHigh 536871145 536871190 \
  "$WORK/audit/first-ABC.g.vcf" "$WORK/audit/first-CBA.g.vcf" \
  "$WORK/audit/second-ABC.g.vcf" "$WORK/audit/second-CBA.g.vcf"
```

Actual gate result: four files, 24 REF/END checks, 24 deliberately crossing-END
rejections, one full reference audit of 543582916 bytes. Six session unit tests
passed, including changed/replaced files, missing sidecars and bad M5. The example
is a development checker for these small plain files; it produces no VCF and is
not a production bounded streaming parser or a CSI/content identity validator.

Next integration requires a parser and model that validate each sample's actual
ploidy, Number=G, deletion/star relationships and complete coverage. The recovered
CLI does not contain the lost mixed-ploidy calling implementation. This gate alone
is insufficient justification to remove its reference or biological restrictions.
