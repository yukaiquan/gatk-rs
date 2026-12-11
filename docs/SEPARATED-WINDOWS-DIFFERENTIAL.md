# Separated-read two-SNP whole/partition differential

This increment adds a runnable differential regression, not broader Caller
support. Runtime Rust code and the previously verified cis/trans/unphased and
low-depth paths are unchanged.

## Artificial input and actual runs

The driver creates a new 2,000-base artificial reference using Python Random
seed 2026121102, with no repeated 15-mer. It preserves the locked ordinary
single-SNP fixture's read lengths, strand flags, qualities and relative start
geometry, while generating bases from the new reference. Thirty reads support
each isolated synthetic SNP cluster, at positions 600 and 1400. The read spans
are 532–650 and 1332–1450; no read covers both SNPs. This is not the previously
validated shared-read assembly shape and does not assert the precise internal
Broad active-region partition from read geometry alone.

The first preflight seed failed the predeclared unique-15-mer check before any
reference/BAM was written or Caller was run. Its empty evidence directory is
retained; the accepted seed and all file hashes are recorded. No original
biological reference, real sample or species-specific input is used.

Broad 4.7.0.0 and the installed Rust binary run the **same BAM and reference**
with matching Caller options, separately for `400-1600`, `400-999`, and
`1000-1600`. Only Rust's required explicit experimental opt-in differs. The
reference/BAM is not cropped, shifted or replaced for local requests. Rust runs
with empty PATH. The oracle is never a Rust calculation input.

## Measured results

| Request | Broad data rows | Installed Rust |
|---|---:|---|
| Whole 400–1600 | 41, including both SNPs | Rejects: one joint assembly window required |
| Left 400–999 | 20, including SNP 600 | Rejects: quiet interval must contain every retained read completely |
| Right 1000–1600 | 22, including SNP 1400 | Same retained-read interval rejection |

The two Broad variant rows are byte-identical between whole and local requests,
including QUAL, INFO and complete FORMAT. The reference blocks are not identical:
the whole call has one zero-coverage block 641–1331; local calls split it into
641–999 and 1000–1331, each with DP/MIN_DP/GQ zero and PL `0,0,0`. Broad reports
GT `0/0` on those blocks in this actual run; the test does not reinterpret it as
covered reference evidence. The new block's REF is the actual base at 1000.

Local outputs total 42 rows, so concatenating them is **not** a 41-row whole-call
match. Expanding block coverage for comparison shows equal per-position
ALT/QUAL/FILTER/INFO excluding END/FORMAT/sample fields over exactly 400–1600.
This comparison omits the representative start-base REF from expanded blocks;
all variant records are separately compared in full. No output stitching or
reference-block coalescing is implemented.

All three Rust requests exit 2 with no output. The first whole-request blocker
is `shared_phase` in `src/isolated_snp_annotations.rs`: the two-event experimental
route invokes the shared-window model, which requires one joint assembly window.
The local blocker is `src/bounded_caller/mod.rs`'s quiet-interval retained-read
check: the ordinary scan retains the other cluster outside the requested domain.
Removing either check would not establish independent assembly, annotation or
reference-confidence correctness. The appropriate next implementation needs
bounded per-region evidence/assembly dispatch and one continuous reference-block
emitter; it cannot simply concatenate two existing CLI calls. No such admission
change is made here.

## Reproduce

`ROOT` is the existing local task directory; `SRC` is this checkout. Use a new
evidence directory. The fixture and pinned jar hashes are checked before use.

```sh
cd "$SRC"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_windows.py \
 --fixture "$ROOT/same-alt-low" \
 --binary "$ROOT/install-unphased-downstream-v1/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/separated-NEW"
```

To test a newly built binary, install this checkout offline with locked Cargo
and pass its absolute path. Each actual command and log is saved in the evidence
folder. The regression currently asserts the measured Rust refusals and absence
of artifacts, as well as the Broad whole/partition scientific comparisons. A
future implementation must deliberately replace these expectations only after
new full-output evidence.

Two independent driver runs recreated identical FASTA/FAI/dictionary/BAM/BAI
hashes and identical Broad data records. Local directories are
`separated-windows-v2` and `separated-windows-replay-v1`; sanitized results are in
`separated-windows-results.json`. The initial successful run took about 6.4 s.
The recovery patch contains scripts/documentation/evidence summaries, not raw
fixtures. There is no new Rust scientific result, downstream Combine/Genotype
claim, production default change, push or upload.

Subsequent internal-kernel verification found an existing continuous emitter;
see [SEPARATED-KERNEL-EVIDENCE.md](SEPARATED-KERNEL-EVIDENCE.md). The public
whole/local request refusals above remain unchanged.
