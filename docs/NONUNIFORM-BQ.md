# Milestone 114: bounded nonuniform base quality

The developer configuration (QuietInterval, CONSERVATIVE PCR, DisjointIndel) now admits **each base quality in 39..41**, including variation within a read, at the existing **MAPQ 40..60** range. Other shared-API configurations retain BQ 40 and their previous MAPQ limits. The change is admission only: existing activity calculation, clipping, PCR adjustment, MAPQ capping and likelihood code are reused without replacement or hardcoded calls.

The initial isolated candidate compared 81 scan/BAI/CSI checks before changing runtime admission. The final matrix adds descending patterns, uniform endpoints and old BQ40 paths. All fixtures are deterministic abstract synthetic sequences with no real samples or pathogen references.

## Evidence and reproduction

- `python scripts/nonuniform_bq_preprocessing.py`: [24 synthetic quality-array comparisons](nonuniform-bq-preprocessing.json), with ascending, descending and block BQ39/40/41 patterns and MAPQ 39/40/41/42/60/255. All four capped arrays exactly match the pinned GATK 4.7.0.0 private-stage oracle. In particular, BQ41 becomes 40 at MAPQ40 but remains 41 at MAPQ41 or higher. This is component evidence, separate from complete calling.
- `python scripts/nonuniform_bq_audit.py`: [45 complete original GATK commands and 135 Rust checks](nonuniform-bq-results.json). SNP, SNP-plus-short-insertion and reference-only cases run via scan, native BAI and native CSI. There are 99 accepted comparisons and 36 explicit refusals. Accepted CHROM/POS/REF/ALT/GT/PL/GQ/AD agree exactly, without tolerance; reference-only cases yield header-only VCF under the existing full-coverage rule. BQ38/42/255 and MAPQ39 remain refused, even when original GATK can process them. Original records and Rust refusal are recorded separately. Seven additional configuration guards confirm that BQ39 is not admitted in other profiles or the NONE PCR configuration.
- `python scripts/nonuniform_bq_regression.py`: [original path and output regression](nonuniform-bq-regression.json), using the actual changed binary. Twelve previous accepted calls, twenty previous refusals (including uncovered/disconnected/invalid intervals) and thirteen publication scenarios retain their behavior. Regular/example tests, strict Clippy and format checks also run. Historical evidence files are restored byte for byte. This does not claim every historical stage was rerun.

The native candidate pipeline never receives original intermediate data or known variant coordinates as hints. Both access strategies retain the existing index-integrity auditing. Nonuniform patterns differ by read as well as position. The validated quality range remains narrow: lower-quality clipping, missing-quality imputation and arbitrary quality distributions are not newly supported.

All file/record/read/window budgets, one sample, unpaired evidence, quiet contiguous intervals, reference/M5 rules, no-coverage refusal and no-clobber ordinary VCF publication remain unchanged. There is no registered main caller CLI or gVCF support. BQ39/41 rejection recorded in milestone 113 is historical and intentionally superseded only in the defined configuration; reproduce that historical matrix at its pinned commit, not as an assertion about current admission.

## Sources and next boundary

The project reuses its existing independently authored Rust preprocessing and GATK 4.7.0.0 test oracle. [Quality source/license provenance](caller-quality-source.json) remains applicable; no dependency or external Rust-project source was added. The scripts and fixtures added here are original project validation work.

A useful next step is a lower, still explicit BQ tier, starting with position-specific reductions around a variant and at read ends. Activity evidence, trimming/filtering and PairHMM effects must be compared separately before extending admission. Passing the current high-quality tier does not establish low-quality or general caller compatibility.
