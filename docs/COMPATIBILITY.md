# Compatibility contract — verified partial commands and components

Baseline: GATK 4.7.0.0, commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`.
Current command inventory: **312** visible commands from the pinned JAR, including Picard; **12 partial same-name Rust entries plus one Rust-only workflow**, zero fully implemented commands. The former 308-entry list missed four long names. See [current full matrix, limitations and regeneration](TOOL-INVENTORY.md) and [machine-readable coverage](command-coverage.json). HaplotypeCaller / CombineGVCFs / GenotypeGVCFs have bounded experimental components/examples but no public same-name CLI.

The table and milestone sections below preserve historical contracts and later superseding evidence; they are not a single up-to-date option list. In particular, native CSI generation and explicit streamed CSI VCF scans now exist, and numerical caller components exist experimentally. Use the current matrix and its linked per-feature contracts for the present scope.

| Surface | Implemented | Remaining |
|---|---|---|
| IndexFeatureFile | Local sorted standard-BGZF VCF/gVCF to native TBI; default adjacent index or explicit .tbi output; atomic index replacement | CSI, plain VCF Tribble indexes, BCF, remote paths, automatic paired data/index publication; bounded resources described below |
| CountVariants | Local plain/indexed-BGZF VCF 4.0–4.2 sequential reading; gzip via explicit counting extension; -V/--variant; -O/--output; streaming row count; structural TBI check; closed interval union/restricted-intersection/exclusion on BGZF or plain VCF/linear or interval-tree IDX | BGZF metadata validation, BCF, remote URIs, stdin, other interval-file formats and unrestricted intersection groups, indexed seeking/consistency, reference dictionaries, generic engine options |
| Record semantics | Filtered, multi-allelic, indel, symbolic, gVCF blocks count once each | Full HTSJDK parser/validation parity; unusual/malformed records |
| Output | Official `Tool returned:\nN\n` stdout; optional numeric output without newline | GATK logs, timing, diagnostics, help formatting |
| Errors | Basic invalid input/CLI exits tested against official binary | Full exception taxonomy and exact message parity |
| VariantsToTable | Seven standard fields including QUAL plus SAMPLE_NAME, TYPE/EVENTLENGTH/TRANSITION/MULTI-ALLELIC and genotype summary counts, exact INFO names and multi-sample special getters and exact textual FORMAT names on plain or indexed-BGZF VCF; missing-data policy; ordered/repeated fields; filtered-record switch; split-multi-allelic and moltenize; bounded -ASGF AD with -SMA (without moltenize); -L literals/BED/interval_list unions/restricted intersections and -ip padding on plain/linear-or-tree-IDX or BGZF/TBI | Embedded/GF wildcards, -ASF and non-AD -ASGF, breakends, ordinary gzip, unrestricted intersection groups and other engine options |
| MakeVcfSampleNameMap | Local VCF 4.0–4.2 single-distinct-sample headers; unindexed gzip/BGZF; duplicate paths/samples; path-first TSV | Exact HashMap row order, URI/BCF, full header grammar, generic Picard options |
| GetSampleName | Single local SAM or standard-BGZF BAM header; ordered distinct RG/SM sample names; optional URL encoding | CRAM, gzip-SAM, merging, full HTSJDK header grammar and generic engine options |
| CountReads | One local standard-BGZF BAM, sequential or BAI/CSI-indexed interval-union traversal, default WellformedReadFilter subset plus explicit additive quality/length filters, optional count output | SAM/CRAM, unmapped interval selector, reference input, arbitrary filters, long-CIGAR CG, full malformed-record semantics |
| FastaReferenceMaker | Validated plain FASTA/FAI/dictionary access; interval-union extraction; normalization/wrapping; matching FASTA/FAI/M5 dictionary outputs | Compressed references, reference creation/index building, exclusion/intersection/padding options, >64 MiB selected bases, overwrite support, external/remote references |
| Pileup | Single-sample BAM, optional verified reference, sequential or native BAI/CSI interval-union traversal, CIGAR projection, default plus explicit quality/length filters and adapter masking, per-position base/quality output | Multiple samples, interval exclusion/padding/intersection, metadata/verbose/insert columns, arbitrary filters/downsampling, unbounded traversal |
| VariantFiltration | Scalar hard-filter predicates on eight named numeric fields; repeated paired expressions/names; existing FILTER union or explicit clearing, missing-value and inversion policies; plain/indexed BGZF input; atomic plain/BGZF VCF output | Full JEXL, unrestricted genotype expressions/FORMAT, mask/clustering, output indexing, general field/schema coercion and canonical VCF rewriting |
| GatherVcfs | Ordered same-sample plain/BGZF VCF/gVCF shard concatenation, optional validated TBI, matching dictionaries/headers, atomic plain/BGZF output | Reordering, list files, block-copy mode, index generation, general header reconciliation, joint genotyping |
| ValidateVariants | Local plain FASTA/FAI/dictionary REF, bounded indexed sites-only known-VCF IDS, plus ALLELES/CHR_COUNTS on plain or TBI-indexed BGZF, optional filtered-site skip; explicit exclusions without reference/resources | unrestricted dbSNP schemas/scale, gVCF, intervals, warn mode, full schema/numeric validation; see VALIDATE-VARIANTS.md |
| Other tools | Explicit unsupported error | All other public commands, Picard, Spark, CNV, variant calling |

No complete public variant caller is implemented; bounded numerical components and developer examples exist. This is not a drop-in GATK replacement. Syntactic acceptance is deliberately narrower; ALT/INFO/genotype fields are not fully semantically validated. Do not treat CountVariants as ValidateVariants.

## Test evidence and boundaries

Run `python scripts/differential.py` from the project. It verifies the reference JAR SHA-256 before testing. It compares exit codes, exact success stdout and output-file bytes; it saves stderr but does not assert log parity. Malformed-input tests compare failure status/stdout and output-file presence/bytes for fresh output paths. Existing-file side effects and exact diagnostics are not asserted. Generated inputs contain no human genomic data and have no downloaded dataset licensing dependency.

Test matrix: empty VCF, SNP, filter/multiallelic, indel, symbolic deletion, gVCF block, no ALT, duplicate records, CRLF, missing trailing newline, sample genotype, 10,000 rows, invalid position, missing header, missing argument, unknown option, missing input file. These cases are finite evidence only. VCF 4.0/4.1 now have explicit official differential cases in tests/boundary-cases.json.

Upstream original CountVariantsIntegrationTest also exercises compressed input, indexed intervals and a 1,375,319-record dbSNP fixture. The five small upstream-derived cases are now exercised by scripts/upstream_countvariants.py; their hashes and provenance are recorded separately and input data remains ignored. The 1,375,319-record dbSNP case has NOT been run; large data still requires separate resource and rights review.

## Ordered next milestones

1. Expand malformed-record matrix, test VCF 4.0/4.1 and output I/O failures; resolve differences explicitly.
2. Select/audit a Rust VCF/BGZF/index library; implement compression and indexed interval traversal with overlapping-record semantics.
3. Shared command argument/IO/sequence dictionary infrastructure; then SelectVariants and VariantsToTable subsets, independently tested.
4. SAM/BAM/CRAM infrastructure and read filtering; CountReads/CountBases, then applicable Picard tools.
5. Numerical primitives (PairHMM, Smith-Waterman, likelihoods), BQSR, HaplotypeCaller, Mutect2. Set reproducibility/tolerance policies per artifact before claiming compatibility.
6. GenomicsDB, joint calling, CNV/Python models, Spark/distributed and cloud execution. Full performance, reproducibility and regression suite.

Every inventory row starts not_implemented; promote only with named tests and observed reference results. Never infer whole-tool compatibility from a passing subset.

## Parser boundary milestone

The additional 32 synthetic cases in `tests/boundary-cases.json` freeze observed official exit codes, in addition to rerunning the pinned oracle. They exercise VCF 4.0/4.1, invalid/nonpositive/overflow positions, invalid/missing/lowercase REF, invalid/duplicate/case-equivalent/reference-equal ALT, spanning deletions, symbolic ALT and a breakend, numeric/special QUAL, END below POS/invalid/overflow, truncated records and duplicate sample names.

Record-level REF/ALT/QUAL/END errors now exit 3 in these tested cases. Negative QUAL values other than the upstream missing-value sentinel -1 are rejected; NaN and positive infinity are accepted to match the reference. The count remains record-based, irrespective of filters or allele count. Output-file equality is now checked on all VCF cases, including failures.

Limits remain: the parser is not a complete HTSJDK replacement. Breakend/symbolic syntax validation is partial; INFO definitions, duplicate INFO keys, FORMAT/genotype semantics, lexical numeric differences between Java and Rust, and multi-error precedence are not fully modeled. Malformed headers and sample cardinality need broader oracle tests. Output permission/existing-file/error-side-effect parity is still pending. No new dependency or license scope was introduced.

## Compression and index milestone (current behavior)

Default: gzip/BGZF input requires an adjacent `.tbi`. The first gzip member is preflighted up to 64 KiB of decompressed data before index checking, matching the observed small-file CRC/truncation precedence. Missing/unreadable index returns 2; tested malformed TBI structure returns 3. After initialization, all gzip members are streamed and checked before output. The original 12 compressed cases now require exact default-mode parity; extension results are checked separately.

`--rust-allow-unindexed-compressed` is an explicit Rust-only boolean flag. It bypasses index requirements AND index validation, enables sequential gzip/BGZF counting, and retains strict gzip integrity checks. It cannot be combined with interval filtering. The default is never silently changed by a missing/bad index.

Structural TBI support: gzip integrity, magic, standard VCF settings, nonnegative counts, reference-name terminator count, bin/chunk/linear-table byte bounds and optional trailing unmapped-count field. Decompressed indices are capped at 64 MiB. Counts do not drive allocations and negative/oversized counts are rejected. This is structural validation only: bin correctness, chunk ordering, virtual offsets, index/data association/freshness and sequence dictionary consistency are NOT verified. CSI for VCF/BCF and Tribble types other than v3 linear/interval-tree, index creation and indexed interval traversal remain unsupported. Interval union filtering by a full scan is described below. The counter still scans the VCF sequentially.

Known deliberate stricter behavior: empty index and bad index CRC return 3 in Rust while the tested GATK 4.7.0.0 returns success. These are recorded as `stricter_index_validation`, never exact matches. The remaining five index cases are compared exactly. This is not complete upstream index-error parity. Error precedence for larger compressed files, missing indexes combined with malformed VCF headers, unusual suffixes and nonstandard gzip headers needs further work; the bounded preflight is not a reimplementation of all HTSJDK initialization buffering.

Test commands: `python scripts/compressed_differential.py`, then `python scripts/index_differential.py`. Each verifies the fixed JAR hash. Indexed BGZF fixtures receive real indices from official IndexFeatureFile; malformed copies are generated deterministically. Existing-output protection is checked for Rust errors; no partial count is emitted. `python scripts/compressed_output_safety.py` checks four corrupt compressed inputs in both default and extension modes.

Format source for original TBI parser implementation: https://samtools.github.io/hts-specs/tabix.pdf . No third-party parser code was copied and no dependency was added in this milestone.

## Interval scan behavior (updated)

`-L contig` or `-L contig:start-end` (also `--intervals`) accepts repeated 1-based inclusive intervals, with positive decimal coordinates fitting signed 32-bit integers. A record overlaps when its start is <= interval end and its end is >= interval start. Record end is POS + REF length - 1, overridden by a single INFO/END when present. Each VCF record is counted once; alleles do not multiply counts. Unknown contigs, reversed/zero/oversized coordinates and intervals beyond dictionary length fail before writing output.

Supported interval inputs are standard BGZF with a readable structurally valid `.tbi` or plain VCF with a supported linear `.idx`, plus simple `##contig=<ID=...,length=...>` dictionary entries. Extra unquoted attributes are tolerated; quoted contig metadata, missing/duplicate dictionary definitions, missing/nonpositive lengths and duplicate END are explicitly rejected. Every record must belong to a dictionary contig and end within its length. Ordinary gzip, unsupported Tribble index variants, interval files other than supported BED/interval_list, single-position shorthand, comma-separated coordinates, unrestricted intersection groups, nondefault interval-merging options, and combining the Rust unindexed extension with `-L` are unsupported and fail explicitly.

Implementation scans the entire file; it does not use TBI virtual offsets. Thus stale/cross-file chunk offsets cannot silently change the computed scan count, but index/data consistency is still NOT verified and the result need not match an upstream query using an incorrect index. No indexed performance claim is made. The full scan validates records and compression outside the requested interval; it may fail on corruption that upstream seeking would never visit. Full FORMAT/genotype and symbolic allele validation remains incomplete as described above. This is not a general guarantee of correctness for malformed VCF.

Evidence: `interval-differential-results.json` contains 12 exact comparisons against the pinned official JAR with an index generated by official IndexFeatureFile: single-position interval, empty gaps, deletion tail overlap/beyond, END tail overlap/beyond, full-contig numeric range, second contig, unknown contig, reversed interval, out-of-bounds and zero start. `interval-safety-results.json` records 12 Rust-specific rejection/preservation tests; those are not labeled upstream parity. Tests include missing/corrupt index, truncated data, duplicate END, invalid record outside interval, missing dictionary and unsupported mode combinations. No dependency or third-party implementation code was added.

## Multi-interval union milestone

Repeated `-L` and `--intervals` now select their union. Intervals are grouped by contig, sorted and merged when overlapping or adjacent. Each VCF record is tested once against the union and counted at most once, even when its deletion/END span intersects disjoint intervals. Distinct duplicate VCF records still count individually. Record lookup uses binary search in the normalized per-contig intervals. Invalid members fail the entire command; there is no partial interval selection or output.

The new 15-case official differential matrix covers disjoint ranges intersecting one deletion/END block, overlapping/repeated/adjacent/nested/unsorted intervals, different contigs, empty union results, invalid/unknown members and actual duplicate records. Short and long interval argument aliases are mixed. Non-union interval rules remain explicitly unsupported, rather than being silently treated as union.

Every interval invocation emits an INFO message to stderr explaining that the scan does not use or validate index offsets against the data. A dedicated test supplies the old index alongside changed data and requires the correct full-scan count plus this disclosure. It does NOT claim to detect index staleness: structural validity and data association are separate. Indexed random access, complete index/data consistency and full HTSJDK damaged-input behavior remain unimplemented. Plain linear indices now receive the partial checks described below. Full scanning still rejects corruption outside the requested union and protects existing output.

Whole-contig shorthand is now supported for the BGZF/TBI scan mode. Every original interval is validated before its normalized union is used, so `-L 1 -L 1:90-101` still rejects the invalid explicit member when contig 1 has length 100. Whole-contig shorthand also works for supported plain-VCF/linear-Tribble intervals.

## Original upstream small-fixture coverage

`CountVariantsIntegrationTest` at the pinned commit expects 26 for plain VCF, BGZF and dictionary VCF, 14 for dictionary VCF with `-L 1`, and digit-only output-file bytes. `scripts/upstream_countvariants.py` verifies fixture hashes and records all four original cases. All four original small cases now match exactly, including plain-VCF `-L 1` = 14. A fifth case converts the same dictionary data into BGZF and generates a new official TBI: both engines return 14 with exact stdout/output bytes. The 1,375,319-record dbSNP fixture remains unexecuted. The large dbSNP case remains an unvalidated coverage gap.

## Plain VCF / linear Tribble milestone

Plain interval scans now require adjacent uncompressed TIDX type 1, version 3 indices. Supported headers have zero flags, empty MD5, and current (non-legacy) linear blocks. Other types (including interval-tree indices that IndexFeatureFile may choose automatically), versions, nonempty MD5, or legacy blocks are explicitly rejected. The 64 MiB reader bounds table/string reads and rejects negative counts, descending/out-of-file offsets, duplicate contigs and trailing bytes.

Before scanning, stored file size must equal the opened VCF size. During scanning, every record contributes to per-contig totals, regardless of the selected union; totals must match the index before output. Stored paths/timestamps are not enforced, to permit moved/downloaded fixtures. These checks detect some mismatches, not cryptographic identity: equal-size, equal-count changes and wrong-but-in-bounds offsets can still pass. Results come from actual data scanned, never index offsets. BGZF/TBI still has only the previously documented structural checks.

The original dictionary VCF/linear IDX returns 14 with `-L 1`, now exactly matching GATK. Synthetic tests use a minimal explicitly encoded linear index independently accepted by the official reader; the automatic official generator's actual non-linear index is kept as an unsupported-type test. Missing/junk/truncated indices are compared against GATK. Size/count mismatch cases are stricter rejections in Rust even when GATK succeeds; reports do not count those as exact matches. All Rust failures preserve preexisting output and emit no count.

## Local BED subset

`-L path.bed` and `--intervals path.bed` read local uncompressed UTF-8 BED3–BED6 files. Whitespace-separated columns, blank lines, # comments, `track ` and `browser ` headers are accepted. The first three fields determine the interval; optional name/score/strand metadata is ignored, not a general BED validation service. BED start/end represent zero-based half-open coordinates and become [start+1,end] for the existing inclusive overlap logic. Multiple files and literals select a union, without duplicating records.

Coordinate parsing errors observed in the fixed oracle use exit 3; negative/empty/reversed/unsupported-range coordinates and unknown/out-of-bounds contigs use exit 2 in tested cases. Unsupported column counts, compressed BED, other existing interval-file types and unreadable/non-UTF8 files fail explicitly. Uppercase/non-.bed suffix conventions, BED7–12 blocks, remote files and other GATK interval file formats are not implemented. Ambiguous contig names ending in .bed are treated as file arguments. Each file is limited to 8 MiB and 100,000 intervals; there is no global multi-file resource budget.

An empty BED contributes no selections; if every supplied BED is empty and there are no literal selections, GATK counts all records. Rust matches that behavior and emits a warning-like INFO explanation on stderr. Empty BED combined with a literal selection leaves that selection intact. This case is explicitly tested to avoid silently interpreting empty input as zero records.

The BED reader changes only interval loading. All prior index restrictions and partial consistency limits remain; full scanning still checks data outside the selected union. No new dependency or external implementation code was added.

## Interval padding and BED metadata boundaries

`-ip N` / `--interval-padding N` accepts one signed 32-bit integer. Positive padding extends both ends of each selected interval; records remain bounded by their validated contig dictionary. Negative values are treated as zero to match the tested upstream behavior. With no interval selection, padding alone leaves the whole-data count unchanged. Original intervals are validated before expansion, so padding does not rescue out-of-bounds input. Padding applies equally to BED and literal unions; records are still counted once when padded intervals overlap.

Known deliberate safety difference: when positive padding plus a selected contig length exceeds the signed 32-bit range, Rust exits 2 before publishing a count. In the captured GATK 4.7.0.0 test, padding 2147483647 around contig-1 position 10 returned all five records including contig 2; Rust refuses to emulate that surprising broadening. This case is explicitly labeled overflow rejection, not exact parity. Values outside the argument's i32 range and invalid/missing/duplicate padding arguments are rejected. Exclusion padding remains unsupported.

The 18-case padding matrix has 17 exact matches and this one explicit difference; it covers ordinary VCF/linear IDX as well as BGZF/TBI, BED files, empty BED, whole-contig shorthand and malformed arguments. Additional argument-protection checks preserve existing output. Padding uses constant-space coordinate arithmetic on existing interval lists and adds no dependencies; existing per-file limits and lack of an aggregate multi-file budget remain unchanged.

Ten additional BED metadata probes confirm that the tested upstream accepts nonnumeric/missing/negative/large/NaN/decimal scores and noncanonical strand strings when loading intervals. Rust continues to ignore these metadata columns rather than introducing an incompatible validity rule. A missing coordinate field is rejected. This does not imply general BED validation or support for BED7–12 blocks.

## VariantsToTable standard fields and INFO subset

Reuses the validated streaming record visitor extracted from CountVariants; index and interval layers remain specific to counting. Accepts required -V/--variant and -O/--output, repeated -F/--fields (CHROM, POS, ID, REF, ALT, FILTER or exact INFO names), and --show-filtered/-raw with optional true/false. Default skips FILTER other than PASS or dot. Output normalizes nucleotide alleles to uppercase, retains symbolic allele spelling, renders missing ALT as dot and unfiltered FILTER as PASS, sorts/deduplicates filter names, and writes TSV header/rows with final newlines and no stdout. Sample columns are evaluated when genotype fields are requested; see the genotype subset below.

16 synthetic official comparisons cover data, ordering/duplicates, filter modes, symbolic alleles, samples, CRLF, malformed rows and missing arguments/files. 13 match complete outputs/status; three malformed rows match exit 3 but deliberately preserve the destination rather than leaving the official partial table. Diagnostic text is recorded but not reproduced. Eight separate explicit-rejection tests preserve existing output; these are not upstream parity claims.

Output is buffered with a 64 MiB limit before opening the destination. Input is streamed, but individual VCF lines/fields are not bounded; this is not a global memory budget. Output creation/write errors can still leave a partial destination. Breakends are rejected even on filtered records. Existing shared-parser limitations (incomplete header/INFO/genotype and malformed-record parity) apply. No embedded/GF wildcard selection, allele-specific arguments, indexed seeking, ordinary gzip, remote input or general engine options. This implementation explicitly rejects those requests. The CountVariants differences and remaining index work above are unchanged.

INFO extension: `--error-if-missing-data` / `-EMD` accepts optional true/false. Absent attributes produce NA by default, or exit 2 when this option is enabled. Explicit dot, empty assignments and bare declared non-flags are present with value dot, so do not trigger the missing-data error. Missing-data checks apply only to emitted records; INFO whitespace validation applies before filtering. Unknown (undeclared) requested names are allowed and yield NA if absent. Implemented standard/derived getters take precedence over same-named INFO attributes; unsupported selector syntax is rejected.

Values remain textual like the observed lazy upstream decoder: integer/float spelling, invalid numeric strings, comma-list empty elements, extra equals signs and percent escapes are retained. This is extraction, not type/cardinality validation. Bare flags/undeclared bare keys yield true. A declared Flag with value exactly 0 is skipped (it does not remove an earlier occurrence); other Flag assignments retain their text. Duplicate attributes otherwise take the final value. Empty semicolon entries are ignored. Tests freeze these observed behaviors instead of inferring VCF-spec normalization.

INFO header processing supports standard unquoted ID/Number/Type and quoted descriptions (including commas/escaped quotes). Requires ID, Number, Type and Description; rejects duplicate INFO definitions, unsupported key syntax (only ASCII letters/digits/underscore/dot/hyphen), unsupported types/numbers, Flag Number other than 0, malformed quoting and over 4096 definitions. These restrictions deliberately fall short of general HTSJDK header compatibility and also apply when exporting standard fields only. Non-INFO header schemas are not fully validated. Individual header/record line size remains unbounded. No new dependencies, numerical coercion or global memory-budget guarantee.

27 INFO differential cases: 23 exact table/stdout/status comparisons and four matching errors with deliberate output-preservation differences. Error diagnostics are captured but not byte-identical; official partial table output is recorded. Eight additional unsupported-header/key/resource checks assert Rust rejection and output protection only. See info-differential-results.json, info-safety-results.json and tests/info-cases.json. All existing CountVariants compatibility restrictions remain unchanged.

## Multi-sample GT/DP/GQ/AD/PL subset

Repeated -GF/--genotype-fields accepts GT, DP, GQ, AD and PL. Either site or genotype fields must be explicit. Site columns precede genotype columns; samples sort by name and each sample retains requested field order/duplicates. ASCII sample names, including spaces, are supported; spaces become underscores in output column names. Duplicate sample names and non-ASCII names are explicitly rejected when genotype export is requested. No samples with site fields ignores genotype requests; no samples with genotype-only selection exits 2 (official creates an empty file, Rust preserves the destination).

GT maps allele indices to display strings, retains allele order and ploidy, represents missing alleles with dot, and uses a pipe throughout if any separator is phased, matching the mixed-separator oracle case. Missing GT in FORMAT produces NA; explicit no-call GT is a present value. Short sample fields leave trailing attributes missing; too many fields and out-of-range allele indices fail with exit 3. GT must be first if present. DP parses signed i32; GQ now follows the Java rounding/long-to-int conversion described in milestone 29, including nonfinite and out-of-i32 decimal values; -1 is missing for either field. Hexadecimal GQ remains explicitly unsupported. Duplicate DP entries retain the tested last non-missing value.

GT/DP/GQ/AD/PL and FT/PS/PID/PGT are decoded within the scopes documented below. Other exact FORMAT names can be exported as text; full header/type semantics are not validated; full FORMAT header/schema and malformed-genotype parity remain open. Genotype decoding occurs for emitted records only; filtered records can therefore bypass genotype validation. This matches lazy traversal in the tested supported scope, not a whole-file validator guarantee. Missing-data errors use the same output staging as INFO.

Evidence: genotype-differential-results.json and tests/genotype-cases.json compare actual tables, stdout and error codes including late corruption, haploid/polyploid, absent/no-call and multi-sample order. genotype-safety-results.json tracks explicit unsupported limits separately. Existing 64 MiB output buffering and unbounded individual-line limitations remain.

## AD/PL array extension

AD and PL are exported as comma-joined signed i32 values with normalized integer spelling, preserving element order. No likelihood reordering, normalization relative to the minimum, array-cardinality or allele/ploidy consistency check is performed: the fixed GATK accepts the tested wrong-length arrays and negative values. Genotype fields remain grouped by sorted sample and requested field order, including repeated array columns.

Oracle behavior is intentionally preserved for malformed values: any noninteger, empty element, whitespace-containing element, partial dot or i32 overflow makes the entire array absent rather than returning a parse error. Default output is NA; -EMD then reports missing data with exit 2 and Rust preserves the prior destination. A whole dot skips the occurrence; a later invalid/empty duplicate clears an earlier valid array. Valid arrays remain available on no-call genotypes. Filtered-out records do not trigger -EMD. These semantics are not an assurance that malformed arrays were valid data.

23 array comparisons cover these boundaries, multiple samples, signed/zero-padded numbers, repeats/order and filtered records (21 exact success cases, two expected missing-data errors with deliberate destination-protection differences). A separate oversized-array-column test verifies the 64 MiB output limit and preservation. Individual arrays/lines still have no input-memory cap, and other FORMAT fields remain unvalidated. No new dependencies or change to CountVariants behavior.

## Multi-allelic table splitting

`--split-multi-allelic` / `-SMA` accepts an optional true/false value. Enabled output emits one row per ALT in original order; ALT columns receive individual display alleles. Other standard fields and GT strings repeat. INFO lists and decoded AD/PL lists are split if their actual length equals the ALT count; otherwise their full value repeats. This matches the fixed command's runtime list-length behavior and does not use Number=A/R/G to determine correspondence. Even a Number=R attribute with matching actual length splits, and an AD array of length three splits when there are three ALT alleles. No genotype allele-index remapping or allele-specific reference-depth combination is performed. -ASF/-ASGF remain unsupported.

ALT dot alone yields no output rows, but requested field/genotype validation still occurs; -EMD can fail on an otherwise non-emitted reference-only record. Mixed missing ALT tokens (e.g. C,.) are explicitly unsupported. Empty input still writes the requested header. Filtered records retain the existing show-filtered policy. Record duplication is bounded by the existing 64 MiB output limit; input row memory remains unbounded. Lists are split once per cell, avoiding repeated linear scans for each expanded allele.

This stage also corrects a discovered default-mode GT difference: symbolic <...> alleles contribute an empty base string in GATK genotype rendering (e.g. A/), while ALT uses the symbolic display string; the spanning-deletion allele * remains *. The original GATK behavior is preserved even when the GT text looks unusual. Breakend genotypes remain unsupported.

Evidence: 18 new official comparisons (15 exact successes, three expected errors with preserved destination rather than official partial output) cover list cardinality, empty list elements, AD/PL splitting, symbolic/default GT, no-ALT valid/invalid records, boolean aliases, late missing data and empty input. Three additional explicit rejection/expansion-limit tests preserve existing outputs. Reports: split-differential-results.json and split-safety-results.json; fixtures: tests/split-cases.json. Existing unsupported formats and CountVariants differences are unchanged.

## Four-column molten output

--moltenize/-moltenize accepts optional true/false and writes `RecordID\tSample\tVariable\tValue`. Header-only inputs retain that fixed header. Each rendered record emits site fields first (Sample=site), then genotype fields by sorted sample and requested field order; duplicate requested fields remain duplicate rows. Spaces in sample labels become underscores. Missing values remain NA; empty symbolic genotype values remain empty final cells, including their trailing tab. Explicit false restores wide output byte-for-byte.

RecordID counts input records passing the show-filtered predicate, starting at 1; filtered-out records do not create gaps. With -SMA, every row expanded from one record shares its ID. A reference-only record that yields no split rows still increments the ID, so subsequent visible IDs can have gaps. This is an input-record identifier, not an expanded-row number or a genomic position. Missing/error handling and validation order remain shared with existing table modes.

The same 64 MiB staged-output limit covers repeated long-format labels and combinations with multi-allelic expansion; existing destinations survive failures. Temporary wide/split rows are also subject to that limit and contribute to peak memory; no global memory cap or streaming file commit is promised. Checked signed-64 record IDs reject overflow rather than wrap. Other table format, field and parser restrictions remain unchanged.

Evidence: 15 official molten comparisons (13 exact successful outputs, two matching missing-data errors with deliberate destination preservation), including alias/false, empty input/value, sample/field ordering, filtered IDs, split sharing/gaps and late error. Three resource checks compare a successful wide baseline to molten and combined expansion-limit failures on the same fixture. See molten-differential-results.json, molten-output-safety-results.json and tests/molten-cases.json.

## Shared sequential compressed input

CountVariants and VariantsToTable use src/vcf_input.rs for file opening/magic detection, bounded first-member preflight, structural TBI validation and full multi-member decoding. Plain VCF needs no index unless CountVariants interval selection requests one. Compressed input defaults to an adjacent .tbi and standard BGZF framing (BC subfield first, as supported by the existing interval path). Missing index yields exit 2. Ordinary gzip with a readable index now yields exit 3, matching the newly tested upstream behavior and closing an acceptance gap in CountVariants. Optional BGZF header layouts beyond the supported standard prefix are not implemented.

The CountVariants explicit unindexed extension remains unchanged and can scan ordinary gzip or BGZF without index validation; it is not available in VariantsToTable. Table compression supports the existing field, genotype, split and molten modes, but not intervals, BCF, remote paths or indexed seeking. Plain CountVariants interval metadata checks remain before shared decoding.

Intentional stricter errors remain: both Rust commands reject data-member CRC and TBI CRC damage with exit 3, whereas the fixed GATK accepted the tested first/later BGZF CRC and index-CRC mutations. A compressed-empty index and malformed index were rejected by both in this matrix; this does not remove the earlier separately documented zero-byte-index differences. A 64 KiB first-member preflight preserves the tested error precedence, but does not promise identical precedence for all large/multiply-invalid files. Full consumption checks later members before output publication.

TBI validation is structural only: offsets are neither queried nor associated with data contents. No proof of index identity or sorted/index-query parity is added. Existing per-line, decompression-resource and table-output limits apply. Table outputs and numeric count files remain untouched on tested failure paths.

Evidence: shared-input-differential-results.json contains 26 command/case comparisons (13 fixtures across both commands), including actual rich genotype/INFO split+molten output over BGZF, ordinary indexed gzip rejection, missing index, truncation, malformed index and CRC deviations. Fixtures and expectations are reconstructed by scripts/shared_input_differential.py and tests/shared-input-cases.json. No new dependency or redistributed source/data; flate2 and retained license notices are unchanged.

## MakeVcfSampleNameMap header-only slice

This third command targets the Picard 3.5.0 implementation bundled in the SHA-pinned GATK 4.7.0.0 JAR. It accepts repeated -I/--INPUT and required -O/--OUTPUT, plus INPUT=/I= and OUTPUT=/O= forms. Only local plain/gzip/BGZF UTF-8 VCF 4.0–4.2 headers are supported; no index is required. It reuses file opening/decoding without requiring an index and stops at the column header. An existing compressed .tbi is nevertheless validated; plain .idx sidecars are ignored, matching the tested upstream distinction. Present compressed indices use the shared standard-BGZF/structural-TBI checks and stricter CRC policy, so ordinary gzip is supported in the no-index mode. Invalid variant body text may therefore be accepted, like the tested upstream. Decompression may read ahead; unread body/trailer integrity is not guaranteed.

The fixed implementation actually writes path, tab, sample name, newline (no output header), despite wording that may suggest the opposite column order. Original input path spelling is preserved. Duplicate identical input strings collapse to one row. Distinct paths with the same sample remain, with a duplicate-sample warning; repeating a path also warns. Duplicate identical names in one VCF header are treated as one distinct sample. Zero, multiple distinct or empty sample names fail. Sample spaces are retained.

Explicit order difference: Rust sorts paths lexically while upstream uses unspecified Java HashMap iteration. The multi-file test records both actual outputs and compares line multisets; it is marked order-only, not byte-exact. Single-file and the other observed cases compare exact output/stdout/status. Success prints Tool returned: then 0. Picard-bridge argument failures use exit 4 and Tool returned: then 1; input/header failures use exit 3 without stdout. Diagnostic wording is not replicated.

Headers are limited to 8 MiB per file; output to 64 MiB, staged before opening the destination. These are subset-specific resource limits, not a global memory budget. The parser checks supported version and required column layout but not full structured metadata grammar. URI paths, TSV control characters in input paths and non-UTF8 headers are rejected explicitly. Body validation, generic Picard options, file-list expansion, BCF and full malformed-input/error-precedence parity remain open. Output-write failures can leave a partial destination.

Evidence: 25 official comparisons (24 exact, one path-order-only difference) cover compression without indexes, header/sample errors, duplicate samples/paths, invalid body text, old/new CLI syntax, argument errors, late-invalid input, valid compressed TBI and corrupt optional sidecars. Five separate subset/protection checks cover oversized headers, unsupported versions/URIs/control paths and invalid UTF-8. Reports: sample-map-differential-results.json and sample-map-safety-results.json. Source and MIT license provenance are pinned separately in sample-map-source.json.

## GetSampleName: local SAM header slice (milestone 18)

`gatk-rust GetSampleName -I input.sam -O sample.txt [-encode]`

Supports one local uncompressed UTF-8 SAM header, `--input`/`--output`, and `--use-url-encoding`/`-encode` with optional boolean. Distinct RG/SM names preserve first occurrence order, including multiple samples; output joins them with newlines without a trailing newline. This reproduces fixed GATK's actual behavior despite its description claiming multiple samples are an error. Duplicate RG IDs do not collapse samples; duplicate tags retain their first value. Missing/empty SM becomes the literal `null`; a missing SM and literal `null` are distinct before rendering. URL encoding matches Java form encoding (space to `+`, UTF-8 percent escapes, `*` unchanged, `~` escaped). Success has empty stdout. No read traversal or alignment validation is performed.

Milestone 38 adds the BAM header slice documented below; CRAM and gzip-SAM remain unsupported. Remote URIs, multiple inputs/header merging, generic engine options and full HTSJDK SAM grammar/validation behavior are unsupported. Header parsing accepts HD/SQ/RG/PG/CO, requires RG ID and positive i32 SQ length, and rejects malformed tags or unknown records. These are stricter than HTSJDK's default lenient recovery and are not full format equivalence. Header input is capped at 8 MiB; this is not a global memory cap. Text before any header is rejected. Body bytes after the header are ignored, matching this command's no-traversal scope. Missing SM with URL encoding exits 3; Rust preserves any existing output instead of creating/truncating it as GATK does. All input/argument failures defer file writes; filesystem write failures can still leave partial output. Error messages/logs are not byte-compatible.

Evidence: 22 frozen original-executable comparisons in `scripts/sam_sample_differential.py` (19 exact exit/stdout/output matches, one deliberate error-output preservation difference and two explicit stricter malformed-header rejections), eight Rust-only format/resource/output protection cases in `scripts/sam_sample_safety.py`. Source and Apache-2.0 licence hashes: `docs/sam-sample-source.json`. Independent implementation, no new dependencies or imported genomic data.

## Derived variant properties (milestone 19)

VariantsToTable now accepts TYPE, EVENTLENGTH, TRANSITION and MULTI-ALLELIC as built-in fields, overriding same-named INFO values. TYPE yields NO_VARIATION, SNP, MNP, INDEL, SYMBOLIC or MIXED from the original allele set. EVENTLENGTH is the signed ALT-minus-REF length with greatest absolute magnitude; ties keep the first ALT. Symbolic ALT has effective length zero, so this value is not a biological SV length and does not use END/SVLEN. `*` has length one and is classified accordingly (SNP against one-base REF). TRANSITION is 1 for biallelic A/G or C/T SNPs, 0 for other biallelic SNPs (including N or *), and -1 otherwise. MULTI-ALLELIC reflects more than one ALT.

With --split-multi-allelic these properties still describe the original site and repeat on each ALT row; they are not recalculated per split allele. This behavior also holds for molten output. No ALT gives NO_VARIATION/0/-1/false and, when splitting, no output rows. Existing breakend rejection remains; mixed missing ALT lists are explicitly rejected when these fields are requested. Full unusual-allele/HTSJDK grammar parity is not claimed. Later milestones add SAMPLE_NAME and QUAL; other limits remain documented in their respective sections.

Evidence: scripts/variant_properties_differential.py (29 frozen synthetic comparisons including a late-failure output-preservation difference), scripts/variant_properties_safety.py (five explicit rejection/protection cases), and scripts/variant_properties_upstream.py (plain and original indexed BGZF fixtures in wide and split/molten modes). Fixed source/licence provenance is recorded in docs/variant-properties-source.json; no new dependencies or imported implementation.

## Genotype summary counts (milestone 20)

VariantsToTable now supports HET, HOM-REF, HOM-VAR, NO-CALL, VAR, NSAMPLES and NCALLED as built-in site fields, overriding same-named INFO values. Classification uses allele indices, preserving distinct symbolic ALT identities. Haploid and polyploid calls are supported: fully called identical reference alleles are HOM-REF, identical nonreference alleles HOM-VAR, differing called alleles HET. All-missing calls are NO-CALL. Partially missing calls and unavailable GT contribute to none of those four categories. VAR is HET + HOM-VAR; NCALLED is NSAMPLES minus NO-CALL, so partial calls and unavailable GT count toward NCALLED. This is the measured GATK getter behavior, not a stricter call-rate metric.

No samples yields zeros. Site counts repeat unchanged on split rows and are available in molten output alongside genotype export. NSAMPLES alone uses sample-column count without decoding GT, matching upstream lazy decoding (even a malformed GT index can remain uninspected). Other summaries use the existing genotype decoder, including its documented DP/GQ and array handling limits; generic FORMAT semantics are not newly implemented. Duplicate sample names and duplicate GT keys in decoded summaries are explicitly rejected; these are narrower support rules, not complete HTSJDK equivalence. Full malformed-header/genotype grammar and error-message parity remain unimplemented. Input failures preserve pre-existing output, unlike upstream partial output on some failures.

Evidence: 27 frozen synthetic comparisons (24 exact, three same-status failures with deliberate output preservation); three explicit rejection/protection checks; six hash-verified original VCF/indexed-BGZF comparisons in wide and split/molten forms. Reproduction scripts: genotype_summary_differential.py, genotype_summary_safety.py and genotype_summary_upstream.py. Source/licence provenance: genotype-summary-source.json. No new dependencies, implementation imports or tracked genomic input data.

## Interval-selected table export (milestone 21)

VariantsToTable now accepts repeated -L/--intervals (contig, contig:start-end, local BED3–6) and -ip/--interval-padding, sharing the same IntervalSet and input preflight as CountVariants. Plain VCF interval mode requires supported TIDX v3 linear or interval-tree .idx; standard BGZF requires .tbi. Selection uses overlap with REF length or INFO END, union/deduplication, existing dictionary checks, padding/clipping and existing BED resource limits. Negative padding retains the existing zero-padding behavior. Empty BED adds no intervals (alone it means unbounded traversal with a warning). Padding without intervals has no selection effect. Filter and split/molten rendering run on selected records; molten IDs begin at one for selected filter-passing records.

This remains a full-file scan. Index offsets are not used for seeking or proven associated with content. Plain index size/count metadata checks cannot detect all stale changes; TBI checks are structural only. Interval-tree indices produced by GATK IndexFeatureFile are supported from milestone 22; the successful synthetic plain-index matrix uses a minimal linear fixture independently read by the original executable, and an original upstream linear index is tested separately. Outside-region record corruption can make Rust fail even when GATK's indexed query succeeds; explicit differential evidence demonstrates this on an unselected contig. Input failures preserve prior output, including late whole-file checks. These are compatibility limits, not guarantees of index identity or full GATK traversal equivalence.

Intersections, other interval-file formats, nonstandard compressed framing and the CountVariants unindexed extension remain unsupported by table export. Existing output-size bounds and full parser limitations remain. Test runners: table_interval_differential.py, table_interval_safety.py, table_interval_upstream.py. No new dependencies or imported implementation; existing Apache-2.0 project and third-party notices are unchanged.

## TIDX v3 interval-tree input validation (milestone 22)

Both CountVariants and VariantsToTable now accept TIDX type 2/version 3 interval-tree indices in plain VCF interval mode, including indices generated by fixed GATK IndexFeatureFile. This supersedes earlier linear-only/unsupported-tree statements. Shared validation retains the 64 MiB index cap, bounded count handling, version/flags/MD5 restrictions and file-size checks. Tree contig names must be nonempty/unique; serialized intervals require positive signed-i32 coordinates with end >= start, positive signed-i32 block lengths, and checked offset+length within the data file. Truncation, trailing bytes, negative counts and offset overflow are rejected before traversal. This is stricter validation than accepting any parseable upstream index.

Tree blocks contain no record-count metadata. Rust therefore does not fabricate the linear per-contig count check and explicitly reports that only structure/file-size/block bounds were checked. Linear count checking is unchanged. Tree ordering, block-to-record correspondence, contig/dictionary correspondence and content identity are not established. No seeking is implemented. A structurally valid index with stale coordinates makes the tested original query miss a record; Rust's full scan returns the actual matching record and discloses its mode. This is a deliberate scan-versus-index behavior difference, not index consistency verification. Outside-region corruption may still fail a Rust scan.

Evidence: 17 auto-generated-tree table comparisons, six independently oracle-validated synthetic multi-block comparisons across both commands, two explicit stale-coordinate differences, 16 malformed-index output-protection checks, plus bounded-parser unit cases. Existing tree-rejection cases now expect successful output. The new source research record is interval-tree-source.json. HTSJDK 5.0.0 IntervalTreeIndex.java has an LGPL-2.1 header; it is not described as uniformly MIT/Apache. The Rust format parser was independently authored and no Java implementation is copied/distributed. No new runtime dependency or licence replacement.

## Excluded intervals (milestone 23)

This supersedes earlier exclusion-unsupported statements.

CountVariants and VariantsToTable now support repeated -XL/--exclude-intervals with the same literal/whole-contig/local BED parser as -L. -ixp/--interval-exclusion-padding expands exclusions independently of inclusion -ip. Negative exclusion padding behaves as zero. Empty exclusion BED adds nothing; exclusion padding without exclusions has no selection effect. When only exclusions are supplied, the initial territory is all contigs from the validated VCF dictionary. The same indexed-input requirements apply, including rejection of the CountVariants unindexed compression extension with actual exclusion regions.

Both included and excluded coordinates are validated before subtraction. The implementation normalizes padded/clipped interval unions and subtracts excluded coordinates, then matches variants against remaining territory. It does not discard every variant that touches an exclusion: spanning REF/END events survive if any base overlaps retained territory and are emitted once. Removing all territory returns argument exit 1 without publishing output; leaving territory with no variants returns zero/a table header normally. Intersections and richer interval-file formats remain unsupported. Existing signed-coordinate overflow limits, per-file BED caps and lack of an aggregate input-memory bound remain. Subtraction materializes interval fragments, not individual genomic bases.

Indexed seeking and index/data identity are still unimplemented. Full-file scanning, stricter malformed data/index checks, outside-region failures and stale-index differences remain as documented. Exclusion support does not strengthen those guarantees. New tests compare both commands on original-generated BGZF and plain interval-tree indices; original dictionary/linear-index data is also exercised. Rust unit checks compare results to a per-base set-difference oracle and cover signed-coordinate maxima. No new upstream implementation, library or dependency is introduced; existing LGPL source-research attribution and notices remain intact.

## Canonical interval_list input (milestone 24)

Both commands accept local uncompressed UTF-8 `.interval_list` files through repeated -L and -XL. This extends earlier BED-only file support. The bounded parser supports HD/SQ/PG/CO header records with unique two-character tags, a nonempty SQ dictionary with positive signed-i32 lengths, and exactly five tab-separated columns: contig, 1-based inclusive start, inclusive end, +/- strand, nonempty name. Strand and name do not change coordinate selection. Both the file dictionary's bounds and the input VCF dictionary's bounds are checked; equal lengths between the two dictionaries are not required, and this does not verify reference identity. Repeated/unsorted intervals normalize through existing set handling; padding, exclusion and table output modes reuse the same pipeline. Header-only valid files add no intervals, explicitly warning that absent other intervals this means unbounded traversal.

Files are read with an 8 MiB + 1 byte bounded read, then capped at 100000 intervals and 100000 dictionary sequences. These are per-file limits, not a global multi-file or VCF-row memory budget. Compressed interval lists, arbitrary SAM header records/grammar, duplicate tags/sequences, blank lines, headers after rows and other interval text formats remain outside the supported subset. Non-numeric coordinates and wrong column counts return 3; invalid range/strand returns 2.

Explicit differences: fixed GATK can silently drop rows with missing dictionary contigs or absent headers, causing all-record traversal when nothing remains. Rust rejects those with exit 2. Unknown header records accepted leniently by GATK are also rejected. These deliberate stricter behaviors are separately classified in the differential report. Existing indexed input requirements, full-scan behavior, lack of index/data identity checking, and outside-region corruption failures remain unchanged.

Evidence: interval_list_differential.py (42 cases; six explicit stricter rejections), interval_list_safety.py (16 resource/format protection checks), interval_list_upstream.py (two original-data wide/split-molten comparisons). Test fixtures are isolated from concurrent index-regeneration runners. No upstream implementation was imported or linked and no dependency was added; existing licence notices and LGPL source-research records remain unchanged.

## Genotype filters and phasing fields (milestone 25)

VariantsToTable -GF/--genotype-fields now supports FT, PS, PID and PGT alongside existing fields. FT=PASS, missing/dot and an all-semicolon value render NA (or trigger -EMD missing-data exit 2). Other FT values are semicolon-split, trailing empty components discarded, and tokens sorted using Java-compatible UTF-16 lexical order, preserving duplicates and internal empty components. Empty FT and exact `0` are malformed (exit 3). A later PASS clears an earlier duplicate FT; a later dot leaves it unchanged. Genotype filters do not themselves cause site-row exclusion; the existing site FILTER policy still governs emitted rows.

PS, PID and PGT preserve textual values, including leading zeros, negative/non-numeric PS, commas, empty strings and literal phase separators. Dot/missing values are NA; later non-dot occurrences replace earlier ones, while dot does not clear prior values. This is extraction, not phase inference or validation. These values and FT remain scalar when splitting multi-allelic records; comma-containing PS/PID do not acquire AD/PL-style list splitting. Sorted multi-sample and molten output work through existing renderers. Existing genotype decoding validates FT when it decodes a sample, including summary requests; NSAMPLES-only and filtered records retain their lazy-decode behavior.

FT normalization is capped at 10000 tokens after trailing-empty removal, returning 2 and preserving output if exceeded. This bounds the sorting vector, not input-line/global memory; the existing 64 MiB staged-table limit and unbounded individual input-row caveat remain. Full header/schema parity and other documented command/index limitations remain incomplete; later milestones add exact custom fields, GL input conversion and automatic discovery. Error-output preservation differs intentionally from GATK partial tables.

Evidence: 27 new comparisons (23 exact; four error-output preservation differences), three FT-boundary/late-failure checks, and six original plain/BGZF/dictionary VCF wide/split-molten comparisons. Immutable table source and licence hashes are recorded in format-extra-source.json. No new dependency, upstream implementation import or licence change; existing LGPL research notices remain intact.

## Exact custom FORMAT extraction (milestone 26)

VariantsToTable accepts exact -GF names composed of ASCII letters/digits/underscore/dot/hyphen, case-sensitively, including GL with the missing-field behavior described in milestone 35. GT/DP/GQ/AD/PL/FT retain their existing special decoding. Other names, including PS/PID/PGT, MIN_DP, RGQ, SB, GP and caller-defined annotations, are extracted as scalar text. Declared Integer/Float/Number=A/R/G metadata does not cause type conversion, range checking or allele splitting for these extended values, matching observed GATK behavior. Numeric spelling, nonnumeric strings, commas, literal NA and empty values are retained. Dot/missing values render NA or fail -EMD; a later dot preserves earlier duplicate data, while a later empty value replaces it. Actual literal NA/empty strings do not trigger missing-data errors. INFO and FORMAT namespaces remain separate.

Only requested extended attributes are stored, using a precomputed selector set; summary-only decoding does not copy unused custom attributes. Multisample ordering, repeated selectors, split and molten output use existing renderers. Custom comma lists repeat unchanged across split rows, unlike special AD/PL array handling. The 64 MiB staged output limit, FT token limit and existing input-row/aggregate-memory limitations remain; this is not a global resource cap or schema validator.

Legacy GL was originally rejected during sample decoding. Milestone 30 below replaces that rejection with bounded GL-to-PL conversion; direct -GF GL selection now follows the original missing-field behavior in milestone 35. The original custom-X/PL rejection evidence has been refreshed to exact successful output comparisons.

Evidence: 24 custom-field comparisons (21 exact, three error-output preservation differences), two explicit legacy-GL boundary comparisons, four selector/output-limit protection checks and six original plain/BGZF/dictionary VCF wide/split-molten comparisons. Source/licence hashes: custom-format-source.json. No new dependency, implementation copy or licence change; existing LGPL research attribution remains intact.


### SAMPLE_NAME field (milestone 27)

-F SAMPLE_NAME uses the first sample in VCF header order, independently of sorted -GF output columns. The string is preserved (spaces, Unicode and commas included); it remains scalar across split ALT rows, takes precedence over same-named INFO and works in molten output. Missing GT is allowed. All samples in emitted records are decoded through the existing genotype validator, so malformed later samples can fail the export. No-sample records return exit 3; header-only no-sample files succeed with a header. Error-if-missing-data does not change the getter behavior.

Duplicate sample headers are explicitly rejected with exit 2, whereas the probed GATK accepts them. Legacy GL in decoded samples is now supported within the milestone-30 conversion limits. Unicode sample names work for this site getter alone; the existing -GF Unicode-name rejection remains. Existing stricter output protection applies: input errors do not publish partial output or truncate an existing destination. GATK's eager input decoding can detect invalid GT in filtered records before this command's filter runs; milestone 28 now implements that behavior for unsorted sample headers. The original milestone-27 filtered-invalid-GT difference (original exit 3 versus Rust exit 0) was traced to unsorted header names and resolved in milestone 28 below. Initial codec read-ahead can also prevent earlier valid rows from being published by the original.

Evidence: sample-name-field-differential-results.json contains 24 cases (16 exact, five matching error statuses with output preservation, two explicit unsupported boundaries and one formerly divergent filtered-decode case, resolved in milestone 28). The six original plain/BGZF/dictionary fixtures in sample-name-field-upstream-results.json test no-sample errors, not successful sample exports. Synthetic success fixtures cover header order, missing GT, Unicode, duplicate requests, combined genotype columns, split/moltens and INFO precedence. No new dependency or source import; immutable source/licence hashes appear in sample-name-field-source.json. Existing index/data association, full-scan and resource limits remain unchanged.


### Header-order-dependent eager decoding (milestone 28)

HTSJDK's pinned AbstractVCFCodec eagerly decodes all genotypes when header sample names were not already sorted. The shared Rust VCF reader now checks adjacent names using Java-compatible UTF-16 code-unit ordering, and invokes the existing genotype decoder for every sample in each unsorted-header record before interval selection or command filtering. This affects CountVariants as well as site-only VariantsToTable exports. Sorted headers retain existing lazy behavior; invalid unused genotypes can still be accepted just as in the probed original. The original header order is retained for SAMPLE_NAME, and -GF retains its existing sorted output order.

This resolves the milestone-27 filtered-invalid-GT case. New tests distinguish sorted/unsorted GT, DP and extra-value failures, valid and GT-absent samples, FT failures, misplaced GT, and Unicode ordering where UTF-8 and UTF-16 differ. Error statuses match the tested oracle; Rust continues to preserve existing output instead of publishing an original partial table header. The four originally unsupported eager cases (GL and NaN GQ, each in both commands) were resolved in milestones 29–30 and now require matching successes.

Moving the existing decoder into src/genotype.rs does not implement its outstanding boundaries: Direct GL selection follows milestone 35; hexadecimal GQ remains unsupported (the nonfinite/range restriction was removed in milestone 29), and FT has a 10000-token cap. Numeric-decoding and resource restrictions also affect otherwise site-only/count operations with unsorted sample headers. Full-scan validation may fail on malformed records outside selected intervals that original indexed seeking skips; a traversal test ensures this behavior cannot silently change. Individual lines and aggregate memory are not globally bounded. No indexed seeking or index/data identity check was added.

Evidence: 28 cases in header-order-decoding-differential-results.json (12 exact success comparisons, twelve matching error statuses with output protection, four original unsupported comparisons; the two NaN-GQ cases become exact successes in milestone 29). SAMPLE_NAME's prior filtered case now matches exit 3. Immutable HTSJDK source provenance is in header-order-decoding-source.json; its specific MIT licence header is retained separately. The Rust decoder remains independently authored; no Java code is copied or linked.


### GQ numeric conversion (milestone 29)

The shared decoder implements the tested VCF decimal GQ conversion: Java-compatible rounding toward positive infinity at a half tie to a saturated signed 64-bit value, then narrowing to signed 32-bit. It avoids the x+0.5 precision error just below a half. NaN yields 0; positive infinity/huge positive magnitude saturates then narrows to -1 (missing); negative infinity/huge negative magnitude narrows to 0. For example 2147483648 exports -2147483648, 4294967295 becomes missing, and 4294967296 exports 0. These reproduce the original converter; they do not assert that such inputs are biologically meaningful.

Case-insensitive signed NaN/Inf/Infinity spellings, decimal exponent notation, f/F/d/D suffixes and Java-style ASCII trimming are supported within the measured parser grammar. Canonical NaN/Infinity permit surrounding ASCII whitespace; fallback abbreviated/case-insensitive special names must occupy the whole raw field, as in the upstream parser. Java hexadecimal float syntax is explicitly rejected with exit 2, although the original accepts it. Invalid decimal/text syntax returns exit 3. Full Java lexical parsing parity is not claimed.

A repeated GQ whose converted value is -1 clears the previous GQ; a dot skips the duplicate and preserves it. Missing-data errors and split/molten behavior retain their existing semantics. The behavior also applies when summaries or unsorted sample headers force decoding. GL array limits, FT token limits, sample-name limits, full-scan/index association and output staging restrictions remain unchanged.

Evidence: 35 frozen gq-numeric comparisons (30 exact success outputs, four matching errors with intentional output preservation, one explicit hexadecimal rejection). Existing header-order NaN cases now match rather than reject, and genotype safety checks now target hexadecimal/invalid text rather than supported NaN/overflow. Source hashes and MIT file-specific provenance appear in gq-numeric-source.json; no dependency or upstream implementation was added.


### Legacy GL-to-PL conversion (milestone 30)

The shared genotype decoder accepts GL inputs and derives PL using the pinned likelihood converter: subtract the largest log10 likelihood, multiply by -10, cap at signed-i32 maximum and apply Java rounding. NaN poisons the maximum and yields zeros; infinities follow measured original output. Likelihood counts are not checked against allele/ploidy Number=G expectations, matching the tested original subset. Decimal/exponent/suffix/nonfinite parsing reuses the GQ numeric layer; hexadecimal floats remain explicitly unsupported (exit 2).

A non-dot explicit PL takes precedence over later GL, even if PL itself decoded as absent. A dot PL does not set that precedence. GL before PL is decoded immediately, so malformed earlier GL still fails even when a later valid PL exists. Repeated GL replaces derived PL; dot GL skips and preserves it; an all-missing comma list clears it. Partial-missing arrays, invalid tokens and empty GL fail with exit 3. Java trailing-comma removal is reproduced, including an all-comma empty vector. These are original behaviors, not biological validity guarantees. Direct -GF GL selection now follows the original missing-field behavior (milestone 35); use -GF PL for the converted representation.

Resource boundary: at most 100000 non-trailing GL elements per decoded field; 100001 returns exit 2 and preserves output. A prior explicit PL skips later GL parsing, including this budget, as the original precedence requires. This caps the likelihood vector, not the input line, aggregate process memory or all genotype data. Existing 64 MiB staged-table output, full-scan/index association, Unicode genotype-column and FT limits remain unchanged.

Evidence: 30 frozen GL comparisons (23 exact successes, six matching error statuses with intentional output preservation, one explicit hexadecimal rejection), five Rust-specific boundary/protection checks, refreshed exact custom-X/PL extraction and eager/sample-name GL cases. Source/license hashes appear in gl-likelihood-source.json; the researched GenotypeLikelihoods.java MIT header matches the retained Broad 2012 notice. No dependencies or upstream implementation code were added.


### INFO prefix wildcards (milestone 31)

-F/--fields accepts an ASCII key prefix followed by one terminal star, or a bare star. Match names case-sensitively against INFO attributes only; standard getters and genotype fields do not participate. The output remains one column bearing the literal requested selector. Matched values are converted to their original Java object-string representation, sorted by Java UTF-16 lexical order, deduplicated, and joined with commas. Numeric strings sort lexically. Exact INFO comma lists render as bracketed lists with comma-space separators inside wildcard results, including empty elements. Flag/missing/duplicate-key handling uses the existing INFO parser.

No matching values yields NA and does not trigger -EMD. Wildcard results remain scalar across -SMA and integrate with molten output; an exact INFO field requested alongside a wildcard still follows its existing list splitting behavior. Repeat selectors preserve requested columns. A terminal-star prefix is not arbitrary glob or regex syntax; embedded/multiple stars, invalid key-prefix characters and genotype-field wildcards remain explicitly rejected. Quote selectors in a shell to prevent filesystem expansion.

The wildcard sorting vector is capped at 100000 matching keys before value deduplication; larger match sets return exit 2 and preserve existing output. This budget applies after the existing INFO map is parsed, so it is not a limit on the complete input map, line or process memory. Existing 64 MiB staged-table output protection and other parser/index restrictions remain. No automatic field discovery or key/value-labelled wildcard output was added.

Evidence: 22 fixed-oracle synthetic comparisons, six original plain/BGZF/dictionary wide/split-molten comparisons, and six resource/syntax/output protection checks. Existing safety cases now test embedded stars instead of newly supported suffix stars; the historical reserved-TYPE safety fixture was corrected at that stage to QUAL; milestone 32 now supports QUAL and uses invalid QUAL? syntax for this rejection check. Source hashes/licence scope appear in info-wildcard-source.json; no dependencies or Java implementation imports were added.


### QUAL table getter (milestone 32)

-F QUAL now exports the original site's quality getter, taking precedence over any INFO/QUAL annotation. The accepted raw number is divided by -10 then multiplied by -10, reproducing the codec/getter round trip; signed zero is normalized to 0.0. Missing dot or the accepted -1 sentinel produces -10.0 rather than NA, so -EMD does not reject it. NaN and positive Infinity render with Java spelling. Split rows repeat the original site value; molten and repeated fields use the existing renderer.

Finite nonzero normal results use shortest-decimal formatting with Java-style plain/scientific thresholds (scientific below 0.001 or at least 10000000), uppercase E, and at least one fractional digit. This targets the pinned Java 21 oracle environment. Nonzero subnormal results return explicit exit 2 and preserve output because Java/Rust shortest representations can differ there; input values underflowing to zero still export 0.0. The 2661-record deterministic normal-number/threshold sweep matches exact output hashes, but is finite evidence rather than a proof for every binary64 value or Java runtime.

Existing shared QUAL input grammar is unchanged: only the previously accepted decimal/special spellings and -1 negative sentinel are accepted. Hexadecimal/other Java numeric syntax and the upstream near-minus-one epsilon acceptance are not newly supported. Filtered records do not invoke the getter unless shown, though shared record validation still applies. Other command/index/resource restrictions and staged output protection remain unchanged.

Evidence: 27 frozen comparisons (23 exact successful outputs, three matching errors with intentional output preservation, one explicit subnormal rejection); six original plain/BGZF/dictionary comparisons; the 2661-record numeric sweep. Source hashes are in quality-field-source.json with existing Apache-2.0/MIT notices retained. No new dependency or Java implementation import.


### Automatic site-field selection (milestone 33)

Without -F/-GF, select CHROM POS ID REF ALT QUAL FILTER, followed by INFO IDs in declaration order. Undeclared INFO/body FORMAT fields are not inferred. Existing explicit selection takes precedence over discovery. Missing, filtered, split and numeric rules are unchanged. FORMAT declarations with no samples are ignored for column selection; this initial slice rejects automatic FORMAT selection when samples are present, pending the next stage.

Discovery buffers at most 8 MiB through the column header, parses INFO through the existing 4096-definition/duplicate safeguards, then replays the original bytes into the shared validated traversal. This preserves index/dictionary/record validation and output staging. The prefix budget is not a whole-file memory bound. Successful output can still overwrite a destination; input failures preserve it. Automatic QUAL inherits the nonzero-subnormal rejection.

Evidence: 12 original comparisons (ten exact successes, one matching missing-data failure with protected output, one explicit auto-FORMAT rejection), six original VCF/BGZF/dictionary comparisons, six header-boundary/output-protection tests, and explicit table/INFO regressions. Immutable table-source provenance is in automatic-table-source.json; no new dependencies or imported implementation.


### Automatic FORMAT columns (milestone 34)

The previous FORMAT-with-samples restriction is replaced by automatic schema discovery. With no explicit selectors, declared FORMAT IDs join the standard/INFO fields; GT is moved to the front, remaining FORMAT IDs retain declaration order, and sample columns retain existing sorted-name rendering. No-sample inputs omit FORMAT columns; undeclared body keys are not inferred. Any explicit -F or -GF disables automatic selection.

INFO and FORMAT share the bounded quoted-attribute schema parser, with independent 4096-definition caps; FORMAT Flag types are rejected. Duplicate/malformed FORMAT definitions and non-ASCII genotype-export sample names remain explicit restrictions. The milestone-34 automatic GL restriction is resolved in milestone 35 by matching the implicit PL declaration and GL missing-attribute semantics. Original duplicate FORMAT acceptance and malformed-header exit 3 versus Rust exit 2 are classified differences, not parity claims. Explicit-selection FORMAT validation remains as before; this stage does not impose discovery's schema checks on that path.

Evidence: 11 automatic-FORMAT comparisons (six exact successes, one missing-data error with output preservation, four explicit schema/GL boundaries); four schema-size/Unicode/description protection checks. The 12 stage-33 cases now include an exact automatic multi-sample FORMAT success. Header replay remains capped at 8 MiB; input bodies, genotype/resource and index restrictions remain unchanged. No dependency or licence changes.


### Implicit PL header repair and GL selectors (milestone 35)

When automatic discovery sees a declared GL but no declared PL, append one PL column per sample after the declared FORMAT fields (with GT still first). If PL is already declared, preserve its original position and do not duplicate it. No-sample inputs omit genotype columns. This mirrors the original header repair for selection only; input VCF bytes are replayed unchanged and no VCF file is rewritten. The 4096 FORMAT budget counts declared definitions; one derived PL selector may bring the selected total to 4097.

-GF GL is accepted. GL is consumed by the shared GL-to-PL decoder and is not retained as an extended genotype attribute, so its selected cell is NA, or exit 2 under -EMD. This is also true for the retained GL column in automatic export. Decoding still checks malformed GL unless an earlier explicit PL suppresses it; bad GL can return exit 3 even when selecting GL alone. Existing conversion, hexadecimal/array budgets, and output protection remain unchanged.

Evidence: eleven fixed-oracle selection/header comparisons (eight exact successes and three matching errors with protected output); two original indexed inclusion/exclusion automatic exports; a schema-limit implicit-PL boundary check. The previous auto-FORMAT GL case is now an exact success. Obsolete GL-selector rejection safety cases now target invalid GL? syntax. Pinned HTSJDK VCFHeader/Genotype MIT source hashes and GATK Apache-2.0 provenance are recorded in gl-selection-source.json; no new dependency or copied implementation.

## Interval intersection slice
CountVariants and VariantsToTable accept `--interval-set-rule INTERSECTION` / `-isr INTERSECTION` (default UNION). Each `-L` argument is a group; a file contributes a union within that group. Padding precedes intersection; exclusions always union and are subtracted afterward. Empty groups are neutral; disjoint nonempty groups fail with exit 1. Original interval validation precedes normalization. To avoid changing the order-sensitive upstream raw-list algorithm, intersection file groups currently must be sorted, non-overlapping, and confined to one contig; other groups explicitly fail with exit 2. This restriction applies only to INTERSECTION. Existing empty-only input behavior, index consistency, full scan, input format and resource limits remain.

The same grouped intersection path serves VariantsToTable explicit and automatic fields; field discovery does not change interval membership. Verified on original sequence-dictionary fixtures as well as synthetic plain/IDX and BGZF/TBI inputs.

## BAM header foundation (milestone 38)
GetSampleName also opens local standard-BGZF BAM. Shared reader verifies each consumed block's framing, CRC, size and <=64 KiB decompression; skips embedded empty members; handles structures crossing block boundaries. Header text and binary dictionary each have an 8 MiB bound; <=100,000 references; positive i32 lengths, unique terminated UTF-8 reference names, and exact text/binary dictionary agreement when SQ records are present. Standard 18-byte BGZF header only; nonstandard extra fields, raw/uncompressed BAM, gzip-SAM and CRAM remain unsupported. BAM header bytes follow observed pinned HTSJDK byte-to-character expansion, distinct from SAM UTF-8 text. Header-only extraction does not validate later blocks/records, index or EOF marker; a whole consumed compressed block is checked. Missing EOF marker acceptance and stricter dictionary/malformed-input rejections are intentional limits. No BAM alignment traversal claimed in this milestone.

## BAM traversal and CountReads (milestone 39)
CountReads accepts one local standard-BGZF BAM via -I/--input, optional -O/--output. Reads records sequentially to physical EOF, skipping empty members. No BAM index is opened/required; no reference/interval argument, multiple input, custom filter, SAM/CRAM or remote source is accepted. Output matches Tool returned plus integer, with optional file containing digits without newline. All traversal errors precede output creation; write failures can still leave partial output. Missing EOF marker is accepted without reproducing GATK's diagnostic.

Record size is bounded to 16 MiB; offsets/lengths, reference IDs, coordinate lower bounds, terminated printable read names, packed sequence/quality layout, CIGAR MIDNSHP=X and auxiliary A/c/C/s/S/i/I/f/Z/H/B layouts are checked. Arrays must fit the record; no whole-file buffering. Zero-length CIGAR, long-CIGAR CG, duplicate tags, unknown types, mixed missing qualities/qualities above 93 and coordinate overflow are explicitly rejected. This is structural decoding, not full SAM/BAM validation or decoded-base APIs; bin correctness, pairing consistency and sort order are not validated.

The tested default well-formed filter requires nonempty sequence, stored qualities, an RG tag, no N operation, and mapped read/CIGAR length agreement plus start within the reference. Unmapped follows flag/ref/start semantics. Unknown RG names are accepted as in the oracle. Duplicate, secondary, supplementary and QC-failure flags are not excluded by this default filter. Reference alignment end may exceed contig length, matching the fixed filter. No promise of equivalence outside the explicitly supported record subset.

Evidence: 27 valid-data differentials, three GATK-converted synthetic BAM workflows (including no output file), six malformed-record comparisons, and 28 output-protection/resource checks. Truncated records, invalid reference ID and invalid CIGAR opcode match exit 3 in the probes. Duplicate auxiliary tags and corrupted CRC are deliberately rejected with exit 2 although pinned GATK accepted the tested files. Other stricter header/resource/record failures retain exit 2; diagnostics do not match byte-for-byte. No new dependency or upstream implementation import; bam-source.json records Apache-2.0 source and separately qualified format-spec provenance.

## Indexed reference access and FastaReferenceMaker (milestone 40)
The shared Reference reader accepts local plain .fa/.fasta/.fna with adjacent .fai and stem .dict. FAI has five tab-separated fields, unique ASCII contig names, positive lengths <=i32::MAX, supported fixed line geometry and <=100000 contigs. Metadata files are capped at 8 MiB each, physical FASTA lines at 1 MiB. The dictionary must match FAI names/order/lengths; when M5 is supplied its digest must match the uppercase unnormalized reference. Missing M5 is permitted. Blank/ragged internal lines, unsupported bases and malformed/inconsistent metadata are explicitly rejected. These checks are stricter than original indexed readers. No proof of reference provenance follows from an optional legacy M5; concurrent input modification is not synchronized.

Open performs a bounded-memory full streaming validation of FASTA names, sequence lengths, offsets, line geometry and optional M5. Each query then uses real absolute seek offsets computed from FAI, without loading the whole reference. Query coordinates are one-based closed; requested bases are uppercased, with RYSWKMBDHV converted to N. LF/CRLF and a final line without newline are covered. Fully scanning before queries catches damage outside selected intervals that upstream seeking may skip, and has O(reference size) startup cost; this is not yet a fast-open reference cache.

FastaReferenceMaker accepts -R/--reference, -O/--output, repeated -L/--intervals literals or the existing supported BED/interval_list inputs, and --line-width (default 60, supported 1..1048576). With no nonempty interval it selects the reference; intervals are unioned and overlapping/adjacent regions merged, emitted in dictionary order. Each disjoint region is numbered from 1 with description contig:start-end. The selected total is capped at 64 MiB; rendered FASTA at 128 MiB; each generated metadata file at 8 MiB. Interval subtraction/intersection/padding and other engine arguments are not accepted here.

FASTA, .fai and stem .dict bytes match the tested GATK outputs, including its requested-line-width FAI geometry for short sequences and M5 over normalized output. They are interoperable on three tested second-pass extractions. All input validation/rendering precedes output creation. Existing destination files or symlinks are rejected and never overwritten; output I/O failures can still leave partial files (the three-file write is not transactional). Compressed output and noncanonical suffixes are unsupported. No reference write-back, BAM reference integration, CRAM decoder or variant caller is implemented.

Evidence: 14 valid-data triple-output differentials, five error-code/output comparisons, three cross-engine round trips, 23 malformed/index/resource/output protection cases, and exhaustive small-query coordinate checks. See fasta-*-results.json and matching scripts. md5 0.8.0 is pinned solely for legacy M5 interoperability; full dependency and consulted file-level notices are retained.

## BAM/reference Pileup (milestone 41)
Pileup accepts one local standard-BGZF BAM (-I/--input), output (-O/--output), and optional plain indexed reference (-R/--reference). All RG records must have unique ASCII IDs and the same nonempty sample name; passing reads must refer to known groups and be coordinate sorted. With a reference, BAM and reference names/order/lengths must match exactly. Reference validation and base normalization retain milestone 40 restrictions. Without reference, the reference column is N. BAM M5 attributes are not independently matched to the reference; only the reference dictionary's own optional M5 is verified.

Default filtering combines the supported WellformedReadFilter with mapped/nonduplicate/vendor-pass/nonsecondary predicates. Supplementary alignments remain included; no base-quality or mapping-quality threshold is added. CIGAR M/=/X project bases, I/S advance query position, H/P consume neither, internal D creates covered loci but deletion observations are removed from output. N-containing reads are excluded by the default well-formed filter. Starting/ending deletion cases match the tested original exit 2 while preserving the old output rather than writing an empty/partial file. Base letters retain BAM orientation and encoded symbols; qualities are emitted as Phred+33. Output matches the original five space-separated components plus its trailing space, not the full samtools mpileup convention.

Paired-read adapter masking follows the pinned ReadUtils boundary conditions, including unmapped-mate checks, strand agreement, fragment-size validity and the original >100 positive-TLEN exception. The reference cache covers at most 65536 bases per fetch and refills across gaps/contigs; each lookup uses validated FAI seeks. Single-sample BAM encounter order is preserved within loci, including multiple RGs of that sample.

This implementation buffers a bounded locus map rather than maintaining a streaming active-read window: at most two million M/=/X/D reference-position contributions (before adapter masking), at most 64 MiB rendered output, plus existing per-record/reference limits. It completes traversal/rendering before creating the output, so input failures preserve existing contents. Successful output overwrites an existing file as upstream does; output I/O failures can still leave partial data. Index files are not opened; -L, other engine options, custom filters, downsampling, verbose/metadata/insert columns, CRAM and SAM text input are rejected. Missing/unrecognized RGs and malformed inputs may be rejected more strictly than upstream.

Evidence: synthetic CIGAR/filter/adapter differentials and protection tests, a single-sample subset of an immutable real upstream BAM (6 of 20 reads; 101 loci; exact output hash), and GATK-generated BAM plus GATK-extracted FASTA/FAI/dictionary interoperability, including a reference-cache boundary. Real original/derived genomic inputs and outputs stay ignored; only source metadata and hashes are committed. No independent fixture data license is asserted; see pileup-real-source.json. Code provenance is in pileup-source.json; no new dependencies. No BAI query or variant calling is claimed.

## BAI indexed CountReads (milestone 42)
Nonempty repeated -L/--intervals selects the existing literal/BED/interval_list union with a local BAI. Either input.bam.bai or input.bai is accepted; having both is explicitly rejected rather than choosing implicitly. Empty-only interval files retain the existing unbounded traversal behavior. Unknown/out-of-range contigs fail before output. Queries are restricted to BAI coordinates <=2^29; CSI, explicit alternate-index arguments, -L unmapped, interval padding/exclusion/intersection and indexed Pileup are unsupported.

BAI is capped at 64 MiB, 100000 references, one million bins/chunks each, and 131072 linear entries per reference. Reference counts, bin IDs/uniqueness, nonnegative bounded counts, metadata-bin shape, ordered chunk ranges, linear-offset ordering, file bounds and trailing data are checked. Pseudo-bin mapped/unmapped counts are correctly treated as counts, not virtual offsets. Candidate bins are selected hierarchically and pruned with the linear index. Chunk pointers normalize block-end aliases and merge across all requested regions before reading; physical reads at identical names/coordinates are distinct and counted independently.

The BGZF reader tracks compressed addresses and decoded offsets, seeks at actual virtual offsets, verifies each decoded member and handles split BAM records. Candidate chunk starts cannot precede the BAM header; chunk ends must not split records; queried record coordinates must be sorted. The exclusive end at a block boundary does not decode the next block. True indexed traversal is tested with corruption in an unselected contig: query succeeds identically to GATK, while Rust whole-file traversal fails and preserves old output. Errors in unselected blocks may consequently go undetected in indexed mode.

Records are filtered for actual coordinate overlap and existing well-formed-read semantics after chunk lookup. Placed unmapped reads with an empty CIGAR are covered by the tested one-base span behavior; unplaced reads are not part of mapped-contig queries. All reads must still fit the existing supported BAM subset. Output is delayed until successful completion.

BAI has no cryptographic/sequence identity field. File bounds, dictionary counts and visited chunk checks cannot prove that a structurally valid stale/cross-file index is associated with the BAM or that every relevant record was indexed. Such indexes can silently omit records, as with upstream query semantics; this limitation is not resolved by the implementation. No full-file index audit, sortedness proof outside visited chunks, concurrent-input snapshot or indexed performance benchmark is claimed.

Evidence: 28 multi-block/cross-record/bin-edge and interval-union comparisons (including identical coordinate reads), five original real-BAM comparisons, 16 corrupt-index/protection checks, an exclusive-end/corrupt-unselected-block differential, and BAI truncation/bin-edge/virtual-seek unit tests. No new dependency. Specification facts and oracle provenance in bai-source.json; original genomic fixtures/output remain ignored.

## Native CSI for BAM CountReads (milestone 44)
This supersedes the CSI exclusion in milestone 42's BAM section; VCF/BCF CSI remains unsupported. BAI and CSI use the same native Rust bounded parser and virtual-offset visitor. Exactly one adjacent `.bam.bai`, `.bai`, `.bam.csi`, or `.csi` is discovered; mixed formats or duplicate naming conventions are rejected explicitly. No samtools/Java subprocess or new runtime dependency is used. Index construction is not yet implemented.

CSI accepts raw or standard-BGZF-wrapped CSI-v1, with 64 MiB limits on both encoded and decoded bytes, <=100000 references, <=1 million bins/chunks, min_shift 0..31, depth 0..10, and an empty BAM auxiliary payload. Valid CSI geometry can exceed BAI's 2^29 range, but BAM reference lengths and positions remain positive signed-i32 bounded. Bin IDs, duplicate bins, metadata shape, loffset/file bounds, chunk ordering/boundaries, decompression integrity and trailers are checked. Populated bins are stored in an ordered map, avoiding iteration over potentially billions of empty bins. CSI loffsets are checked but not used for pruning; all overlapping populated bins are conservative candidates. BAI retains linear-index pruning.

The shared visitor merges physical chunks and filters each visited record against the interval union, retaining distinct identical-coordinate physical reads. It preserves the exclusive chunk end: a subsequent unselected corrupt block need not be decoded. BAI/CSI cannot prove index freshness, identity or completeness; a structurally valid stale index may silently omit records, and unvisited BAM corruption remains unexamined. No full-file audit, concurrent-input snapshot or performance claim is made. Other BAM/filter, interval and output limitations above remain.

Test-only independent index generation uses pinned pysam 0.23.3 / samtools 1.21 in an ignored isolated environment. Pinned GATK 4.7.0.0 remains the behavioral oracle. `csi-source.json` records specification facts, hashes and license scope; no specification text, Java/C source or original/derived genomic data is redistributed.

Validation: 49 successful CSI queries exactly match GATK output and status, 27 malformed-index/resource/ambiguity cases preserve prior output, and the unselected-corrupt-block differential proves actual seeking. Five corrected malformed/container comparisons reject in both engines and preserve output; GATK exits 3 while Rust uses its index-validation exit 2. A sixth case contains an invalid compressed address: GATK returns four instead of the valid-index count seven, while Rust rejects it and preserves prior output. That diagnostic/status mismatch is retained explicitly, not counted as exact compatibility. All 37 Rust unit tests, Clippy with denied warnings, formatting and release build pass; comprehensive post-CSI regression is recorded separately.

Milestone 45 corrects a shared exclusive-end bug: after each empty BGZF member, the reader now checks the end before decoding the next member. Eight BAI/CSI comparisons with one/three empty members match GATK on both intact and corrupt-next-block BAMs; two fake end-address cases reject and preserve output. The before-fix failure is retained in index-empty-block-before-fix.json.

Compressed CSI now uses the strict standard-BGZF reader. Raw CSI and BGZF CSI match GATK; ordinary gzip CSI and compressed BAI are rejected rather than silently extending the supported formats. Earlier malformed-CSI differential fixtures used ordinary gzip, masking the intended content failures behind a container error. They now use BGZF and the corrected actual behaviors are recorded, including the upstream undercount noted above. A damaged index may be rejected more strictly than upstream; no blanket identity/completeness guarantee follows from these checks.

## Indexed Pileup (milestone 47)
This supersedes earlier exclusions of indexed Pileup. Repeated `-L/--intervals` accepts the existing literal `contig` / `contig:start-end`, BED3–6 or canonical interval_list inputs. The dictionary-resolved union selects BAM chunks through the shared native BAI/CSI index; the projection additionally clips every emitted locus to that union. Physical reads are visited once even with overlapping/disjoint requested intervals; distinct identical records remain separate observations. The same index naming, format, resource, chunk-boundary and ambiguity rules apply as CountReads. No external process is used by the executable.

Unlike CountReads, an explicitly supplied but empty interval collection is rejected with exit 3, matching the tested GATK LocusWalker failure. GATK creates/truncates an output in this case; Rust preserves existing output and does not create a new output on validation failure. Without -L, existing sequential behavior remains. Only selected reads are projected, but candidate chunks can contain unselected records that are decoded and checked. Unvisited corruption remains outside validation. Optional reference access still audits the entire FASTA/FAI/dictionary before indexed BAM traversal.

Single named sample, read-group/default-filter/CIGAR/adapter/reference restrictions are unchanged. The two-million contribution budget counts the complete selected reads' M/=/X/D spans, including positions clipped from output; this is deliberately conservative, not a selected-output-only or streaming-active-window budget. Output remains buffered and capped at 64 MiB. Terminal-deletion reads selected by an interval are rejected even when the deletion itself lies outside it. Recorded GATK cases can emit a prefix before a trailing deletion; this strict unsupported behavior and error-output differences are not exact compatibility. Multi-sample support, exclusions/padding/intersection, -L unmapped, CRAM, custom downsampling, BAM index creation and variant calling remain unsupported.

Evidence includes synthetic BAI/CSI queries with small/large BGZF members and crossing records, deletions and duplicate physical reads, >2^29 CSI coordinates, reference-backed clipped output, BED/interval_list and empty collections; original real-data single-sample derivation queries; malformed-index/argument protection; actual seeking past excluded corrupt members; and explicit terminal-deletion boundaries. Structural index validation still cannot prove stale-index association/completeness. No new runtime/test dependency; existing Apache-2.0 provenance and retained test-tool notices apply. See pileup-indexed-source.json.

## Shared additive read filters (milestone 49)
CountReads and Pileup now support repeated `-RF` / `--read-filter` for exactly `MappingQualityReadFilter`, `MappingQualityAvailableReadFilter`, and `ReadLengthReadFilter`. They compose with logical AND and retain each tool's existing default filters. One shared parser/predicate implementation applies in sequential, BAI and CSI paths, before pileup CIGAR projection. This supersedes prior blanket exclusions of custom filters only for these three named filters.

MappingQualityReadFilter compares BAM MAPQ inclusively against `--minimum-mapping-quality` (default 10) and optional `--maximum-mapping-quality`. It treats 255 as an ordinary numeric value, matching GATK; MappingQualityAvailableReadFilter independently excludes only 255. ReadLengthReadFilter compares the stored sequence length inclusively against `--min-read-length` (default 1) and required `--max-read-length`. Soft clips and insertions count toward length; hard clips and deletion/reference skips do not. Bounds accept signed ASCII 32-bit integers; negative or inverted ranges use the literal comparisons and can select no reads, rather than being silently clamped. Parameter order is independent of the enabling filter's position.

Duplicate filter names, repeated scalar bounds, out-of-range/noninteger values, orphan bounds and missing required values fail with CLI exit 1 before output is touched. Defaults cannot be disabled or inverted; arbitrary filters, Java plugin discovery/serialization, SAM/CRAM inputs and broader engine flags remain unsupported. No numerical variant caller or multi-sample Pileup is introduced.

Binary BAM records are still decoded/validated before predicates; requesting a range that rejects every read does not bypass corruption checks in visited data. Conversely, a structurally valid low-MAPQ terminal-deletion read removed by a filter never reaches pileup projection, matching measured upstream behavior. Existing stricter validation, indexed traversal/identity limitations, single-sample pileup scope and output/resource bounds remain. No performance, full plugin-framework or complete malformed-input equivalence claim is made.

Evidence: read-filter-differential-results.json covers both tools and sequential/BAI/CSI paths with CIGAR/flag interactions and signed/MAPQ boundaries; read-filter-real-results.json uses the complete original real BAM for counting and the established single-sample derivation for pileup; read-filter-error-results.json records CLI, corruption and unsupported-scope checks. read-filter-source.json pins behavior sources and unchanged license scope.

## SelectVariants sites-only slice — 2026-11-18

Supported: local VCF 4.0–4.2 sites-only input, or sample-bearing input with sorted unique ASCII sample names (extended in milestone 52), plain or indexed standard BGZF/TBI using the shared sequential reader. Repeated `-select-type`/`--select-type-to-include` and `-xl-select-type`/`--select-type-to-exclude` accept SNP/INDEL/MNP/MIXED/SYMBOLIC/NO_VARIATION. `--exclude-filtered` accepts an optional boolean; PASS and unfiltered `.` both survive. `--restrict-alleles-to` accepts ALL/BIALLELIC/MULTIALLELIC.

Two measured pinned-engine quirks are intentional: MULTIALLELIC means not exactly two total alleles, so it includes NO_VARIATION; removing all included types disables type filtering, rather than returning no records. Repeated records and input order are preserved.

The command requires explicit `-OVI false --add-output-vcf-command-line false`; output is a plain `.vcf`, limited to 64 MiB including header. It preserves the input fileformat declaration, metadata and selected record fields, with normalized line endings. GATK instead sorts/augments metadata, adds AC/AF/AN definitions and replaces standard descriptions (e.g. DP). Thus full output-file byte parity is NOT claimed. The 45 measured cases compare exact record bytes and separately check preserved input headers; broader numeric/annotation normalization parity is unproven. Existing VCF structural validation applies, but full INFO/header schema validation is not implemented and this tool must not be used as a VCF validator.

Unsorted/non-ASCII sample headers, sample subsetting, expression filters, breakends, intervals, alternate/reference sequence correction, reference inputs, full engine options, BCF, ordinary gzip, compressed output, output index generation and VCF CSI are unsupported. This slice does not validate the user's complete filtering workflow end to end; VariantFiltration and several required engine defaults remain outstanding. Type filtering does not waive structural validation of unselected records; unsupported breakends are rejected even if an inclusion list might otherwise discard them.

Publication uses a new temporary file beside the destination, writes and syncs it, then renames only after full traversal and serialization succeed. Input/output alias paths and pre-existing `.idx`/`.tbi`/`.csi` output sidecars are rejected. Failures preserve prior output; temporary files are removed on ordinary write/rename failure. Abrupt termination may leave a temporary file, and directory fsync/power-loss durability is not claimed. Existing indexed-input association and parser resource limitations remain; a structural TBI validation does not prove index/data identity.

Evidence: `select-variants-source.json`, `select-variants-differential-results.json`, `select-variants-safety-results.json`, and `select-variants-regression-results.json`. Upstream-derived input remains ignored and only hashes/results are tracked.

## SelectVariants all-sample preservation — 2026-11-18

Sample-bearing input is now accepted when names are nonempty, unique, ASCII and already ordered as Java strings. All sample columns remain present and retain their original order and raw FORMAT payloads. There is no genotype transformation, sample subset, allele trimming or AC/AF/AN recalculation. This corresponds to the measured default no-subsetting/lazy-decoding path. Site selection and existing output requirements remain unchanged.

Lazy payload preservation is deliberately not genotype validation: the pinned GATK also passes invalid allele indices, nonnumeric DP and extra FORMAT payload components through this path. These observations are explicit differential cases, not assurances those records are valid. Structural column counts remain checked by Rust. Missing trailing FORMAT values are preserved.

Unsorted headers need genotype decoding and canonical re-encoding and are rejected with exit 2. Non-ASCII names are also rejected with exit 2: the measured original writer replaced the tested supplementary/private-use names with question marks, so reproducing that loss would compromise identity. Duplicate or empty sample names reject with exit 3; truncated sample columns also reject with exit 3, preserving the old output. These are explicit stricter differences: the original may deduplicate the header while retaining extra payload columns or write truncated rows successfully. The unmodified upstream vcfexample2 fixture has an unsorted header and trailing empty sample column and is included as a rejection comparison, not a supported workflow.

Evidence: 32 record-and-sample-header comparisons across synthetic haploid/diploid/tetraploid/missing/phased data and an original upstream tetraploid fixture, each plain and indexed cross-block BGZF; 14 edge cases with exact or intentionally different classifications; two selection-to-VariantsToTable workflow comparisons including GT/DP/GQ/AD/PL output. Metadata rewriting differences remain. Source fixture URLs and hashes are in select-samples-assets.json; files and biological result text remain ignored. No whole-genome or cohort-wide equivalence is claimed.

## Genotype-based nonvariant selection and sites-only output — 2026-11-18

`--sites-only-vcf-output [true|false]` emits the first eight VCF columns, preserving metadata (including FORMAT definitions) and INFO; it does not imply AC/AF/AN recomputation. `--exclude-non-variants [true|false]` currently requires sites-only output when enabled. Emitting rewritten genotype columns in this mode is explicitly rejected, because enabling the original predicate forces genotype decoding/canonical writing that the raw-payload path does not implement. Default/false behavior retains the earlier lazy semantics.

For selected variant records, every sample is decoded with the shared genotype parser. Any called nonreference allele in a genotype not marked filtered by FT makes the site polymorphic; partial calls, haploid/polyploid and symbolic alleles participate. Filtered genotypes contribute neither reference nor alternate called chromosomes. No-ALT records are excluded without genotype decoding. Without samples, variant sites survive. Sole ALT `*` or deprecated `<*:DEL>` is excluded after polymorphism assessment; a mixed ALT list containing a spanning deletion is not automatically excluded. Site/type/filter restrictions run before this predicate. Duplicate FORMAT keys are explicitly unsupported in this mode.

This is site selection over all original samples, not sample subsetting: no allele removal, index remapping, trimming, AC/AF/AN recalculation or MLE annotation removal occurs. Existing sample-name/order, input validation, output publication and metadata differences remain. The implementation does not use the optional external Rust reference.

## ID inclusion and exclusion — 2026-11-18

SelectVariants supports repeated `-ids`/`--keep-ids` and `-xl-ids`/`--exclude-ids`. The record ID is split on semicolons with trailing empty tokens discarded, and each token is matched case-sensitively against literal requested IDs. Commas do not split IDs. Thus requesting `rs1` matches `rs1;rs2`, whereas requesting the literal string `rs1;rs2` does not match those separate tokens. `.` is matchable as the missing-ID token. Both keep and exclude sets apply; any exclusion wins. ID selection precedes genotype-based nonvariant evaluation, so an excluded malformed lazy genotype need not be decoded. Shared structural VCF checks still apply.

Arguments ending exactly in `.list` or `.args` expand a local UTF-8 text file. Lines are trimmed using Java's ASCII-control/space trim rule; blank lines and trimmed lines starting with `#` are ignored. Other whitespace, BOMs and inline comment text remain literal. CRLF, LF and CR are accepted. List entries are not recursively expanded. A literal command-line `null` clears that collection; a line containing `null` inside a file is an ordinary ID. An empty final set disables that predicate, including an empty keep-list file.

Each file is capped at 8 MiB, and each collection at 100,000 distinct IDs and 8 MiB of retained string bytes. Duplicate IDs do not consume additional retained entries. Invalid UTF-8 and resource-limit violations are explicitly unsupported (exit 2); missing/unreadable lists are CLI failures (exit 1). Existing output remains intact on all tested failures. No remote list URLs, recursive include files or generic argument-file syntax are implemented. Existing default writer flags, sample-order limits, raw payload/metadata behavior and sites-only restriction for nonvariant selection remain.

Evidence: select-ids-source.json and select-ids-results.json; original fixture contents remain ignored. The preceding complete 114-runner audit applies to the earlier implementation; this stage separately records targeted SelectVariants regression and source hashes.

## VariantFiltration scalar hard filters — milestone 56

Supports paired repeated `-filter`/`--filter-expression` and `--filter-name`; fields are QUAL, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum and DP. Expressions contain three space-separated tokens: field, `<`/`<=`/`>`/`>=`, finite decimal threshold containing a decimal point. Decimal exponents and negative thresholds are covered. Integer threshold tokens deliberately fail with exit 2: the pinned JEXL engine may attempt incompatible integer coercion of textual float annotations (the measured `QD < 2` fails with exit 3). No compound expressions, equality, functions, arbitrary INFO keys, implicit spacing, genotype filters, masks, clustered-SNP filters or inversion/missing-value switches.

INFO fields used in filters must declare Number=1 and Type=Float/Integer when declared. Absent annotations evaluate false; an explicit dot/nonnumeric scalar is an error (exit 3), not missing. Absent schema with absent attribute is allowed; a present field without its declaration is explicitly rejected. Arrays, duplicate keys for evaluated fields, incompatible declarations, nonfinite/subnormal values and unsupported numeric spellings are outside the supported contract. Values are compared as f64; signed zero compares equal. QUAL uses the existing pinned getter semantics (dot/-1 evaluates as -10). No new external evaluator or dependency is used.

Every record is retained. Existing declared FILTER tags are combined with matched names, deduplicated, sorted and emitted as semicolon-separated tags; empty sets become PASS. New FILTER header descriptions preserve expression text. Names must be nonempty ASCII alphanumeric/underscore/hyphen/dot, at most 128 bytes, and cannot be PASS or dot. Duplicate/colliding filter names and duplicate INFO/FILTER declarations are explicitly rejected. At most 128 expressions, each at most 4096 bytes and without control characters, are accepted. Header attributes are split at unquoted commas, including escaped quotes inside descriptions.

Input is local plain VCF 4.0–4.2 or indexed standard BGZF under the shared reader's existing restrictions. Output requires `-OVI false --add-output-vcf-command-line false` and a plain `.vcf` destination. Samples must already have unique, nonempty, sorted ASCII names. FORMAT payloads stay lazy and unchanged; this is not genotype validation, sample selection, allele remapping or annotation recalculation. No interval traversal options are exposed by this command.

Output intentionally preserves original QUAL and INFO text and original metadata order. GATK sorts INFO/metadata, may regenerate standard header declarations, rounds QUAL (measured 1.9999 becomes 2), and rewrites the -1 QUAL sentinel as dot. Tests separately assert these differences; full-file byte parity is not claimed. Filter decisions use the original pre-serialization value. Chaining tools can expose QUAL rounding differences at boundary thresholds. The selection/filter/table workflow compares all table values and FILTER sets: original VariantsToTable iterates a hash-set order for some multi-tag combinations, while Rust sorts them. This newly observed pre-existing table ordering gap is not hidden by claiming exact table bytes.

The shared output publisher buffers at most 64 MiB, validates all input before replacement, rejects existing output index sidecars, same paths, symlink aliases and (on Unix) hard-link aliases, and uses same-directory create-new temporary files followed by sync and rename. Individual input lines and total process memory are not globally bounded, and concurrent external path/index modification is not locked. Rust preserves prior output on errors where GATK may leave a header or partial output. These are intentional safety differences.

Evidence: `filtration-results.json` records fixed-original synthetic plain/BGZF, original tetraploid data, missing/dot/signed-zero/coercion boundaries and an end-to-end selection/filter/table workflow. `filtration-safety-results.json` records explicit unsupported cases, late errors, header injection rejection, aliases, sidecars and output budget. Original fixture content remains ignored. Full regression status is recorded separately in STATUS.md and full-regression-results.json.

## Ordered VCF/gVCF shard gathering — milestone 57

The tenth command slice implements bundled Picard GatherVcfs's conventional gathering path. Modern repeated `-I`/`--INPUT`, required `-O`/`--OUTPUT` and `--CREATE_INDEX false` are supported. Entirely legacy `I=...`/`INPUT=...`, `O=...`/`OUTPUT=...`, `CREATE_INDEX=false` arguments are also supported. Mixed syntaxes are rejected, matching the tested bridge. Successful stdout is `Tool returned:\n0\n`; tested sample/boundary errors use exit 4 and `Tool returned:\n1\n`, while dictionary mismatch uses exit 1. Parser/resource errors have documented intentional differences, including a malformed late allele giving Rust 3 versus original 4. Exact diagnostics are not matched.

Inputs must have an ordered contig dictionary with positive i32 lengths and identical ordered contig names/lengths and column headers. Unique nonempty sorted ASCII sample names are required. All metadata lines must match as sets, apart from `##GATKCommandLine=` / `##GATKCommandLine.` provenance; first-shard metadata is retained in original order. This intentionally rejects annotation/schema differences that GATK may silently ignore by using the first header. No general header merger or genotype re-encoding is implemented.

Shards are read in argument order without coordinate sorting. Internal positions must be nondecreasing in dictionary order; internally unsorted input is rejected with exit 2 although original conventional gathering can accept it. Duplicate positions within a shard remain intact. The first record of each nonempty shard must be strictly after the final record of the preceding nonempty shard; equal boundary positions are errors even if alleles differ. Empty shards are permitted, including all-empty input. Unknown contigs and starts beyond dictionary length are explicitly rejected. Like the original, ordering concerns start coordinates, not END spans: reference blocks/deletions whose END spans overlap another shard can still concatenate. This is not a gVCF overlap validator, block merger or joint genotyper.

Local `.vcf` and standard `.vcf.gz`/`.g.vcf.gz` BGZF inputs are accepted; mixed plain/BGZF inputs work. No input index is required. An existing adjacent TBI is structurally validated; its offsets are not used and identity/freshness is not proven. CSI/Tribble sidecars are explicitly unsupported for this command rather than silently ignored when no supported TBI applies. Ordinary gzip, BCF, remote URLs, input-list files, automatic reordering, comments, reference overrides, output MD5 and compressed output/block-copy gathering are unsupported. Native BAM BAI/CSI support in other commands remains unchanged; this does not add VCF CSI.

Records retain original text, including QUAL, INFO order and sample likelihood payloads. Original writer metadata/INFO ordering and QUAL canonicalization may differ, as already documented for selection/filtration. The real tetraploid split and synthetic chromosome-scattered reference-confidence cases verify raw genotype/likelihood preservation; the synthetic gVCF suite compares exact record bytes. The gathered-to-filtered-to-table workflow is also compared, without claiming the user's complete calling pipeline works.

At most 1024 shards and 64 MiB staged output are accepted. The shared publisher rejects output aliases to any input (including Unix hard links), pre-existing output index sidecars and unsupported output extensions. Full validation precedes atomic same-directory replacement. Existing output is preserved on errors even where original gathering deletes it. Input-line and total process memory are not globally bounded; concurrent external file mutation is not locked. Evidence: gather-results.json, gather-gvcf-results.json, gather-safety-results.json and gather-regression-results.json. Original fixture content and generated VCFs remain ignored.

## Native BGZF VCF/gVCF output — milestone 58

This stage supersedes the plain-output-only restrictions in the earlier SelectVariants, VariantFiltration and GatherVcfs milestones. Destinations ending in lowercase `.vcf.gz`, including `.g.vcf.gz`, now use native standard BGZF; `.vcf` remains plain. Bare `.gz`, BCF and other extensions are explicitly rejected. Existing explicit index-disabling flags remain mandatory (`-OVI false` for selection/filtration; `--CREATE_INDEX false` for gather). No TBI, CSI, MD5 or other sidecar is automatically generated.

The independently authored framer uses the existing locked flate2 pure-Rust DEFLATE backend at fixed level 2 and its public CRC API. Input is chunked at 32768 uncompressed bytes, leaving safe overhead for incompressible DEFLATE; BSIZE is checked against the 65536-byte BGZF maximum. Every block contains correct CRC32/ISIZE, deterministic zero timestamp and standard BC metadata; the canonical 28-byte EOF block is appended. Blocks may divide headers, UTF-8 byte sequences and long VCF records. A failed write propagates before publication. No new Cargo dependency or imported upstream implementation is involved.

This changes container encoding only. Decompressing Rust compressed output produces exactly the same bytes as its plain output for each tested command. Existing differences from GATK in header/INFO ordering, QUAL normalization, raw sample preservation and unsupported semantic cases remain. Compressed bytes and block boundaries are intentionally not expected to match GATK's compressor. The 64 MiB limit applies to the prepared uncompressed text, even when it would compress very well. Compression is written to the existing same-directory temporary file, synced, then renamed; aliases, stale output sidecars, malformed late input and rename failures retain prior output and clean up temporary files.

GatherVcfs continues to decode, validate and recompress every shard. GATK may instead copy BGZF blocks when all inputs and output are compressed; that path can accept a later shard whose first record overlaps the previous shard's last record. Rust retains its explicit boundary rejection (exit 4) and does not adopt that unsafe gap. The valid and empty-shard compressed gVCF cases compare exact decompressed bytes; the overlapping-boundary difference is separately asserted in bgzf-gather-copy-results.json.

Independent interoperability covers HTSlib/pysam BGZFile reads, TBI and CSI index generation without changing compressed bytes, full-contig and first/middle/last point seeks (including INFO/END spans), and original GATK CountVariants reads. Original GATK IndexFeatureFile also produces TBI files that the existing Rust reader accepts. These are **external index generation** tests, not native TBI/CSI creation or native VCF-CSI reading claims. Existing native BAM BAI/CSI functionality is unchanged. Native VCF index writing, multi-file publication of data plus index, VCF CSI input support and unrestricted engine compatibility remain open.

Evidence: 18 original-output/interoperability scenarios across all three commands and small, empty, 5000-record, 100000-character ID, original tetraploid and synthetic gVCF inputs; 33 compressed-destination protection checks; three compressed gather/block-copy comparisons; and two Rust BGZF unit tests covering size boundaries, deterministic incompressible roundtrips and sink failures. See bgzf-output-results.json, bgzf-output-safety-results.json, bgzf-gather-copy-results.json and bgzf-output-source.json. Original fixture data, generated genomic outputs and test-only tools remain ignored.

## Native VCF TBI creation (milestone 59)

`IndexFeatureFile -I input.vcf.gz [-O output.tbi]` independently writes standard BGZF-compressed TBI. The default output is the source path plus `.tbi`; success prints the absolute index path after `Tool returned:`. Rebuilding an existing index is supported. Input is standard BGZF, local lowercase `.vcf.gz` (including `.g.vcf.gz`), with shared VCF 4.0–4.2 parser limitations. Contigs must be grouped once, positions nondecreasing; duplicate positions are retained. Binning uses REF span or INFO/END, and linear windows retain offsets for spanning records. Cross-block records, exact 65536-byte boundaries, CRLF, absent terminal newline/EOF, empty VCF and real tetraploid data are tested. Optional TBI pseudo-bin statistics are omitted; equivalent indexed retrieval, not byte-identical indexes, is the contract.

Limits (updated by [streamed input](INDEX-STREAM.md)): one MiB physical line, one million records, 100000 observed contigs, 1–1024 printable ASCII bytes per name, 8 MiB aggregate null-terminated names, two million linear windows, and 64 MiB serialized TBI. Coordinates must fit TBI through 2^29. Large coordinates require CSI, which this command explicitly does not generate. Native BAM BAI/CSI reading remains supported independently; VCF CSI reading/writing and plain VCF Tribble index generation remain outstanding. Input is now decoded incrementally with an exact disk-backed source snapshot; bounded index structures remain in memory. Index publication is Linux-only and no-replace.

The index is staged in its output directory, synced, then atomically renamed. Source bytes are re-read and compared before publication; equal-size changes, growth and truncation are rejected. Source aliases and hard links are refused, and failures preserve existing index/source. There is no filesystem lock: mutation after the final check can still invalidate an index. Users must keep inputs immutable during indexing and subsequent use. No paired data/index transaction or directory-fsync crash durability is promised.

Explicit differences from pinned GATK: Rust rejects out-of-TBI-range coordinates, duplicate END, non-ASCII names and interior empty BGZF members even where original indexing succeeds. Original acceptance does not prove reliable querying; Rust fails closed. CRC corruption returns 3 while the original tested indexer accepts it. Malformed POS returns Rust 3/original 2; END before POS returns Rust 3/original 0; ordinary gzip returns Rust 3/original 2. Leading empty members and unsorted/regrouped records return 2; truncated input returns 3 in both. Detailed observations and output protection are fixed in `vcf-index-safety-results.json`. Exact diagnostics are not replicated.

Validation: 14 paired original/native index cases, HTSlib region queries against scan-derived expectations, native CountVariants readback and selected original GATK indexed interval queries (`vcf-index-results.json`); 27 failure/resource/output scenarios; source-change unit test. The separate affected regression report is not a full-command audit. Source/protocol provenance is in `vcf-index-source.json`; implementation is independently authored.

## PairHMM likelihood foundation (milestone 60)

A separate Rust library now implements bounded raw read/haplotype log10 likelihoods against the pinned `Log10PairHMM(true)` reference engine. This does not add a public GATK command or make HaplotypeCaller available. See [PAIRHMM.md](PAIRHMM.md) for API, model/quality rules, 4096-base/four-million-cell bounds, exact-log tolerance, developer probe and explicit exclusions. Original JAR differential coverage includes exhaustive gap-open qualities, full legal base/continuation quality ranges, real read sequences/qualities with synthetic haplotypes and resource/output protections. Existing BAM BAI/CSI support is unchanged. Default AVX engine parity, assembly, PCR/DRAGstr preprocessing, active regions, genotype/reference-confidence calculations and complete calling workflows remain unimplemented.

## Post-PCR quality capping (milestone 61)

The reusable `caller_quality` module now matches pinned GATK MAPQ capping, minimum-quality replacement and signed-byte boundary behavior, with exact-array and downstream PairHMM comparisons. See CALLER-QUALITY.md for strict input bounds and the separate developer probe. Missing-quality imputation, BI/BD defaults, clipping, PCR/DRAGstr models, assembly and complete caller behavior remain unsupported. No public GATK command is added.

## Terminal soft-clipping checkpoint (milestone 62)

The `read_clipping` library implements bounded mapped terminal S-to-H removal with synchronized BQ/IQ/DQ slices. Supported CIGAR cores start/end aligned and exclude adjacent gaps/internal clips. Exact fields and downstream capped PairHMM likelihoods are compared to original GATK on both strands. Full record/tag rewriting, arbitrary coordinate clipping and empty/unmapped results remain unsupported. See READ-CLIPPING.md; no public GATK command is added.

## Activity smoothing checkpoint (milestone 63)

The `activity` library now filters contiguous ordinary (Type.NONE) activity probabilities with the pinned Gaussian/adaptive kernel and unflushed-tail semantics. It returns numeric arrays and strict threshold flags, not assembly regions. See ACTIVITY.md for bounds, edge behavior and differences. Read-derived probabilities, HIGH_QUALITY_SOFT_CLIPS propagation, region readiness/splitting/extensions and complete caller integration remain unimplemented.

## Forced region checkpoint (milestone 64)

The `activity_regions` library now implements bounded forced completion for finalized contiguous single-contig probabilities, with strict threshold classification, maximum-size/local-minimum cuts, tail trimming and contig-clipped padding. Coordinates/flags match original forced-region extraction in the documented suite. Streaming readiness, HQ-soft-clip propagation, read attachment, assembly and genotyping remain unsupported. See ACTIVITY-REGIONS.md; no public GATK command is added.

## HQ activity checkpoint (milestone 65)

Supplied ordinary and numeric HIGH_QUALITY_SOFT_CLIPS states now share a bounded original-compatible band-pass implementation. Extents truncate, cap at base propagation plus selected radius and clip to contig boundaries; kernels repeat at the original center exactly as pinned GATK does. No probability clamping. Forced-region integration is tested; raw metadata inference and streaming readiness remain unsupported. See ACTIVITY-HQ.md.


## SNP evidence checkpoint (milestone 66)

The new activity_evidence library computes bounded preassembly SNP-only reference-vs-any genotype log10 likelihoods. Synthetic native BAM/FASTA/Pileup evidence matches original ReferenceConfidenceModel; no activity posterior, HQ inference or caller command is implemented. CIGAR/event exclusion is a caller precondition. See ACTIVITY-EVIDENCE.md for domain, numeric tolerance and missing steps.


## SNP activity posterior checkpoint (milestone 67)

Single-sample default-prior SNP likelihoods now pass through HTSJDK-compatible PL rounding and original-style reference-maximum gates to a bounded activity posterior. The developer example connects this to ordinary smoothing and forced regions, including a synthetic BAM/FASTA validation path. No caller command, multi-sample/non-default priors, indels, read-derived HQ or streaming region readiness is provided. See ACTIVITY-POSTERIOR.md for numeric bounds, tolerance and preconditions.


## Read-threading graph checkpoint (milestone 68)

A bounded reference-first, single-sample, unique-kmer unpruned graph now matches original vertices, edge total multiplicities/reference flags and recovered reference sequence. Backward support and read order are preserved. Repeated kmers, internal reference-source reuse and cycles are explicitly rejected; complex indel reconstruction, pruning, dangling recovery, region read attachment and haplotype generation remain absent. See READ-THREADING.md.


## Graph pruning and candidate paths checkpoint (milestone 69)

Fixed-threshold whole-chain pruning and complete bounded reference-endpoint path extraction now extend the unique-kmer DAG. Pruned graphs and candidate sets match the original in the synthetic corpus; scores agree within 1e-12, while two near-tie order differences are explicitly retained. More than 256 candidates is rejected, not truncated. Adaptive/multi-sample pruning, repeated/cyclic graphs, full assembly and calling remain missing. See ASSEMBLY-PATHS.md.


## Candidate/read matrix checkpoint (milestone 70)

Bounded pruned graph candidates now feed raw EXACT PairHMM matrices with explicit prepared reads/qualities. Candidate-major rows preserve the returned candidate order and input-read columns; graph scores are not used as priors. Missing/invalid preparation and matrix budgets fail before PairHMM work. Caller normalization/filtering, reference alignment/event extraction and genotyping remain absent; near-tie candidate ranking differences persist. See CANDIDATE-LIKELIHOODS.md.


## Likelihood postprocessing checkpoint (milestone 71)

Single-sample original-style likelihood flooring and non-dynamic capped fixed-error filtering now extend the candidate matrix pipeline. The reference is resolved by sequence, qualified lengths are explicit, and retained/rejected original read indices are preserved. This is not sum-to-one normalization, dynamic filtering, genotype calculation or a new upstream command. See LIKELIHOOD-POSTPROCESS.md; other caller gaps and known ranking differences remain.


## Candidate/reference alignment checkpoint (milestone 72)

Fixed-score Java-style SOFTCLIP/INDEL alignment and a restricted padded caller CIGAR builder are available as library/developer interfaces. The caller domain accepts M-only substitutions or a single pure indel <=32 bases, rejects compound/mixed cases and missing reference coverage, and preserves candidate order with all-or-error output. See HAPLOTYPE-ALIGNMENT.md. Event extraction, general assembler fallbacks, allele marginalization and genotyping remain absent; the 11 partial-command inventory does not change.


## Candidate-event checkpoint (milestone 73)

Supported full-span aligned candidates now yield separate SNPs (maxMnpDistance=0) or one anchored pure short indel, matching original EventMap coordinates and alleles. Leading indels and terminal insertions are explicitly rejected where original EventMap omits them; no reference call is inferred. Candidate identities/order are retained without merging. Genotyping, confidence, complex events and full calling remain absent; see CANDIDATE-EVENTS.md. No upstream command classification changes.


## Diploid genotyping checkpoint (milestone 74)

One isolated biallelic event can now combine candidate/read likelihoods via original-style maximum marginalization, quantized diploid GL, HTSJDK PL and explicit USE_PLS_TO_ASSIGN semantics. The boundary contract, no-evidence behavior and low-confidence reference no-call gate are documented in DIPLOID-GENOTYPING.md. Multiple sites/alternate alleles, priors, GQ/QUAL, formal VCF and full caller genotyping remain unsupported. No command status changes.


## Experimental VCF checkpoint (milestone 75)

A developer pipeline exports one isolated candidate genotype as VCF 4.2 with verified CHROM/POS/REF/ALT/GT/PL, explicit experimental metadata and absent QUAL/FILTER/INFO/GQ/DP/AD. Filters are not asserted PASS. Original component comparison plus independent HTSJDK/GATK reading establishes the stated field/interoperability scope, not full caller equivalence. See EXPERIMENTAL-VCF.md; upstream command classifications do not change.


## BAM/FASTA experimental bridge checkpoint (milestone 76)

A developer example now reads bounded BAM plus indexed/audited plain FASTA and reaches the single-site experimental VCF pipeline for explicit exact-span unpaired reads. Full-scan selection, MAPQ/BQ limits, absent-BI/BD Q45 defaults, PCR-disabled preparation and fixed pruning are explicit; unsupported overlap/clipping and complex cases fail. See BAM-EXPERIMENTAL-VCF.md. This adds no complete upstream command or general caller compatibility.


## Audited BAI/CSI experimental VCF (milestone 77)

The BAM/FASTA example now offers `--indexed-audit`: actual native BAI/CSI interval queries are checked against all decoded overlapping full-scan records before output. Missing/ambiguous/stale or corrupt indexes reject; no fallback or speedup claim. Exact-span unpaired/single-site restrictions remain. See [BAM-INDEXED-VCF.md](BAM-INDEXED-VCF.md) for bounded audit semantics and verification; no additional upstream command is counted.


Milestone 78 adds opt-in [single-M partial-read clipping](BAM-PARTIAL-VCF.md) to the experimental BAM bridge, combinable with audited BAI/CSI. Default exact-span behavior and all general-caller limitations remain; partial indels/pairing and short retained evidence reject explicitly. No new upstream command is counted.


Milestone 79 adds a separate `--partial-indel` opt-in for [retained internal short indels](BAM-INDEL-VCF.md), preserving at least one aligned base on both sides. Cuts touching/removing gap flanks reject; prior single-M mode and all complete-caller limitations remain.


Milestone 80 adds an independent [known-pair overlap quality component](FRAGMENT-QUALITY.md) for single-M alignments. Original base/indel quality behavior is verified on explicit mate pairs; no BAM pairing or caller integration is enabled, and existing paired-read rejection remains.


Milestone 81 provides a separate [strict BAM fragment diagnostic](BAM-FRAGMENTS.md): per-RG name grouping, reciprocal metadata guards and interval/index audits. It does not enable paired reads in the caller or invoke overlap-quality adjustment.


Milestone 82 connects the bounded components through an [explicit exact-span paired VCF option](BAM-PAIRED-VCF.md). It requires complete single-M pairs, rejects other paired scenarios and leaves default calling unchanged; this is not complete paired HaplotypeCaller behavior.


Milestone 83 adds a separate [partial-region paired option](BAM-PARTIAL-PAIRED-VCF.md) for adapter-free single-M mates that both remain valid and overlap after clipping. It follows the verified clip-sort-adjust sequence, rejects outside/incomplete mates and leaves earlier modes unchanged.


Milestone 84 connects a [restricted whole-contig multi-region SNP experiment](BAM-MULTI-REGION.md). Multiple distant sites in separate active cores can be emitted together; duplicate, padding-owned or uncovered admitted mismatches reject the entire output. No new upstream command is counted as complete; within-region multiple variants, full caller semantics and general noisy inputs remain unsupported.


Milestone 85 adds [opt-in multiple SNPs within one active core](REGIONAL-SNPS.md). Site maps reuse full regional haplotype likelihoods; ambiguous/multi-allelic/non-SNP events and reads not covering all regional sites reject. Default one-site constraints, ownership and complete mismatch coverage remain. Validation is original-component comparison, not full HaplotypeCaller equivalence or a new complete command.


Milestone 86 adds [full HaplotypeCaller command comparisons](HAPLOTYPECALLER-E2E.md), separate from prior component probes. Optional fixed Q45 symmetric likelihood processing resolves measured PL gaps; controlled GT/PL match all tested records, while default PCR-dependent PL differences and missing confidence/annotations remain. Raw default behavior, strict rejection, native BAI/CSI scope and partial-command classification remain unchanged.


Milestone 87 adds an [explicit read-oriented PCR quality model](PCR-ERROR-MODEL.md), with original repeat/unit/quality-array comparisons and actual HC default/controlled command reports. The prior PCR residual is repaired; a distinct default k-setting-sensitive boundary residual and long-repeat rejection remain. PairHMM recursion, existing refusal bounds, sparse-output limitations and partial command classification are unchanged.

Milestone 88: mixed SNP/short-indel calling remains blocked; joint assembly evidence and actual original command comparisons are documented in MIXED-EVENT-ACCEPTANCE.md. No production option or default changed; normalized overlapping-event acceptance is unverified.

Milestone 89 adds experimental disjoint mixed-event diagnostic components (`--mixed-events`), not a mixed BAM caller. See MIXED-EVENT-MAPPING.md for per-field full-command differences, normalized overlap refusal and the multiallelic boundary blocker. Existing defaults remain unchanged.

Milestone 90: actual full-command traces locate mixed PL preparation/normalization differences; bounded GQ/AD diagnostics are opt-in with `--mixed-events --annotations`. See MIXED-PL-TRACE.md. Mixed BAM-to-VCF remains refused, with no default changes.

Milestone 91 provides an independent **test-only** BAM mixed-candidate audit. The release gate fails on two controlled repeat-insertion PL differences; no public mixed-calling opt-in is enabled. See INDEPENDENT-MIXED-AUDIT.md for scope, negative cases and reproduction.

Milestone 92 traces the two residual PL failures to differing candidate-window lengths and PairHMM initialization, not a rounding implementation bug. No tolerance or public mixed opt-in is added. See MIXED-ROUNDING-ROOT.md for exact-stage and rounding-boundary evidence.

Milestone 93 adds event-aware post-assembly windows to the independent test adapter, using original SNP/indel/STR padding semantics. The historical broad-window audit remains reproducible; production defaults and BAI/CSI are unchanged. See EVENT-WINDOW.md and event-window-verification.json for strict full-command and direct-trimmer evidence, explicit input refusals and remaining activity/read-trimming gaps. This is not a public mixed caller.

Milestone 94 adds a test-only, independent SNP activity/attachment path for varied-span unpaired reads and one or two active cores. It verifies two-stage clipping and strict complete-command output on bounded synthetic fixtures; unsupported ownership and evidence cases fail. Existing mixed-indel audit/default commands and BAI/CSI are unchanged. See ACTIVITY-ATTACHMENT.md and activity-attachment-verification.json.

Milestone 95 adds a separate test-only short-indel activity/attachment path for varied-span unpaired reads, one or two unambiguously owned active cores, and nonoverlapping SNP-plus-indel events. Original activity probabilities, two-stage clipping and complete-command fields are checked independently; unsupported ownership, gap cuts and merging remain refused. See INDEL-ACTIVITY-ATTACHMENT.md and indel-activity-verification.json. Production defaults and BAI/CSI remain unchanged.

Milestone 96 introduces a separate SNP-only overlapping-padding ownership audit. Shared reads and identical projected-candidate deduplication are checked against original full commands; mixed/indel overlap, normalization ownership shifts and endpoint recovery gaps remain refused. See OVERLAP-OWNERSHIP.md and the current STATUS.md; milestone 91/92 PL failures are historical, resolved by milestone 93 in the newer trimmed path. No production command/default changes.

Milestone 97 validates local biallelic short indels in two overlapping padded
regions with shared reference reads, without candidate merging. The test adapter
checks projected event identity and rejects anchor/normalization changes. This
is not a public calling command; see [scope and evidence](INDEL-OWNERSHIP.md).

Milestone 98 adds explicit experimental disjoint-gap clipping; public commands
and defaults are unchanged. Touching cuts, owner shifts and indel merges remain
refused. See [scope](BOUNDARY-OWNERSHIP.md) and [release gates](CALLER-RELEASE-GATES.md).

Milestone 99 verifies BAI/CSI versus full scan directly in the bounded combined
caller for whole-contig interval unions only. Mandatory scan audit, no speedup;
partial domains remain refused. No public command enabled. See
[scope](CALLER-INDEX-INVARIANCE.md) and [release gates](CALLER-RELEASE-GATES.md).

Milestone 100 adds an explicit test-only quiet contiguous domain with complete
retained evidence and inactive endpoint guards. BAI/CSI and scan comparisons
cover merged adjacent/overlapping requests; independently partitioned calls and
general interval semantics remain blocked. Defaults and public commands unchanged.
See [scope](QUIET-INTERVALS.md) and [release gates](CALLER-RELEASE-GATES.md).

Milestone 101 adds test-only padded external read evidence while computing activity
only within the quiet contiguous request. Stock GATK attachment diagnostics and
VCF fields are compared with scan/BAI/CSI. Outside-domain variation and general
intervals remain blocked; see [scope](PADDED-READS.md). Defaults unchanged.

Milestone 102 validates two disconnected quiet domains in the bounded test caller,
with independent activity and scan/BAI/CSI comparisons. Joint/separate equivalence
is checked only in the admitted subset; original whole-contig differences are
reported explicitly. General intervals remain blocked. See [scope](DISCONNECTED-INTERVALS.md).

Milestone 103 validates reference-identical reads shared across overlapping padded
ranges of two quiet requests. Physical index chunk repetition is distinguished
from genuine record multiplicity; nonreference sharing and changed ownership
remain refused. Defaults unchanged; see [scope](SHARED-DOMAINS.md).

### Milestone 104: shared SNP admission (test path only)

One shared SNP locus is admitted under an explicit ignored-test option only when uniquely owned and removed before assembly from all nonowner active padded regions. Original full-command target fields and intermediate evidence are compared; remaining shared-variant and general interval cases are not established. [Evidence and limits](SHARED-SNP.md). This is not a newly supported public GATK command.

### Milestone 105: shared one-base indel and caller-entry reassessment

A separate ignored-test option validates uniquely owned, unshifted shared one-base insertions/deletions and pre-assembly removal from nonowner padding. [Evidence and limits](SHARED-INDEL.md). The [user milestone](EXPERIMENTAL-CALLER-MILESTONE.md) remains blocked, including an actual trace/VCF I/O atomicity failure. This is not a new public command or a generally usable caller.

### Milestone 106: output safety in the ownership test entry

The test entry now uses a same-parent, no-clobber staged writer with ordinary-error rollback. This changes unsafe overwrite behavior into explicit refusal. It fixes the earlier partial-trace I/O witness without changing numerical calling results or public tools. [Limits](OUTPUT-PUBLICATION.md) distinguish normal rollback from crash/concurrency/cleanup-failure guarantees. No caller command is added.

## Milestone 107 — shared bounded calling API

The independent ownership calling test now delegates to `bounded_caller::call` with typed configuration; event ownership/window helpers are library code. This is a research API, not a newly registered tool or broader calling compatibility claim. Fresh synthetic same-input comparisons and preserved historical regressions are documented in [SHARED-CALLER.md](SHARED-CALLER.md). All public command registrations and defaults remain unchanged.

## Milestone 108 update

`Config.inactive` is an explicit typed policy; `Reject` preserves the old behavior. `CoveredReference` admits only the fully covered single-domain, exact-reference, zero-activity subset documented in [INACTIVE-CALLER.md](INACTIVE-CALLER.md). Empty BAM, uncovered/low-depth domains and general inactive-domain semantics remain unsupported. No command is opened, no reference format or M5 handling is changed, and all seven release gates have not passed together.

## Milestone 109: interval validation without expansion

The existing quiet contiguous single-domain subset is verified for equivalent request unions and independently checked exact-read-edge intervals, with native scan/BAI/CSI consistency and request-domain activity traces. Unsupported boundaries and invalid coordinates remain rejected. This is scoped gate-4 evidence, not general interval support or CLI approval; all implementation/default/reference/M5 behavior is unchanged. See [scope and evidence](INTERVAL-ACCEPTANCE.md).

## SelectVariants indel length bounds — 2026-11-24

The real CLI supports `--min-indel-size` and `--max-indel-size` using inclusive per-ALT length differences on INDEL/MIXED records. Any out-of-range ALT rejects the whole record; non-INDEL/non-MIXED types bypass these bounds. Defaults0 and2147483647, signed32-bit inputs, original negative/inverted-bound semantics are verified. Existing mandatory index/provenance flags, sorted-sample, header preservation, resource and format limits remain. See [SELECT-INDEL-SIZE.md](SELECT-INDEL-SIZE.md) and its36 CLI comparisons/12 guards.

## SelectVariants NON_REF type selection

`--ignore-non-ref-in-types [true|false]` now matches pinned type-only selection for `<NON_REF>` and `<*>`, without removing ALT or changing AC/AN/AF/GT. Default false, cardinality and indel bounds remain unchanged. 64 exact CLI data-row comparisons and nine protection cases pass; sample subsetting remains unsupported. [Evidence and usage](SELECT-NONREF-TYPES.md).

## Formal SelectVariants sample subsetting (current limited support)

Supersedes historical statements that all sample subsetting is unsupported: `-sn`/`--sample-name` supports a proper subset of 2–3 sorted samples, plain diploid biallelic SNP VCF, GT/DP and AC/AF/AN/DP only. Counts and depth are recomputed; keep-original-ac/dp flags preserve existing values. Unknown fields and broader shapes reject, including late/unselected malformed genotypes.43 complete CLI row/header comparisons and37 guards pass. [Contract and evidence](SELECT-SAMPLE-SUBSET.md).

## Selected-sample AD/GQ/PL extension

The bounded `-sn` path now accepts declared GT/AD/DP/GQ/PL, reorders present fields, trims missing values and caps GQ at99 as the original writer does. AD/PL retain original values, including non-normalized PL.26 complete CLI comparisons and36 guards pass; previous GT/DP evidence remains valid. All other sample/allele/INFO limits remain. [Evidence and usage](SELECT-SUBSET-FORMAT.md).

## Larger bounded SelectVariants subsets

`-sn` now supports2–128 input samples,1–127 selected as a proper subset, and arbitrary input/request order with sorted output. Existing field/allele bounds remain. AF formatting reuses the pinned-compatible helper;17 CLI comparisons cover32,832 rows, including everyAC/AN pair through254.20 refusal/output guards pass. [Current contract](SELECT-SUBSET-COHORT.md).

## Retained two-ALT SelectVariants sample subsets

The existing2–128-sample proper-subset path accepts ordinary SNPs with one or two distinct ALT, preserving original ALT and GT/AD/PL indices while recomputing per-ALT AC/AF.24 full CLI comparisons/244 rows and38 guards pass. `--remove-unused-alternates` remains refused; two separate original diagnostics demonstrate GT/AD/PL remapping and GQ changes. Other field/resource bounds remain. [Evidence](SELECT-SUBSET-MULTIALLELIC.md).

## Biallelic sample-subset FORMAT/FT

FT is supported on biallelic records: filtered genotypes remain in output but are excluded from AC/AN/AF/DP; eligible missing/zero depth and conditional FT/PASS output match original. Number=1 header repair and standard Number=. preservation are independently verified.27 full CLI comparisons/270 rows and26 guards pass. Multiallelic FT and optional no-call/ALT transformations still reject. [Evidence](SELECT-SUBSET-FT.md).

## Bounded unused-ALT removal

`--remove-unused-alternates [true|false]` now supports fully called selected GT, without FT, in existing one/two-ALT SNP subsets. GT/AD/PL and original counts project correctly, including PL normalization/GQ semantics and REF-only records.30 complete CLI comparisons/261 rows and22 guards pass. Partial/no-call selected GT and FT combinations remain rejected; default false retains existing behavior. [Evidence](SELECT-SUBSET-REMOVE-ALT.md).

## Filtered-GT conversion (2026-11-24)

`SelectVariants --set-filtered-gt-to-nocall` is verified for existing biallelic proper sample subsets. Preserves evidence/phase, conditional no-call count semantics and depth fallback. 32 CLI comparisons, 384 rows and 34 guards; see [exact boundaries and evidence](SELECT-SUBSET-NOCALL.md). Multiallelic conversion, stars, no ALT and conversion plus unused-ALT removal remain rejected. Default and pending BAM/joint integrations unchanged.

## SelectVariants combined subset options (2026-11-24)

FT and no-call conversion now support both one/two-ALT SNPs and unused-ALT removal, including partial/no-call GT. Retention uses pre-conversion selected GT, whereas counts exclude filtered evidence. 72 full CLI comparisons / 936 rows and 34 guards pass; [current exact contract](SELECT-SUBSET-COMBINATIONS.md) supersedes earlier combination refusals. Stars, third ALT and unverified schema remain rejected. Pending BAM/joint integrations unchanged.

## Compressed SelectVariants sample subsets (2026-11-24)

Indexed standard BGZF input and plain/BGZF output now work for the existing sample/FT/no-call/removal contract. 17 full comparisons, 15,300 rows and 21 guards; native input/output TBI interoperates with original GATK. [Workflow and exact boundaries](SELECT-SUBSET-BGZF.md). Full scan with structural TBI checks only, no data-association proof or interval options; this supersedes the earlier sample-path plain-only restriction.

## SelectVariants interval union (2026-11-24)

Repeated `-L`/`--intervals` literal contigs or closed ranges now work with plain/BGZF input and existing sample transformations. Full scan; structurally validated TBI or supported plain IDX required, not arbitrary stale-index detection. 40 exact data comparisons, 20 matching sample-subset headers, 20 explicit site-header differences, 25 guards. [Exact bounds and evidence](SELECT-INTERVALS.md). Interval files, padding, exclusion/intersection remain unsupported.

## SelectVariants interval files/exclusions (2026-11-24)

Local BED3–6 and bounded interval_list work with -L/-XL coordinate subtraction, including exclusion-only and existing sample/BGZF paths. Standard interval-mode AC/AF/AN/DP metadata now matches original tested definitions. 60 new plus 40 previous full-header/data comparisons pass. [Exact scope and provenance](SELECT-INTERVAL-FILES.md). Padding/intersection, arbitrary schema and random access remain unsupported; index identity is not certified.

## Allele-specific AD table export — 2026-11-24

`-ASGF AD -SMA` now emits reference/selected-ALT depth pairs; ordinary `-GF AD` remains unchanged. This supersedes the historical blanket ASGF rejection above only for the documented AD slice. [Commands, exact scope and pipeline header-order difference](TABLE-ALLELE-DEPTH.md). No new variant-calling/BAM entry.

## Ordered local VCF workflow — 2026-11-24

SelectVariants sample-subset and interval paths now sort metadata using Java UTF-16 text order, preserving contig declaration order. Other site-only selection paths are unchanged. [VCF-WORKFLOW.md](VCF-WORKFLOW.md) records exact full ordered VCF and final TSV checks, superseding the metadata-order difference in the preceding table workflow fixture. This does not assert arbitrary header normalization, duplicate-definition reconciliation or untested writer options.

## Rust-only workflow extension

`RustVcfWorkflow` directly composes the bounded VCF select/index/validate/table implementations, with Linux no-replace directory publication. It is not an additional upstream tool covered by the inventory. See [contract and original comparisons](NATIVE-VCF-WORKFLOW.md).

## VariantFiltration filter policies

The three scalar policies `--invalidate-previous-filters`, `--missing-values-evaluate-as-failing` and `--invert-filter-expression` now compose with existing filters. See [contract and original evidence](FILTRATION-POLICIES.md); this does not implement general JEXL.

## Optional native workflow hard filtering

RustVcfWorkflow accepts paired filters and explicit policies after selection, with unchanged no-filter behavior and publication guarantees. [Complete VCF and TSV evidence](WORKFLOW-FILTERING.md) separates matched outputs from remaining table FILTER-tag ordering differences. VariantFiltration now shares the verified metadata ordering rule.

## Pinned table FILTER enumeration

VariantsToTable now reproduces measured JDK21/HTSJDK5 linked-bucket enumeration instead of lexical tag sorting, resolving all four recorded workflow TSV differences. ASCII/4096-token bounds and collision/tree refusals are explicit. See [evidence and compatibility limits](FILTER-ENUMERATION.md).

## Bounded genotype FT filtering

VariantFiltration now supports named DP/GQ integer comparisons and `isHet == 1` for one-ALT SNP GT/DP/GQ/FT input, plus independent inversion and missing-value semantics. The [complete original chain and limits](GENOTYPE-FILTRATION.md) distinguish this from arbitrary genotype JEXL and unchanged SelectVariants scope.

## Genotype AD/PL payloads and native integration

Bounded genotype filtering now preserves standard biallelic AD/PL and can precede selection/no-call inside RustVcfWorkflow. [Actual field semantics, stage order and acceptance](GENOTYPE-ARRAYS-WORKFLOW.md) supersede the earlier four-field restriction; no array expressions or multiallelic/indel expansion.

## Final VCF short-indel sample subsets

The existing SNP sample subset path also accepts biallelic anchored concrete 1–20-base insertion/deletion records. Native selection/index/REF+count validation/table and optional scalar site filtration are original-verified. No indel genotype filtration or unused-ALT removal; other schema limits remain. [Scope and evidence](SHORT-INDEL-WORKFLOW.md). This is final-VCF processing, not BAM indel calling.

## Short-indel FT and no-call

Bounded biallelic anchored 1–20-base indels now support genotype DP/GQ/isHet filtering, FT retention and subsequent no-call/subset/table in the native workflow. Full outputs and failure protection are original-verified. Indel unused-ALT removal and multiallelic genotype filtering remain rejected. [Contract and evidence](SHORT-INDEL-GENOTYPES.md).

## Short-indel unused-ALT projection

SelectVariants now permits removal on existing bounded biallelic short indels; complete original comparisons cover REF-only, FT/no-call, partial calls, original counts and deletion overlap. RustVcfWorkflow accepts explicit `--remove-unused-alternates true|false` without changing defaults or validation. [Current contract](SHORT-INDEL-ALT-REMOVAL.md).

## Two-ALT short-indel default subsets

Bounded concrete two-ALT records with prefix-anchored short indels and optional single padded SNP now support ALT-retaining sample subsets and native reference validation/table workflows. GT/AD/PL order, FT/no-call and original counts match pinned original comparisons. Trimming and genotype filtration of two-ALT indels remain refused. [Exact scope](TWO-ALT-INDEL-SUBSETS.md).

## Two-ALT indel trimming

The existing bounded two-ALT shape now supports used-ALT projection followed by original-equivalent suffix/prefix trimming and POS changes. REF-only preserves span; input-overlap intervals and output indexing are verified. Coordinate-shift-induced descending output explicitly fails rather than sorting. [Scope and evidence](TWO-ALT-INDEL-TRIMMING.md).

## Stable output ordering after trimming

Actual trimming-induced POS changes now use dictionary/POS stable ordering within the existing output budget, capped at 100000 pending window records and 10000 dictionary contigs; total records are instead constrained by the unchanged 64 MiB output budget. Unsorted input, dictionary disagreement and excess resources reject. Complete VCF, original Tabix interval queries and TSV workflows match pinned GATK. [Original ordering evidence](TRIM-COORDINATE-ORDER.md) and [current window bounds](TRIM-WINDOW-REORDER.md).


## Explicit plain SelectVariants disk streaming

`--rust-stream-output true` is a Linux Rust extension for new ordinary `.vcf` or BGZF `.vcf.gz` outputs, plain input, no intervals or ALT removal. It stages bounded header/record buffers on disk and atomically publishes without replacement after complete traversal; default and other stages remain unchanged. Verified 250000 synthetic records and 77278621 output bytes against the complete original VCF, plus Tabix, late input/write failure and destination races. Line/header limits remain explicit. [Scope and evidence](SELECT-STREAM.md).


Streaming BGZF output uses bounded native block encoding and the same no-replace staging. Native index size limits remain, and no index is published with the VCF. [BGZF evidence and exact scope](SELECT-STREAM-BGZF.md).


Native IndexFeatureFile now streams BGZF source decoding and record offsets, removing the previous 64 MiB source caps while retaining index/dictionary/coordinate budgets. It refuses pre-existing destinations and uses exact disk-backed source comparison before no-replace publication. [Acceptance and limitations](INDEX-STREAM.md).


ValidateVariants now streams its driving plain/BGZF VCF via bounded lines (1 MiB) and metadata (8 MiB), removing the old total decoded-input cap. Known-site/reference budgets remain independent. The 250000-record input validates, but wide VariantsToTable output still exceeds its unchanged 64 MiB budget. [Scope and acceptance](VALIDATE-STREAM.md).


VariantsToTable `--rust-stream-output true` adds Linux no-replace staged plain TSV output, preserving the existing renderer while buffering one bounded record group. Input is incremental plain/BGZF with 1 MiB line and 8 MiB metadata caps; 128 samples, 1024 fields and 64 MiB expanded header/record group bounds remain. Full 69777880-byte original TSV matches; default whole-table limit and workflow option propagation remain unchanged. [Acceptance and scope](TABLE-STREAM.md).
