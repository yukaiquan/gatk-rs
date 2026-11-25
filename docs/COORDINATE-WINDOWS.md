# Coordinate-only window audit

## Actual defect and correction

The existing `src/interval.rs::IntervalSet` already provides core interval normalization; a new planner would duplicate it. Its `resolve` no-exclusion branch returned the original object, leaving padding implicit. Consequently `overlaps` and `ranges` disagreed. For cores `b:10-10,b:14-14`, padding 2, length 100, `ranges` returned the two unpadded points instead of `b:8-16`. Whole-contig ranges retained `i32::MAX` instead of the dictionary length.

The correction reuses the existing exclusion branch's coordinate expansion and `IntervalSet::new` normalization. Successful resolution now materializes padding, clips to known contig bounds, and merges overlapping/adjacent expanded ranges. Re-resolving does not pad again. Different contigs remain isolated; callers choose dictionary traversal order through `ranges(contig)` because this type deliberately has no global ordered iterator.

Only `src/interval.rs` changes production behavior. No Caller, read attachment, reference access, smoothing, event-window, assembly or CLI mode was added or modified. Existing Caller code already clips whole-contig returned ranges itself; no new Caller claim is inferred from this component correction.

## Independent original API comparison

Pinned GATK 4.7.0.0, commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`; the harness checks the local JAR against `docs/upstream-lock.json` before invocation. It invokes only `IntervalUtils.loadIntervals` with `UNION` and `ALL`, a synthetic dictionary and decimal interval strings. Java receives no bases, reference file, reads or variants. The Rust probe directly includes the production `src/interval.rs`; its error adapter does not implement interval logic.

The 10 numeric cases include unsorted/duplicate inputs, adjacent and separated cores, padding-induced merging, both contig ends, whole-contig selection, padding exceeding contig size, and two contigs in nonlexical dictionary order. [Before](coordinate-window-before.json): 3/10 matched. [After](coordinate-window-after.json): 10/10 matched. Records contain the actual coordinate outputs and Rust source hash. These are component comparisons, not full HaplotypeCaller runs.

Source contract: Apache-2.0 Broad Institute [IntervalUtils.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/IntervalUtils.java), `loadIntervals`, `getIntervalsWithFlanks`, `sortAndMergeIntervals`. Expansion precedes final normalization; the dictionary restricts bounds. Existing source attribution and license remain unchanged; the patch adapts the existing Rust code and redistributes no upstream source or JAR.

## Regression and limits

12 `interval::tests` pass, including existing intersection/subtraction tests and three new tests. The membership test enumerates 1,600 combinations against an independent integer membership predicate and checks ranges and overlap predicates agree. Other new checks cover repeat resolution, absent contigs, invalid cores, signed maximum coordinate and overflow refusal. Overflow is tested as the existing strict Rust refusal, not claimed to reproduce Java integer wrapping. Negative padding remains existing clamp-to-zero behavior. No arbitrary coordinate-width extension or new interval mode is introduced. Empty selections and exclusion error policy are unchanged.

Reproduce with retained pinned JAR and standard Rust toolchain (the script uses the workspace toolchain):

```sh
./scripts/cargo-local test --locked --offline --bin gatkrs interval::tests
python3 scripts/coordinate_window_audit.py --out tests/work/new-coordinate-audit --require-match
```

Only targeted coordinate tests run. Full Caller/BAM and biological CLI regression were deliberately not executed under this task's no-payload constraint. This patch corrects the shared resolved geometry, so those downstream consumers remain outside this round's execution evidence. No output publishing, sample/variant processing or previously restricted experiments were exercised.
