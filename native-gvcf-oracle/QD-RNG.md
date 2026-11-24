# Isolated high-QD shared random stream — 2026-11-24

Based on private maind729d91. This milestone implements an independently executable QD stream component and verifies its consumption order. **Native high-QD admission remains closed.** The production/developer calling paths still reject QD>=35 before publishing a VCF. No general multi-site Rust calling command is introduced.

## Implemented component

[qd_rng.rs](qd_rng.rs) maintains one explicitly owned stream, seeded once with the pinned GATK default47382911. It implements the documented48-bit Java Random recurrence, double generation and polar Gaussian sampling with a cached second value. A high-QD adjustment uses30+3×Gaussian; ordinary raw QD below35 returns unchanged. There are no stored expected-output tables or per-row resets. Invalid/nonfinite/out-of-budget component input is rejected before state advancement. The diagnostic numeric input budget is finite0..1000000.

[qd_stream_dev](../examples/qd_stream_dev.rs) is an stdin/stdout diagnostic, not a variant caller or VCF publisher. Numeric input exercises the component; `SKIP`, `ERROR` and `RESET` exercise no-annotation, validation failure and explicit command-start reset respectively. It reuses the existing bounded Java-style two-decimal formatter, including raw34.995→display35.00 without a draw. Only formatter visibility changes in the existing code; native annotation behavior is unchanged.

## Independent original component evidence

The [harness](verify_qd_rng.py) calls the original pinned `QualByDepth.fixTooHighQD`, the original annotator for a valid reference-only no-annotation result, and its null-input exception path. It independently resets the original global generator once at each explicitly marked sequence start. Rust runs with empty PATH.

The first sequence reproduces34.99 unchanged,35→25.36, then45→28.73. Inserting no-annotation and error operations between these two adjustments does not change the second value. Explicit resets reproduce the initial sequence; the interleaved tests also exercise reuse of the cached second Gaussian value. The stress sequence contains10000 further high adjustments, interleaved ordinary values, no-annotation operations and errors. In total13778 events match **every formatted output exactly**, including10004 high draws across explicit reset segments. This is not an approximate tolerance comparison.

Raw binary comparison is recorded separately:29 adjusted doubles differ from original Java by one ULP, although their two-decimal values all match. Every differing input index and both raw bit patterns are retained in [evidence](qd-rng-verification.json). Rust uses platform `ln`/`sqrt`; original Java Random specifies StrictMath. The discrepancy is consistent with transcendental rounding differences, but this milestone does not claim a proven first-divergence mathematical operation or bit-exact cross-platform fidelity. Do not erase these differences or treat formatted sample equality as proof for every seed/platform/rounding boundary.

## Actual multi-site original commands

The harness runs three complete original GenotypeGVCFs4.7.0.0 invocations on explicitly **modified diagnostic merged gVCFs**, with different sequences of high-QD, ordinary and legal no-call records:

- high, ordinary, no-call, high, high;
- high, high, high;
- ordinary, no-call, high, ordinary, high, no-call, high.

All three consume the high-QD sequence25.36,28.73,30.97. Ordinary sites report19.05; no-call sites have no output row. Original commands are independently started, so their common first values are command-start state, not an in-command reset.

A separate Rust adapter uses the existing AF/retention core to derive QUAL and no-call decisions independently from the same input PL/AD. One QD stream spans that adapter invocation. It exactly matches original emitted QUAL/QD fields and omitted-site decisions, without consuming Java intermediate values. Twelve emitted records and three no-call positions are checked across15 input records. This is AF/QD adapter verification, **not full final-row compatibility**: other final annotations are outside this adapter. Original complete output rows are recorded for inspection.

Errors in the component test are caught solely to inspect subsequent state. This does not imply an original CLI can continue after an invalid file; no such recovery mode is added.

## Why admission remains closed

There is no newly verified **untouched HaplotypeCaller multi-site high-QD producer pair** in this milestone. The command cases deliberately alter depth/likelihoods to expose random-stream consumption; they are not native producer evidence. Also, raw one-ULP differences remain, and invocation-level sharing across all future Rust caller modules/other random consumers has not been integrated. Replacing the current guard with a new RNG per site would be wrong even though the first sample value matches.

Next concrete work is to localize and resolve StrictMath-level differences or define a rigorously justified formatting contract, then obtain untouched synthetic producer high-QD evidence and thread one invocation state through all participating annotations. Preserve errors, resource limits, no-coverage refusal and transactional output while doing so. Do not expand native admission based only on this diagnostic.

## Regression and reproduction

The harness checks that the existing native positive full row and valid header-only result remain unchanged. High QD still exits2 with no new VCF/temp file; malformed low-confidence input also refuses. Reusing an existing output preserves its bytes. Cargo309 tests pass, six existing ignored; fmt and all-target Clippy with warnings denied pass. Added test counts include shared annotation tests compiled through the new example.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/verify_qd_rng.py --out tests/work/qd-rng-new
printf '34.99\n35\nSKIP\nERROR\n45\n' | target/debug/examples/qd_stream_dev
./scripts/cargo-local test --locked --all-targets
```

Prerequisites are the prior ordinary synthetic `tests/work/distinct-alt/distinct_alt` and `tests/work/lowconf-native/q20-20` fixtures. The harness creates its own modified high-QD inputs. Pinned JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Generated Java classes, JARs, BAMs and temporary VCFs are not committed.

## Sources and licenses

Behavioral references: pinned GATK4.7.0.0 [QualByDepth](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth.java) and [Utils](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/Utils.java), Apache-2.0, with existing notices retained. The RNG is independently authored from the mathematical algorithm contract in the [Java21 Random API specification](https://docs.oracle.com/en/java/javase/21/docs/api/java.base/java/util/Random.html), not copied from OpenJDK implementation source. No JDK implementation is redistributed or linked into Rust; no new crate or real biological dataset is added.
