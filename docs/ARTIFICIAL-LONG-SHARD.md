# Artificial long-reference shard comparison

This milestone establishes a new original-GATK comparison beyond the core
4096/16384-base limits and an independent internal Rust path for exactly this
honest artificial contract. No existing public CLI, producer admission or limit
was changed. No HaplotypeCaller or BAM was run or read.

## New original evidence, not translated expectations

Two artificial contigs have lengths 24000 and 36000. Each independent request
contains a single SNP at absolute position 20041 or 35941. The two input files
have overlapping, unequal positive-depth coverage. Contributor A covers
POS-120..POS+20 with a SNP; reference sample B covers POS-60..POS+59. Thus reference
blocks cross both ends of the nominal POS-20..POS+20 shard window. Inputs are
explicitly labeled `gatkrs-artificial-long-shard`, with no HaplotypeCaller command
or producer impersonation. The nominal window is descriptive: neither program
receives -L and the whole supplied coverage union is preserved.

The original 4.7.0.0 JAR is SHA256 pinned. Fresh CombineGVCFs and GenotypeGVCFs
commands run directly on these inputs and full FAI/dictionary/M5-backed references,
for both input orders. No frozen row or source coordinate was moved. First a
periodic artificial reference was tested, then a deterministic reference varying
across line boundaries and the old size thresholds to better distinguish bad
absolute-offset calculations. One contig uses LF, the other CRLF.

[Evidence](artificial-long-shard-results.json) includes all original commands,
source/reference hashes, full original/Rust data rows and downstream original
consumer results. Eight original merge/final pairs (two reference constructions,
two target contigs, two input orders) match every complete Rust data row. Eight
additional original Genotype runs directly read the Rust merged files and match
the independent original final rows. Each request emits five merged records and
one final record. Outer absent samples remain `./.`, not invented zero-depth data.

The stronger fixture's final Rust version reproduces the exact same file bytes
that passed the consumer run before the final formatting/identifier-validation
cleanup. This was checked independently, not assumed from row equality.

## Internal Rust implementation

`native-gvcf-oracle/artificial_long_shard.rs` takes a shared audited Session, a
contig index and two complete input texts. It validates an exact artificial schema,
all input REF bases at their actual coordinates, dictionary lengths, positive
nonflat evidence, continuous bracketing tracks, one SNP contributor and unique
samples. Bounds: exactly two simple-named ACGT contigs of 20–50 kb, <=1 MiB per
input, <=3 records per source, two diploid samples and depth 1–200. Unsupported
schemas, ALT kinds, missing site evidence, low confidence and high QD reject.

The internal block-union adapter preserves all input record boundaries and reads
new block-start REF bases through the same reference session. It never loads a
whole reference string or reopens the FASTA per request. Genotyping reuses the
existing AF likelihood model, genotype/AD/PL projection, QD and ExcessHet kernels;
no expected-output lookup or Java runtime fallback exists. The internal function
returns both unpublished strings after the session's source-stability postcheck.
The harness publishes them with the existing no-replace pair writer.

Final inference consumes the same strictly validated site evidence used to build
the merged record. This is **not** a new standalone parser for arbitrary merged
files or two newly exposed core CLI commands. The merged and final output headers
truthfully identify artificial Rust producers and the selected contig; header
text is not claimed identical to original GATK. All final data fields match:
CHROM/POS/REF/ALT/QUAL, AC/AF/AN/DP/ExcessHet/MLEAC/MLEAF/QD and both GT/AD/DP/GQ/PL
columns. No MQ/SB/RankSum input evidence is accepted or fabricated.

## Tests and remaining limits

Each reference construction runs all four cases and two identical retries in one
Rust process/session, with empty runtime PATH. Existing Session tests establish
the one-audit invariant; this run reuses that implementation and retained handle.
Each audit checks eight bad requests (late row, unknown source/schema and unsupported
block GT across both target contigs), three reference failures (bad FAI offset,
M5 mismatch and tail truncation) and two overwrite guards. Errors publish no new
request result. Pair publication retains its existing normal-error rollback limits;
it is not crash-atomic across two files. Earlier successful requests remain intact.
Source-change detection retains the documented metadata/race limitations in
[REFERENCE-SESSION.md](REFERENCE-SESSION.md); no identity scan was skipped.

Existing tests: 656 Rust passes, six ignored; all-target and internal-driver
Clippy and formatting pass. Original narrow CLI regressions remain two region
merge/final pairs with 19 guards, and 16 cohort merges/32 finals with 88 guards.

The remaining blockers are actual native producer schemas/annotations, larger or
arbitrary shard structure, more sites/samples, compressed core profiles at these
coordinates, and independent merged-input admission. Old scalar/block limits
cannot simply be lifted without proving those paths. This internal adapter avoids
the short block decoder rather than changing its default contract. It supports
20–50 kb artificial references, not gigabase chromosomes or unrestricted genotyping.
No real biological data, prior rejected experiment, BioTools or other project changed.
Existing Apache-2.0/NOTICE and kernel attribution remain; no new dependency added.

## Reproduce

```sh
python3 scripts/artificial_long_shard_oracle.py --out tests/work/NEW-long-original
python3 scripts/artificial_long_shard_audit.py --oracle tests/work/NEW-long-original --out tests/work/NEW-long-rust
python3 scripts/artificial_long_shard_consumer.py --oracle tests/work/NEW-long-original --rust tests/work/NEW-long-rust
```

Requires the pinned original JAR, Java and the repository's Rust toolchain/cache.
Java runs only original oracles, not Rust inference. Directories must be new.
The current generator uses the stronger threshold-sensitive artificial reference;
its explicit formula and hashes make the source reproducible. Generated artifacts
remain outside version-controlled source.

Follow-up: [independent disk-only genotyping and CSI interoperability](ARTIFICIAL-MERGED-LONG.md) now validate the merged-file handoff separately.
