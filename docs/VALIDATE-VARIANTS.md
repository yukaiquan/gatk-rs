# Bounded local ValidateVariants

**Driving-input update:** [streaming validation](VALIDATE-STREAM.md) replaces its former total 64 MiB cap with bounded lines/metadata. Known-site resource limits remain unchanged.

This independent CLI checks REF, known-site IDs, ALT usage and chromosome counts after local VCF processing. It is not a full VCF schema validator or a complete GATK replacement. With `-R`, REF checking is enabled by default; `--dbsnp` enables the bounded local IDS mode below. Without a reference, explicitly exclude REF; without either reference or known sites, retain explicit REF/IDS exclusions:

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust ValidateVariants -V selected.vcf -R reference.fa
# reference.fa.fai and reference.dict must exist and match reference.fa.
# Or deliberately validate only ALT usage / chromosome counts:
./target/debug/gatk-rust ValidateVariants -V selected.vcf -Xtype REF -Xtype IDS
# For standard BGZF: first create its adjacent native TBI, if absent.
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -Xtype REF -Xtype IDS
```

The validator itself writes no files. Success exits 0 with empty stdout and a bounded-scope stderr summary. Tested semantic REF/ALLELES/CHR_COUNTS failures exit 2, identify category and locus. Unsupported CLI exits 1; malformed input can exit 3. Java log wording, timing and full exception parity are not reproduced. Unrestricted known-site schemas/scale, gVCF, intervals, output, warn mode, and excluding every category are rejected. REF, IDS, ALLELES and CHR_COUNTS may be individually excluded, but at least one available category must remain enabled. Missing dbSNP is reported in the success summary; IDS is not claimed unless a known-site resource is supplied and IDS is enabled. `--do-not-validate-filtered-records [true|false]` skips semantic checks for filtered sites, but not format/scope guards.

## Exact scope

- Local plain VCF 4.0–4.2 or standard BGZF with structurally validated adjacent TBI. Full scan, not random access. No guarantee that a structurally valid index matches its data. No ordinary gzip/BCF/remote input/CSI. Decoded input budget 64 MiB; at most 128 uniquely named samples.
- Concrete uppercase A/C/G/T/N alleles, zero to two ALT, each at most 1000 bases. SNP and simple insertion/deletion cases tested. No star, symbolic allele or gVCF placeholder.
- Sample records require declared GT, GT-first unique fields from GT/FT/DP/AD/GQ/PL, explicit diploid GT, including phased, partial and no-call. FT supports PASS, dot or simple filter identifiers. Site-only and header-only inputs supported.
- ALLELES requires every ALT to occur in some called allele, including partial and FT-filtered genotypes. Site-only records skip this check.
- CHR_COUNTS checks present AC/AF cardinality; present AC and AN values must match called chromosomes in unfiltered genotypes. Partial called alleles count; filtered GT does not. Missing annotations are allowed. Site-only input checks cardinality but has no genotype counts to compare.
- As in the pinned original, AF value consistency with AC/AN is **not checked**. DP/AD/GQ/PL and unrelated INFO values are not semantically validated. Passing this command does not certify those fields, all header declarations or unrestricted reference formats. Canonical nonnegative integer AC/AN is required where counts are compared.

## Reproducible evidence

```sh
python3 scripts/validate_variants_audit.py --out tests/work/validate-fresh
```

Requires the pinned GATK 4.7.0.0 jar at `upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar`; its SHA256 is asserted. Java is an audit oracle only: Rust subprocesses run with empty PATH. Fixtures are generated ordinary synthetic records, with no biological sample or downloaded dataset. A new output directory is required. `--reuse` may reuse prior original cases only after matching their input hashes/arguments; compressed and pipeline oracle runs are still executed.

[Recorded evidence](validate-variants-results.json): 24 plain cases match original exit, empty stdout and semantic failure category; four compressed cases match exits/stdout. The actual Rust SelectVariants sample selection plus ALT removal → BGZF → native IndexFeatureFile → ValidateVariants chain succeeds; original ValidateVariants accepts that same Rust product. Nineteen rejection guards verify no file changes, including existing output sentinel, missing/bad index and corrupt final compressed block. A late semantic error is separately covered in the 24-case group. Full original stderr is retained as evidence, not claimed identical.

Reference behavior was checked against GATK ValidateVariants and bundled HTSJDK VariantContext. No copied upstream tests/data or new dependency. See NOTICE for Apache-2.0/MIT attribution. Pending BAM/joint integrations are unchanged.

[Regression summary](validate-variants-regression.json): ten existing SelectVariants audits rerun successfully, plus 487 Rust tests (six ignored), strict Clippy and formatting checks.

## Local FASTA REF milestone (historical evidence; IDS added below)

`-R` / `--reference` reuses the existing audited plain `.fa/.fasta/.fna` reader. Adjacent `.fai` and stem `.dict` are required, checked against actual FASTA layout, sequence lengths/order and optional M5. It audits the complete reference before random-access fetches, so startup cost scales with reference size. Existing reader budgets remain: metadata 8 MiB, lines 1 MiB, at most 100,000 contigs with positive signed-32-bit lengths. No compressed FASTA, automatic sidecar creation, remote reference or bypass of dictionary validation. No new dependency.

REF is compared over its complete length, across wrapped lines. Lowercase FASTA is uppercased and IUPAC ambiguities normalize to N, matching tested original behavior. VCF REF remains limited to uppercase A/C/G/T/N. Any declared VCF contig must have a positive length matching the reference; missing VCF contig declarations and reordering are tested. Quoted/incomplete metadata and declarations of absent contigs remain outside this strict slice. Record contigs must be present; a REF span beyond the reference exits 3. With `-R`, dictionary/layout validation and record-span checks remain active even when REF comparison is excluded. Filtered-site skipping skips REF/ALT/count checks after supported-shape validation.

[Reference evidence](validate-reference-results.json) records 38 original executions: 36 cases match exits and empty stdout, including multi-base REF, contig ends, multiple contigs, unknown contig, dictionary mismatch, missing/corrupt sidecars, missing AC/AN, explicit REF exclusion, filtered boundary, header-only and BGZF. REF mismatches additionally assert the Rust category/locus diagnostic. Every case checks unchanged input/sidecar files. A real Rust SelectVariants → BGZF → native TBI → reference validation product is also accepted by original GATK 4.7.0.0.

Two deliberate pre-existing stricter CLI decisions remain explicit: original without `-R` and without exclusions warns and succeeds on the valid fixture; Rust exits 1 until REF/IDS are explicitly excluded. Original accepts excluding every category, while Rust exits 1. Missing `-R` is different from a supplied missing FASTA: both implementations reject the latter even with `-Xtype REF`. REF correctness does not imply dbSNP identity validation, gVCF validation or validation of all INFO/FORMAT schemas. Full diagnostic text parity is not claimed.

Reproduce with `python3 scripts/validate_reference_audit.py --out tests/work/reference-fresh`. The original jar is hash-locked, synthetic inputs are generated locally, and all Rust runtime calls use empty PATH. `--reuse` checks fixture hashes before reusing recorded original cases. The oracle needs Java; the Rust command does not.

## Bounded local known-site IDS validation

```sh
# known.vcf.gz is a local, sites-only standard BGZF VCF in the bounded schema.
./target/debug/gatk-rust IndexFeatureFile -I known.vcf.gz
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -R reference.fa --dbsnp known.vcf.gz
# IDS + ALT/count checking without a reference:
./target/debug/gatk-rust ValidateVariants -V selected.vcf --dbsnp known.vcf.gz -Xtype REF
```

`--dbsnp` accepts exactly one local indexed resource. Standard BGZF requires adjacent TBI; plain VCF requires a supported pre-existing Tribble `.idx`. Native IndexFeatureFile creates TBI only, so a completely Rust workflow uses BGZF resources. Missing/bad indexes fail even with `-Xtype IDS`. No download or real dbSNP database is bundled or tested. Resource bytes are completely decoded/parsed before query validation. This uses a full scan into an in-memory overlap structure, **not indexed seeking**. Structural index checks and available plain-index record counts do not prove index/data identity. Stale-but-structurally-valid index equivalence to Java indexed retrieval is not guaranteed.

The resource must be sites-only VCF 4.0–4.2, with positive declared contig lengths covering each record, at most two concrete uppercase ALT and alleles no longer than 1000 bases. No symbolic/star/gVCF, INFO/END spans, samples or unsupported reference metadata. Matching declared contig lengths are required between input/resource, and all resource contigs must match a supplied reference dictionary. The resource is not itself subjected to REF or chromosome-count validation; its allele sequences do not determine an ID match. Supplying a resource never changes FASTA checks on the driving VCF.

Limits: 64 MiB decoded resource, 100,000 resource records, 4096 ASCII ID bytes and 128 nonempty semicolon-separated ID tokens per record; 1,000,000 candidate overlap inspections per invocation. Existing driving-input budgets remain. Resource records are ordered in memory and queried using start positions and prefix maximum ends, so an earlier long record is still considered past later short records. IDS-enabled driving records with INFO/END are rejected rather than assigned guessed spans. IDs outside this bounded syntax are rejected; arbitrary database schema validation is not claimed.

Exact pinned semantics:

- Collect the union of semicolon-separated IDs from **all overlapping** known records on the same contig; overlap is the full REF span, not just identical POS. Repeated resource records and IDs are allowed.
- Resource FILTER and REF/ALT equality do not select matches. This checks rsID membership at an overlapping location, not biological variant identity.
- Only driving ID tokens starting with case-sensitive lowercase `rs` are checked. Dot, custom IDs and uppercase `RS` do not create IDS failures. Every checked token must be in the union.
- With no overlapping records the union is empty and original GATK skips IDS; Rust follows it. An overlapping resource with ID dot contributes `.` to a nonempty union, so an unmatched driving `rs` then fails. Thus passing IDS does **not** certify that every input site exists in the resource.
- `-Xtype IDS` disables membership comparison; supplied resource format/index checks remain. Existing filtered-site skipping is retained.

[IDS evidence](validate-ids-results.json): 35 original CLI comparisons match exit and empty stdout, with IDS category/locus assertions on semantic failures. Cases include missing/nonmatching/multiple IDs, same-position multiple resources, earlier long overlaps past short nonoverlaps, differing alleles, filtered records, different contigs, plain/standard-BGZF resources, compressed driving input, default REF/AC/AN combination, missing/broken indexes and explicit exclusions. Ten independent rejection/no-file-change guards cover unsupported resource shapes, late record/trailer damage, duplicate resource argument, dictionary mismatch and a pre-existing output sentinel.

The actual pipeline selects a sample in Rust, writes BGZF, creates TBI natively, then performs REF/IDS/ALLELES/CHR_COUNTS validation. The original accepts the same Rust output. All runtime Rust calls use empty PATH; Java is only the pinned oracle. Reproduce: `python3 scripts/validate_ids_audit.py --out tests/work/ids-fresh`. Only ordinary synthetic fixtures are generated. [Regression summary](validate-ids-regression.json) records prior validation, REF and SelectVariants checks. GATK Apache-2.0 / HTSJDK MIT attribution remains in NOTICE; no dependency added. No BAM/joint entry was changed.
