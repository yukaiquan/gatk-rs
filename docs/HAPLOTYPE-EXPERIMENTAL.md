# Explicit isolated-SNP HaplotypeCaller experiment

This is **not general HaplotypeCaller compatibility**. The command exposes only
the previously validated `isolated_snp_annotations::call` path. Its arguments
fix `multi=false` and `paired=false`; no paired writer, multi-site integration
or new assembly algorithm is added. Existing internal components are reused.

```sh
cargo build --locked --bin gatkrs
./target/debug/gatkrs HaplotypeCaller --rust-experimental true \
  -R REF.fa -I READS.bam -L chr1:301-750 -ERC GVCF -O NEW.g.vcf \
  --create-output-variant-index false
```

The optional independent [pure-reference block profile](HAPLOTYPE-REFERENCE-EXPERIMENTAL.md) is selected only by `--rust-reference-only true`; it is never a fallback.

Exactly these seven options are required, each once; `--help` describes the general mode and points here.
Unknown options, other reference-confidence modes, omitted opt-in/index disabling,
repeated intervals, other ploidies and ordinary VCF output are rejected. Output
must be new plain `.g.vcf`; there is no compressed output or index creation.
The interval must explicitly name one contig and positive start/end, at most2000.

## Inherited contract, not widened

The [existing isolated producer](ISOLATED-SNP-GVCF.md) and its
[quality-range update](SINGLE-SNP-QUALITY-RANGE.md) still define admission: one
matching ACGT contig up to2000 bases, one sample, bounded explicit quiet interval,
coordinate-sorted unpaired forward/reverse single-M reads, BQ20–40, existing
MAPQ40–60 limits, bounded preparation/activity/assembly, at most128 reads and50
at one start. All reads must satisfy the original containment, informative
allele and SNP-overlap restrictions. At least one allele group needs10 reads
for the implemented RankSum branch. Only one discovered heterozygous biallelic
SNP plus its flanking reference blocks is output. Input FASTA requires the
existing reference sidecars and checks; BAM/FASTA must remain stable throughout
execution because existing stages reread them.

No supplied variant coordinate or frozen result is used by the algorithm.
In the default SNP profile, reference-only/no-variant input remains rejected: there is no
fallback to the separate reference-only component. Paired reads, second variant,
indels/clips, ordinary VCF, arbitrary assembly, full-genome input and generalized
no-call/ploidy modes remain outside the contract. Scan only: this command does
not claim BAI/CSI random access, nor remove existing index support in other tools.

All computation finishes before the existing no-replace Unix publisher writes.
Existing output (including input aliases) or index sidecars is refused;
metadata errors other than NotFound also fail. Ordinary failures leave no new
result; crash/power-loss durability and hostile concurrent input mutation are
not promised. Output source remains `gatk-rust-isolated-snp-development`, not a
fabricated original producer header. It is not accepted by the narrow public
CombineGVCFs original-producer contract; no three-command BAM-to-joint workflow
is claimed here.

## Verification and prior restrictions

The implementation was submitted through normal action review and accepted.
Full regression passes559 Rust tests (six existing ignored), all-target Clippy
with warnings denied and formatting.
The single-SNP `call` route was read before editing: it fixes the paired/multi
switches false. Previously rejected paired BAM write-out, multi-site integration
and SNP-inside-flat-terminal-block tests were not retried or used as substitutes.
The historical caller release-gate documents are not proof of general release;
this newly documented experiment does not declare those broad gates satisfied.

[Results](haplotype-cli-results.json):12 approved saved ordinary synthetic BAMs
and FASTAs, checked against recorded input hashes, yield all82 frozen original
GATK4.7.0.0 gVCF data rows exactly. These cover depth, strand, mapping-quality and
read-span/context variation already saved in the prior producer milestone.
Existing outputs remain unchanged. Fourteen additional CLI refusal/sidecar
checks leave no output, covering interval bounds, missing input, unknown/repeated
options, ordinary VCF mode, ploidy, index requests and suffixes. No new BAMs or
Java oracle runs were made. Paired/multi-site/flat-tail scenarios were not rerun;
their rejection boundaries were inspected in source, not newly certified.

```sh
python3 scripts/haplotype_cli_frozen.py --out tests/work/NEW-haplotype-audit
```

This replay requires existing approved fixtures and fails if absent; it never
regenerates them. Rust runs from `/tmp` with empty PATH. Complete data-row equality
is not header equality or broad correctness evidence. Existing licenses,
attribution and dependencies remain unchanged.
