# Standalone bcftools single-window handoff

The existing experimental region modes now recognize the actual standalone
bcftools 1.21 + HTSlib 1.21 metadata as well as the previously tested pysam form.
This does not broaden the two-sample, single-SNP, positive-depth/nonflat region
contract or the 4096-base reference limit. BioTools and other projects are not
modified.

## Real command and observed metadata

The official [1.21 release](https://github.com/samtools/bcftools/releases/tag/1.21)
source archive was downloaded and built locally, not replaced with a pysam shim.
[Build provenance](standalone-bcftools-source.json) records the official URL,
archive and binary hashes, flags and license. Optional GSL, bz2, lzma and curl
were disabled because this oracle only needs local VCF; this is not a general
CRAM/network-capable bcftools distribution. No system installation was made.
The MIT/Expat licensing option and upstream notices are retained in
[the license](third-party-notices/BCFTOOLS-1.21-LICENSE.txt). The executable is a
validation tool, not linked or shipped as a Rust runtime dependency.

Actual execution uses the requested ordering:

```sh
bcftools view --threads 2 -r chr1:450-550 -Ov INPUT.g.vcf.gz -o OUTPUT.gvcf
```

The resulting header says `bcftools_viewVersion=1.21+htslib-1.21` and records
`view --threads 2 -r chr1:450-550 -Ov -o OUTPUT.gvcf INPUT.g.vcf.gz; Date=...`.
The input operand moves to the end during option processing. The pre-change
Rust binary rejected the standalone version in both input orders; the
[baseline report](standalone-region-before.json) records the real headers,
commands, input hashes and failures. No success metadata was manufactured.

The shared parser now accepts precisely the existing version pair and the
measured token layout, optionally preceded by `--threads N` (decimal 0..64).
The supported path token alphabet is ASCII letters/digits plus `/_.-`, with
existing `.gvcf` output and `.g.vcf.gz` input suffixes. Absolute and relative
paths were both executed. Unknown versions/options, duplicate version lines,
duplicate options, invalid/oversized threads and ambiguous paths are refused.
Command text is never executed and is not cryptographic proof of provenance.
Original HaplotypeCaller schema/provenance and record validation remain required.

The real standalone path containing a space produces a valid VCF but metadata
outside this strict token contract; Rust explicitly refuses it. Remote URLs,
quoting, alternate option layouts, other bcftools versions and additional flags
are not claimed supported. Users should retain the real metadata and use simple
local paths, not edit headers to force acceptance.

## Rust usage

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-region-input true \
 -R REF.fa -V SNP.gvcf -V REFERENCE.gvcf -O NEW.g.vcf \
 --create-output-variant-index false
gatkrs GenotypeGVCFs --rust-experimental true --rust-indexed-reference true \
 -R REF.fa -V NEW.g.vcf -O FINAL.vcf --create-output-variant-index false
```

No new switches are introduced. Both original and Rust merged outputs are
validated before Genotype; default non-region paths are unchanged. Indexing,
compression and larger cohort/interval capabilities are not added here.

## Actual evidence

[Audit script](../scripts/standalone_region_audit.py) uses the same approved
original synthetic SNP/reference pair and same `chr1:450-550` window as the
prior region milestone. Source compressed bytes decode exactly to the locked
original files. No BAM or caller executes, no underlying biological records are
rewritten, and the pre/post source hashes are unchanged.

[Results](standalone-region-results.json) cover five real thread settings
(0/1/2/4/64), each with forward and reverse input order. All **10 complete
five-row Rust merges** equal newly run pinned original CombineGVCFs and the
frozen baseline. Genotype consumes both the newly produced Rust and original
merges: **20 complete final-row comparisons** match original GenotypeGVCFs.
These are data-row comparisons; header provenance intentionally differs.

**45 guards/old-path checks** cover both output overwrites, unknown/duplicate
metadata, invalid thread options, late bad records, real whitespace-path refusal,
real empty-window extraction, concurrent publishers, pre-existing sidecars and
both old pysam input orders. Negative metadata copies are labeled failures,
never presented as actual successful producer output. The two empty extractions
are genuinely executed; no empty or unsupported biological result is fabricated.

All-target Rust regression: **586 passed, 6 ignored**. The new parser boundary
test is compiled through multiple shared example modules, so this count is not
586 independent compatibility cases. Clippy with warnings denied, fmt and diff
checks pass. There is no change to prior restricted BAM/gVCF integrations.

```sh
python3 scripts/standalone_region_audit.py --out tests/work/NEW-standalone-region
```

Reproduction requires the built official binary at `upstream/bcftools-1.21/bcftools`,
the pinned original JAR, approved saved region materials and current `gatkrs`.
The output directory must be new. Rust commands execute with empty PATH; there
is no runtime bcftools or Java fallback.
