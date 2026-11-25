# Bounded indexed reference experiment for GenotypeGVCFs

`--rust-indexed-reference true` selects a new reference-validation path only for
experimental GenotypeGVCFs. The existing original merged producer schema,
two-sample/single-SNP record contract and provenance checks remain required.
Native Rust merged producer modes are deliberately rejected with this option
until independently tested. Combine and HaplotypeCaller behavior is unchanged.

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-indexed-reference true \
 -R reference.fa -V original-merged.g.vcf -O NEW.vcf \
 --create-output-variant-index false
```

The FASTA must be a regular file at most 1 MiB, with exactly one indexed contig
of at most 16384 bases. `.fai` and the existing `.dict` location are required.
`Reference::open` performs its full streaming FASTA layout/name/length/FAI and
dictionary validation, including M5 when supplied. Only after that scan are
individual record REF bases fetched at their original one-based absolute POS.
No coordinate rebasing, fabricated prefix, cropped header length or whole-contig
sequence allocation is used by the new merged validator. Whole-file disk I/O
still occurs: this is not a claim to read only a few reference bytes. Dictionary
M5 is optional in the reused reader; when absent, no full checksum identity is
asserted. Inputs must remain stable during validation/inference.

The shared merged-record validator now accepts full contig length and an
absolute-base accessor. The old memory path retains its 8192-byte/2000/4096-base
limits and reference-first read order. Genotype uses a dedicated bounded block
reader with the full contig limit for END; all other block entry points retain
4096. The existing generic POS parser's one-million ceiling remains unchanged;
the new 16384-base limit is below it. This is not chromosome-scale support or a
change to CSI structure/coordinate claims. Existing gVCF byte, record, sample,
annotation and output budgets remain unchanged.

## Measured evidence

[Results](genotype-indexed-reference-results.json) compare three self-consistent
ordinary synthetic diagnostics: 6000 bases at POS500, 6000 at POS4500, and 10000
at POS8700. Existing synthetic single-sample evidence rows were translated in
POS/END and paired with matching reference sequences and contig declarations.
These are **derived diagnostic inputs**, not untouched HaplotypeCaller products;
no new HaplotypeCaller run or BAM was used. GATK 4.7.0.0 actually ran CombineGVCFs
on each pair, producing the merged input with its real command metadata, then
GenotypeGVCFs. Rust consumed that unchanged original merged output. Every final
data row matches exactly; headers are not claimed equal. Source/provenance
validation was not bypassed. This does not establish all real producer cases.

Each successful output resists overwrite and the default path still rejects the
long reference. Eight negative cases fail without output: REF mismatch, bad FAI
offset, bad FAI length, dictionary name mismatch, dictionary M5 mismatch, missing
FAI, trailing bad row and extra SNP row. An initial POS4500 attempt exposed a
separate fixed END4096 decoder guard; the dedicated Genotype accessor fixes it
without changing Combine's default decoder. No claim is made for arbitrary
large coordinates, multiple contigs, native-producer indexed mode, or every
compression/CSI combination with the new option.

```sh
cargo build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/genotype_indexed_reference_audit.py \
 --out tests/work/NEW-indexed-reference
```

The script checks the pinned original JAR hash, generates only small synthetic
references and derived VCF diagnostics, and never runs a caller. Existing license,
source attribution and dependencies remain unchanged. Previous reference-contract
audit anchors are historical evidence; this change deliberately replaces the
whole-array reference access described there for the explicit new mode only.
