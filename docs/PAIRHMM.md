# PairHMM calling foundation

`gatk_rust::pairhmm::log10_likelihood(haplotype, read, ReadQualities)` computes a single read/haplotype log10 likelihood. This is a reusable experimental library, not a new GATK CLI command or an implemented HaplotypeCaller. The baseline is GATK 4.7.0.0 `Log10PairHMM(true)`, the reference EXACT implementation. Default AVX/logless engine agreement, calling accuracy and production performance are not claimed.

The independently authored algorithm keeps match, insertion and deletion states in two rolling rows. Memory is O(haplotype length), work O(read length × haplotype length). It uses exact log-space sums, free leading deletions, and final match/insertion states only. Uppercase N uses the upstream wildcard emission behavior; mismatches use standard error/3 tristate correction. The match-to-match transition preserves the pinned integer-quality lookup semantics, including the eight-log-unit cutoff even in EXACT mode. No approximation engine or altered normalization is silently substituted.

Inputs must be nonempty uppercase A/C/G/T/N. Four raw integer Phred arrays must exactly match read length: base quality 0–254; insertion-open, deletion-open and gap-continuation qualities 0–127. These ranges reflect the Java signed-byte transition API. Missing base quality 255 is rejected. Negative infinity is an allowed zero-probability result, never converted to a finite floor. Each sequence is limited to 4096 bases and each pair to 4000000 cells, checked before allocating DP rows. Repeated calls share no mutable cache or state. Lowercase and other IUPAC ambiguity codes are explicitly rejected even though the upstream low-level engine compares arbitrary bytes.

Callers must supply already oriented sequences and already adjusted qualities. Read clipping, mapping-quality capping, minimum usable quality rules, PCR/DRAGstr models, overlapping-pair handling, likelihood normalization, poorly modeled read removal, candidate haplotype assembly, active-region detection, Smith–Waterman realignment, allele marginalization, genotype likelihoods and reference-confidence blocks are NOT provided. Existing BAM BAI/CSI and reference readers are not yet connected to this API in a calling command.

## Developer probe

```sh
./scripts/cargo-local build --release --example pairhmm
printf 'AC\tAC\t30,30\t40,40\t40,40\t10,10\n' | ./target/release/examples/pairhmm
python scripts/pairhmm_differential.py
```

The example accepts six tab-separated columns on stdin: haplotype, read, base qualities, insertion qualities, deletion qualities and gap-continuation qualities. Quality columns contain comma-separated unsigned decimals. It prints one log10 number per pair (or `-inf`). It is a developer probe, not an upstream-compatible command. The whole batch must succeed before anything is printed. Limits: 8 MiB input, 10000 pairs and 20000000 aggregate cells, in addition to library limits. Unsupported arguments or input return exit 2. No files are created by the probe.

## Validation and provenance

`tests/oracles/PairHMMProbe.java` is a newly authored adapter in the upstream package solely to access its test-visible API. It delegates all numerical work to the original hash-checked GATK JAR and does not reimplement an oracle. The local Java compiler module builds this ignored test harness; Java is not a Rust runtime dependency. `scripts/pairhmm_differential.py` compares finite values with absolute log10 tolerance 1e-10 and checks zero-probability results exactly.

17892 supported pairs cover all 128×128 legal gap-open combinations, all 255 legal base qualities with match/mismatch/N cases, all 128 continuation qualities, seeded per-position quality combinations, insertions/deletions, free flanks, highly unfavorable long pairs, maximum sequence lengths and the four-million-cell boundary. The initial observed maximum error is 1.4210854715202004e-14. The real-data group uses 20 original BAM read sequences and qualities unchanged, against 100 explicitly synthetic candidates with uniform gap qualities. It is not assembled haplotype truth or a biological calling benchmark. Original data are ignored and not redistributed; their separate licensing limitation remains in `pileup-real-source.json`.

Seventeen malformed-input/resource/output-protection cases are included. Original exception classes and permissive base behavior are recorded rather than presented as Rust CLI exit-code parity. Two Rust unit tests additionally check independent one-base closed-form probabilities and validation boundaries; all existing 44 binary unit tests still run. The verification report records affected workflow regressions and frozen source hashes; it is not a full-command audit.

The Apache-2.0 GATK references and exact hashes are in `pairhmm-source.json`. Existing LICENSE/NOTICE and third-party notices remain intact. No external implementation or dataset is copied into the distributed source, and no Cargo dependency is added. The adapter, Rust code and synthetic fixtures are independently authored.

## Quality-capping integration

The separate `caller_quality` module now provides the pinned post-PCR MAPQ/minimum-quality capping stage and a constant continuation array. Its `as_pairhmm()` output feeds this raw likelihood API. See CALLER-QUALITY.md: it still requires already clipped/oriented quality arrays and does not supply PCR/DRAGstr adjustments, missing-tag defaults or a complete caller. The raw likelihood API itself is unchanged.

## Terminal soft-clipping checkpoint (milestone 62)

The developer `read_clipping` probe now exercises supported terminal soft-clip removal followed by quality capping and this raw likelihood core. It is still not a complete calling command; see READ-CLIPPING.md.


## Candidate matrix integration (milestone 70)

The candidate_likelihoods module now feeds validated assembly candidate strings and explicitly prepared reads into this raw numerical core, with whole-matrix resource preflight. See CANDIDATE-LIKELIHOODS.md. This does not add caller normalization, default AVX equivalence or full variant calling.
