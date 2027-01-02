#!/usr/bin/env python3
"""Compare gatkrs with GATK 4.7.0.0 on inputs that ordinary data does not have.

tests/fixtures/rare-cases holds random synthetic files and what GATK wrote for
them:

reads   reads without a read group, with BI/BD tags, unusual CIGARs, missing
        qualities, N and IUPAC bases; the reference lists its contigs in
        another order than the BAM
star    with one alternate allele allowed, a site keeps only `*`
gvcf    GVCFs that HaplotypeCaller would not write: IDs, filters, many
        alleles, missing and extra fields, samples without likelihoods
headers GVCFs whose headers differ in wording, number of values and extra lines
fields  GVCFs with haploid and diploid samples, samples in no order and lowercase
        alleles. GenotypeGVCFs also takes a GVCF of this and the last one
        directly, with the calls that are in it
old     GVCFs with two records of a sample at one place and the `<*:DEL>` of GATK 3
copies  one sample in two BAMs and a CRAM that have most reads in common, some of
        them with other qualities
options a sample with SNPs and deletions of many lengths, called with options that
        drop alleles, change the priors or the quality of deletions
        known.vcf.gz has alleles of these sites and others, some of them filtered
parts   a sample whose GVCF is in two files, each with a part of the contigs
uncalled a GVCF with a site that is left without a genotype and a most likely count
vcf     VCFs as other programs write them, and calls with GQ 0; cohort.vcf.gz is
        a joint VCF of simulate_joint_vcf.py --records 150 --samples 5 --seed 5 --odd

The whole output is compared, but for the command lines in the header.

Usage:
    rare_cases.py -- PROGRAM [ARG...]
    rare_cases.py --update --gatk path/to/gatk-4.7.0.0/gatk [--only NAME]...

release_check.py runs these cases too.
"""
import argparse, gzip, os, subprocess, sys, tempfile

FIXTURE = os.path.relpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                       "../../tests/fixtures/rare-cases"))
PLAIN = ["-OVI", "false", "--add-output-vcf-command-line", "false"]
# Name, tool, directory, arguments ({} is the directory), ending of the output.
CASES = [
    ("reads", "HaplotypeCaller", "reads",
     ["-R", "{}/ref.fa", "-I", "{}/S1.bam", "-ERC", "GVCF"], ".g.vcf"),
    ("reads-interval", "HaplotypeCaller", "reads",
     ["-R", "{}/ref.fa", "-I", "{}/S1.bam", "-ERC", "GVCF", "-L", "c5:50-150", "-L", "c1"], ".g.vcf"),
    ("star", "HaplotypeCaller", "star",
     ["-R", "{}/ref.fa", "-I", "{}/S1.bam", "-ERC", "GVCF",
      "--max-alternate-alleles", "1"], ".g.vcf"),
    ("combined", "CombineGVCFs", "gvcf",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-V", "{}/S1.g.vcf.gz",
      "-V", "{}/S2.g.vcf.gz"], ".g.vcf"),
    ("joint-of-one", "GenotypeGVCFs", "gvcf",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz"], ".vcf"),
    ("joint", "GenotypeGVCFs", "gvcf",
     ["-R", "{}/ref.fa", "-V", "{}/combined.g.vcf.gz"], ".vcf"),
    ("headers-combined", "CombineGVCFs", "headers",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-V", "{}/S1.g.vcf.gz", "-V", "{}/S2.g.vcf.gz"], ".g.vcf"),
    ("headers-again", "CombineGVCFs", "headers",
     ["-R", "{}/ref.fa", "-V", "{}/headers-combined.g.vcf.gz"], ".g.vcf"),
    ("headers-joint", "GenotypeGVCFs", "headers",
     ["-R", "{}/ref.fa", "-V", "{}/headers-combined.g.vcf.gz"], ".vcf"),
    ("headers-called", "GenotypeGVCFs", "headers",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-stand-call-conf", "0"], ".vcf"),
    ("fields-combined", "CombineGVCFs", "fields",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-V", "{}/S1.g.vcf.gz", "-V", "{}/S2.g.vcf.gz", "-V", "{}/S3.g.vcf.gz"], ".g.vcf"),
    ("fields-joint", "GenotypeGVCFs", "fields",
     ["-R", "{}/ref.fa", "-V", "{}/fields-combined.g.vcf.gz"], ".vcf"),
    ("fields-called", "GenotypeGVCFs", "fields",
     ["-R", "{}/ref.fa", "-V", "{}/S3.g.vcf.gz", "-stand-call-conf", "0"], ".vcf"),
    ("old-combined", "CombineGVCFs", "old",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-V", "{}/S1.g.vcf.gz", "-V", "{}/S2.g.vcf.gz"], ".g.vcf"),
    ("old-joint", "GenotypeGVCFs", "old",
     ["-R", "{}/ref.fa", "-V", "{}/old-combined.g.vcf.gz"], ".vcf"),
    ("old-called", "GenotypeGVCFs", "old",
     ["-R", "{}/ref.fa", "-V", "{}/S0.g.vcf.gz", "-stand-call-conf", "0"], ".vcf"),
    ("old-all-sites", "GenotypeGVCFs", "old",
     ["-R", "{}/ref.fa", "-V", "{}/old-combined.g.vcf.gz", "-all-sites"], ".vcf"),
    ("copies", "HaplotypeCaller", "copies",
     ["-R", "{}/ref.fa", "-I", "{}/a.bam", "-I", "{}/b.cram", "-I", "{}/c.bam", "-ERC", "GVCF",
      "--max-reads-per-alignment-start", "10"], ".g.vcf"),
    *((f"options-{name}", "HaplotypeCaller", "options",
       ["-R", "{}/ref.fa", "-I", "{}/S1.bam", "-ERC", "GVCF", *options], ".g.vcf")
      for name, options in (
          ("genotypes", ["--max-genotype-count", "5"]),
          ("alleles", ["--max-alternate-alleles", "1"]),
          ("deletions", ["--reference-model-deletion-quality", "8"]),
          ("prior", ["--heterozygosity", "0.00001", "--min-pruning", "1"]),
          ("known", ["--dbsnp", "{}/known.vcf.gz"]),
          ("given", ["--alleles", "{}/known.vcf.gz"]))),
    *((f"options-{name}", "HaplotypeCaller", "options",
       ["-R", "{}/ref.fa", "-I", "{}/S1.bam", *options], ".vcf")
      for name, options in (
          ("given-vcf", ["--alleles", "{}/known.vcf.gz", "--force-call-filtered-alleles",
                         "-D", "{}/known.vcf.gz"]),
          ("confident", ["--output-mode", "EMIT_ALL_CONFIDENT_SITES"]),
          ("active", ["--output-mode", "EMIT_ALL_ACTIVE_SITES", "-ploidy", "3"]))),
    ("reads-filters", "HaplotypeCaller", "reads",
     ["-R", "{}/ref.fa", "-I", "{}/S1.bam", "-ERC", "GVCF", "-DF", "NotDuplicateReadFilter",
      "-DF", "MappingQualityAvailableReadFilter", "--minimum-mapping-quality", "10", "-RF", "OverclippedReadFilter",
      "-RF", "ReadLengthReadFilter", "--max-read-length", "90", "-XRF", "MateDistantReadFilter"],
     ".g.vcf"),
    ("parts-combined", "CombineGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/a1.g.vcf.gz", "-V", "{}/b.g.vcf.gz", "-V", "{}/a2.g.vcf.gz"], ".g.vcf"),
    ("parts-bands", "CombineGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/a2.g.vcf.gz", "-V", "{}/a1.g.vcf.gz", "-V", "{}/b.g.vcf.gz",
      "--break-bands-at-multiples-of", "20"], ".g.vcf"),
    ("parts-positions", "CombineGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/parts-combined.g.vcf.gz", "-L", "c1:20-28", "-L", "c1:29-30",
      "-imr", "OVERLAPPING_ONLY", "--convert-to-base-pair-resolution"], ".g.vcf"),
    ("parts-within", "CombineGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/parts-combined.g.vcf.gz", "-L", "c1:20-50",
      "--variant-output-filtering", "STARTS_IN"], ".g.vcf"),
    ("parts-joint", "GenotypeGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/parts-combined.g.vcf.gz", "-D", "{}/known.vcf.gz"], ".vcf"),
    ("parts-sites", "GenotypeGVCFs", "parts",
     ["-R", "{}/ref.fa", "-V", "{}/parts-combined.g.vcf.gz", "-L", "c2:30-60", "-all-sites",
      "--only-output-calls-starting-in-intervals", "--sites-only-vcf-output"], ".vcf"),
    ("uncalled-all-sites", "GenotypeGVCFs", "uncalled",
     ["-R", "{}/ref.fa", "-V", "{}/S1.g.vcf.gz", "-all-sites", "-stand-call-conf", "0"], ".vcf"),
    ("select-snp", "SelectVariants", "vcf",
     ["-V", "{}/other.vcf.gz", "-select-type", "SNP", *PLAIN], ".vcf"),
    ("select-sample", "SelectVariants", "vcf",
     ["-V", "{}/calls.vcf.gz", "-sn", "S2", "--remove-unused-alternates", *PLAIN], ".vcf"),
    ("filter", "VariantFiltration", "vcf",
     ["-V", "{}/other.vcf.gz", "--filter-expression", "QUAL < 30.0", "--filter-name", "low",
      "--filter-expression", "SOR > 3.0", "--filter-name", "SOR3", *PLAIN], ".vcf"),
    ("cohort-part", "SelectVariants", "vcf",
     ["-V", "{}/cohort.vcf.gz", "-sn", "S1", "-sn", "S4", "--exclude-non-variants",
      "--remove-unused-alternates", "--keep-original-ac", "--keep-original-dp", *PLAIN], ".vcf"),
    ("cohort-filter", "VariantFiltration", "vcf",
     ["-V", "{}/cohort.vcf.gz", "--filter-expression", "QD < 2.0", "--filter-name", "QD2",
      "--genotype-filter-expression", "GQ < 20", "--genotype-filter-name", "GQ20",
      "--genotype-filter-expression", "DP < 5", "--genotype-filter-name", "DP5",
      "--set-filtered-genotype-to-no-call", *PLAIN], ".vcf"),
    ("cohort-joined", "VariantFiltration", "vcf",
     ["-V", "{}/cohort.vcf.gz", "--filter-expression", "QD < 5.0 || MQRankSum < -1.0 && FS > 3.0",
      "--filter-name", "A", "--filter-expression", "!(DP > 100 || ReadPosRankSum >= -0.5)",
      "--filter-name", "B", "--missing-values-evaluate-as-failing",
      "--genotype-filter-expression", "DP < 10 || GQ < 20 && isHet == 1",
      "--genotype-filter-name", "C", *PLAIN], ".vcf"),
    ("gather", "GatherVcfs", "vcf",
     ["-I", "{}/other.vcf.gz", "--CREATE_INDEX", "false"], ".vcf"),
    ("table", "VariantsToTable", "vcf",
     ["-V", "{}/other.vcf.gz", "-raw", "-SMA", "-F", "CHROM", "-F", "POS", "-F", "ALT",
      "-F", "TYPE", "-F", "TRANSITION", "-F", "AC", "-GF", "GT"], ".tsv"),
]


def lines(path):
    opened = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with opened as f:
        return [line for line in f if "CommandLine" not in line.split("=")[0]]


def run(program, work, fixture, case):
    name, tool, directory, arguments, ending = case
    output = f"{work}/{name}{ending}"
    cmd = [*program, tool, *(a.replace("{}", f"{fixture}/{directory}") for a in arguments),
           "-O", output]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        sys.exit(f"failed ({p.returncode}): {' '.join(cmd)}\n{p.stdout}")
    return lines(output)


def compare(program, fixture, work):
    """Return the numbers of lines and of different lines."""
    fixture = f"{os.path.dirname(fixture)}/rare-cases"
    total = different = 0
    for case in CASES:
        name, tool, directory, _, ending = case
        want = lines(f"{fixture}/{directory}/{name}{ending}.gz")
        got = run(program, work, fixture, case)
        bad = [(w, g) for w, g in zip(want, got) if w != g]
        n = len(bad) + abs(len(want) - len(got))
        total, different = total + len(want), different + n
        print(f"rare {tool} {name}: {len(want)} lines, {n} different", flush=True)
        for w, g in bad[:2]:
            print(f"  GATK   {w.rstrip()}\n  gatkrs {g.rstrip()}")
    return total, different


def bgzip(text):
    """BGZF blocks, which GATK needs to index a file."""
    import struct, zlib
    out = b""
    for i in list(range(0, len(text), 65000)) + [len(text)]:
        part = text[i:i + 65000]
        c = zlib.compressobj(9, zlib.DEFLATED, -15)
        d = c.compress(part) + c.flush()
        out += bytes.fromhex("1f8b08040000000000ff060042430200") + struct.pack("<H", len(d) + 25)
        out += d + struct.pack("<II", zlib.crc32(part), len(part))
    return out


def update(gatk, fixture, work, only=None):
    for case in CASES:
        name, _, directory, _, ending = case
        if only and name not in only:
            continue
        text = "".join(run([gatk], work, fixture, case)).encode()
        stored = f"{fixture}/{directory}/{name}{ending}.gz"
        with open(stored, "wb") as f:
            f.write(bgzip(text))
        if name.endswith("combined"):
            subprocess.run([gatk, "IndexFeatureFile", "-I", stored], check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--update", action="store_true")
    ap.add_argument("--gatk")
    ap.add_argument("--only", action="append", help="update this case")
    ap.add_argument("program", nargs="*")
    a = ap.parse_args()
    if a.update != bool(a.gatk) or a.update == bool(a.program):
        ap.error("give either a program or --update with --gatk")
    fixture = FIXTURE.replace(os.sep, "/")
    with tempfile.TemporaryDirectory(prefix="release-check-", dir=".") as work:
        work = os.path.basename(work)
        if a.update:
            return update(a.gatk, fixture, work, a.only)
        total, different = compare(a.program, fixture, work)
    print(f"{total} lines compared with GATK 4.7.0.0, {different} different")
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    main()
