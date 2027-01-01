#!/usr/bin/env python3
"""Compare HaplotypeCaller with GATK on many variations of a few real reads.

Rare differences hide in what simulated reads lack. This takes a piece of a real
sample (a small BAM and its reference, a few 10 kb are enough), and makes sets from
it: the reference gets random SNPs, indels and repeated stretches, read pairs are left
out, repeated, shortened, given errors or low qualities, pairs of a second haplotype
are added, and bwa aligns all of it again. Both programs make a GVCF of each set with
an option chosen at random, and every record is compared.

Usage:
    remix_reads.py --bam piece.bam --reference piece.fa --gatk path/to/gatk \\
        --gatkrs target/release/gatkrs --dir work/remix [--seed 1] [--sets 20]

Needs pysam, bwa and samtools. A set with a difference is kept in --dir, the others
are deleted. Exits 1 on a difference.
"""
import argparse, gzip, os, random, subprocess, sys

import pysam

OPTIONS = [[], [], [], ["-ploidy", "1"], ["-ploidy", "4"], ["--min-pruning", "1"],
           ["--max-reads-per-alignment-start", "0"], ["--max-assembly-region-size", "120"]]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def mutate(r, text, snps, indels):
    """`text` with substitutions, deletions, insertions and tandem repeats."""
    out, i = [], 0
    while i < len(text):
        x = r.random()
        if x < snps:
            out.append(r.choice("ACGT"))
        elif x < snps + indels:
            n = min(int(1 + r.expovariate(0.25)) if r.random() < 0.9 else r.randint(20, 120), 150)
            kind = r.random()
            if kind < 0.4:
                i += n
                continue
            if kind < 0.7:
                out.append(text[i] + "".join(r.choice("ACGT") for _ in range(n)))
            else:
                unit = text[i:i + r.choice([1, 1, 2, 3, 4, 6])]
                out.append(unit * r.randint(2, 6))
                i += len(unit)
                continue
        else:
            out.append(text[i])
        i += 1
    return "".join(out)


def read_pairs(bam, reference):
    """The bases and qualities of each pair, by contig, and where it lies."""
    pairs = {name: {} for name in reference}
    for x in pysam.AlignmentFile(bam):
        if not (x.is_secondary or x.is_supplementary or x.is_unmapped) and x.query_sequence:
            mates = pairs[x.reference_name].setdefault(x.query_name, {})
            mates[1 + x.is_read2] = (x.get_forward_sequence(), list(x.get_forward_qualities()),
                                     x.reference_start)
    return {c: [m for m in by.values() if len(m) == 2] for c, by in pairs.items()}


def fastq(files, name, mates):
    for f, (bases, quals) in zip(files, mates):
        f.write(f"@{name}\n{''.join(bases)}\n+\n{''.join(chr(33 + q) for q in quals)}\n")


def one_set(r, path, reference, pairs):
    contig = r.choice([c for c in reference if pairs[c]])
    whole = reference[contig]
    length = min(r.choice([6_000, 12_000, 40_000]), len(whole))
    start = r.randint(0, len(whole) - length)
    piece = whole[start:start + length]
    changed = mutate(r, piece, 10 ** r.uniform(-4, -1.5), 10 ** r.uniform(-4.5, -2.2))
    if r.random() < 0.2:
        w = min(r.randint(300, 2000), len(changed))
        at = r.randint(0, len(changed) - w)
        copy = mutate(r, changed[at:at + w], 0.01, 0.001)
        changed = changed[:at + w] + copy + changed[at + w:]
    files = [open(f"{path}.{m}.fq", "w") for m in (1, 2)]
    keep, times = r.choice([0.3, 0.6, 1, 1]), r.choice([1, 1, 1, 2, 4, 8])
    errors, n = 10 ** r.uniform(-4, -1.7), 0
    for mates in pairs[contig]:
        if not any(start <= at < start + length for _, _, at in mates.values()):
            continue
        for again in range(times):
            if r.random() > keep:
                continue
            n, low, out = n + 1, r.random() < 0.1, []
            for m in (1, 2):
                bases, quals = list(mates[m][0]), list(mates[m][1])
                for i in range(len(bases)):
                    if r.random() < errors:
                        bases[i] = r.choice("ACGT")
                    if low:
                        quals[i] = r.choice([2, 6, 10, 12, 18, 23, 37])
                cut = r.randint(0, len(bases) // 2) if again and r.random() < 0.5 else 0
                out.append((bases[:len(bases) - cut], quals[:len(quals) - cut]))
            fastq(files, f"r{n:06d}", out)
    if r.random() < 0.6:
        other = mutate(r, piece, 10 ** r.uniform(-3.5, -1.8), 10 ** r.uniform(-4.5, -2.5))
        known = [x[1] for mates in pairs[contig][:500] for x in mates.values()]
        for _ in range(r.choice([1, 3, 8, 20]) * length // 300):
            size = max(160, int(r.gauss(350, 60)))
            at = r.randint(0, max(0, len(other) - size))
            text, out = other[at:at + size], []
            for side in (text, text[::-1].translate(COMPLEMENT)):
                quals = r.choice(known)
                bases = list(side[:len(quals)])
                for i in range(len(bases)):
                    if r.random() < 10 ** (-quals[i] / 10) / 2:
                        bases[i] = r.choice("ACGT")
                out.append((bases, quals[:len(bases)]))
            n += 1
            fastq(files, f"h{n:06d}", out if r.random() < 0.5 else out[::-1])
    for f in files:
        f.close()
    with open(path + ".fa", "w") as f:
        f.write(f">{contig}\n{'N' * 200}{changed}{'N' * 200}\n")
    subprocess.run(["bash", "-c", """set -eo pipefail
        samtools faidx "$0.fa"; samtools dict "$0.fa" -o "$0.dict"; bwa index "$0.fa" 2> /dev/null
        bwa mem -R '@RG\\tID:1\\tSM:S' "$0.fa" "$0.1.fq" "$0.2.fq" 2> /dev/null |
            samtools sort -o "$0.bam" - 2> /dev/null
        samtools index "$0.bam" """, path], check=True)


def records(path):
    with gzip.open(path, "rt") as f:
        return [line for line in f if not line.startswith("##")]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    for name in ("bam", "reference", "gatk", "gatkrs", "dir"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--sets", type=int, default=20)
    args = p.parse_args()
    os.makedirs(args.dir, exist_ok=True)
    fasta = pysam.FastaFile(args.reference)
    reference = {c: fasta.fetch(c).upper().strip("N") for c in fasta.references}
    pairs = read_pairs(args.bam, reference)
    total = bad = 0
    for k in range(args.sets):
        r = random.Random(f"{args.seed}.{k}")
        name = f"s{args.seed}-{k}"
        path = os.path.join(args.dir, name)
        one_set(r, path, reference, pairs)
        options, out = r.choice(OPTIONS), []
        for label, program in (("gatk", args.gatk), ("gatkrs", args.gatkrs)):
            output = f"{path}.{label}.g.vcf.gz"
            subprocess.run([program, "HaplotypeCaller", "-R", path + ".fa", "-I", path + ".bam",
                            "-O", output, "-ERC", "GVCF", *options], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            out.append(records(output))
        total += len(out[0])
        if out[0] != out[1]:
            bad += 1
            first = next((x for x in zip(*out) if x[0] != x[1]), None)
            print(f"{path}: different with options {options}", *(first or ()), sep="\n")
            continue
        for file in os.listdir(args.dir):
            if file.startswith(name + "."):
                os.remove(os.path.join(args.dir, file))
    print(f"{args.sets} sets, {total} records, {bad} sets different")
    sys.exit(bad > 0)


if __name__ == "__main__":
    main()
