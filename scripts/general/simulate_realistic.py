#!/usr/bin/env python3
"""Simulate short reads with the features of real sequencing data.

simulate_cohort.py and simulate_population.py make clean reads: every read is
inside its fragment, aligns end to end and has its mate beside it. This one
adds what real libraries have and callers must treat exactly as GATK does:

- fragments shorter than a read, so reads run into the adapter;
- low-quality tails and starts, N bases, binned base qualities;
- chimeric fragments, unrelated mates and PCR duplicates;
- deletions, insertions and inversions, so reads are soft clipped;
- a reference with repeat families, tandem repeats, lowercase and N runs, so
  mates map elsewhere (also to the other contig) and mapping quality varies;
- with --piles, places where dozens of fragments start at the same base;
- with --tandem, short tandem repeats whose length differs between --haps
  haplotypes, for sites with many alleles.

Writes ref.fa and S0.bam, S1.bam ..., ready for identical.py. Requires bwa and
samtools (1.15 or later) on the PATH, and otherwise only the standard library.

    python3 scripts/general/simulate_realistic.py --out tests/work/real1
    python3 scripts/general/simulate_realistic.py --out tests/work/str1 --length 20000 \\
        --depth 60 --tandem --haps 6 --piles 6
"""
import argparse, os, random, subprocess

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
ADAPTERS = (
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
)


def reverse_complement(s):
    return s.translate(COMPLEMENT)[::-1]


class Simulation:
    def __init__(self, args):
        self.a = args
        self.rng = random.Random(args.seed)
        self.families = [self.bases(self.rng.randint(300, 3000)) for _ in range(12)]

    def bases(self, n):
        return "".join(self.rng.choices(BASES, k=n))

    def indel_length(self):
        return min(60, 1 + int(self.rng.expovariate(0.25)))

    def mutate(self, s, density, indels=0.15):
        rng, out, i = self.rng, [], 0
        while i < len(s):
            if rng.random() < density:
                x = rng.random()
                if x < 1 - indels:
                    out.append(rng.choice([b for b in BASES if b != s[i]]))
                elif x < 1 - indels / 2:
                    out.append(s[i] + self.bases(self.indel_length()))
                else:
                    i += self.indel_length()
                    continue
            else:
                out.append(s[i])
            i += 1
        return "".join(out)

    def contig(self, length):
        rng, parts, n = self.rng, [], 0
        while n < length:
            x = rng.random()
            if x < 0.45:
                part = "".join(rng.choices(BASES, (3, 2, 2, 3), k=rng.randint(300, 2500)))
            elif x < 0.8:
                part = self.mutate(rng.choice(self.families), rng.choice([0.01, 0.03, 0.08]))
                if rng.random() < 0.5:
                    part = reverse_complement(part)
            elif x < 0.99:
                unit = self.bases(rng.choice([1, 1, 2, 2, 3, 4, 5, 6, 9, 15, 31]))
                part = self.mutate(unit * rng.randint(4, 25), 0.01)
            else:
                part = "N" * rng.randint(1, 300)
            parts.append(part.lower() if rng.random() < 0.3 else part)
            n += len(part)
        return "".join(parts)[:length]

    def structural(self, h, n):
        rng = self.rng
        for _ in range(n):
            at, size = rng.randrange(1000, len(h) - 5000), rng.choice([60, 120, 300, 900, 2000])
            kind = rng.random()
            if kind < 0.4:
                h = h[:at] + h[at + size :]
            elif kind < 0.8:
                new = rng.choice([self.bases(size), rng.choice(self.families)[:size]])
                h = h[:at] + new + h[at:]
            else:
                h = h[:at] + reverse_complement(h[at : at + size]) + h[at + size :]
        return h

    def tandem_contig(self, length):
        """Unique stretches alternating with tandem repeats, as (unique, unit, copies)."""
        rng, parts, n = self.rng, [], 0
        while n < length:
            part = (
                self.bases(rng.randint(60, 400)),
                self.bases(rng.choice([1, 2, 2, 3, 4, 6])),
                rng.randint(5, 16),
            )
            parts.append(part)
            n += len(part[0]) + len(part[1]) * part[2]
        return parts, self.bases(500)

    def tandem_haplotype(self, parts, end):
        rng, out = self.rng, []
        for unique, unit, copies in parts:
            if rng.random() < 0.8:
                copies = max(1, copies + rng.randint(-5, 5))
            out.append(self.mutate(unique, self.a.density * 2 / 3, 0) + unit * copies)
        return "".join(out) + end

    def qualities(self, n):
        rng = self.rng
        tail = n if rng.random() < 0.7 else rng.randint(20, n)
        q = []
        for i in range(n):
            if self.a.binned:
                x = rng.random()
                v = 37 if x < 0.93 else 25 if x < 0.97 else 11
                if i >= tail:
                    v = rng.choice([2, 11, 11, 25, 2])
            else:
                v = max(2, min(41, int(rng.gauss(38 - 10 * i / n, 3))))
                if i >= tail:
                    v = rng.choice([2, 2, 2, 5, 8, 9, 10, 11, 14])
            q.append(v)
        if rng.random() < 0.05:
            k = rng.randint(1, 12)
            q[:k] = [rng.choice([2, 7, 9, 11])] * k
        return q

    def sequenced(self, s, q):
        rng, out = self.rng, []
        for base, v in zip(s, q):
            if v == 2 and rng.random() < 0.15:
                base = "N"
            elif rng.random() < 10 ** (-v / 10):
                base = rng.choice(BASES)
            out.append(base)
        return "".join(out)

    def fragments(self, haps, everything):
        """The fragments of one contig, from its haplotypes."""
        a, rng = self.a, self.rng
        size = lambda: max(35, int(rng.gauss(a.fragment, a.fragment_sd)))
        for _ in range(int(a.depth * len(haps[0]) / (2 * a.read_length))):
            h, n = rng.choice(haps), size()
            at = rng.randrange(0, len(h) - n)
            f = h[at : at + n]
            if rng.random() < a.chimeras:
                other = rng.choice(everything)
                at = rng.randrange(0, len(other) - 200)
                part = other[at : at + rng.randint(50, 200)]
                f = f[: rng.randint(30, len(f))]
                f += part if rng.random() < 0.5 else reverse_complement(part)
            yield f if rng.random() < 0.5 else reverse_complement(f)
        for _ in range(a.piles):
            at = rng.randrange(0, min(map(len, haps)) - 1000)
            for _ in range(rng.choice([30, 52, 60, 90, 200])):
                yield rng.choice(haps)[at : at + size()]

    def reads(self, f):
        a = self.a
        for i, s in enumerate((f, reverse_complement(f))):
            s = (s + ADAPTERS[i] + self.bases(a.read_length))[: a.read_length]
            if i == 1 and self.rng.random() < 0.01:
                s = self.bases(a.read_length)
            yield s


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--samples", type=int, default=2)
    ap.add_argument("--length", type=int, default=150000, help="of chr1; chr2 has a third")
    ap.add_argument("--depth", type=float, default=8)
    ap.add_argument("--haps", type=int, default=2, help="haplotypes per sample")
    ap.add_argument("--density", type=float, default=0.006, help="variants per base")
    ap.add_argument("--read-length", type=int, default=150)
    ap.add_argument("--fragment", type=float, default=280)
    ap.add_argument("--fragment-sd", type=float, default=90)
    ap.add_argument("--chimeras", type=float, default=0.01)
    ap.add_argument("--piles", type=int, default=0, help="crowded start positions per contig")
    ap.add_argument("--tandem", action="store_true")
    ap.add_argument("--binned", type=int, choices=(0, 1), default=1, help="base quality bins")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    sim, rng = Simulation(a), random.Random(a.seed + 1)
    ref, tandem = {}, {}
    for name, length in (("chr1", a.length), ("chr2", a.length // 3)):
        if a.tandem:
            parts, end = tandem[name] = sim.tandem_contig(length)
            ref[name] = "".join(u + unit * n for u, unit, n in parts) + end
        else:
            ref[name] = sim.contig(length)
    fasta = os.path.join(a.out, "ref.fa")
    with open(fasta, "w") as f:
        for name, s in ref.items():
            f.write(f">{name}\n")
            f.writelines(s[i : i + 60] + "\n" for i in range(0, len(s), 60))
    shell = lambda c: subprocess.run(c, shell=True, check=True, stderr=subprocess.DEVNULL)
    shell(f"samtools faidx {fasta} && samtools dict {fasta} -o {a.out}/ref.dict")
    shell(f"bwa index {fasta}")
    for k in range(a.samples):
        haps = {}
        for name, s in ref.items():
            if a.tandem:
                haps[name] = [sim.tandem_haplotype(*tandem[name]) for _ in range(a.haps)]
                continue
            known = "".join(c if c in BASES else rng.choice(BASES) for c in s.upper())
            first = sim.structural(sim.mutate(known, a.density), len(s) // 40000)
            haps[name] = [first] + [sim.mutate(first, a.density * 0.3) for _ in range(a.haps - 1)]
        everything = [h for hs in haps.values() for h in hs]
        paths = [os.path.join(a.out, f"S{k}_{i}.fq") for i in (1, 2)]
        n = 0
        with open(paths[0], "w") as f1, open(paths[1], "w") as f2:
            for hs in haps.values():
                for fragment in sim.fragments(hs, everything):
                    pair = list(sim.reads(fragment))
                    for _ in range(1 + (rng.random() < 0.08)):
                        n += 1
                        for f, s in zip((f1, f2), pair):
                            q = sim.qualities(a.read_length)
                            s = sim.sequenced(s, q)
                            f.write(f"@r{n}\n{s}\n+\n{''.join(chr(33 + v) for v in q)}\n")
        bam = os.path.join(a.out, f"S{k}.bam")
        shell(
            f"bwa mem -t 4 -R '@RG\\tID:S{k}\\tSM:S{k}\\tLB:l\\tPL:ILLUMINA' {fasta} {paths[0]} {paths[1]}"
            f" | samtools fixmate -m - - | samtools sort - | samtools markdup - {bam}"
            f" && samtools index {bam}"
        )
        for p in paths:
            os.remove(p)
        print(f"sample S{k} done")


if __name__ == "__main__":
    main()
