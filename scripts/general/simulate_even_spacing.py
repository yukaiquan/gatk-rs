#!/usr/bin/env python3
"""Reads at low, even depth over long stretches of evenly spaced SNPs.

Such a stretch is active for more than 300 bases, and several places to cut it are
equally good but for the last bit of the activity. gatkrs up to 0.1.8 cut a few of
these elsewhere than GATK. Other simulated samples hardly ever have such a place, so
this one is for comparing with GATK after a change to the activity or the regions:

    simulate_even_spacing.py OUT SEED [LENGTH]

writes OUT.fa and OUT.bam with their indexes, for HaplotypeCaller -ERC GVCF of
both programs; compare_gvcf.py compares the two GVCFs. Needs samtools.
"""
import random
import subprocess
import sys

out, seed = sys.argv[1], int(sys.argv[2])
length = int(sys.argv[3]) if len(sys.argv) > 3 else 600_000
READ = 150
rng = random.Random(seed)
ref = [rng.choice("ACGT") for _ in range(length)]
alt = ref[:]
stretches, at = [], 400
while at < length - 3000:
    start, gap = at, rng.randint(18, 61)
    other = rng.choice([gap, gap, rng.randint(18, 61)])
    for i in range(rng.randint(8, 24)):
        alt[at] = {"A": "C", "C": "G", "G": "T", "T": "A"}[alt[at]]
        at += gap if i % 2 else other
    stretches.append((start, at))
    at += rng.randint(350, 500)

reads = []
for start, end in stretches:
    quality = chr(33 + rng.randint(17, 41)) * READ
    heterozygous = rng.random() < 1 / 3
    for layer in range(rng.randint(2, 5)):
        bases = ref if heterozygous and layer % 2 else alt
        for pos in range(start - READ - rng.randrange(READ), end + 100, READ):
            if pos >= 0:
                seq = "".join(bases[pos:pos + READ])
                reads.append((pos, f"{16 * (layer % 2)}\tchr1\t{pos + 1}\t60\t{READ}M"
                                   f"\t*\t0\t0\t{seq}\t{quality}\tRG:Z:1\n"))
reads.sort(key=lambda x: x[0])

with open(out + ".fa", "w") as f:
    f.write(">chr1\n")
    f.writelines("".join(ref[i:i + 80]) + "\n" for i in range(0, length, 80))
header = (f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n"
          "@RG\tID:1\tSM:S1\n")
sam = header + "".join(f"r{i}\t{line}" for i, (_, line) in enumerate(reads))
subprocess.run(["samtools", "view", "-b", "-o", out + ".bam", "-"], input=sam,
               text=True, check=True)
for command in (["index", out + ".bam"], ["faidx", out + ".fa"],
                ["dict", out + ".fa", "-o", out + ".dict"]):
    subprocess.run(["samtools", *command], check=True)
