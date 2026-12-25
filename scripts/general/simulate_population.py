#!/usr/bin/env python3
"""Simulate a larger cohort for the joint steps: many samples, rare alleles.

Like simulate_cohort.py (which it uses), with two differences: allele
frequencies come from a beta distribution, so most variants are rare, and the
samples are simulated in parallel, each from its own random stream.

Requires: pysam, mappy.  Example (the 100-sample cohort in
docs/GENERAL-PIPELINE.md):
    python3 scripts/general/simulate_population.py --out tests/work/wide \\
        --samples 100 --lengths 100000,50000 --depth 10 --density 0.012 --seed 11
"""
import argparse, multiprocessing, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mappy, pysam
import simulate_cohort as sim


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", type=int, required=True)
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--lengths", default="100000,50000")
    ap.add_argument("--depth", type=float, default=10)
    ap.add_argument("--density", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    contigs = sim.make_reference(rng, [int(x) for x in a.lengths.split(",")])
    fa = os.path.join(a.out, "ref.fa")
    with open(fa, "w") as f:
        for name, seq in contigs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")
    pysam.faidx(fa)
    with open(os.path.join(a.out, "ref.dict"), "w") as f:
        f.write("@HD\tVN:1.6\n")
        for name, seq in contigs:
            f.write(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
    pool = sim.make_variants(rng, contigs, a.density, 0.15)
    for v in pool:
        most = 0.9 / len(v["freqs"])
        v["freqs"] = [min(most, rng.betavariate(0.35, 1.6)) for _ in v["freqs"]]
    sim.draw_genotypes(rng, pool, a.samples, a.ploidy)
    aligner = mappy.Aligner(fa, preset="sr")

    global one

    def one(s):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"},
                  "SQ": [{"SN": n, "LN": len(q)} for n, q in contigs],
                  "RG": [{"ID": f"rg{s}", "SM": f"S{s:03d}", "PL": "ILLUMINA", "LB": f"lib{s}"}]}
        sim.simulate_sample(random.Random(a.seed * 1000 + s), aligner, contigs, pool, s,
                            a.ploidy, a.depth, 150, os.path.join(a.out, f"S{s:03d}.bam"), header)

    # Forked workers share the reference, variants and aligner.
    with multiprocessing.get_context("fork").Pool(a.jobs) as p:
        p.map(one, range(a.samples), chunksize=1)


if __name__ == "__main__":
    main()
