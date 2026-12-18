#!/usr/bin/env python3
"""Simulate a small synthetic cohort for the general-mode pipeline tests.

Writes reference FASTA (+.fai/.dict), one coordinate-sorted, indexed BAM per
sample (minimap2/mappy short-read alignments of simulated paired-end reads),
with --cram also an indexed CRAM per sample, and a truth VCF.  Everything is synthetic and deterministic for a given seed.

Requires: pysam, mappy.  Example:
    python3 scripts/general/simulate_cohort.py --out tests/work/sim2 --ploidy 2 --samples 4
"""
import argparse, os, random, sys
import mappy, pysam

BASES = "ACGT"
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def make_reference(rng, lengths):
    contigs = []
    for i, n in enumerate(lengths):
        seq = [rng.choice(BASES) for _ in range(n)]
        # sprinkle short tandem repeats so indel left-alignment matters
        for _ in range(n // 2000):
            unit = "".join(rng.choice(BASES) for _ in range(rng.randint(1, 4)))
            rep = unit * rng.randint(4, 10)
            p = rng.randint(200, n - 200 - len(rep))
            seq[p:p + len(rep)] = list(rep)
        contigs.append((f"chr{i + 1}", "".join(seq)))
    return contigs


def make_variants(rng, contigs, density, multi_frac):
    pool = []
    for name, seq in contigs:
        n = len(seq)
        pos = 300
        while True:
            pos += rng.randint(int(0.5 / density), int(1.5 / density))
            if pos > n - 300:
                break
            kind = rng.random()
            ref_base = seq[pos]
            if kind < 0.7:
                alts = [b for b in BASES if b != ref_base]
                rng.shuffle(alts)
                k = 2 if rng.random() < multi_frac else 1
                alleles = [(seq[pos], a) for a in alts[:k]]
            elif kind < 0.85:
                L = rng.randint(1, 8)
                ins = "".join(rng.choice(BASES) for _ in range(L))
                alleles = [(seq[pos], seq[pos] + ins)]
            else:
                L = rng.randint(1, 8)
                alleles = [(seq[pos:pos + L + 1], seq[pos])]
            freqs = [rng.uniform(0.15, 0.85) for _ in alleles]
            s = sum(freqs)
            if s > 0.95:
                freqs = [f * 0.95 / s for f in freqs]
            pool.append(dict(contig=name, pos=pos, ref=alleles[0][0],
                             alleles=alleles, freqs=freqs))
    return pool


def draw_genotypes(rng, pool, nsamples, ploidy):
    for v in pool:
        gts = []
        for _ in range(nsamples):
            gt = []
            for _ in range(ploidy):
                r = rng.random(); acc = 0.0; a = 0
                for i, f in enumerate(v["freqs"]):
                    acc += f
                    if r < acc:
                        a = i + 1
                        break
                gt.append(a)
            gts.append(gt)
        v["gts"] = gts


def haplotype(seq, contig, pool, sample, copy):
    out = []
    last = 0
    for v in pool:
        if v["contig"] != contig:
            continue
        a = v["gts"][sample][copy]
        if a == 0:
            continue
        ref, alt = v["alleles"][a - 1]
        p = v["pos"]
        if p < last:
            continue
        out.append(seq[last:p])
        out.append(alt)
        last = p + len(ref)
    out.append(seq[last:])
    return "".join(out)


def qual_profile(rng, n):
    q = []
    for i in range(n):
        base = 37 if i < n * 0.7 else 37 - int((i - n * 0.7) / (n * 0.3) * 17)
        q.append(max(2, min(41, base + rng.randint(-5, 3))))
    return q


def mutate(rng, s, quals):
    out = list(s)
    for i, qv in enumerate(quals):
        if rng.random() < 10 ** (-qv / 10):
            out[i] = rng.choice([b for b in BASES if b != out[i]])
    return "".join(out)


def simulate_sample(rng, aligner, contigs, pool, sample, ploidy, depth, rlen, outbam, header):
    reads = []
    qid = 0
    for name, seq in contigs:
        haps = [haplotype(seq, name, pool, sample, c) for c in range(ploidy)]
        npairs = int(depth * len(seq) / (2 * rlen))
        for _ in range(npairs):
            h = haps[rng.randrange(ploidy)]
            frag = max(rlen + 20, int(rng.gauss(350, 35)))
            if frag >= len(h):
                continue
            st = rng.randrange(0, len(h) - frag)
            f = h[st:st + frag]
            r1 = f[:rlen]; r2 = rc(f[-rlen:])
            if rng.random() < 0.5:
                r1, r2 = rc(f[-rlen:]), f[:rlen]
            q1 = qual_profile(rng, rlen); q2 = qual_profile(rng, rlen)
            r1 = mutate(rng, r1, q1); r2 = mutate(rng, r2, q2)
            qid += 1
            # 2% PCR/optical duplicates of the previous pair
            dup = qid > 1 and rng.random() < 0.02
            reads.append((f"s{sample}_{qid}", r1, q1, r2, q2, dup))
    out = pysam.AlignmentFile(outbam + ".unsorted.bam", "wb", header=header)
    for qn, r1, q1, r2, q2, dup in reads:
        hits = []
        for s in (r1, r2):
            h = [x for x in aligner.map(s) if x.is_primary]
            hits.append(h[0] if h else None)
        recs = []
        for i, (s, q, h) in enumerate(((r1, q1, hits[0]), (r2, q2, hits[1]))):
            a = pysam.AlignedSegment(header=out.header)
            a.query_name = qn
            flag = 0x1 | (0x40 if i == 0 else 0x80)
            if h is None:
                flag |= 0x4
                a.query_sequence = s
                a.query_qualities = pysam.qualitystring_to_array("".join(chr(x + 33) for x in q))
            else:
                seq = s if h.strand > 0 else rc(s)
                qq = q if h.strand > 0 else q[::-1]
                if h.strand < 0:
                    flag |= 0x10
                a.reference_name = h.ctg
                a.reference_start = h.r_st
                body = [(op, ln) for ln, op in h.cigar]
                qlen = sum(ln for op, ln in body if op in (0, 1, 7, 8))
                lead = h.q_st if h.strand > 0 else len(s) - h.q_en
                tail = len(s) - lead - qlen
                if tail < 0:
                    lead, tail = max(0, len(s) - qlen), 0
                ops = ([(4, lead)] if lead > 0 else []) + body + ([(4, tail)] if tail > 0 else [])
                a.cigartuples = ops
                a.mapping_quality = h.mapq
                a.query_sequence = seq
                a.query_qualities = pysam.qualitystring_to_array("".join(chr(x + 33) for x in qq))
            if dup:
                flag |= 0x400
            a.flag = flag
            a.set_tag("RG", f"rg{sample}")
            recs.append((a, h))
        (a1, h1), (a2, h2) = recs
        for a, me, mh in ((a1, a2, h2), (a2, a1, h1)):
            if mh is None:
                a.flag |= 0x8
                if not a.is_unmapped:
                    a.next_reference_id = a.reference_id; a.next_reference_start = a.reference_start
            else:
                a.next_reference_id = me.reference_id
                a.next_reference_start = me.reference_start
                if me.is_reverse:
                    a.flag |= 0x20
            if a.is_unmapped and mh is not None:
                a.reference_id = me.reference_id; a.reference_start = me.reference_start
        if h1 is not None and h2 is not None and h1.ctg == h2.ctg and h1.strand != h2.strand:
            lo = min(a1.reference_start, a2.reference_start)
            hi = max(a1.reference_end, a2.reference_end)
            if hi - lo < 1000:
                a1.flag |= 0x2; a2.flag |= 0x2
                tl = hi - lo
                if a1.reference_start <= a2.reference_start:
                    a1.template_length, a2.template_length = tl, -tl
                else:
                    a1.template_length, a2.template_length = -tl, tl
        out.write(a1); out.write(a2)
    out.close()
    pysam.sort("-o", outbam, outbam + ".unsorted.bam")
    os.remove(outbam + ".unsorted.bam")
    pysam.index(outbam)


def write_truth(path, contigs, pool, nsamples, ploidy):
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for name, seq in contigs:
            f.write(f"##contig=<ID={name},length={len(seq)}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(f"S{i}" for i in range(nsamples)) + "\n")
        for v in pool:
            ref = max((r for r, _ in v["alleles"]), key=len)
            alts = []
            for r, a in v["alleles"]:
                alts.append(a + ref[len(r):])
            gts = ["/".join(str(x) for x in sorted(g)) for g in v["gts"]]
            if all(set(g) == {0} for g in v["gts"]):
                continue
            f.write(f"{v['contig']}\t{v['pos'] + 1}\t.\t{ref}\t{','.join(alts)}\t.\t.\t.\tGT\t"
                    + "\t".join(gts) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--samples", type=int, default=4)
    ap.add_argument("--lengths", default="40000,25000")
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--density", type=float, default=1 / 300)
    ap.add_argument("--multi-frac", type=float, default=0.1)
    ap.add_argument("--read-length", type=int, default=150)
    ap.add_argument("--cram", action="store_true",
                    help="also write S*.cram (+.crai) against ref.fa")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    contigs = make_reference(rng, [int(x) for x in a.lengths.split(",")])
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
    pool = make_variants(rng, contigs, a.density, a.multi_frac)
    draw_genotypes(rng, pool, a.samples, a.ploidy)
    write_truth(os.path.join(a.out, "truth.vcf"), contigs, pool, a.samples, a.ploidy)
    aligner = mappy.Aligner(fa, preset="sr")
    for s in range(a.samples):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"},
                  "SQ": [{"SN": n, "LN": len(q)} for n, q in contigs],
                  "RG": [{"ID": f"rg{s}", "SM": f"S{s}", "PL": "ILLUMINA", "LB": f"lib{s}"}]}
        simulate_sample(rng, aligner, contigs, pool, s, a.ploidy, a.depth, a.read_length,
                        os.path.join(a.out, f"S{s}.bam"), header)
        if a.cram:
            bam = os.path.join(a.out, f"S{s}.bam")
            cram = os.path.join(a.out, f"S{s}.cram")
            pysam.view("-C", "-T", fa, "-o", cram, bam, catch_stdout=False)
            pysam.index(cram)
        print(f"sample S{s} done", file=sys.stderr)


if __name__ == "__main__":
    main()
