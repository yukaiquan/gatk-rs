#!/usr/bin/env python3
"""Write a synthetic joint VCF with the fields and allele combinations of GenotypeGVCFs.

    simulate_joint_vcf.py OUT.vcf.gz [--records 2000] [--samples 6] [--seed 1]
                          [--ploidy 2] [--odd] [--unsorted-samples]

Everything is random and synthetic: SNPs, indels, up to six alternate alleles, `*`,
phased genotypes, samples without a call or without reads. --odd adds what
GenotypeGVCFs does not write but other programs do: FT, partly missing and
half-missing genotypes, several ploidies in a record, fields that are missing or
of another length, extra fields. OUT ending in .gz is BGZF with a .tbi made by
`gatkrs IndexFeatureFile` or GATK afterwards. Standard library only.
"""
import argparse, itertools, math, random

from rare_cases import bgzip

CONTIGS = [("chr1", 60_000_000), ("chr2", 40_000_000)]
INFO = """AC A Integer;AF A Float;AN 1 Integer;BaseQRankSum 1 Float;DP 1 Integer;END 1 Integer
ExcessHet 1 Float;FS 1 Float;InbreedingCoeff 1 Float;MLEAC A Integer;MLEAF A Float;MQ 1 Float
MQRankSum 1 Float;QD 1 Float;RAW_MQandDP 2 Integer;ReadPosRankSum 1 Float;SOR 1 Float"""
FORMAT = """AD R Integer;DP 1 Integer;GQ 1 Integer;GT 1 String;MIN_DP 1 Integer;PGT 1 String
PID 1 String;PL G Integer;PS 1 Integer;RGQ 1 Integer;SB 4 Integer"""
ODD_INFO = "DB 0 Flag;NOTE . String"
ODD_FORMAT = "FT . String;GP G Float;XX . String"


def number(d):
    """A float as HTSJDK writes it."""
    if d < 1:
        if d < 0.01:
            return "%.3e" % d if abs(d) >= 1e-20 else "0.00"
        return "%.3f" % d
    return "%.2f" % d


def header(names, odd):
    out = ["##fileformat=VCFv4.2",
           '##ALT=<ID=NON_REF,Description="Represents any possible alternative allele">',
           '##FILTER=<ID=LowQual,Description="Low quality">']
    for kind, text in [("FORMAT", FORMAT + (";" + ODD_FORMAT if odd else "")),
                       ("INFO", INFO + (";" + ODD_INFO if odd else ""))]:
        rows = sorted(x.split() for x in text.replace("\n", ";").split(";"))
        out += [f'##{kind}=<ID={i},Number={n},Type={t},Description="{i} of the simulation">'
                for i, n, t in rows]
    out += [f"##contig=<ID={n},length={l}>" for n, l in CONTIGS]
    out += ["##source=GenotypeGVCFs"]
    return "\n".join(out + ["\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + names)])


def alleles(rng):
    base = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    kind = rng.random()
    n = 1 if rng.random() < 0.8 else rng.randint(2, 6)
    ref = base(1)
    if kind > 0.75:
        ref = base(rng.choice([1, 1, 2, 3, 5, 8, 30]))
    alts = set()
    while len(alts) < n:
        if len(ref) == 1 and kind < 0.75 and n <= 3:
            a = base(1)
        else:
            a = rng.choice([ref[0] + base(rng.randint(1, 12)), ref[:rng.randint(1, len(ref))],
                            ref + base(rng.randint(1, 4)), base(1) + ref[1:],
                            ref[:-1] + base(1)])
        if a != ref:
            alts.add(a)
    alts = list(alts)
    if rng.random() < 0.08:
        alts.insert(rng.randint(0, len(alts)), "*")
    return ref, alts


def genotypes(ploidy, n):
    """All genotypes in the order of PL."""
    return sorted(itertools.combinations_with_replacement(range(n), ploidy), key=lambda g: g[::-1])


def sample(rng, n, ploidy, freq, phase, pos, odd, orders):
    """The fields of one sample."""
    if odd and rng.random() < 0.1:
        ploidy = rng.choice([1, 2, 3, 4])
    order = orders.setdefault((ploidy, n), genotypes(ploidy, n)) if n * ploidy <= 16 else None
    dp = max(0, int(rng.gauss(12, 6)))
    if dp == 0 or rng.random() < 0.03:
        dp = 0 if rng.random() < 0.8 else dp
        pl = "0" + ",0" * (len(order) - 1) if order else "."
        gt = "/".join("." * ploidy)
        f = {"GT": gt, "AD": ",".join("0" * n), "DP": str(dp), "GQ": ".", "PL": pl}
        if rng.random() < 0.5:
            f = {"GT": "/".join("0" * ploidy), "AD": f["AD"], "DP": str(dp), "GQ": "0", "PL": pl}
        return f
    gt = sorted(rng.choices(range(n), freq)[0] for _ in range(ploidy))
    counts = [0] * n
    for _ in range(dp):
        counts[rng.choice(gt)] += 1
    f = {"GT": "/".join(map(str, gt)), "AD": ",".join(map(str, counts)), "DP": str(dp)}
    if order:
        pls = [rng.randint(1, 40) * (1 + dp // 3) for _ in order]
        pls[order.index(tuple(gt))] = 0
        f["PL"] = ",".join(map(str, pls))
        f["GQ"] = str(min(99, sorted(pls)[1]) if len(pls) > 1 else 0)
        if rng.random() < 0.04:
            f["GQ"] = "0"
    else:
        f["GQ"] = str(rng.randint(0, 99))
    if phase and ploidy == 2:
        pid = f"{pos - pos % 100}_A_C"
        if gt[0] != gt[1]:
            f["GT"] = "|".join(map(str, gt))
        f.update(PGT=rng.choice(["0|1", "1|0"]), PID=pid, PS=str(pos - pos % 100))
    if odd:
        if rng.random() < 0.15:
            f["FT"] = rng.choice(["PASS", "lowGQ", "b;a", "."])
        if rng.random() < 0.1:
            f["GT"] = f["GT"].replace(str(gt[-1]), ".", 1)
        if rng.random() < 0.05:
            f["GT"] = "."
        if rng.random() < 0.1:
            f["XX"] = rng.choice(["a", ".,.", "1,2", "x|y"])
        if rng.random() < 0.1:
            f["GP"] = ",".join(["0.5"] * n)
        for key in ["AD", "DP", "GQ", "PL"]:
            if rng.random() < 0.05:
                f[key] = "."
        if rng.random() < 0.03:
            f["PL"] = "0,1,2"
        if rng.random() < 0.03:
            f["AD"] = ",".join("." * n)
        if rng.random() < 0.03:
            f["GQ"] = rng.choice(["150", "12.5", "-1", "7.4"])
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--records", type=int, default=2000)
    ap.add_argument("--samples", type=int, default=6)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--odd", action="store_true")
    ap.add_argument("--unsorted-samples", action="store_true")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    names = sorted(f"S{i}" for i in range(a.samples))
    if a.unsorted_samples:
        rng.shuffle(names)
    lines, pos, contig, orders = [header(names, a.odd)], 1000, 0, {}
    for record in range(a.records):
        if contig == 0 and record >= a.records * 0.6:
            contig, pos = 1, 500
        # Dense enough that trimming can move a record past the next ones.
        pos += rng.choice([0, 1, 1, 2, 3, 8, 40, 200, 900])
        ref, alts = alleles(rng)
        n = len(alts) + 1
        alt_freq = rng.random() ** 2
        freq = [1 - alt_freq] + [alt_freq * rng.random() for _ in alts]
        phase = rng.random() < 0.2
        data = [sample(rng, n, a.ploidy, freq, phase and rng.random() < 0.6, pos, a.odd, orders)
                for _ in names]
        called = [int(x) for f in data for x in f["GT"].replace("|", "/").split("/") if x != "."]
        ac = [called.count(i) for i in range(1, n)]
        an = len(called)
        qual = rng.expovariate(1 / 900)
        info = {"AC": ",".join(map(str, ac)), "AN": str(an),
                "AF": ",".join(number(c / an if an else 0.0) for c in ac),
                "DP": str(sum(int(f["DP"]) if f["DP"].isdigit() else 0 for f in data)),
                "ExcessHet": "%.4f" % rng.uniform(0, 5), "FS": "%.3f" % rng.expovariate(1 / 15),
                "MLEAC": ",".join(map(str, ac)),
                "MLEAF": ",".join(number(c / an if an else 0.0) for c in ac),
                "MQ": "%.2f" % rng.uniform(25, 60), "QD": "%.2f" % rng.uniform(0, 36),
                "SOR": "%.3f" % rng.uniform(0, 5)}
        if rng.random() < 0.6:
            for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"]:
                info[key] = number(round(rng.gauss(0, 3), 3))
        if a.samples >= 10:
            info["InbreedingCoeff"] = "%.4f" % rng.uniform(-1, 1)
        if a.odd:
            if rng.random() < 0.2:
                info["DB"] = None
            if rng.random() < 0.1:
                info["NOTE"] = rng.choice(["a,b", "x", "."])
            for key in ["AC", "AF", "AN", "DP", "QD"]:
                if rng.random() < 0.05:
                    del info[key]
        keys = [k for k in ["GT", "AD", "DP", "FT", "GP", "GQ", "PGT", "PID", "PL", "PS", "XX"]
                if any(k in f for f in data)]
        columns = []
        for f in data:
            values = [f.get(k, ".") for k in keys]
            while len(values) > 1 and values[-1].strip(".,") == "":
                values.pop()
            columns.append(":".join(values))
        text = ";".join(k if v is None else f"{k}={v}" for k, v in sorted(info.items()))
        shown = ("%.2f" % qual).removesuffix(".00")
        filt = "LowQual" if qual < 30 else "."
        ident = f"rs{record}" if rng.random() < 0.05 else "."
        lines.append("\t".join([CONTIGS[contig][0], str(pos), ident, ref, ",".join(alts), shown, filt,
                                text, ":".join(keys), *columns]))
    text = ("\n".join(lines) + "\n").encode()
    with open(a.out, "wb") as f:
        f.write(bgzip(text) if a.out.endswith(".gz") else text)


if __name__ == "__main__":
    main()
