#!/usr/bin/env python3
"""End-to-end check of the general-mode pipeline against GATK 4.7.

For one simulated cohort directory (from simulate_cohort.py: ref.fa, S*.bam or
S*.cram, truth.vcf) this runs the full chain twice,

    gatkrs HaplotypeCaller/CombineGVCFs/GenotypeGVCFs --rust-mode general
    gatk   HaplotypeCaller/CombineGVCFs/GenotypeGVCFs

and reports how the two final multi-sample VCFs compare with each other and
with the simulation truth.  Outputs go to <dir>/e2e/{gatkrs,gatk}/.

Usage:
    e2e.py --dir tests/work/sim2 --gatk upstream/gatk-4.7.0.0/gatk \\
           [--gatkrs target/release/gatkrs] [--ploidy 2] [--input bam|cram] [--jobs 4]
           [--json report.json]

Requires only the Python standard library.  The cohort is synthetic, so the
truth comparison measures the pipeline, not real-data accuracy.
"""
import argparse, concurrent.futures as cf, glob, gzip, json, os, subprocess, sys, time


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        sys.exit(f"failed ({r.returncode}): {' '.join(cmd)}\nsee {log}")


def pipeline(tool, args, samples, inputs, out):
    os.makedirs(out, exist_ok=True)
    ref = os.path.join(args.dir, "ref.fa")
    general = ["--rust-mode", "general"] if tool == "gatkrs" else []
    exe = args.gatkrs if tool == "gatkrs" else args.gatk
    t0 = time.time()

    def call(i):
        s, bam = samples[i], inputs[i]
        cmd = [exe, "HaplotypeCaller", *general, "-R", ref, "-I", bam,
               "-O", os.path.join(out, f"{s}.g.vcf.gz"), "-ERC", "GVCF"]
        if args.ploidy != 2:
            cmd += ["-ploidy", str(args.ploidy)]
        run(cmd, os.path.join(out, f"{s}.hc.log"))

    with cf.ThreadPoolExecutor(args.jobs) as ex:
        list(ex.map(call, range(len(samples))))
    t1 = time.time()
    combined = os.path.join(out, "cohort.g.vcf.gz")
    cmd = [exe, "CombineGVCFs", *general, "-R", ref, "-O", combined]
    for s in samples:
        cmd += ["-V", os.path.join(out, f"{s}.g.vcf.gz")]
    run(cmd, os.path.join(out, "combine.log"))
    t2 = time.time()
    joint = os.path.join(out, "cohort.vcf.gz")
    run([exe, "GenotypeGVCFs", *general, "-R", ref, "-V", combined, "-O", joint],
        os.path.join(out, "genotype.log"))
    t3 = time.time()
    return joint, {"HaplotypeCaller": t1 - t0, "CombineGVCFs": t2 - t1,
                   "GenotypeGVCFs": t3 - t2}


REFERENCE = {}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip().upper())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def normalize(chrom, pos, ref, alt):
    """Left-aligned, minimal representation of one REF/ALT pair (vt normalize)."""
    seq = REFERENCE[chrom]
    while True:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt, changed = ref[:-1], alt[:-1], True
        if (not ref or not alt) and pos > 1:
            b = seq[pos - 2]
            ref, alt, pos, changed = b + ref, b + alt, pos - 1, True
        if not changed:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (chrom, pos, ref, alt)


def load(path):
    """{(chrom, pos): (ref, alts, {sample: sorted allele keys or None}), lines}."""
    op = gzip.open if path.endswith(".gz") else open
    sites, lines, names = {}, {}, []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = t[9:]
                continue
            chrom, pos, ref, alts = t[0], int(t[1]), t[3], t[4].split(",")
            keys = [None] + [normalize(chrom, pos, ref, a) if a != "*" else None for a in alts]
            fmt = t[8].split(":")
            gts = {}
            for name, col in zip(names, t[9:]):
                gt = col.split(":")[fmt.index("GT")]
                al = gt.replace("|", "/").split("/")
                if "." in al:
                    gts[name] = None
                else:
                    gts[name] = tuple(sorted((keys[int(a)] or ("REF",)) if int(a) else ("REF",)
                                             for a in al))
            sites[(chrom, pos)] = (ref, alts, gts, keys)
            lines[(chrom, pos)] = "\t".join(t[:5] + t[6:])
    return sites, lines, names


def allele_set(sites):
    return {k for (_, _, _, keys) in sites.values() for k in keys[1:] if k}


def genotype_table(sites):
    """{(allele-set key, sample): genotype} using the site's alt alleles as key."""
    out = {}
    for (chrom, pos), (_, _, gts, keys) in sites.items():
        site_key = tuple(sorted(k for k in keys[1:] if k))
        for s, g in gts.items():
            out[(site_key, s)] = g
    return out


def compare(a_path, b_path):
    a, a_lines, names = load(a_path)
    b, b_lines, _ = load(b_path)
    aa, bb = allele_set(a), allele_set(b)
    ga, gb = genotype_table(a), genotype_table(b)
    shared = [k for k in ga if k in gb]
    called = [k for k in shared if ga[k] is not None and gb[k] is not None]
    same = sum(1 for k in called if ga[k] == gb[k])
    identical = sum(1 for k in a_lines if b_lines.get(k) == a_lines[k])
    return {
        "sites": [len(a), len(b)],
        "alleles": [len(aa), len(bb)],
        "alleles_shared": len(aa & bb),
        "records_identical": identical,
        "genotypes_compared": len(called),
        "genotypes_same": same,
        "no_calls": [sum(1 for k in shared if ga[k] is None), sum(1 for k in shared if gb[k] is None)],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--input", choices=["bam", "cram"], default="bam")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--json")
    args = ap.parse_args()
    args.gatk = os.path.abspath(args.gatk)
    args.gatkrs = os.path.abspath(args.gatkrs)

    inputs = sorted(glob.glob(os.path.join(args.dir, f"S*.{args.input}")),
                    key=lambda p: int(os.path.basename(p)[1:].split(".")[0]))
    if not inputs:
        sys.exit(f"no S*.{args.input} in {args.dir}")
    samples = [os.path.basename(p).split(".")[0] for p in inputs]
    REFERENCE.update(read_fasta(os.path.join(args.dir, "ref.fa")))

    report = {"dir": args.dir, "ploidy": args.ploidy, "samples": len(samples), "input": args.input}
    outs = {}
    for tool in ("gatkrs", "gatk"):
        joint, times = pipeline(tool, args, samples, inputs, os.path.join(args.dir, "e2e", tool))
        outs[tool] = joint
        report[f"seconds_{tool}"] = {k: round(v, 1) for k, v in times.items()}
    truth = os.path.join(args.dir, "truth.vcf")
    report["gatkrs_vs_gatk"] = compare(outs["gatkrs"], outs["gatk"])
    for tool in ("gatkrs", "gatk"):
        report[f"{tool}_vs_truth"] = compare(outs[tool], truth)

    r = report["gatkrs_vs_gatk"]
    print(f"{args.dir}: {len(samples)} samples, ploidy {args.ploidy}, {args.input}")
    print(f"  gatkrs vs GATK: sites {r['sites'][0]} / {r['sites'][1]}, "
          f"identical records {r['records_identical']}, "
          f"genotypes same {r['genotypes_same']}/{r['genotypes_compared']}")
    for tool in ("gatkrs", "gatk"):
        t = report[f"{tool}_vs_truth"]
        print(f"  {tool} vs truth: alleles found {t['alleles_shared']}/{t['alleles'][1]}, "
              f"extra {t['alleles'][0] - t['alleles_shared']}, "
              f"genotypes right {t['genotypes_same']}/{t['genotypes_compared']}, "
              f"no-calls {t['no_calls'][0]}")
        s = report[f"seconds_{tool}"]
        print(f"  {tool} seconds: " + ", ".join(f"{k} {v}" for k, v in s.items()))
    if args.json:
        with open(args.json, "w") as f:
            json.dump(report, f, indent=1)


if __name__ == "__main__":
    main()
