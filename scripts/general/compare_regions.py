#!/usr/bin/env python3
"""Compare HaplotypeCaller GVCFs of general mode and GATK 4.7.0.0 on real reads.

Cuts regions of one BAM into pieces, runs GATK and gatkrs on each piece with
the same arguments, and compares every record line (all lines not starting
with '#') byte for byte. Several pieces run side by side. GATK's outputs are
kept, so a second run with another gatkrs build only repeats gatkrs.

    compare_regions.py -R ref.fa -I sample.bam --gatk path/to/gatk --out DIR \\
        [--gatkrs target/release/gatkrs] [--piece 1000000] [--jobs 4] \\
        [--threads 2] chr1A:1-20000000 [chr1B ...] [-- -ploidy 6]

Chromosomes longer than 512 Mb need a CSI index beside the BAM (GATK cannot
read such chromosomes from CRAM). Arguments after `--` go to both programs.
Prints one line per piece and the first differing records; exits 1 if any
record differs or a run fails. Needs only the Python standard library.
"""
import argparse, concurrent.futures as cf, gzip, os, subprocess, sys


def records(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                yield line


def key(line):
    f = line.split("\t", 5)
    return f[0], int(f[1]), f[3], f[4]


def compare(a, b):
    """Numbers of records, of variant records and of differing ones, and a few of these."""
    n = variants = 0
    x, y = records(a), records(b)
    only_a, only_b = {}, {}
    while True:
        p, q = next(x, None), next(y, None)
        if p is None and q is None:
            break
        if p is not None:
            n += 1
            variants += "\t<NON_REF>\t" not in p
        if p == q:
            continue
        if p is not None and only_b.get(key(p)) == p:
            del only_b[key(p)]
        elif p is not None:
            only_a[key(p)] = p
        if q is not None and only_a.get(key(q)) == q:
            del only_a[key(q)]
        elif q is not None:
            only_b[key(q)] = q
    keys = sorted(only_a.keys() | only_b.keys(), key=lambda k: k[1])
    return n, variants, len(keys), [(only_a.get(k), only_b.get(k)) for k in keys[:3]]


def main():
    argv = sys.argv[1:]
    extra = argv[argv.index("--") + 1 :] if "--" in argv else []
    if "--" in argv:
        argv = argv[: argv.index("--")]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-R", dest="ref", required=True)
    ap.add_argument("-I", dest="bam", required=True)
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--out", required=True)
    ap.add_argument("--piece", type=int, default=1_000_000)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--heap", default="4g")
    ap.add_argument("regions", nargs="+")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    with open(a.ref + ".fai") as f:
        length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in f}
    pieces = []
    for region in a.regions:
        contig, start, end = region, 1, length.get(region)
        if end is None:
            contig, span = region.rsplit(":", 1)
            start, end = (int(v.replace(",", "")) for v in span.split("-"))
        for s in range(start, end + 1, a.piece):
            pieces.append((contig, s, min(end, s + a.piece - 1)))

    def run(cmd, out):
        """Run cmd writing to a temporary name, so that `out` is always complete."""
        tmp = out.replace(".g.vcf.gz", ".part.g.vcf.gz")
        with open(out + ".log", "w") as log:
            r = subprocess.run([*cmd, "-O", tmp], stdout=log, stderr=subprocess.STDOUT)
        if r.returncode:
            raise RuntimeError(f"failed, see {out}.log")
        os.replace(tmp, out)

    def one(piece):
        contig, s, e = piece
        name = f"{a.out}/{os.path.basename(a.bam)}.{contig}_{s}_{e}{''.join(extra)}"
        common = ["HaplotypeCaller", "-R", a.ref, "-I", a.bam, "-ERC", "GVCF", "-L", f"{contig}:{s}-{e}", *extra]
        gatk, ours = f"{name}.gatk.g.vcf.gz", f"{name}.gatkrs.g.vcf.gz"
        try:
            if not os.path.exists(gatk):
                run(
                    [a.gatk, "--java-options", f"-Xmx{a.heap}", *common,
                     "--native-pair-hmm-threads", "1", "--create-output-variant-index", "false"],
                    gatk,
                )
            run([a.gatkrs, *common, "--rust-mode", "general", "--threads", str(a.threads)], ours)
        except RuntimeError as e:
            return piece, None, str(e)
        return piece, compare(gatk, ours), None

    total, bad = [0, 0, 0], 0
    with cf.ThreadPoolExecutor(a.jobs) as pool:
        for job in cf.as_completed([pool.submit(one, p) for p in pieces]):
            (contig, s, e), result, error = job.result()
            if error:
                bad += 1
                print(f"{contig}:{s}-{e} {error}", flush=True)
                continue
            n, variants, different, examples = result
            total = [t + v for t, v in zip(total, (n, variants, different))]
            print(f"{contig}:{s}-{e} {n} records, {variants} variants, {different} different", flush=True)
            for g, r in examples:
                print(f"  GATK   {(g or '(none)').strip()}\n  gatkrs {(r or '(none)').strip()}", flush=True)
    print(f"total: {total[0]} records, {total[1]} variants, {total[2]} different; {bad} pieces failed")
    sys.exit(bool(total[2] or bad))


if __name__ == "__main__":
    main()
