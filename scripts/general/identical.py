#!/usr/bin/env python3
"""Check that general mode writes the same records as GATK 4.7.0.0.

For one simulated cohort directory (from simulate_cohort.py or
simulate_population.py: ref.fa, S*.bam) this runs, beside each other,

    gatk   HaplotypeCaller -ERC GVCF, CombineGVCFs, GenotypeGVCFs
    gatkrs the same three with --rust-mode general, once per --threads value

and compares every record line (all lines not starting with '#') of each
output with GATK's, byte for byte. Header lines differ by design (command
lines, dates, the source) and are not compared. It also reports the wall time
of the gatkrs runs and HaplotypeCaller's peak memory.

Usage:
    identical.py --dir tests/work/sim2 --gatk upstream/gatk-4.7.0.0/gatk \\
                 [--gatkrs target/release/gatkrs] [--ploidy 2] [--threads 1,4]
                 [--jobs 4] [--json report.json]

Outputs go to <dir>/identical/{gatk,gatkrs-t<N>}/; existing GATK outputs are
reused, so a second run only reruns gatkrs. Exits 1 if any record differs.
Requires only the Python standard library.
"""
import argparse, concurrent.futures as cf, glob, gzip, json, os, subprocess, sys, time


def run(cmd, log):
    """Run cmd; return (wall seconds, peak resident memory in MB)."""
    t0 = time.time()
    with open(log, "w") as f:
        p = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
    p.returncode = os.waitstatus_to_exitcode(status)
    if p.returncode != 0:
        sys.exit(f"failed ({p.returncode}): {' '.join(cmd)}\nsee {log}")
    return time.time() - t0, ru.ru_maxrss / 1024


def records(path):
    with gzip.open(path, "rt") as f:
        return [line for line in f if not line.startswith("#")]


def differing(a, b):
    ra, rb = records(a), records(b)
    return len(ra), sum(x != y for x, y in zip(ra, rb)) + abs(len(ra) - len(rb))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--threads", default="1,4")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--json")
    args = ap.parse_args()
    ref = os.path.join(args.dir, "ref.fa")
    bams = sorted(glob.glob(os.path.join(args.dir, "S*.bam")),
                  key=lambda p: int(os.path.basename(p)[1:-4]))
    samples = [os.path.basename(b)[:-4] for b in bams]
    threads = [int(t) for t in args.threads.split(",")]
    base = os.path.join(args.dir, "identical")
    ploidy = ["-ploidy", str(args.ploidy)]

    def hc(exe, general, out, extra):
        os.makedirs(out, exist_ok=True)

        def one(i):
            g = os.path.join(out, f"{samples[i]}.g.vcf.gz")
            if not general and os.path.exists(g):
                return None
            cmd = [exe, "HaplotypeCaller", *general, "-R", ref, "-I", bams[i],
                   "-O", g, "-ERC", "GVCF", *ploidy, *extra]
            return run(cmd, os.path.join(out, f"{samples[i]}.hc.log"))

        jobs = args.jobs if not extra else max(1, args.jobs // int(extra[1]))
        with cf.ThreadPoolExecutor(jobs) as ex:
            return list(ex.map(one, range(len(samples))))

    def joint(exe, general, out, extra):
        """Outputs and seconds of CombineGVCFs and GenotypeGVCFs."""
        c = os.path.join(out, "cohort.g.vcf.gz")
        j = os.path.join(out, "cohort.vcf.gz")
        used = []
        if general or not os.path.exists(j):
            cmd = [exe, "CombineGVCFs", *general, "-R", ref, "-O", c, *extra]
            for s in samples:
                cmd += ["-V", os.path.join(out, f"{s}.g.vcf.gz")]
            used.append(run(cmd, os.path.join(out, "combine.log"))[0])
            cmd = [exe, "GenotypeGVCFs", *general, "-R", ref, "-V", c, "-O", j, *extra]
            used.append(run(cmd, os.path.join(out, "genotype.log"))[0])
        return c, j, used

    gdir = os.path.join(base, "gatk")
    hc(args.gatk, [], gdir, [])
    gc, gj, _ = joint(args.gatk, [], gdir, [])
    report = {"dir": args.dir, "samples": len(samples), "ploidy": args.ploidy, "runs": {}}
    bad = 0
    for t in threads:
        rdir = os.path.join(base, f"gatkrs-t{t}")
        general, extra = ["--rust-mode", "general"], ["--threads", str(t)]
        stats = hc(args.gatkrs, general, rdir, extra)
        n = d = 0
        for s in samples:
            a, b = differing(os.path.join(rdir, f"{s}.g.vcf.gz"), os.path.join(gdir, f"{s}.g.vcf.gz"))
            n, d = n + a, d + b
        run_report = {
            "gvcf_records": n, "gvcf_different": d,
            "hc_seconds_mean": round(sum(x[0] for x in stats) / len(stats), 2),
            "hc_peak_mb_max": round(max(x[1] for x in stats)),
        }
        bad += d
        rc, rj, used = joint(args.gatkrs, general, rdir, extra)
        for name, a, b, secs in (("combined", rc, gc, used[0]), ("joint", rj, gj, used[1])):
            n2, d2 = differing(a, b)
            run_report[f"{name}_records"], run_report[f"{name}_different"] = n2, d2
            run_report[f"{name}_seconds"] = round(secs, 2)
            bad += d2
        report["runs"][f"threads={t}"] = run_report
        print(f"{args.dir} threads={t}: " + ", ".join(f"{k2} {v}" for k2, v in run_report.items()))
    if args.json:
        with open(args.json, "w") as f:
            json.dump(report, f, indent=1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
