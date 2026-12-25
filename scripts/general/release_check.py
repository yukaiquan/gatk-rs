#!/usr/bin/env python3
"""Check a built gatkrs against stored GATK 4.7.0.0 records.

The release workflow runs this on every platform it builds for, on the
unpacked download itself. It needs only the Python standard library and the
data in tests/fixtures/release-check: two small simulated cohorts (diploid and
hexaploid, from simulate_cohort.py) with the records GATK 4.7.0.0 wrote for
them. General mode runs from BAM (and one CRAM) to the joint VCF at 1 and 4
threads, and every record line is compared byte for byte.

Usage:
    release_check.py [--allow-different] [--summary FILE --label NAME] -- PROGRAM [ARG...]
    release_check.py --update --gatk path/to/gatk-4.7.0.0/gatk

PROGRAM may carry a prefix, such as "docker run ... gatkrs". It runs in the
current directory with paths relative to it. Exits 1 on a different record;
with --allow-different (platforms where GATK's math functions are not
reproduced) only failed runs and different sites (CHROM, POS, REF, ALT) count.
--summary appends the result as a row of a Markdown table: label, processor,
records, different records. --update rewrites the stored records from GATK.
"""
import argparse, gzip, os, platform, subprocess, sys, tempfile

FIXTURE = os.path.relpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                       "../../tests/fixtures/release-check"))
COHORTS = [("diploid", 2, ["S0.bam", "S1.bam", "S2.bam"], ["S0.cram"]),
           ("hexaploid", 6, ["S0.bam", "S1.bam"], [])]


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        sys.exit(f"failed ({p.returncode}): {' '.join(cmd)}\n{p.stdout}")


def processor():
    """The CPU's name; Java's math functions depend on the model."""
    if sys.platform == "darwin":
        return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    if os.path.exists("/proc/cpuinfo"):
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def records(path):
    with gzip.open(path, "rt", newline="") as f:
        return [line for line in f if not line.startswith("#")]


def pipeline(program, options, threads, ploidy, data, inputs, out):
    """Run the three steps; yield (name of the stored records, output path)."""
    ref = f"{data}/ref.fa"
    gvcfs = []
    for name in inputs:
        gvcf = f"{out}/{name}.g.vcf.gz"
        run([*program, "HaplotypeCaller", *options, "-R", ref, "-I", f"{data}/{name}", "-O", gvcf,
             "-ERC", "GVCF", "-ploidy", str(ploidy), *threads])
        yield name.split(".")[0], gvcf
        if name.endswith(".bam"):
            gvcfs += ["-V", gvcf]
    combined, joint = f"{out}/combined.g.vcf.gz", f"{out}/joint.vcf.gz"
    run([*program, "CombineGVCFs", *options, "-R", ref, *gvcfs, "-O", combined, *threads])
    yield "combined", combined
    run([*program, "GenotypeGVCFs", *options, "-R", ref, "-V", combined, "-O", joint, *threads])
    yield "joint", joint


def update(gatk, fixture, work):
    for cohort, ploidy, bams, _ in COHORTS:
        out, data = f"{work}/{cohort}", f"{fixture}/{cohort}"
        os.makedirs(out)
        for name, path in pipeline([gatk], [], [], ploidy, data, bams, out):
            with open(f"{data}/{name}.records.gz", "wb") as raw, \
                    gzip.GzipFile("", "wb", 9, raw, 0) as f:
                f.write("".join(records(path)).encode())


def compare(program, fixture, work):
    """Return the numbers of records, different records and different sites."""
    total = different = moved = 0
    for cohort, ploidy, bams, crams in COHORTS:
        data = f"{fixture}/{cohort}"
        for threads in ["1", "4"]:
            out = f"{work}/{cohort}-{threads}"
            os.makedirs(out)
            for name, path in pipeline(program, ["--rust-mode", "general"], ["--threads", threads],
                                       ploidy, data, bams + crams, out):
                want, got = records(f"{data}/{name}.records.gz"), records(path)
                bad = [(w, g) for w, g in zip(want, got) if w != g]
                n = len(bad) + abs(len(want) - len(got))
                w_sites, g_sites = ({(c[0], c[1], c[3], c[4]) for c in (r.split("\t") for r in rs)}
                                    for rs in (want, got))
                m = len(w_sites ^ g_sites)
                total, different, moved = total + len(want), different + n, moved + m
                print(f"{cohort} {os.path.basename(path)} threads={threads}: "
                      f"{len(want)} records, {n} different, {m} other sites", flush=True)
                for w, g in bad[:2]:
                    print(f"  GATK   {w.rstrip()}\n  gatkrs {g.rstrip()}")
    return total, different, moved


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-different", action="store_true")
    ap.add_argument("--summary", help="append a table row with the result to this file")
    ap.add_argument("--label", default="", help="first column of that row")
    ap.add_argument("--update", action="store_true")
    ap.add_argument("--gatk")
    ap.add_argument("program", nargs="*")
    a = ap.parse_args()
    if a.update != bool(a.gatk) or a.update == bool(a.program):
        ap.error("give either a program or --update with --gatk")
    fixture = FIXTURE.replace(os.sep, "/")
    with tempfile.TemporaryDirectory(prefix="release-check-", dir=".") as work:
        work = os.path.basename(work)
        if a.update:
            return update(a.gatk, fixture, work)
        total, different, moved = compare(a.program, fixture, work)
    print(f"{total} records compared with GATK 4.7.0.0, {different} different")
    if a.summary:
        with open(a.summary, "a", encoding="utf-8", newline="\n") as f:
            f.write(f"| {a.label} | {processor()} | {total:,} | {different:,} |\n")
    sys.exit(1 if moved or (different and not a.allow_different) else 0)


if __name__ == "__main__":
    main()
