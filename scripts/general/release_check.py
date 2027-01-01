#!/usr/bin/env python3
"""Check a built gatkrs against stored GATK 4.7.0.0 records.

The release workflow runs this on every platform it builds for, on the
unpacked download itself. It needs only the Python standard library and the
data in tests/fixtures/release-check: two small simulated cohorts (diploid and
hexaploid, from simulate_cohort.py) and a sample with many reads at some starts
("crowded", where GATK picks reads and QD values from one random generator), with the
records GATK 4.7.0.0 wrote for them. gatkrs runs from BAM (and one CRAM) to the joint
VCF at 1 and 4 threads, also to the VCF of each sample and to a joint VCF with all
sites, and every record line is compared byte for byte. The unusual inputs of
rare_cases.py and the MarkDuplicates cases of mark_duplicates_cases.py come on
top.

Usage:
    release_check.py [--summary FILE --label NAME] -- PROGRAM [ARG...]
    release_check.py --update --gatk path/to/gatk-4.7.0.0/gatk

PROGRAM may carry a prefix, such as "docker run ... gatkrs". It runs in the
current directory with paths relative to it. Exits 1 on a different record.
--summary appends the result as a row of a Markdown table: label, processor,
records, different records. --update rewrites the stored records from GATK.
"""
import argparse, gzip, os, platform, subprocess, sys, tempfile

import mark_duplicates_cases, rare_cases

FIXTURE = os.path.relpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                       "../../tests/fixtures/release-check"))
COHORTS = [("diploid", 2, ["S0.bam", "S1.bam", "S2.bam"], ["S0.cram"]),
           ("hexaploid", 6, ["S0.bam", "S1.bam"], []),
           ("crowded", 2, ["S0.bam"], [])]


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


# Java's math functions on x86-64 are ported bit for bit. Elsewhere the last bit of a
# logarithm can differ, which shows in the sign of a QD that is 0 (sites without a variant).
OTHER_MATH = platform.machine().lower() not in ("x86_64", "amd64")


def records(path):
    with gzip.open(path, "rt", newline="") as f:
        lines = [line for line in f if not line.startswith("#")]
    return [x.replace("QD=-0.00;", "QD=0.00;") for x in lines] if OTHER_MATH else lines


def pipeline(program, threads, ploidy, data, inputs, out):
    """Run the steps; yield (name of the stored records, output path). Without
    `threads` the program is GATK, which cannot genotype several GVCFs at once."""
    ref = f"{data}/ref.fa"
    gvcfs = []
    for name in inputs:
        sample, gvcf, vcf = name.split(".")[0], f"{out}/{name}.g.vcf.gz", f"{out}/{name}.vcf.gz"
        call = ["HaplotypeCaller", "-R", ref, "-I", f"{data}/{name}", "-ploidy", str(ploidy)]
        run([*program, *call, "-O", gvcf, "-ERC", "GVCF", *threads])
        yield sample, gvcf
        run([*program, *call, "-O", vcf, *threads])
        yield f"{sample}-vcf", vcf
        if name.endswith(".bam"):
            gvcfs += ["-V", gvcf]
    combined = f"{out}/combined.g.vcf.gz"
    run([*program, "CombineGVCFs", "-R", ref, *gvcfs, "-O", combined, *threads])
    yield "combined", combined
    for source, v in [("", ["-V", combined])] + [("-direct", gvcfs)] * bool(threads):
        for name, options in [("joint", []), ("all-sites", ["-all-sites"])]:
            path = f"{out}/{name}{source}.vcf.gz"
            run([*program, "GenotypeGVCFs", "-R", ref, *v, "-O", path, *options, *threads])
            yield name, path


def update(gatk, fixture, work):
    for cohort, ploidy, bams, _ in COHORTS:
        out, data = f"{work}/{cohort}", f"{fixture}/{cohort}"
        os.makedirs(out)
        for name, path in pipeline([gatk], [], ploidy, data, bams, out):
            with open(f"{data}/{name}.records.gz", "wb") as raw, \
                    gzip.GzipFile("", "wb", 9, raw, 0) as f:
                f.write("".join(records(path)).encode())


def compare(program, fixture, work):
    """Return the numbers of records and of different records."""
    total = different = 0
    for cohort, ploidy, bams, crams in COHORTS:
        data = f"{fixture}/{cohort}"
        for threads in ["1", "4"]:
            out = f"{work}/{cohort}-{threads}"
            os.makedirs(out)
            for name, path in pipeline(program, ["--threads", threads],
                                       ploidy, data, bams + crams, out):
                want, got = records(f"{data}/{name}.records.gz"), records(path)
                bad = [(w, g) for w, g in zip(want, got) if w != g]
                n = len(bad) + abs(len(want) - len(got))
                total, different = total + len(want), different + n
                print(f"{cohort} {os.path.basename(path)} threads={threads}: "
                      f"{len(want)} records, {n} different", flush=True)
                for w, g in bad[:2]:
                    print(f"  GATK   {w.rstrip()}\n  gatkrs {g.rstrip()}")
    return total, different


def main():
    ap = argparse.ArgumentParser()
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
        total, different = compare(a.program, fixture, work)
        lines, bad = rare_cases.compare(a.program, fixture, work)
        total, different = total + lines, different + bad
        lines, bad = mark_duplicates_cases.compare(a.program, work)
        total, different = total + lines, different + bad
    print(f"{total} records compared with GATK 4.7.0.0, {different} different")
    if a.summary:
        row = f"| {a.label} | {processor()} | {total:,} | {different:,} |"
        print(row)
        with open(a.summary, "a", encoding="utf-8", newline="\n") as f:
            f.write(row + "\n")
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    main()
