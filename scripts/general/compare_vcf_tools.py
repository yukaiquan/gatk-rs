#!/usr/bin/env python3
"""Compare SelectVariants and VariantFiltration with GATK 4.7.0.0 on joint VCFs.

    compare_vcf_tools.py --gatk path/to/gatk-4.7.0.0/gatk [--gatkrs target/release/gatkrs]
                         [--work DIR] [--only TEXT] [--jobs 4] VCF...

Each VCF (a .vcf.gz with its index, for example from simulate_joint_vcf.py) goes
through every case below with both programs. The whole output is compared, header
included, but for the lines that name the command. gatkrs writes compressed output
with its index, and GATK counts the records of some regions through that index. Where GATK stops
with an error, gatkrs must stop too. Exits 1 on any difference.
"""
import argparse, gzip, itertools, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HARD = [x for e, n in [("QD < 2.0", "QD2"), ("FS > 60.0", "FS60"), ("MQ < 40.0", "MQ40"),
                       ("SOR > 3.0", "SOR3"), ("MQRankSum < -12.5", "MQRS"),
                       ("ReadPosRankSum < -2.0", "RPRS")]
        for x in ("--filter-expression", e, "--filter-name", n)]
G = ["-G-filter", "GQ < 20", "-G-filter-name", "lowGQ2"]
JOINED = [x for e, n in [("QD < 5.0 || MQRankSum < -1.0 && FS > 3.0", "A"),
                         ("!(DP > 100 || ReadPosRankSum >= -0.5)", "B"),
                         ("QUAL<100&&SOR>1.0", "C"), ("AF < 0.05 or not (2.0 ge MQRankSum)", "D")]
          for x in ("--filter-expression", e, "--filter-name", n)]
GJOINED = [x for e, n in [("DP < 10 || GQ < 20 && isHet == 1", "gA"),
                          ("isHomVar == 1 and (GQ lt 30 or DP le 8)", "gB"),
                          ("!(DP > 5) && MQRankSum < 0.5", "gC")]
           for x in ("-G-filter", e, "-G-filter-name", n)]


def cases(names, regions, listed):
    """The arguments of each case; `names` are the samples, `listed` a file of some."""
    one, some = ["-sn", names[-1]], [x for n in names[::2] for x in ("-sn", n)]
    every = [x for n in names[::-1] for x in ("-sn", n)]
    env, unused, nocall = "--exclude-non-variants", "--remove-unused-alternates", \
        "--set-filtered-gt-to-nocall"
    taken_back = "--set-filtered-genotype-to-no-call"
    keep = ["--keep-original-ac", "--keep-original-dp"]
    select = [[], ["-select-type", "SNP"], ["-select-type", "INDEL", "-select-type", "MIXED"],
              ["--restrict-alleles-to", "BIALLELIC"], ["--exclude-filtered"],
              ["--sites-only-vcf-output"], one, some, every, [env], [unused], [nocall],
              [env, unused], [*one, env], [*one, unused], [*one, env, unused], [*some, env],
              [*some, unused, *keep], [*some, *keep], [*some, nocall, env, unused],
              [*every, unused], [*one, env, unused, "--sites-only-vcf-output"],
              [*some, "-select-type", "SNP", "--restrict-alleles-to", "BIALLELIC", env],
              [*one, env, unused, *regions], ["-sn", listed, env, unused]]
    filters = [HARD, G, [*HARD, *G], ["-G-filter", "DP < 5", "-G-filter-name", "lowDP", *G],
               [*G, "-invG-filter", "true"], ["-G-filter", "isHet == 1", "-G-filter-name", "het"],
               [*HARD, "--invalidate-previous-filters"],
               [*HARD, *G, "--missing-values-evaluate-as-failing"],
               [*HARD, *G, "--invert-filter-expression"],
               ["-G-filter", "DP >= 10.0", "-G-filter-name", "DP10", *G],
               [*G, taken_back], [taken_back], [*HARD, *G, "-invG-filter", "true", taken_back],
               JOINED, [*JOINED, "--missing-values-evaluate-as-failing"],
               [*JOINED, "--invert-filter-expression"], GJOINED,
               [*GJOINED, "-invG-filter", "true", "--missing-values-evaluate-as-failing"],
               [*JOINED, *GJOINED, taken_back]]
    return [("SelectVariants", a) for a in select] + [("VariantFiltration", a) for a in filters]


def lines(path):
    opened = gzip.open if path.endswith(".gz") else open
    with opened(path, "rt") as f:
        return [x for x in f if "CommandLine" not in x.split("=")[0]]


def regions(body):
    """A stretch in the middle of the records of each contig, as arguments for -L."""
    places = {}
    for line in body:
        contig, position = line.split("\t", 2)[:2]
        places.setdefault(contig, []).append(int(position))
    return [x for contig, p in places.items()
            for x in ("-L", f"{contig}:{p[len(p) // 4]}-{p[len(p) * 3 // 4]}")]


def inside(body, arguments):
    """How many records overlap the regions."""
    wanted = {}
    for region in arguments[1::2]:
        contig, _, span = region.rpartition(":")
        wanted[contig] = [int(x) for x in span.split("-")]
    n = 0
    for line in body:
        cols = line.split("\t", 8)
        start, end = int(cols[1]), int(cols[1]) + len(cols[3]) - 1
        end = next((int(x[4:]) for x in cols[7].split(";") if x.startswith("END=")), end)
        n += cols[0] in wanted and start <= wanted[cols[0]][1] and end >= wanted[cols[0]][0]
    return n


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout


def compare(a, work, vcf, number, tool, arguments):
    stem = f"{work}/{os.path.basename(vcf)}.{number}"
    theirs, ours = stem + ".gatk.vcf", stem + ".gatkrs.vcf.gz"
    head = [tool, "-V", vcf, *arguments, "-O"]
    # GATK reads -G-filter as -G and its value.
    code, log = run([a.gatk, *head, theirs, "-OVI", "false"])
    mine, message = run([a.gatkrs, *head, ours])
    text = f"{os.path.basename(vcf)} {tool} {' '.join(arguments)}"
    if code or mine:
        if code and mine:
            return text, 0, 0, [f"both stop: {message.strip()}"]
        which = log[-1500:] if code else message
        return text, 0, 1, [("only GATK stops: " if code else "only gatkrs stops: ") + which]
    want, got = lines(theirs), lines(ours)
    bad = []
    for meta in (True, False):
        parts = [[x for x in side if x.startswith("##") == meta] for side in (want, got)]
        if meta and parts[0] != parts[1]:
            bad += [(x, "(nothing)\n") for x in parts[0] if x not in parts[1]]
            bad += [("(nothing)\n", x) for x in parts[1] if x not in parts[0]]
            bad = bad or [("(another order of the header)\n",) * 2]
        elif not meta:
            pairs = itertools.zip_longest(*parts, fillvalue="(nothing)\n")
            bad += [x for x in pairs if x[0] != x[1]]
    notes = [f"  GATK   {w[:600].rstrip()}\n  gatkrs {g[:600].rstrip()}" for w, g in bad[:2]]
    body = [x for x in want if not x.startswith("#")]
    if number % 8 == 0 and body:
        # GATK finds the same records through the index.
        code, log = run([a.gatk, "CountVariants", "-V", ours, *regions(body)])
        found = log.partition("Tool returned:\n")[2].split("\n")[0]
        if found != str(inside(body, regions(body))):
            bad.append(("", ""))
            notes.append(f"  through the index GATK finds {found or log[-800:]}")
    for path in (theirs, ours, ours + ".tbi", ours + ".csi"):
        if os.path.exists(path) and not bad:
            os.remove(path)
    return text, len(want), len(bad), notes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf", nargs="+")
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--work")
    ap.add_argument("--only", default="")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp()
    os.makedirs(work, exist_ok=True)
    jobs = []
    for vcf in a.vcf:
        text = lines(vcf)
        names = next(x for x in text if x.startswith("#CHROM")).rstrip().split("\t")[9:]
        middle = regions([x for x in text if not x.startswith("#")])
        listed = f"{work}/{os.path.basename(vcf)}.samples.list"
        with open(listed, "w") as f:
            f.write("".join(f"{x}\n" for x in names[1::2]))
        for i, (tool, arguments) in enumerate(cases(names, middle, listed)):
            if a.only in f"{tool} {' '.join(arguments)}":
                jobs.append((vcf, i, tool, arguments))
    total = different = 0
    with ThreadPoolExecutor(a.jobs) as pool:
        for text, n, bad, notes in pool.map(lambda job: compare(a, work, *job), jobs):
            total, different = total + n, different + bad
            print(f"{text}: {n} lines, {bad} different", *notes, sep="\n", flush=True)
    print(f"{len(jobs)} runs, {total} lines, {different} different")
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    main()
