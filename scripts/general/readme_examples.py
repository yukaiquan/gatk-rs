#!/usr/bin/env python3
"""Run the README's examples with gatkrs and GATK 4.7.0.0 and compare the outputs.

    readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk \\
                       [--gatkrs target/release/gatkrs] [--ploidy N]

DIR holds ref.fa and the samples the examples name (S0.bam, S1.bam, S2.cram), from
    simulate_cohort.py --out DIR --samples 3 --density 0.02 --cram
The commands are taken from README.md, between "<!-- examples -->" and
"<!-- /examples -->"; README.zh-CN.md must hold the same ones. Each tool runs all
of them in order in a directory of its own, on its own earlier outputs. GATK gets
the same command lines without the gatkrs-only options (--rust-*, --threads).
VCF outputs are compared record by record (header lines differ), everything else
byte for byte; an index is only used, not compared. Exits 1 on any difference.
"""
import argparse, gzip, os, re, shlex, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")


def commands(name):
    with open(os.path.join(ROOT, name), encoding="utf-8") as f:
        text = f.read().split("<!-- examples -->")[1].split("<!-- /examples -->")[0]
    lines = "\n".join(re.findall(r"```sh\n(.*?)```", text, re.S)).replace("\\\n", " ").splitlines()
    return [shlex.split(line)[1:] for line in lines if line.startswith("gatkrs ")]


def for_gatk(args):
    out, i = [], 0
    while i < len(args):
        if args[i].startswith("--rust-") or args[i] == "--threads":
            i += 2
        else:
            out.append(args[i])
            i += 1
    return out


def content(path):
    opened = gzip.open if path.endswith(".gz") else open
    with opened(path, "rb") as f:
        lines = f.read().splitlines()
    return [x for x in lines if not x.startswith(b"#")] if ".vcf" in path else lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--ploidy")
    a = ap.parse_args()
    todo = commands("README.md")
    if todo != commands("README.zh-CN.md"):
        sys.exit("README.md and README.zh-CN.md have different examples")
    with tempfile.TemporaryDirectory() as top:
        def run(tool):
            work = os.path.join(top, tool)
            os.mkdir(work)
            for f in os.listdir(a.dir):
                if re.match(r"(ref|S\d+)\.", f) and ".vcf" not in f:
                    os.symlink(os.path.abspath(os.path.join(a.dir, f)), os.path.join(work, f))
            for args in todo:
                if a.ploidy and args[0] == "HaplotypeCaller":
                    args = args + ["-ploidy", a.ploidy]
                cmd = [os.path.abspath(a.gatkrs), *args] if tool == "gatkrs" else [os.path.abspath(a.gatk), *for_gatk(args)]
                p = subprocess.run(cmd, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                if p.returncode:
                    sys.exit(f"{tool} failed: {shlex.join(cmd)}\n{p.stdout[-2000:]}")
            return work
        with ThreadPoolExecutor(2) as ex:
            ours, theirs = ex.map(run, ["gatkrs", "gatk"])
        bad = 0
        for args in todo:
            if "-O" not in args:
                print(f"{args[0]}: ran, no output file")
                continue
            out = args[args.index("-O") + 1]
            x, y = content(os.path.join(theirs, out)), content(os.path.join(ours, out))
            n = sum(p != q for p, q in zip(x, y)) + abs(len(x) - len(y))
            bad += n
            print(f"{args[0]} {out}: {len(x)} {'records' if '.vcf' in out else 'lines'}, {n} different")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
