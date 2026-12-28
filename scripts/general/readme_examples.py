#!/usr/bin/env python3
"""Run the README's examples with gatkrs and GATK 4.7.0.0 and compare the outputs.

    readme_examples.py --dir tests/work/readme --gatk path/to/gatk-4.7.0.0/gatk \\
                       [--gatkrs target/release/gatkrs] [--ploidy N]

DIR holds ref.fa and S0.bam, S1.bam, S2.bam, for example from
    simulate_cohort.py --out DIR --samples 3 --density 0.02
The shell blocks are taken from README.md, between each "<!-- examples -->" and
"<!-- /examples -->", quick start included; README.zh-CN.md must hold the same
commands. Each tool runs all of them as one bash script (with samtools on the
PATH) in a directory of its own, on its own earlier outputs. For GATK, "gatkrs"
is a wrapper that calls it without the gatkrs-only options (--rust-*, --threads).
VCF outputs are compared record by record (header lines differ), BAM outputs
record by record after decompression, metrics files without the command line
and date, everything else byte for byte; indexes are used, not compared. Exits 1 on any difference.
"""
import argparse, gzip, os, re, shlex, stat, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

from compare_duplicates import comparable_header, metrics_body, read_bam

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")
WRAPPER = """#!/bin/bash
args=()
[ -n "$ploidy" ] && [ "$1" = HaplotypeCaller ] && set -- "$@" -ploidy "$ploidy"
if [ "$tool" = gatk ]; then
  while [ $# -gt 0 ]; do
    case "$1" in --rust-*|--threads) shift 2;; *) args+=("$1"); shift;; esac
  done
  set -- "${args[@]}"
fi
exec "$program" "$@"
"""


def script(name):
    with open(os.path.join(ROOT, name), encoding="utf-8") as f:
        parts = re.findall(r"<!-- examples -->(.*?)<!-- /examples -->", f.read(), re.S)
    lines = "\n".join(re.findall(r"```sh\n(.*?)```", "\n".join(parts), re.S)).splitlines()
    return "\n".join(x for x in lines if x and not x.startswith("#"))


def content(path):
    if path.endswith(".bam"):
        # The records after decompression; the compressed blocks differ.
        text, refs, records = read_bam(path)
        return [(comparable_header(text) + repr(refs)).encode("latin-1"), *records]
    if path.endswith(".metrics.txt"):
        return [line.encode("latin-1") for line in metrics_body(path)]
    opened = gzip.open if path.endswith(".gz") else open
    with opened(path, "rb") as f:
        lines = f.read().splitlines()
    return [x for x in lines if not x.startswith(b"#")] if ".vcf" in path else lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--gatk", required=True)
    ap.add_argument("--gatkrs", default="target/release/gatkrs")
    ap.add_argument("--ploidy", default="")
    a = ap.parse_args()
    todo = script("README.md")
    if todo != script("README.zh-CN.md"):
        sys.exit("README.md and README.zh-CN.md have different examples")
    inputs = ["ref.fa", "S0.bam", "S1.bam", "S2.bam"]
    with tempfile.TemporaryDirectory() as top:
        def run(tool):
            work, programs = os.path.join(top, tool), os.path.join(top, tool + "-bin")
            os.mkdir(work)
            os.mkdir(programs)
            for f in inputs:
                os.symlink(os.path.abspath(os.path.join(a.dir, f)), os.path.join(work, f))
            wrapper = os.path.join(programs, "gatkrs")
            with open(wrapper, "w") as f:
                f.write(WRAPPER)
            os.chmod(wrapper, stat.S_IRWXU)
            env = dict(os.environ, tool=tool, ploidy=a.ploidy, program=os.path.abspath(getattr(a, tool)))
            env["PATH"] = programs + os.pathsep + env["PATH"]
            p = subprocess.run(["bash", "-euxc", todo], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if p.returncode:
                sys.exit(f"{tool} failed:\n{p.stdout[-3000:]}")
            skip = (".tbi", ".csi", ".idx", ".fai", ".bai", ".dict")
            return work, {f for f in os.listdir(work) if f not in inputs and not f.endswith(skip)}
        with ThreadPoolExecutor(2) as ex:
            (ours, x_files), (theirs, y_files) = ex.map(run, ["gatkrs", "gatk"])
        bad = 0
        if x_files != y_files or not x_files:
            sys.exit(f"different output files: {sorted(x_files ^ y_files)}")
        for out in sorted(x_files):
            x, y = content(os.path.join(theirs, out)), content(os.path.join(ours, out))
            n = sum(p != q for p, q in zip(x, y)) + abs(len(x) - len(y))
            bad += n
            kind = "records" if ".vcf" in out or out.endswith(".bam") else "lines"
            print(f"{out}: {len(x)} {kind}, {n} different")
        commands = len(re.findall(r"^\s*gatkrs ", todo, re.M))
        print(f"{commands} gatkrs commands, {len(x_files)} outputs, {bad} different records or lines")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
