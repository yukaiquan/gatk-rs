#!/usr/bin/env python3
"""Compare gatkrs MarkDuplicates with stored GATK 4.7.0.0 results.

tests/fixtures/mark-duplicates holds three small simulated BAMs (from
simulate_duplicates.py: one in coordinate and one in queryname order, and one
with reads past 600 Mb on a reference of 700 Mb), three tiny ones from
duplicates_edge_cases.py, the first of all in two parts whose headers differ (lane1, lane2)
and, in expected.json, what GATK wrote for each case below: the number of records and
duplicates, SHA-256 sums of the header (VN and CL of MarkDuplicates' @PG line
blanked) and of all record bytes, and the metrics file without its command
line and date, or that GATK stopped with an error. The CRAM of
tests/fixtures/release-check is a case too.

Usage:
    mark_duplicates_cases.py -- PROGRAM [ARG...]
    mark_duplicates_cases.py --update --gatk path/to/gatk-4.7.0.0/gatk [--only NAME]...

release_check.py runs these cases too. Exits 1 on a difference.
"""
import argparse, hashlib, json, os, subprocess, sys, tempfile

from compare_duplicates import comparable_header, flags, metrics_body, read_bam

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE = os.path.relpath(os.path.join(HERE, "../../tests/fixtures/mark-duplicates"))
CRAM = os.path.relpath(os.path.join(HERE, "../../tests/fixtures/release-check/diploid"))
# Name, input, MarkDuplicates options.
CASES = [
    ("default", "{f}/coordinate.bam", []),
    ("tag-sets", "{f}/coordinate.bam",
     ["--TAGGING_POLICY", "All", "--TAG_DUPLICATE_SET_MEMBERS", "true"]),
    ("remove-optical", "{f}/coordinate.bam",
     ["--REMOVE_SEQUENCING_DUPLICATES", "true", "--TAGGING_POLICY", "OpticalOnly"]),
    ("length-score", "{f}/coordinate.bam",
     ["--DUPLICATE_SCORING_STRATEGY", "TOTAL_MAPPED_REFERENCE_LENGTH",
      "--READ_NAME_REGEX", "null", "--CLEAR_DT", "false"]),
    ("remove-all", "{f}/coordinate.bam",
     ["--REMOVE_DUPLICATES", "true", "--ADD_PG_TAG_TO_READS", "false",
      "--MAX_OPTICAL_DUPLICATE_SET_SIZE", "3", "--OPTICAL_DUPLICATE_PIXEL_DISTANCE", "250",
      "-CO", "a comment"]),
    ("queryname", "{f}/queryname.bam", []),
    ("queryname-tag-sets", "{f}/queryname.bam",
     ["--TAG_DUPLICATE_SET_MEMBERS", "true", "--TAGGING_POLICY", "All", "-PG", "null"]),
    ("cram", "{c}/S0.cram", ["-R", "{c}/ref.fa"]),
    ("past-512-mb", "{f}/far.bam", ["--TAGGING_POLICY", "All"]),
    ("random-score", "{f}/coordinate.bam", ["-DS", "RANDOM", "--TAGGING_POLICY", "All"]),
    ("assume-coordinate", "{f}/unsorted-header.bam", ["-ASO", "coordinate"]),
    ("assume-queryname", "{f}/queryname.bam", ["-ASO", "queryname", "-PG_NAME", "null"]),
    ("lenient", "{f}/invalid-cigar.bam", ["--VALIDATION_STRINGENCY", "LENIENT"]),
    ("twice-near", "{f}/twice-near.bam", []),
    ("lanes", "{f}/lane1.bam", ["-I", "{f}/lane2.bam"]),
    ("lanes-tag-sets", "{f}/lane2.bam",
     ["-I", "{f}/lane1.bam", "--TAG_DUPLICATE_SET_MEMBERS", "true", "--TAGGING_POLICY", "All"]),
    # GATK stops on these.
    ("twice", "{f}/twice.bam", []),
    ("unsorted-header", "{f}/unsorted-header.bam", []),
    ("strict", "{f}/invalid-cigar.bam", []),
    ("name-order", "{f}/name-order.bam", []),
    ("lanes-of-two-orders", "{f}/lane1.bam", ["-I", "{f}/queryname.bam"]),
]


def summary(bam, metrics):
    text, refs, records = read_bam(bam)
    header = comparable_header(text) + repr(refs)
    return {
        "records": len(records),
        "duplicates": sum(1 for r in records if flags(r) & 0x400),
        "header_sha256": hashlib.sha256(header.encode("latin-1")).hexdigest(),
        "records_sha256": hashlib.sha256(b"".join(len(r).to_bytes(4, "little") + r
                                                  for r in records)).hexdigest(),
        "metrics": metrics_body(metrics),
    }


def run(program, work, case):
    name, source, options = case
    fill = lambda s: s.format(f=FIXTURE, c=CRAM).replace(os.sep, "/")
    bam, metrics = f"{work}/{name}.bam", f"{work}/{name}.txt"
    cmd = [*program, "MarkDuplicates", "-I", fill(source), *map(fill, options),
           "-O", bam, "-M", metrics]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        return {"records": 0, "fails": True}
    return summary(bam, metrics)


def compare(program, work):
    """Return the numbers of records and of cases that differ."""
    with open(f"{FIXTURE}/expected.json", encoding="utf-8") as f:
        expected = json.load(f)
    total = different = 0
    for case in CASES:
        want, got = expected[case[0]], run(program, work, case)
        bad = [k for k in want if want[k] != got.get(k)]
        total += want["records"]
        different += max(want["records"], 1) if bad else 0
        if want.get("fails"):
            result = "different: GATK stops with an error" if bad else "stops with an error, as GATK does"
        else:
            result = "different: " + ", ".join(bad) if bad else "identical"
        print(f"MarkDuplicates {case[0]}: {want['records']} records, {result}", flush=True)
    return total, different


def update(gatk, work, only=None):
    results = {}
    if only:
        with open(f"{FIXTURE}/expected.json", encoding="utf-8") as f:
            results = json.load(f)
    results.update({case[0]: run([gatk], work, case) for case in CASES
                    if not only or case[0] in only})
    with open(f"{FIXTURE}/expected.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, indent=1)
        f.write("\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--update", action="store_true")
    ap.add_argument("--gatk")
    ap.add_argument("--only", action="append", help="update this case")
    ap.add_argument("program", nargs="*")
    a = ap.parse_args()
    if a.update != bool(a.gatk) or a.update == bool(a.program):
        ap.error("give either a program or --update with --gatk")
    with tempfile.TemporaryDirectory(prefix="mark-duplicates-", dir=".") as work:
        work = os.path.basename(work)
        if a.update:
            return update(a.gatk, work, a.only)
        total, different = compare(a.program, work)
    print(f"{total} records compared with GATK 4.7.0.0, {different} in cases that differ")
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    main()
