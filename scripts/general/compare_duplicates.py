#!/usr/bin/env python3
"""Run GATK and gatkrs MarkDuplicates on one input and compare what they write.

The output BAMs are compared record by record, byte for byte after
decompression, with the header; the @PG line of MarkDuplicates may differ in
VN and CL only. The metrics files are compared without the lines that hold the
command line and the start time. Only the Python standard library is needed.

Usage:
    compare_duplicates.py --gatk path/to/gatk --gatkrs target/release/gatkrs \\
        --work DIR -- -I in.bam [-R ref.fa] [MarkDuplicates options]
    compare_duplicates.py --files gatk.bam gatk.txt gatkrs.bam gatkrs.txt

Exits 1 when anything differs.
"""
import argparse, difflib, gzip, os, struct, subprocess, sys


def read_bam(path):
    """Header text, references and the bytes of each record (without length)."""
    data = gzip.open(path).read()
    if data[:4] != b"BAM\x01":
        sys.exit(f"{path}: not a BAM file")
    (length,) = struct.unpack_from("<i", data, 4)
    text = data[8:8 + length].decode("latin-1")
    p = 8 + length
    (n,) = struct.unpack_from("<i", data, p)
    p += 4
    refs = []
    for _ in range(n):
        (size,) = struct.unpack_from("<i", data, p)
        name = data[p + 4:p + 4 + size - 1]
        (ref_length,) = struct.unpack_from("<i", data, p + 4 + size)
        refs.append((name, ref_length))
        p += 8 + size
    records = []
    while p < len(data):
        (size,) = struct.unpack_from("<i", data, p)
        records.append(data[p + 4:p + 4 + size])
        p += 4 + size
    return text, refs, records


def comparable_header(text):
    """The header with VN and CL of MarkDuplicates' @PG lines blanked (found by
    their program name, or by the command line when -PG_NAME is null)."""
    lines = []
    for line in text.split("\n"):
        fields = line.split("\t")
        ours = "PN:MarkDuplicates" in fields or any(
            f.startswith(("CL:MarkDuplicates ", "CL:gatkrs MarkDuplicates ")) for f in fields)
        if fields[0] == "@PG" and ours:
            fields = [f[:3] + "*" if f[:3] in ("VN:", "CL:") else f for f in fields]
        lines.append("\t".join(fields))
    return "\n".join(lines)


def metrics_body(path):
    with open(path, encoding="latin-1") as f:
        return [line for line in f.read().split("\n")
                if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


def flags(record):
    return struct.unpack_from("<H", record, 14)[0]


def read_name(record):
    return record[32:32 + record[8] - 1].decode("latin-1")


def compare(gatk_bam, gatk_metrics, rust_bam, rust_metrics):
    """Print the differences; return True when there are none."""
    a, b = read_bam(gatk_bam), read_bam(rust_bam)
    same = True
    if comparable_header(a[0]) != comparable_header(b[0]):
        same = False
        print("header text differs")
    if a[1] != b[1]:
        same = False
        print("reference list differs")
    if len(a[2]) != len(b[2]):
        same = False
        print(f"records: GATK {len(a[2])}, gatkrs {len(b[2])}")
    different = different_flags = 0
    for i, (x, y) in enumerate(zip(a[2], b[2])):
        if x != y:
            different += 1
            different_flags += flags(x) != flags(y)
            if different <= 3:
                print(f"record {i} ({read_name(x)}): flags {flags(x)} and {flags(y)}")
                print("  GATK  ", x.hex())
                print("  gatkrs", y.hex())
    duplicates = sum(1 for r in a[2] if flags(r) & 0x400)
    print(f"records={len(a[2])} duplicates={duplicates} "
          f"different_records={different} different_flags={different_flags}")
    ma, mb = metrics_body(gatk_metrics), metrics_body(rust_metrics)
    if ma == mb:
        print(f"metrics identical ({len(ma)} lines)")
    else:
        same = False
        for line in difflib.unified_diff(ma, mb, "GATK", "gatkrs", lineterm="", n=1):
            print(line)
    return same and different == 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gatk")
    ap.add_argument("--gatkrs")
    ap.add_argument("--work", default=".")
    ap.add_argument("--files", nargs=4, metavar="FILE")
    ap.add_argument("arguments", nargs="*")
    a = ap.parse_args()
    if a.files:
        sys.exit(0 if compare(*a.files) else 1)
    if not (a.gatk and a.gatkrs and a.arguments):
        ap.error("give --gatk, --gatkrs and the MarkDuplicates arguments, or --files")
    os.makedirs(a.work, exist_ok=True)
    out = {}
    for name, program in (("gatk", a.gatk), ("gatkrs", a.gatkrs)):
        bam, metrics = f"{a.work}/{name}.bam", f"{a.work}/{name}.metrics.txt"
        p = subprocess.run([program, "MarkDuplicates", *a.arguments, "-O", bam, "-M", metrics],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode != 0:
            sys.exit(f"{name} failed:\n{p.stdout[-2000:]}")
        out[name] = (bam, metrics)
    sys.exit(0 if compare(*out["gatk"], *out["gatkrs"]) else 1)


if __name__ == "__main__":
    main()
