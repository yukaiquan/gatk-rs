#!/usr/bin/env python3
"""Write the small BAMs of tests/fixtures/mark-duplicates that test how
MarkDuplicates treats unusual input, with the Python standard library only:

unsorted-header.bam  reads in coordinate order under a header that says
                     SO:unsorted (GATK runs it only with -ASO coordinate)
invalid-cigar.bam    one read with a soft clip inside its CIGAR (GATK stops on
                     it, unless VALIDATION_STRINGENCY is LENIENT or SILENT)
name-order.bam       SO:queryname, with r2 before r10 as samtools sorts names;
                     HTSJDK compares names character by character and stops
twice.bam            a pair over two references that stands in the file twice
                     with all its records, as after merging a file with itself;
                     GATK stops where it looks for the second mates
twice-near.bam       the same with a pair on one reference, which GATK takes

Usage: duplicates_edge_cases.py OUT_DIR
"""
import os, struct, sys, zlib

OPS = "MIDNSHP=X"
CODES = "=ACMGRSVTWYHKDBN"
REFS = [("c1", 10000), ("c2", 5000)]
SQ = "".join(f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in REFS)
RG = "@RG\tID:g1\tSM:s\tLB:L1\n"
QUALS = [30] * 50


def reg2bin(beg, end):
    end -= 1
    for shift, off in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if beg >> shift == end >> shift:
            return off + (beg >> shift)
    return 0


def record(name, flag, ref, pos, cigar, mref=-1, mpos=-1, tlen=0):
    ops = []
    number = ""
    for c in cigar:
        if c.isdigit():
            number += c
        else:
            ops.append((int(number), c))
            number = ""
    length = sum(n for n, o in ops if o in "MIS=X")
    seq = ("ACGT" * length)[:length]
    span = sum(n for n, o in ops if o in "MDN=X")
    tags = b"RGZg1\0"
    name = name.encode() + b"\0"
    core = struct.pack("<iiBBHHHiiii", ref, pos, len(name), 60, reg2bin(pos, pos + max(span, 1)),
                       len(ops), flag, length, mref, mpos, tlen)
    cig = b"".join(struct.pack("<I", n << 4 | OPS.index(o)) for n, o in ops)
    packed = bytes(CODES.index(seq[i]) << 4 | (CODES.index(seq[i + 1]) if i + 1 < length else 0)
                   for i in range(0, length, 2))
    body = core + name + cig + packed + bytes(QUALS[:length]) + tags
    return struct.pack("<i", len(body)) + body


def pair(name, p1, p2):
    return [record(name, 0x63, 0, p1, "50M", 0, p2, p2 + 50 - p1),
            record(name, 0x93, 0, p2, "50M", 0, p1, -(p2 + 50 - p1))]


def write(path, header, records):
    raw = bytearray(b"BAM\x01") + struct.pack("<i", len(header)) + header.encode()
    raw += struct.pack("<i", len(REFS))
    for name, length in REFS:
        raw += struct.pack("<i", len(name) + 1) + name.encode() + b"\0" + struct.pack("<i", length)
    for r in records:
        raw += r
    deflate = zlib.compressobj(6, zlib.DEFLATED, -15)
    data = deflate.compress(bytes(raw)) + deflate.flush()
    out = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(data) + 25)
    out += data + struct.pack("<II", zlib.crc32(raw) & 0xffffffff, len(raw))
    out += bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    with open(path, "wb") as f:
        f.write(out)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    reads = []
    for i in range(4):
        reads += pair(f"M:1:FC:1:1101:{1000 + 10 * i}:2000", 100, 300)
    reads += pair("M:1:FC:1:1102:9000:9000", 500, 700)
    reads.sort(key=lambda r: struct.unpack_from("<i", r, 8)[0])
    write(f"{out}/unsorted-header.bam", "@HD\tVN:1.6\tSO:unsorted\n" + SQ + RG, reads)
    write(f"{out}/invalid-cigar.bam", "@HD\tVN:1.6\tSO:coordinate\n" + SQ + RG,
          reads + [record("x", 0, 0, 900, "20M5S25M")])
    write(f"{out}/name-order.bam", "@HD\tVN:1.6\tSO:queryname\n" + SQ + RG,
          pair("r2", 100, 300) + pair("r10", 100, 300))
    header = "@HD\tVN:1.6\tSO:coordinate\n" + SQ + RG
    write(f"{out}/twice.bam", header,
          [record("far", 0x61, 0, 100, "50M", 1, 200)] * 2 +
          [record("far", 0x91, 1, 200, "50M", 0, 100)] * 2)
    write(f"{out}/twice-near.bam", header, [r for r in pair("near", 100, 300) for _ in range(2)])


if __name__ == "__main__":
    main()
