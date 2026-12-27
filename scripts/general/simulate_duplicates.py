#!/usr/bin/env python3
"""Write a BAM full of the cases MarkDuplicates has to get right: optical
clusters, every pair orientation, clipped 5' ends, mates on other references,
unmapped mates, single reads beside pairs, secondary and supplementary
alignments, failed reads, missing qualities, old duplicate flags, DT and PG
tags, every tag type, repeated and unsorted tags, a reference longer than
512 Mb. Only the Python standard library is needed.

Usage: simulate_duplicates.py out.bam SEED [FRAGMENTS] [options]

  --dense       few start positions, so most reads are duplicates
  --onelib      one library (Picard then also writes the ROI histogram)
  --queryname   sort by read name instead of coordinate
  --long-cigar  add a read with more than 65535 CIGAR operations
  --bwa-tlen    TLEN from 5' end to 5' end, as BWA-MEM writes it
  --far         put the reads of the long reference past 600 Mb
  --ref FA      also write a random reference FA (with .fai) that the reads
                follow, for a CRAM; leaves out the long reference
"""
import random, struct, sys, zlib

out, seed = sys.argv[1], int(sys.argv[2])
n_frag = int(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith("--") else 3000
queryname = "--queryname" in sys.argv
long_cigar = "--long-cigar" in sys.argv
dense = "--dense" in sys.argv
rng = random.Random(seed)

REFS = [("chr1", 200000), ("chr2", 150000), ("chrBig", 700000000), ("chr3", 50000)]
RGS = [("rg1", "libA", "s1"), ("rg2", "libA", "s1"), ("rg3", None, "s1"), ("rg4", "libB", "s1")]
REF_OUT = sys.argv[sys.argv.index("--ref") + 1] if "--ref" in sys.argv else None
if REF_OUT:
    REFS = [("chr1", 200000), ("chr2", 150000), ("chr3", 50000)]
if "--onelib" in sys.argv:
    RGS = [("rg1", "libA", "s1"), ("rg2", "libA", "s1")]
OPS = "MIDNSHP=X"


def reg2bin(beg, end):
    end -= 1
    for shift, off in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if beg >> shift == end >> shift:
            return off + (beg >> shift)
    return 0


def parse_cigar(c):
    ops, num = [], ""
    for ch in c:
        if ch.isdigit():
            num += ch
        else:
            ops.append((int(num), ch)); num = ""
    return ops


def ref_len(ops):
    return sum(n for n, o in ops if o in "MDN=X")


def read_len(ops):
    return sum(n for n, o in ops if o in "MIS=X")


def tag_bytes(tag, kind, value):
    t = tag.encode()
    if kind == "A":
        return t + b"A" + value.encode()
    if kind in "cCsSiI":
        fmt = {"c": "<b", "C": "<B", "s": "<h", "S": "<H", "i": "<i", "I": "<I"}[kind]
        return t + kind.encode() + struct.pack(fmt, value)
    if kind == "f":
        return t + b"f" + (value if isinstance(value, bytes) else struct.pack("<f", value))
    if kind in "ZH":
        return t + kind.encode() + value.encode() + b"\0"
    if kind == "B":
        sub, items = value
        fmt = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}[sub]
        return t + b"B" + sub.encode() + struct.pack("<i", len(items)) + struct.pack("<" + fmt * len(items), *items)
    raise ValueError(kind)


class Read:
    def __init__(self, **k):
        self.__dict__.update(k)

    def encode(self):
        name = self.name.encode() + b"\0"
        ops = parse_cigar(self.cigar) if self.cigar != "*" else []
        seq = self.seq
        quals = self.qual
        l = len(seq)
        pos = self.pos  # 0-based, -1 none
        if self.ref >= 0 and pos >= 0:
            rl = ref_len(ops) if not self.flag & 4 else 0
            end = pos + rl if rl > 0 else pos + 1
            bin_ = 0 if REFS[self.ref][1] > (1 << 29) else reg2bin(pos, end)
        else:
            bin_ = 4680
        cig = b"".join(struct.pack("<I", n << 4 | OPS.index(o)) for n, o in ops)
        if len(ops) > 65535:
            cg = tag_bytes("CG", "B", ("I", [n << 4 | OPS.index(o) for n, o in ops]))
            cig = struct.pack("<II", l << 4 | 4, ref_len(ops) << 4 | 3)
            n_ops = 2
            extra = cg
        else:
            n_ops = len(ops)
            extra = b""
        codes = "=ACMGRSVTWYHKDBN"
        packed = bytearray()
        for i in range(0, l, 2):
            hi = codes.index(seq[i]); lo = codes.index(seq[i + 1]) if i + 1 < l else 0
            packed.append(hi << 4 | lo)
        q = bytes([0xFF] * l) if quals is None else bytes(quals)
        aux = b"".join(self.tags) + extra
        core = struct.pack("<iiBBHHHiiii", self.ref, pos, len(name), self.mapq, bin_, n_ops, self.flag, l,
                           self.mref, self.mpos, self.tlen)
        body = core + name + cig + bytes(packed) + q + aux
        return struct.pack("<i", len(body)) + body


REFSEQ = {}
if REF_OUT:
    with open(REF_OUT, "w") as fa, open(REF_OUT + ".fai", "w") as fai:
        off = 0
        for name, length in REFS:
            seq = "".join(rng.choice("ACGTacgtN" if rng.random() < 0.01 else "ACGT") for _ in range(length))
            REFSEQ[name] = seq
            head = f">{name}\n"
            fa.write(head)
            off += len(head)
            fai.write(f"{name}\t{length}\t{off}\t60\t61\n")
            for i in range(0, length, 60):
                fa.write(seq[i:i + 60] + "\n")
            off += length + (length + 59) // 60


def bases(n, ref=None, pos=None):
    if REF_OUT and ref is not None and ref >= 0:
        seq = REFSEQ[REFS[ref][0]][pos:pos + n].upper().ljust(n, "A")
        return "".join(c if rng.random() > 0.02 else rng.choice("ACGTN") for c in seq)
    return "".join(rng.choice("ACGT") for _ in range(n))


def quals(n):
    if rng.random() < 0.02:
        return None
    return [rng.choice([2, 10, 14, 15, 20, 30, 37, 40, 41]) for _ in range(n)]


tile_cache = {}


def illumina_name(serial, cluster=None):
    """7-field CASAVA name; a cluster gives a nearby position on the same tile."""
    kind = rng.random()
    if cluster is not None:
        tile, x, y = cluster
        x += rng.randint(-150, 150); y += rng.randint(-150, 150)
    else:
        tile = rng.choice([1101, 1102, 2101]); x = rng.randint(1000, 30000); y = rng.randint(1000, 30000)
    if kind < 0.05:
        return f"read{serial}", None
    if kind < 0.15:
        return f"HWI:{serial}:{tile}:{x}:{y}", (tile, x, y)
    return f"M0:{serial}:FC:1:{tile}:{x}:{y}", (tile, x, y)


def extra_tags(rg):
    tags = []
    pool = [
        lambda: tag_bytes("NM", rng.choice("cCsSiI"), rng.randint(0, 5)),
        lambda: tag_bytes("AS", "i", rng.randint(-5, 300)),
        lambda: tag_bytes("XS", "C", rng.randint(0, 255)),
        lambda: tag_bytes("XN", "S", rng.choice([0, 128, 255, 256, 40000, 65535])),
        lambda: tag_bytes("XI", "I", rng.choice([0, 70000, 3000000000])),
        lambda: tag_bytes("XF", "f", rng.choice([1.5, -0.25, b"\x01\x00\xc0\x7f"])),
        lambda: tag_bytes("XA", "Z", "chr1,+100,10M,0;"),
        lambda: tag_bytes("XC", "A", rng.choice("A=z")),
        lambda: tag_bytes("XH", "H", rng.choice(["1AE3", "00", ""])),
        lambda: tag_bytes("XB", "B", (rng.choice("cCsSiIf"), [1, 2, 3])),
        lambda: tag_bytes("DT", "Z", rng.choice(["LB", "SQ"])),
        lambda: tag_bytes("PG", "Z", rng.choice(["bwa", "other"])),
        lambda: tag_bytes("MC", "Z", "10M"),
    ]
    for f in rng.sample(pool, rng.randint(0, 6)):
        tags.append(f())
    if rg is not None:
        tags.insert(rng.randint(0, len(tags)), tag_bytes("RG", "Z", rg))
    if rng.random() < 0.05:
        tags.append(tag_bytes("NM", "i", 7))  # repeated tag: the last wins
    return tags


def clip(length, reverse):
    """CIGAR with clips at either end; the 5' end moves with the clips."""
    lead = rng.choice([0] * (12 if dense else 3) + [2, 5]); trail = rng.choice([0, 0, 0, 3, 7])
    hard_lead = rng.choice([0] * (20 if dense else 4) + [4])
    body = length - lead - trail
    parts = []
    if hard_lead:
        parts.append(f"{hard_lead}H")
    if lead:
        parts.append(f"{lead}S")
    if rng.random() < 0.1 and body > 20:
        parts.append(f"{body // 2}M2D{body - body // 2}M")
    elif rng.random() < 0.05 and body > 20:
        parts.append(f"{body // 2}M3I{body - body // 2 - 3}M")
    else:
        parts.append(f"{body}M")
    if trail:
        parts.append(f"{trail}S")
    if rng.random() < 0.05:
        parts.append("6H")
    return "".join(parts)


reads = []
serial = 0
L = 100
far = 600_000_000 if "--far" in sys.argv else 0
hotspots = {r: [rng.randint(500, min(n, 100000) - 2000) + (far if n > 1 << 29 else 0)
                for _ in range(12 if dense else 40)] for r, (_, n) in enumerate(REFS)}


def flags_pair(first, rev, mrev, mate_unmapped=False, unmapped=False):
    f = 1 | (0x40 if first else 0x80)
    if rev: f |= 0x10
    if mrev: f |= 0x20
    if mate_unmapped: f |= 8
    if unmapped: f |= 4
    if not mate_unmapped and not unmapped: f |= 2
    return f


def common(f):
    if rng.random() < 0.03: f |= 0x200
    if rng.random() < 0.05: f |= 0x400
    return f


for i in range(n_frag):
    serial += 1
    ref = rng.choice([0, 0] + list(range(1, len(REFS))))
    rg = rng.choice(RGS)[0]
    spot = rng.choice(hotspots[ref])
    cluster_src = None
    if rng.random() < (0.6 if dense else 0.3) and tile_cache.get(spot):
        cluster_src = tile_cache[spot]
    name, loc = illumina_name(serial, cluster_src)
    if loc and spot not in tile_cache:
        tile_cache[spot] = loc
    kind = rng.random()
    pos1 = spot + (rng.choice([0, 0, 0, 1]) if dense else rng.choice([0, 0, 0, 1, 2, rng.randint(0, 300)]))
    insert = rng.choice([250, 300]) if dense else rng.choice([250, 250, 300, rng.randint(120, 600)])
    rev1 = rng.random() < 0.5
    if kind < 0.65:
        # A pair on one reference, any orientation.
        rev2 = rng.choice([not rev1, not rev1, not rev1, rev1])
        mref = ref
        if rng.random() < 0.05:
            mref = rng.choice([r for r in range(len(REFS)) if r != ref])
            pos2 = rng.choice(hotspots[mref])
        else:
            pos2 = pos1 + insert - L if rng.random() < 0.95 else pos1
        pos2 = max(pos2, 0)
        c1, c2 = clip(L, rev1), clip(L, rev2)
        s1, s2 = bases(L, ref, pos1), bases(L, mref, pos2)
        first_is_1 = rng.random() < 0.5
        tlen = (pos2 + L - pos1) if mref == ref else 0
        tlen2 = -tlen
        if "--bwa-tlen" in sys.argv and mref == ref:
            # BWA-MEM: from 5' end to 5' end.
            e1 = pos1 + ref_len(parse_cigar(c1)) - 1 if rev1 else pos1
            e2 = pos2 + ref_len(parse_cigar(c2)) - 1 if rev2 else pos2
            tlen = -(e1 - e2 + (1 if e1 > e2 else -1 if e1 < e2 else 0))
            tlen2 = -(e2 - e1 + (1 if e2 > e1 else -1 if e2 < e1 else 0))
        f1 = common(flags_pair(first_is_1, rev1, rev2)); f2 = common(flags_pair(not first_is_1, rev2, rev1))
        reads.append(Read(name=name, ref=ref, pos=pos1, mapq=60, flag=f1, cigar=c1, seq=s1, qual=quals(L),
                          mref=mref, mpos=pos2, tlen=tlen, tags=extra_tags(rg)))
        reads.append(Read(name=name, ref=mref, pos=pos2, mapq=60, flag=f2, cigar=c2, seq=s2, qual=quals(L),
                          mref=ref, mpos=pos1, tlen=tlen2, tags=extra_tags(rg)))
        if rng.random() < 0.04:
            # Supplementary piece with hard clips.
            reads.append(Read(name=name, ref=ref, pos=pos1 + 1000, mapq=20, flag=(f1 | 0x800) & ~0x400,
                              cigar="60H40M", seq=bases(40), qual=quals(40), mref=mref, mpos=pos2, tlen=0,
                              tags=extra_tags(rg)))
        if rng.random() < 0.04:
            reads.append(Read(name=name, ref=mref, pos=pos2 + 50, mapq=0, flag=f2 | 0x100,
                              cigar=f"{L}M", seq=s2, qual=quals(L), mref=ref, mpos=pos1, tlen=0,
                              tags=extra_tags(rg)))
    elif kind < 0.8:
        # Pair with an unmapped mate, placed beside it.
        first_is_1 = rng.random() < 0.5
        c1 = clip(L, rev1)
        f1 = common(flags_pair(first_is_1, rev1, False, mate_unmapped=True))
        f2 = flags_pair(not first_is_1, False, rev1, unmapped=True)
        reads.append(Read(name=name, ref=ref, pos=pos1, mapq=60, flag=f1, cigar=c1, seq=bases(L, ref, pos1), qual=quals(L),
                          mref=ref, mpos=pos1, tlen=0, tags=extra_tags(rg)))
        reads.append(Read(name=name, ref=ref, pos=pos1, mapq=0, flag=f2, cigar="*", seq=bases(L), qual=quals(L),
                          mref=ref, mpos=pos1, tlen=0, tags=extra_tags(rg)))
    elif kind < 0.97:
        # Single-end read.
        f = common(0x10 if rev1 else 0)
        reads.append(Read(name=name, ref=ref, pos=pos1, mapq=60, flag=f, cigar=clip(L, rev1), seq=bases(L, ref, pos1),
                          qual=quals(L), mref=-1, mpos=-1, tlen=0, tags=extra_tags(rg)))
    else:
        # Both unmapped, at the end of the file.
        for first in (True, False):
            reads.append(Read(name=name, ref=-1, pos=-1, mapq=0, flag=1 | 4 | 8 | (0x40 if first else 0x80),
                              cigar="*", seq=bases(L), qual=quals(L), mref=-1, mpos=-1, tlen=0,
                              tags=extra_tags(rg)))

if long_cigar:
    ops = "1M1I" * 33000 + "1M"
    l = read_len(parse_cigar(ops))
    reads.append(Read(name="long:1:FC:1:1101:5:5", ref=0, pos=5000, mapq=60, flag=0, cigar=ops, seq=bases(l),
                      qual=quals(l), mref=-1, mpos=-1, tlen=0, tags=[tag_bytes("RG", "Z", "rg1")]))

if queryname:
    reads.sort(key=lambda r: (r.name, r.flag & 0x80))
else:
    reads.sort(key=lambda r: (r.ref if r.ref >= 0 else 1 << 30, r.pos))

header = "@CO\tsimulated reads\n@HD\tVN:1.5\tSO:" + ("queryname" if queryname else "coordinate") + "\tSS:x\n"
for name, length in REFS:
    header += f"@SQ\tLN:{length}\tSN:{name}\tAS:test\n"
for rid, lib, sm in RGS:
    header += f"@RG\tID:{rid}\tSM:{sm}" + (f"\tLB:{lib}" if lib else "") + "\tPL:ILLUMINA\n"
header += "@PG\tID:bwa\tPN:bwa\tVN:0.7\n@PG\tID:MarkDuplicates\tPN:MarkDuplicates\tPP:bwa\n"

raw = bytearray(b"BAM\x01")
h = header.encode()
raw += struct.pack("<i", len(h)) + h + struct.pack("<i", len(REFS))
for name, length in REFS:
    raw += struct.pack("<i", len(name) + 1) + name.encode() + b"\0" + struct.pack("<i", length)
for r in reads:
    raw += r.encode()


def bgzf(data):
    out = bytearray()
    for i in range(0, len(data), 60000):
        chunk = bytes(data[i:i + 60000])
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        comp = c.compress(chunk) + c.flush()
        out += struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(comp) + 25)
        out += comp + struct.pack("<II", zlib.crc32(chunk) & 0xffffffff, len(chunk))
    out += bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    return out


open(out, "wb").write(bgzf(raw))
print(f"{len(reads)} records")
