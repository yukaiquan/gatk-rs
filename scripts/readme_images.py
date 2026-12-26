#!/usr/bin/env python3
"""Draw the pictures of README.md and README.zh-CN.md into docs/images.

Each picture is written for light and dark pages and, where it holds words, in
English and Chinese. Text becomes outlines, so it looks the same on every
machine. The reads in the title picture are those of the test sample S0
(tests/fixtures/release-check/diploid) around chr1:652, and the record under
them is GATK 4.7.0.0's, which gatkrs repeats.

Needs samtools, the Python packages fonttools and uharfbuzz, and the fonts
Inter, JetBrains Mono and Noto Sans CJK (Debian: fonts-inter,
fonts-jetbrains-mono, fonts-noto-cjk).
"""
import gzip
import os
import re
import subprocess

import uharfbuzz as hb
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTCollection, TTFont

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "docs/images")
FIXTURE = os.path.join(ROOT, "tests/fixtures/release-check/diploid")
SHARE = "/usr/share/fonts/"

THEMES = {
    "light": dict(card="#f4f7fa", ink="#15202b", soft="#5a6672", line="#d3dae1",
                  gatk="#bcc6d0", rs="#257de0", alt="#f47230", page="#ffffff"),
    "dark": dict(card="#161b22", ink="#eef2f6", soft="#9ba6b2", line="#30363d",
                 gatk="#4a5561", rs="#338ced", alt="#e76624", page="#0d1117"),
}

# Seconds with gatkrs on one thread and with GATK 4.7.0.0, from
# docs/CONCORDANCE.md and docs/GENERAL-PIPELINE.md#eight-plant-samples.
SPEED = [
    ("All three steps", "8 real plant samples, 2.1 Mb each", "三步合计", "8 个真实植物样本，各 2.1 Mb", 98, 276),
    ("HaplotypeCaller", "1 diploid sample, a variant every 25 bp", "HaplotypeCaller", "1 个二倍体样本，每 25 bp 一个变异", 9.9, 20),
    ("HaplotypeCaller", "1 hexaploid sample, a variant every 100 bp", "HaplotypeCaller", "1 个六倍体样本，每 100 bp 一个变异", 1.5, 8.2),
    ("CombineGVCFs", "100 diploid samples, 150 kb", "CombineGVCFs", "100 个二倍体样本，150 kb", 2.5, 32.7),
    ("GenotypeGVCFs", "100 diploid samples, 150 kb", "GenotypeGVCFs", "100 个二倍体样本，150 kb", 0.7, 18.2),
]


class Face:
    def __init__(self, path, index=None):
        self.tt = TTCollection(path).fonts[index] if index is not None else TTFont(path)
        self.glyphs = self.tt.getGlyphSet()
        self.order = self.tt.getGlyphOrder()
        self.upem = self.tt["head"].unitsPerEm
        blob = hb.Blob.from_file_path(path)
        self.hb = hb.Font(hb.Face(blob, index or 0))


def noto(name):
    path = SHARE + "opentype/noto/NotoSansCJK-%s.ttc" % name
    fonts = TTCollection(path).fonts
    for i, f in enumerate(fonts):
        if f["name"].getDebugName(1) == "Noto Sans CJK SC":
            return Face(path, i)
    raise SystemExit("no Noto Sans CJK SC in " + path)


FACES = {
    "display": (Face(SHARE + "opentype/inter/InterDisplay-Bold.otf"), noto("Bold")),
    "bold": (Face(SHARE + "opentype/inter/Inter-SemiBold.otf"), noto("Bold")),
    "text": (Face(SHARE + "opentype/inter/Inter-Regular.otf"), noto("Regular")),
    "mono": (Face(SHARE + "truetype/jetbrains-mono/JetBrainsMono-Medium.ttf"), noto("Regular")),
}


def outline(string, style, size, tracking=0.0):
    """(path data with its origin at the baseline start, width)"""
    latin, cjk = FACES[style]
    x, parts = 0.0, []
    for run in re.findall(r"[⺀-鿿　-〿＀-￯]+|[^⺀-鿿　-〿＀-￯]+", string):
        face = cjk if ord(run[0]) >= 0x2E80 else latin
        buf = hb.Buffer()
        buf.add_str(run)
        buf.guess_segment_properties()
        hb.shape(face.hb, buf, {"kern": True, "liga": False, "calt": False})
        k = size / face.upem
        for info, pos in zip(buf.glyph_infos, buf.glyph_positions):
            pen = SVGPathPen(face.glyphs, ntos=lambda v: ("%.1f" % v).rstrip("0").rstrip("."))
            face.glyphs[face.order[info.codepoint]].draw(
                TransformPen(pen, (k, 0, 0, -k, x + pos.x_offset * k, -pos.y_offset * k)))
            parts.append(pen.getCommands())
            x += pos.x_advance * k + tracking * size
    return "".join(parts), x - tracking * size


class Picture:
    def __init__(self, width, height, title):
        self.head = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" '
                     'width="%d" height="%d" role="img"><title>%s</title>'
                     % (width, height, width, height, title))
        self.body = []

    def add(self, item):
        self.body.append(item)

    def text(self, x, y, string, style, size, fill, anchor="start", tracking=0.0):
        d, width = outline(string, style, size, tracking)
        x -= {"start": 0, "middle": width / 2, "end": width}[anchor]
        self.add('<path fill="%s" transform="translate(%.1f %.1f)" d="%s"/>' % (fill, x, y, d))
        return x + width

    def rect(self, x, y, w, h, fill, r=0.0, opacity=1):
        self.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%.1f" fill="%s"%s/>'
                 % (x, y, w, h, r, fill, "" if opacity == 1 else ' opacity="%s"' % opacity))

    def save(self, name):
        with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
            f.write(self.head + "\n" + "\n".join(self.body) + "\n</svg>\n")


def reads(first, last):
    """Aligned blocks and mismatches of S0's reads in a window, packed in rows"""
    seq = "".join(l.strip() for l in open(os.path.join(FIXTURE, "ref.fa")).read().split(">chr1")[1].split(">")[0].splitlines()[1:])
    sam = subprocess.run(["samtools", "view", os.path.join(FIXTURE, "S0.bam"), "chr1:%d-%d" % (first, last)],
                         check=True, capture_output=True, text=True).stdout
    rows, ends = [], []
    for line in sam.splitlines():
        f = line.split("\t")
        pos, at, mism = int(f[3]), 0, []
        start = pos
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
            n = int(n)
            if op in "M=X":
                mism += [(pos + i, f[9][at + i]) for i in range(n) if f[9][at + i] != seq[pos + i - 1]]
                pos += n
                at += n
            elif op in "IS":
                at += n
            elif op in "DN":
                pos += n
        for row, end in enumerate(ends):
            if start > end + 6:
                break
        else:
            row = len(ends)
            ends.append(0)
        ends[row] = pos
        rows.append((row, start, pos - 1, mism))
    return rows, len(ends)


def hero(theme, lang):
    c = THEMES[theme]
    p = Picture(1200, 460, "gatkrs")
    p.rect(0, 0, 1200, 460, c["card"], 24)
    p.text(60, 206, "gatkrs", "display", 132, c["ink"], tracking=-0.022)
    if lang == "en":
        p.text(66, 294, "GATK 4.7 germline calling,", "text", 33, c["ink"], tracking=-0.01)
        p.text(66, 338, "rewritten in Rust.", "text", 33, c["ink"], tracking=-0.01)
    else:
        p.text(66, 294, "用 Rust 重新实现的", "text", 33, c["ink"])
        p.text(66, 342, "GATK 4.7 胚系变异检测", "text", 33, c["ink"])

    site, first, last = 652, 556, 748
    left, right, top = 610, 1140, 48
    x = lambda pos: left + (pos - first) * (right - left) / (last + 1 - first)
    step = x(first + 1) - x(first)
    rows, count = reads(first, last)
    pitch = 252 / count
    p.add('<clipPath id="w"><rect x="%d" y="0" width="%d" height="460" rx="3"/></clipPath><g clip-path="url(#w)">' % (left, right - left))
    for row, a, b, _ in rows:
        p.rect(x(a), top + row * pitch, x(b + 1) - x(a), pitch * 0.58, c["rs"], pitch * 0.29, 0.34 if theme == "light" else 0.42)
    for row, _, _, mism in rows:
        for pos, base in mism:
            if pos == site:
                p.rect(x(pos) - 3.5, top + row * pitch - pitch * 0.11, step + 7, pitch * 0.8, c["alt"], 2)
            else:
                p.rect(x(pos), top + row * pitch, step, pitch * 0.58, c["soft"], 0, 0.75)
    p.add("</g>")

    record = next(l.rstrip("\n").split("\t") for l in gzip.open(os.path.join(FIXTURE, "joint.records.gz"), "rt")
                  if l.startswith("chr1\t%d\t" % site))
    words = [record[0], record[1], record[3], record[4], record[9]]
    cx = x(site) + step / 2
    p.rect(cx - 0.75, top + 252 + 4, 1.5, 26, c["alt"])
    for y, who, tint in ((368, "GATK", c["gatk"]), (404, "gatkrs", c["rs"])):
        p.rect(left, y - 13, 12, 12, tint, 3)
        p.text(left + 24, y, who, "mono", 18, c["soft"])
        at = left + 112
        for word in words:
            at = p.text(at, y, word, "mono", 17.6, c["ink"]) + 13
    p.save("hero-%s-%s.svg" % (lang, theme))


def pipeline(theme, lang):
    c = THEMES[theme]
    p = Picture(1200, 268, "BAM to joint VCF" if lang == "en" else "从 BAM 到联合 VCF")
    ys, mid = (120, 180, 240), 180
    a, b, d, end = 270, 640, 900, 1150
    line = '<path fill="none" stroke="%s" stroke-width="3" stroke-linecap="round" d="%s"/>'
    for y in ys:
        p.add(line % (c["gatk"], "M40 %d H%d" % (y, a)))
        p.add(line % (c["gatk"], "M%d %d H%d C%d %d %d %d %d %d" % (a, y, b - 170, b - 80, y, b - 80, mid, b, mid)))
    p.add(line % (c["rs"], "M%d %d H%d" % (b, mid, end)))
    for i, y in enumerate(ys):
        p.text(40, y - 12, "S%d.bam" % i, "mono", 19, c["soft"])
        p.text(a + 26, y - 12, "S%d.g.vcf.gz" % i, "mono", 19, c["soft"])
    p.text((b + d) / 2, mid + 36, "cohort.g.vcf.gz", "mono", 19, c["soft"], "middle")
    p.text(end + 10, mid + 40, "cohort.vcf.gz", "mono", 21, c["ink"], "end")
    # stations
    p.add('<rect x="%d" y="%d" width="22" height="%d" rx="11" fill="%s" stroke="%s" stroke-width="4"/>'
          % (a - 11, ys[0] - 16, ys[2] - ys[0] + 32, c["page"], c["rs"]))
    for at in (b, d):
        p.add('<circle cx="%d" cy="%d" r="12" fill="%s" stroke="%s" stroke-width="4"/>' % (at, mid, c["page"], c["rs"]))
    p.add('<circle cx="%d" cy="%d" r="10" fill="%s"/>' % (end, mid, c["rs"]))
    words = [("HaplotypeCaller", "call each sample", "每个样本单独检测"),
             ("CombineGVCFs", "merge the samples", "合并所有样本"),
             ("GenotypeGVCFs", "genotype them together", "一起定基因型")]
    for at, (tool, en, zh) in zip((a, b, d), words):
        p.text(at, 36, tool, "bold", 23, c["ink"], "middle", -0.01)
        p.text(at, 66, en if lang == "en" else zh, "text", 19, c["soft"], "middle")
    p.save("pipeline-%s-%s.svg" % (lang, theme))


def speed(theme, lang):
    c = THEMES[theme]
    en = lang == "en"
    top, row = 78, 86
    p = Picture(1200, top + row * len(SPEED) - 14, "Run time, gatkrs and GATK 4.7.0.0" if en else "gatkrs 和 GATK 4.7.0.0 的耗时")
    left, full = 430, 660
    p.rect(left, 14, 14, 14, c["rs"], 3)
    at = p.text(left + 24, 28, "gatkrs, 1 thread" if en else "gatkrs，1 个线程", "text", 20, c["ink"])
    p.rect(at + 32, 14, 14, 14, c["gatk"], 3)
    p.text(at + 56, 28, "GATK 4.7.0.0", "text", 20, c["ink"])
    unit = " s" if en else " 秒"
    for i, (name, what, zname, zwhat, rs, gatk) in enumerate(SPEED):
        y = top + i * row
        p.text(0, y + 20, name if en else zname, "bold", 22, c["ink"], tracking=-0.01)
        p.text(0, y + 48, what if en else zwhat, "text", 19, c["soft"])
        for dy, value, tint in ((4, rs, c["rs"]), (28, gatk, c["gatk"])):
            w = full * value / gatk
            r = 4
            p.add('<path fill="%s" d="M%d %d h%.1f a%d %d 0 0 1 %d %d v%d a%d %d 0 0 1 -%d %d h-%.1f z"/>'
                  % (tint, left, y + dy, w - r, r, r, r, r, 20 - 2 * r, r, r, r, r, w - r))
            p.text(left + w + 12, y + dy + 17, ("%g" % value) + unit, "bold" if tint == c["rs"] else "text", 20, c["ink"])
    p.add('<rect x="%d" y="%d" width="1.5" height="%d" fill="%s"/>' % (left - 1, top - 8, row * len(SPEED) - 14, c["line"]))
    p.save("speed-%s-%s.svg" % (lang, theme))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for theme in THEMES:
        for lang in ("en", "zh"):
            hero(theme, lang)
            pipeline(theme, lang)
            speed(theme, lang)
    print("wrote", len(os.listdir(OUT)), "files to", OUT)
