#!/usr/bin/env python3
"""Translate Intel's x86-64 math library assembly into Rust.

Usage: libm2rs.py DIR | rustfmt --edition 2024 > src/calling/intel_libm.rs

DIR holds e_log.S, e_log10.S, e_exp.S and e_pow.S from Android's C library
(platform/bionic, libm/x86_64, tag android-9.0.0_r1), Copyright (c) 2014 Intel
Corporation, under the 3-clause BSD license. That license is copied into the
generated file and kept in docs/third-party-notices/INTEL-LIBM-LICENSE.txt.

Each instruction becomes one or two Rust statements. xmm0 to xmm7 are __m128i
variables, general registers are u64, the stack frame is an array, and
every label is one arm of a loop over a match. Tables stay as they are.
"""
import hashlib, os, re, sys

FILES = [("log", "e_log.S"), ("log10", "e_log10.S"), ("exp", "e_exp.S"), ("pow", "e_pow.S")]
SHA256 = {
    "e_log.S": "469e1eb8780436a0cba0cf8cbe274b807ddd1ffae3319a85f248e6d4f2772f93",
    "e_log10.S": "45f8bff528cf62e3ddb36845d0c040a2903942122686341f403a02cfd1f88cbf",
    "e_exp.S": "7f2546fd9ee2bfa5347cc7fe12b8a7e9adf548cc30e30a1d8d3d7a05836fa3a3",
    "e_pow.S": "eba3a587d460080d38683c6aac2d17c9746d1e1b0950c79cd65f4d4cb6fce7d1",
}
REG32 = {"%eax": "rax", "%ecx": "rcx", "%edx": "rdx", **{f"%r{k}d": f"r{k}" for k in range(8, 12)}}
REG64 = {f"%{r}": r for r in ("rax", "rcx", "rdx", "r8", "r9", "r10", "r11")}

# Two-operand vector instructions: intrinsic, register view, bytes read from memory.
VEC = {
    "addsd": ("_mm_add_sd", "pd", 8), "subsd": ("_mm_sub_sd", "pd", 8),
    "mulsd": ("_mm_mul_sd", "pd", 8), "divsd": ("_mm_div_sd", "pd", 8),
    "addpd": ("_mm_add_pd", "pd", 16), "subpd": ("_mm_sub_pd", "pd", 16),
    "mulpd": ("_mm_mul_pd", "pd", 16), "mulss": ("_mm_mul_ss", "ps", 4),
    "unpcklpd": ("_mm_unpacklo_pd", "pd", 16), "unpckhpd": ("_mm_unpackhi_pd", "pd", 16),
    "andpd": ("_mm_and_si128", "", 16), "pand": ("_mm_and_si128", "", 16),
    "orpd": ("_mm_or_si128", "", 16),
    "xorpd": ("_mm_xor_si128", "", 16), "pxor": ("_mm_xor_si128", "", 16),
    "paddd": ("_mm_add_epi32", "", 16), "paddq": ("_mm_add_epi64", "", 16),
    "psubd": ("_mm_sub_epi32", "", 16),
}
SHIFT = {"psllq": ("sll", "epi64"), "psrlq": ("srl", "epi64"),
         "psrld": ("srl", "epi32"), "psrad": ("sra", "epi32")}
# Conditional jumps in terms of the four flags kept by Flags.
JUMP = {"je": "f.zero", "jne": "!f.zero", "jb": "f.carry", "jae": "!f.carry", "jnb": "!f.carry",
        "ja": "!(f.carry || f.zero)", "jbe": "f.carry || f.zero",
        "jl": "f.less", "jge": "!f.less", "jle": "f.less || f.zero", "jg": "!(f.less || f.zero)"}


def operands(text):
    out, depth, cur = [], 0, ""
    for ch in text:
        depth += (ch == "(") - (ch == ")")
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


class Function:
    def __init__(self, name, source):
        self.name = name
        code, data = re.split(r"^END\(\w+\)$", source, flags=re.M)
        code = code.split(f"ENTRY({name})", 1)[1]
        self.tables = self.read_tables(data)
        self.labels = {}
        raw = [(0, [])]
        for line in code.splitlines():
            line = line.split("#")[0].strip()
            if not line or line.startswith("..___tag"):
                continue
            if line.endswith(":"):
                n = self.label(line[:-1])
                raw[-1][1].append(("jmp", [line[:-1]]))
                raw.append((n, []))
                continue
            op, _, rest = line.partition(" ")
            raw[-1][1].append((op, operands(rest)))
        # Nothing after an unconditional jump or return can run.
        for _, body in raw:
            stop = next(k for k, (op, _) in enumerate(body) if op in ("jmp", "ret"))
            del body[stop + 1:]
        entry = self.table_pointers(dict(raw))
        self.blocks = []
        for n, body in raw:
            if n not in entry:
                continue  # never reached
            self.pointer = dict(entry[n])
            self.blocks.append((n, []))
            for op, a in body:
                self.instruction(op, a)
                self.overwrite(self.pointer, op, a)

    def table_pointers(self, blocks):
        """Which registers hold which table's address on entry to each block."""
        entry, todo = {0: {}}, [0]
        while todo:
            n = todo.pop()
            now = dict(entry[n])
            for op, a in blocks[n]:
                if op == "lea":
                    now[REG64[a[1]]] = a[0].split("(")[0]
                elif op == "jmp" or op in JUMP:
                    to = self.label(a[0])
                    old = entry.get(to)
                    new = now if old is None else {r: t for r, t in old.items() if now.get(r) == t}
                    if new != old:
                        entry[to] = dict(new)
                        todo.append(to)
                else:
                    self.overwrite(now, op, a)
        return entry

    @staticmethod
    def overwrite(pointer, op, a):
        if a and op not in ("lea", "cmpl", "testl"):
            pointer.pop(REG64.get(a[-1], REG32.get(a[-1])), None)

    @staticmethod
    def read_tables(data):
        tables, name = {}, None
        for line in data.split(".eh_frame")[0].splitlines():
            if m := re.match(r"(\w+):$", line.strip()):
                name = m[1]
                tables[name] = []
            elif m := re.match(r"\.long\s+(\d+)$", line.strip()):
                tables[name].append(int(m[1]))
            elif m := re.match(r"\.size\s+(\w+),(\d+)$", line.strip()):
                assert len(tables[m[1]]) * 4 == int(m[2]), m[1]
        return tables

    def label(self, text):
        return self.labels.setdefault(text, len(self.labels) + 1)

    def emit(self, text):
        self.blocks[-1][1].append(text)

    def static(self, table):
        return f"{self.name}_{table}".upper()

    def memory(self, text):
        """(array, byte offset) of a memory operand."""
        m = re.fullmatch(r"(?:(\d+)\+)?(\w+)\(%rip\)", text)
        if m:
            return self.static(m[2]), m[1] or "0"
        m = re.fullmatch(r"(\d+)?\(%rsp\)", text)
        if m:
            return "stack", m[1] or "0"
        m = re.fullmatch(r"(-?\d+)?\((%\w+),(%\w+)(?:,(\d))?\)", text)
        base, index = REG64[m[2]], REG64[m[3]]
        if base not in self.pointer:  # (%rcx,%r8) with the table in %r8
            base, index = index, base
        offset = f"{index} as usize"
        if m[4]:
            offset += f" * {m[4]}"
        if m[1]:
            offset += f" - {-int(m[1])}"
        return self.static(self.pointer[base]), offset

    def load(self, text, size):
        array, offset = self.memory(text)
        return f"load{size * 8}(&{array}, {offset})"

    def vector(self, text, size):
        return text[1:] if text.startswith("%xmm") else self.load(text, size)

    def value(self, text):
        """A 32-bit source operand."""
        if text.startswith("$"):
            return f"{int(text[1:]) & 0xffffffff:#x}u32"
        if text in REG32:
            return f"{REG32[text]} as u32"
        return self.load(text, 4)

    def instruction(self, op, a):
        e = self.emit
        is_xmm = [x.startswith("%xmm") for x in a]
        if op in ("subq", "addq"):
            assert a[1] == "%rsp"
            self.frame = int(a[0][1:])
        elif op == "ret":
            e("return _mm_cvtsd_f64(_mm_castsi128_pd(xmm0));")
        elif op == "jmp":
            e(f"pc = {self.label(a[0])}; continue;")
        elif op in JUMP:
            e(f"if {JUMP[op]} {{ pc = {self.label(a[0])}; continue; }}")
        elif op in VEC:
            fn, view, size = VEC[op]
            src, dst = self.vector(a[0], size), a[1][1:]
            if view:
                e(f"{dst} = _mm_cast{view}_si128({fn}(_mm_castsi128_{view}({dst}), _mm_castsi128_{view}({src})));")
            else:
                e(f"{dst} = {fn}({dst}, {src});")
        elif op in SHIFT:
            kind, lanes = SHIFT[op]
            dst = a[1][1:]
            if is_xmm[0]:
                e(f"{dst} = _mm_{kind}_{lanes}({dst}, {a[0][1:]});")
            else:
                e(f"{dst} = _mm_{kind}i_{lanes}::<{a[0][1:]}>({dst});")
        elif op == "rcpps":
            e(f"{a[1][1:]} = _mm_castps_si128(_mm_rcp_ps(_mm_castsi128_ps({a[0][1:]})));")
        elif op == "pshufd":
            e(f"{a[2][1:]} = _mm_shuffle_epi32::<{a[0][1:]}>({a[1][1:]});")
        elif op == "movddup":
            e(f"{a[1][1:]} = _mm_shuffle_epi32::<0x44>({a[0][1:]});")
        elif op == "pinsrw":
            e(f"{a[2][1:]} = _mm_insert_epi16::<{a[0][1:]}>({a[2][1:]}, {REG32[a[1]]} as i32);")
        elif op == "pextrw":
            e(f"{REG32[a[2]]} = _mm_extract_epi16::<{a[0][1:]}>({a[1][1:]}) as u64;")
        elif op == "cvtsi2sd":
            dst = a[1][1:]
            e(f"{dst} = _mm_castpd_si128(_mm_cvtsi32_sd(_mm_castsi128_pd({dst}), {REG32[a[0]]} as i32));")
        elif op in ("movapd", "movdqa"):
            e(f"{a[1][1:]} = {self.vector(a[0], 16)};")
        elif op in ("movq", "movsd"):
            if a[0].startswith("$"):
                e(f"{REG64[a[1]]} = {a[0][1:]};")
            elif not is_xmm[1]:
                array, offset = self.memory(a[1])
                e(f"store64(&mut {array}, {offset}, _mm_cvtsi128_si64({a[0][1:]}) as u64);")
            elif is_xmm[0]:
                assert op == "movq"
                e(f"{a[1][1:]} = _mm_move_epi64({a[0][1:]});")
            else:
                e(f"{a[1][1:]} = {self.load(a[0], 8)};")
        elif op == "movd":
            src, dst = a
            if src in REG32:
                e(f"{dst[1:]} = _mm_cvtsi32_si128({REG32[src]} as i32);")
            elif src in REG64:
                e(f"{dst[1:]} = _mm_cvtsi64_si128({REG64[src]} as i64);")
            elif dst in REG32:
                e(f"{REG32[dst]} = _mm_cvtsi128_si32({src[1:]}) as u32 as u64;")
            else:
                e(f"{REG64[dst]} = _mm_cvtsi128_si64({src[1:]}) as u64;")
        elif op == "movl":
            if a[1] in REG32:
                e(f"{REG32[a[1]]} = ({self.value(a[0])}) as u64;")
            else:
                array, offset = self.memory(a[1])
                e(f"store32(&mut {array}, {offset}, {self.value(a[0])});")
        elif op == "movw":
            assert a[1] == "%cx"
            array, offset = self.memory(a[0])
            e(f"rcx = (rcx & !0xffff) | load16(&{array}, {offset});")
        elif op == "andw":
            assert a[1] == "%cx"
            e(f"rcx &= !0xffff | {a[0][1:]};")
        elif op == "cmpw":
            assert a[1] == "%cx"
            e(f"f = Flags::unsigned16(rcx as u16, {a[0][1:]});")
        elif op == "lea":
            m = re.fullmatch(r"(\w+)\(%rip\)", a[0])
            self.pointer[REG64[a[1]]] = m[1]
        elif op in ("addl", "subl", "cmpl"):
            d, s = REG32[a[1]], self.value(a[0])
            e(f"f = Flags::{'add' if op == 'addl' else 'sub'}({d} as u32, {s});")
            if op != "cmpl":
                e(f"{d} = ({d} as u32).wrapping_{op[:3]}({s}) as u64;")
        elif op in ("andl", "orl", "xorl", "testl"):
            d, s = REG32[a[1]], self.value(a[0])
            r = f"({d} as u32) {dict(andl='&', testl='&', orl='|', xorl='^')[op]} ({s})"
            e(f"f = Flags::logic({r});")
            if op != "testl":
                e(f"{d} = ({r}) as u64;")
        elif op in ("shll", "shrl", "sarl"):
            d = REG32[a[1]]
            n = "(rcx as u32 & 31)" if a[0] == "%cl" else a[0][1:]
            e({"shll": f"{d} = (({d} as u32) << {n}) as u64;",
               "shrl": f"{d} = (({d} as u32) >> {n}) as u64;",
               "sarl": f"{d} = (({d} as i32) >> {n}) as u32 as u64;"}[op])
        elif op == "shlq":
            e(f"{REG64[a[1]]} <<= {a[0][1:]};")
        elif op == "bsr":
            e(f"{REG32[a[1]]} = 31 - ({REG32[a[0]]} as u32).leading_zeros() as u64;")
        else:
            raise SystemExit(f"{self.name}: {op} {a}")

    def rust(self):
        out = [f"unsafe fn {self.name}_sd(x: f64, y: f64) -> f64 {{ unsafe {{",
               f"let mut stack = [0u32; {self.frame // 4}];",
               "let (mut rax, mut rcx, mut rdx) = (0u64, 0u64, 0u64);",
               "let (mut r8, mut r9, mut r10, mut r11) = (0u64, 0u64, 0u64, 0u64);",
               "let mut xmm0 = _mm_castpd_si128(_mm_set_sd(x));",
               "let mut xmm1 = _mm_castpd_si128(_mm_set_sd(y));"]
        out += [f"let mut xmm{k} = _mm_setzero_si128();" for k in range(2, 8)]
        out += ["let mut f = Flags::default();", "let mut pc = 0u32;", "loop { match pc {"]
        for n, body in self.blocks:
            out += [f"{n} => {{", *body, "}"]
        out += ["_ => unreachable!(),", "} }", "} }", ""]
        for table, words in self.tables.items():
            if self.static(table) not in "\n".join(out):
                raise SystemExit(f"{self.name}: {table} is not used")
            rows = [", ".join(f"{w:#010x}" for w in words[i:i + 8]) for i in range(0, len(words), 8)]
            # `jmath::pow10` uses these two as well.
            shared = "pub(super) " if self.static(table) in ("POW_T_EXP", "POW_E_COEFF") else ""
            out += ["#[rustfmt::skip]", f"{shared}static {self.static(table)}: [u32; {len(words)}] = [",
                    *(f"    {r}," for r in rows), "];", ""]
        return "\n".join(out)


PRELUDE = '''//! Intel's x86-64 `log`, `log10`, `exp` and `pow`, translated to Rust.
//!
//! Java's `Math` functions run the same Intel algorithms with the same tables,
//! so on one CPU these give Java's results bit for bit. "On one CPU" because
//! the logarithms start from `rcpps`, whose low bits differ between CPU
//! makers, in Java too. Where there is no x86-64 CPU, `super::sse` stands in
//! for its instructions, as an Intel one runs them. [`super::jmath`] adds the
//! few cases where Java's `Math.pow` differs.
//!
//! Generated by `tools/libm2rs.py` from `libm/x86_64/e_{log,log10,exp,pow}.S`
//! of Android's C library (platform/bionic, tag android-9.0.0_r1, commit
//! 196632fb3c59ebbf1184d791a3e7124dd0c3f22b). Do not edit by hand. Those files
//! carry this notice, which also covers this translation:
//!
//! ```text
@LICENSE@
//! ```
#![allow(clippy::all, unused_assignments, unused_mut, unused_variables)]

#[cfg(not(target_arch = "x86_64"))]
use super::sse::*;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

/// The CPU flags that the conditional jumps read.
#[derive(Clone, Copy, Default)]
struct Flags {
    zero: bool,
    carry: bool,
    /// The exact signed result is below zero (sign flag != overflow flag).
    less: bool,
}

impl Flags {
    #[inline(always)]
    fn sub(a: u32, b: u32) -> Self {
        Self {
            zero: a == b,
            carry: a < b,
            less: (a as i32) < (b as i32),
        }
    }
    #[inline(always)]
    fn add(a: u32, b: u32) -> Self {
        let (sum, carry) = a.overflowing_add(b);
        Self {
            zero: sum == 0,
            carry,
            less: (a as i32 as i64) + (b as i32 as i64) < 0,
        }
    }
    #[inline(always)]
    fn logic(r: u32) -> Self {
        Self {
            zero: r == 0,
            carry: false,
            less: (r as i32) < 0,
        }
    }
    #[inline(always)]
    fn unsigned16(a: u16, b: u16) -> Self {
        Self::sub(a as u32, b as u32)
    }
}

// Memory operands: `at` is a byte offset into a table or the stack frame.
#[inline(always)]
unsafe fn address<T>(words: &[u32], at: usize) -> *const T {
    debug_assert!(at + size_of::<T>() <= size_of_val(words));
    unsafe { words.as_ptr().cast::<u8>().add(at).cast() }
}
#[inline(always)]
unsafe fn load128(words: &[u32], at: usize) -> __m128i {
    unsafe { _mm_loadu_si128(address(words, at)) }
}
#[inline(always)]
unsafe fn load64(words: &[u32], at: usize) -> __m128i {
    unsafe { _mm_loadl_epi64(address::<[u32; 2]>(words, at).cast()) }
}
#[inline(always)]
unsafe fn load32(words: &[u32], at: usize) -> u32 {
    unsafe { address::<u32>(words, at).read_unaligned() }
}
#[inline(always)]
unsafe fn load16(words: &[u32], at: usize) -> u64 {
    unsafe { address::<u16>(words, at).read_unaligned() as u64 }
}
#[inline(always)]
unsafe fn store64(words: &mut [u32], at: usize, v: u64) {
    debug_assert!(at + 8 <= size_of_val(words));
    unsafe { words.as_mut_ptr().cast::<u8>().add(at).cast::<u64>().write_unaligned(v) }
}
#[inline(always)]
unsafe fn store32(words: &mut [u32], at: usize, v: u32) {
    debug_assert!(at + 4 <= size_of_val(words));
    unsafe { words.as_mut_ptr().cast::<u8>().add(at).cast::<u32>().write_unaligned(v) }
}

pub(super) fn log(x: f64) -> f64 {
    unsafe { log_sd(x, 0.0) }
}
pub(super) fn log10(x: f64) -> f64 {
    unsafe { log10_sd(x, 0.0) }
}
pub(super) fn exp(x: f64) -> f64 {
    unsafe { exp_sd(x, 0.0) }
}
pub(super) fn pow(x: f64, y: f64) -> f64 {
    unsafe { pow_sd(x, y) }
}
'''


def main():
    folder = sys.argv[1]
    sources = {}
    for name, file in FILES:
        raw = open(os.path.join(folder, file), "rb").read()
        if hashlib.sha256(raw).hexdigest() != SHA256[file]:
            raise SystemExit(f"{file}: not the expected version")
        sources[name] = raw.decode()
    notices = {s[s.index("/*") + 3 : s.index("*/")].strip("\n") for s in sources.values()}
    assert len(notices) == 1 and "Intel Corporation" in next(iter(notices))
    notice = "\n".join(f"//! {line}".rstrip() for line in notices.pop().splitlines())
    print(PRELUDE.replace("@LICENSE@", notice))
    for name, _ in FILES:
        print(Function(name, sources[name]).rust())


if __name__ == "__main__":
    main()
