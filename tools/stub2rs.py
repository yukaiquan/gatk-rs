#!/usr/bin/env python3
"""Translate HotSpot x86-64 libm stub generators (C++ macro assembler) into Rust.

Usage: stub2rs.py DIR > src/general/jstub.rs, where DIR holds OpenJDK 21's
src/hotspot/cpu/x86/stubGenerator_x86_64_{log,exp,pow,constants}.cpp
(the constants file saved as consts.cpp or under its own name).

Each `__ op(args);` becomes Rust over a simulated register file: xmm0-7 as
__m128i, general registers as u64, a real stack buffer for Address(rsp, n),
and real pointers for table addressing. Flags are tracked at run time.
"""
import re, sys

def read_tables(paths):
    tabs = {}
    for p in paths:
        src = open(p).read()
        for m in re.finditer(r'static const juint (_\w+)\[\]\s*=\s*\{(.*?)\};', src, re.S):
            vals = [int(v, 16) for v in re.findall(r'0x([0-9a-fA-F]+)UL', m.group(2))]
            tabs[m.group(1)] = vals
    return tabs

def body(src, name):
    i = src.index('address StubGenerator::%s()' % name)
    j = src.index('\n}\n', i)
    return src[i:j]

GPR = {'rax','rcx','rdx','r8','r9','r10','r11','rsp'}
XMM = {'xmm%d' % k for k in range(8)}

def split_args(s):
    out, d, cur = [], 0, ''
    for ch in s:
        if ch == '(': d += 1
        if ch == ')': d -= 1
        if ch == ',' and d == 0:
            out.append(cur.strip()); cur = ''
        else:
            cur += ch
    if cur.strip(): out.append(cur.strip())
    return out

class T:
    def __init__(self, fname, sym, consts):
        self.fname = fname; self.sym = sym; self.consts = consts
        self.blocks = []; self.cur = None; self.labels = {}
    def label_id(self, l):
        if l not in self.labels: self.labels[l] = len(self.labels) + 1
        return self.labels[l]
    def addr(self, a):
        """Rust expression for a *const u8 address."""
        m = re.match(r'ExternalAddress\((\w+)\s*(?:\+\s*(\d+))?\)$', a)
        if m:
            nm, off = m.group(1), int(m.group(2) or 0)
            return '(%s.as_ptr() as *const u8).add(%d)' % (self.sym[nm], off)
        m = re.match(r'Address\((\w+),\s*(-?\d+)\)$', a)
        if m:
            return '(%s as *const u8).offset(%d)' % (m.group(1), int(m.group(2)))
        m = re.match(r'Address\((\w+),\s*(\w+),\s*Address::times_(\d+),\s*(-?\d+)\)$', a)
        if m:
            return '(%s as *const u8).offset((%s as i64 * %s + %s) as isize)' % (m.group(1), m.group(2), m.group(3), m.group(4))
        m = re.match(r'Address\((\w+),\s*(\w+)\)$', a)
        if m:
            return '(%s as *const u8).offset(%s as isize)' % (m.group(1), m.group(2))
        raise ValueError(a)
    def ismem(self, a): return 'Address' in a
    def imm(self, a):
        a = a.strip()
        if a == 'INT_MIN': return '0x80000000u32 as i32 as i64'
        return '(%s) as i64' % a
    def emit(self, s): self.cur.append(s)
    def new_block(self, lid):
        self.cur = []; self.blocks.append((lid, self.cur))
    def setflags(self, kind, a, b, w):
        self.emit('fl = Fl::%s(%s as u64, %s as u64, %d);' % (kind, a, b, w))
    def ld128(self, a): return '_mm_loadu_si128(%s as *const __m128i)' % self.addr(a)
    def ld64(self, a): return '_mm_loadl_epi64(%s as *const __m128i)' % self.addr(a)
    def xsrc(self, a, wide):
        if a in XMM: return a
        return self.ld128(a) if wide else self.ld64(a)
    def op(self, name, args):
        e = self.emit
        pd = {'addsd':'_mm_add_sd','subsd':'_mm_sub_sd','mulsd':'_mm_mul_sd','divsd':'_mm_div_sd',
              'addpd':'_mm_add_pd','subpd':'_mm_sub_pd','mulpd':'_mm_mul_pd'}
        ii = {'pand':'_mm_and_si128','por':'_mm_or_si128','xorpd':'_mm_xor_si128','pxor':'_mm_xor_si128',
              'paddd':'_mm_add_epi32','paddq':'_mm_add_epi64','psubd':'_mm_sub_epi32','andpd':'_mm_and_si128'}
        if name in ('enter','leave','pc'): return
        if name in ('subq','addq') and args[0] == 'rsp': return
        if name == 'ret':
            e('return f64::from_bits(_mm_cvtsi128_si64(xmm0) as u64);'); return
        if name in pd:
            d, s = args[0], args[1]
            wide = name.endswith('pd')
            e('%s = _mm_castpd_si128(%s(_mm_castsi128_pd(%s), _mm_castsi128_pd(%s)));' % (d, pd[name], d, self.xsrc(s, wide)))
            return
        if name in ii:
            d, s = args[0], args[1]
            e('%s = %s(%s, %s);' % (d, ii[name], d, self.xsrc(s, True)))
            return
        if name == 'mulss':
            e('%s = _mm_castps_si128(_mm_mul_ss(_mm_castsi128_ps(%s), _mm_castsi128_ps(%s)));' % (args[0], args[0], args[1])); return
        if name == 'sqrtsd':
            e('%s = _mm_castpd_si128(_mm_sqrt_sd(_mm_castsi128_pd(%s), _mm_castsi128_pd(%s)));' % (args[0], args[0], args[1])); return
        if name == 'rcpps':
            e('%s = _mm_castps_si128(_mm_rcp_ps(_mm_castsi128_ps(%s)));' % (args[0], args[1])); return
        if name in ('psllq','psrlq','psrld','psrad'):
            fn = {'psllq':'epi64','psrlq':'epi64','psrld':'epi32','psrad':'epi32'}[name]
            kind = {'psllq':'sll','psrlq':'srl','psrld':'srl','psrad':'sra'}[name]
            if args[1] in XMM:
                e('%s = _mm_%s_%s(%s, %s);' % (args[0], kind, fn, args[0], args[1]))
            else:
                e('%s = _mm_%si_%s::<%s>(%s);' % (args[0], kind, fn, args[1], args[0]))
            return
        if name == 'pshufd':
            e('%s = _mm_shuffle_epi32::<%s>(%s);' % (args[0], args[2], args[1])); return
        if name == 'pinsrw':
            e('%s = _mm_insert_epi16::<%s>(%s, %s as i32);' % (args[0], args[2], args[0], args[1])); return
        if name == 'pextrw':
            e('%s = (_mm_extract_epi16::<%s>(%s) as u32) as u64;' % (args[0], args[2], args[1])); return
        if name == 'unpcklpd':
            e('%s = _mm_castpd_si128(_mm_unpacklo_pd(_mm_castsi128_pd(%s), _mm_castsi128_pd(%s)));' % (args[0], args[0], args[1])); return
        if name == 'unpckhpd':
            e('%s = _mm_castpd_si128(_mm_unpackhi_pd(_mm_castsi128_pd(%s), _mm_castsi128_pd(%s)));' % (args[0], args[0], args[1])); return
        if name == 'movlhps':
            e('%s = _mm_castps_si128(_mm_movelh_ps(_mm_castsi128_ps(%s), _mm_castsi128_ps(%s)));' % (args[0], args[0], args[1])); return
        if name == 'movddup':
            e('%s = _mm_shuffle_epi32::<68>(%s);' % (args[0], args[1])); return
        if name == 'cvtsi2sdl':
            e('%s = _mm_castpd_si128(_mm_cvtsi32_sd(_mm_castsi128_pd(%s), %s as u32 as i32));' % (args[0], args[0], args[1])); return
        if name in ('movdqu','movapd','movdqa'):
            d, s = args
            if d in XMM and s in XMM: e('%s = %s;' % (d, s))
            elif d in XMM: e('%s = %s;' % (d, self.ld128(s)))
            else: e('_mm_storeu_si128(%s as *mut __m128i, %s);' % (self.addr(d), s))
            return
        if name in ('movq','movsd'):
            d, s = args
            if d in XMM and s in XMM:
                if name == 'movsd': e('%s = _mm_castpd_si128(_mm_move_sd(_mm_castsi128_pd(%s), _mm_castsi128_pd(%s)));' % (d, d, s))
                else: e('%s = _mm_move_epi64(%s);' % (d, s))
            elif d in XMM: e('%s = %s;' % (d, self.ld64(s)))
            else: e('_mm_storel_epi64(%s as *mut __m128i, %s);' % (self.addr(d), s))
            return
        if name == 'movdq':
            d, s = args
            if d in XMM: e('%s = _mm_cvtsi64_si128(%s as i64);' % (d, s))
            else: e('%s = _mm_cvtsi128_si64(%s) as u64;' % (d, s))
            return
        if name == 'movdl':
            d, s = args
            if d in XMM: e('%s = _mm_cvtsi32_si128(%s as u32 as i32);' % (d, s))
            else: e('%s = (_mm_cvtsi128_si32(%s) as u32) as u64;' % (d, s))
            return
        if name == 'mov64':
            e('%s = %s as u64;' % (args[0], args[1])); return
        if name == 'movl':
            d, s = args
            if d in GPR and s in GPR: e('%s = (%s as u32) as u64;' % (d, s))
            elif d in GPR and self.ismem(s): e('%s = (*(%s as *const u32)) as u64;' % (d, self.addr(s)))
            elif d in GPR: e('%s = ((%s) as i64 as u32) as u64;' % (d, self.imm(s)))
            elif s in GPR: e('*(%s as *mut u32) = %s as u32;' % (self.addr(d), s))
            else: e('*(%s as *mut u32) = (%s) as u32;' % (self.addr(d), self.imm(s)))
            return
        if name == 'movw':
            d, s = args
            e('%s = (%s & !0xffff) | (*(%s as *const u16)) as u64;' % (d, d, self.addr(s))); return
        if name == 'lea':
            e('%s = %s as u64;' % (args[0], self.addr(args[1]))); return
        if name in ('addl','subl','andl','orl','xorl'):
            d, s = args
            sv = ('(%s as u32)' % s) if s in GPR else ('((%s) as u32)' % self.imm(s))
            opx = {'addl':'wrapping_add','subl':'wrapping_sub'}
            if name in opx:
                e('{ let a = %s as u32; let b = %s; %s = a.%s(b) as u64; fl = Fl::%s(a as u64, b as u64, 32); }' % (d, sv, d, opx[name], 'Add' if name=='addl' else 'Sub'))
            else:
                o = {'andl':'&','orl':'|','xorl':'^'}[name]
                e('{ let r = (%s as u32) %s %s; %s = r as u64; fl = Fl::Logic(r as u64, 32); }' % (d, o, sv, d))
            return
        if name == 'cmpl':
            d, s = args
            if self.ismem(d):
                dv = '(*(%s as *const u32))' % self.addr(d)
            else:
                dv = '(%s as u32)' % d
            sv = ('(%s as u32)' % s) if s in GPR else ('((%s) as u32)' % self.imm(s))
            e('fl = Fl::Sub(%s as u64, %s as u64, 32);' % (dv, sv)); return
        if name == 'cmp64':
            e('fl = Fl::Sub(%s, *(%s as *const u64), 64);' % (args[0], self.addr(args[1]))); return
        if name == 'testl':
            d, s = args
            sv = ('(%s as u32)' % s) if s in GPR else ('((%s) as u32)' % self.imm(s))
            e('fl = Fl::Logic(((%s as u32) & %s) as u64, 32);' % (d, sv)); return
        if name in ('shll','shrl','sarl'):
            d = args[0]; cnt = args[1] if len(args) > 1 else 'rcx'
            cv = '((%s as u32) & 31)' % cnt if cnt in GPR else '((%s) as u32 & 31)' % cnt
            if name == 'shll': e('%s = ((%s as u32) << %s) as u64; fl = Fl::Unknown;' % (d, d, cv))
            elif name == 'shrl': e('%s = ((%s as u32) >> %s) as u64; fl = Fl::Unknown;' % (d, d, cv))
            else: e('%s = (((%s as u32) as i32) >> %s) as u32 as u64; fl = Fl::Unknown;' % (d, d, cv))
            return
        if name == 'shlq':
            e('%s <<= (%s) & 63; fl = Fl::Unknown;' % (args[0], args[1])); return
        if name == 'bsrl':
            e('%s = (31 - (%s as u32).leading_zeros()) as u64; fl = Fl::Unknown;' % (args[0], args[1])); return
        if name in ('jcc','jccb'):
            cond = re.sub(r'([A-Z])', lambda m: '_' + m.group(1).lower(), args[0].split('::')[1]); lid = self.label_id(args[1])
            e('if fl.%s() { pc = %d; continue; }' % (cond, lid)); return
        if name in ('jmp','jmpb'):
            e('pc = %d; continue;' % self.label_id(args[0])); return
        raise ValueError((name, args))
    def run(self, text):
        text = re.sub(r'/\*.*?\*/', '', text)
        # keep the SSE3 branch, drop its else
        text = re.sub(r'if \(VM_Version::supports_sse3\(\)\) \{(.*?)\}\s*else\s*\{.*?\}', r'\1', text, flags=re.S)
        self.new_block(0)
        for line in text.split('\n'):
            line = re.sub(r'//.*', '', line).strip()
            if line.startswith('if (VM_Version::supports_sse3())'):
                self.skip_else = True
            m = re.match(r'__ (\w+)\((.*)\);$', line)
            if not m: continue
            name, args = m.group(1), split_args(m.group(2))
            if len(args) == 3 and re.match(r'^r\d+$', args[2]) and any('Address' in a for a in args[:2]):
                args = args[:2]
            if name == 'bind':
                lid = self.label_id(args[0])
                self.emit('pc = %d; continue;' % lid)
                self.new_block(lid)
                continue
            self.op(name, args)
    def rust(self):
        out = []
        out.append('#[allow(unused_assignments, unused_mut, unused_variables, unreachable_code, clippy::all)]')
        out.append('unsafe fn %s(x: f64, y: f64) -> f64 {' % self.fname)
        out.append('    unsafe {')
        out.append('    let mut stack = [0u64; 8];')
        out.append('    let mut rsp: u64 = stack.as_mut_ptr() as u64;')
        out.append('    let (mut rax, mut rcx, mut rdx, mut r8, mut r9, mut r10, mut r11) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);')
        out.append('    let mut xmm0 = _mm_cvtsi64_si128(x.to_bits() as i64);')
        out.append('    let mut xmm1 = _mm_cvtsi64_si128(y.to_bits() as i64);')
        for k in range(2, 8): out.append('    let mut xmm%d = _mm_setzero_si128();' % k)
        out.append('    let mut fl = Fl::Unknown;')
        out.append('    let mut pc: u32 = 0;')
        out.append('    loop {')
        out.append('        match pc {')
        for lid, ins in self.blocks:
            out.append('            %d => {' % lid)
            for s in ins: out.append('                ' + s)
            out.append('            }')
        out.append('            _ => unreachable!(),')
        out.append('        }')
        out.append('    }')
        out.append('    }')
        out.append('}')
        return '\n'.join(out)

PRELUDE = r'''//! HotSpot x86-64 libm stubs (`Math.log`, `Math.log10`, `Math.exp`,
//! `Math.pow`) translated to Rust.
//!
//! Generated mechanically from OpenJDK 21's
//! `src/hotspot/cpu/x86/stubGenerator_x86_64_{log,exp,pow}.cpp` by
//! `tools/stub2rs.py` (run it as
//! `python3 tools/stub2rs.py DIR > src/general/jstub.rs`, with DIR holding
//! those three files and `stubGenerator_x86_64_constants.cpp`). Do not edit
//! by hand. Each `__ op(...)` of the macro
//! assembler maps to one Rust statement over a simulated register file,
//! so the results match Java bit for bit on the same CPU (the stubs use
//! `rcpps`, whose precision is CPU-specific, exactly like Java does).
#![allow(clippy::all, unused_parens, non_upper_case_globals)]

use std::arch::x86_64::*;

/// Flags left by the last flag-setting instruction.
#[derive(Clone, Copy)]
enum Fl {
    Unknown,
    Sub(u64, u64, u32),
    Add(u64, u64, u32),
    Logic(u64, u32),
}

impl Fl {
    fn mask(w: u32) -> u64 {
        if w == 64 { u64::MAX } else { (1u64 << w) - 1 }
    }
    fn sext(v: u64, w: u32) -> i128 {
        if w == 64 {
            v as i64 as i128
        } else {
            v as u32 as i32 as i128
        }
    }
    /// (zero, carry, signed result as exact integer for sign/overflow tests)
    fn eval(self) -> (bool, bool, i128) {
        match self {
            Fl::Sub(a, b, w) => {
                let m = Fl::mask(w);
                let (a, b) = (a & m, b & m);
                (a == b, a < b, Fl::sext(a, w) - Fl::sext(b, w))
            }
            Fl::Add(a, b, w) => {
                let m = Fl::mask(w);
                let (a, b) = (a & m, b & m);
                let s = (a as u128) + (b as u128);
                (
                    (s as u64 & m) == 0,
                    s > m as u128,
                    Fl::sext(a, w) + Fl::sext(b, w),
                )
            }
            Fl::Logic(r, w) => {
                let r = r & Fl::mask(w);
                (r == 0, false, Fl::sext(r, w))
            }
            Fl::Unknown => panic!("flags read after an unmodelled instruction"),
        }
    }
    fn equal(self) -> bool {
        self.eval().0
    }
    fn not_equal(self) -> bool {
        !self.eval().0
    }
    fn above(self) -> bool {
        let (z, c, _) = self.eval();
        !z && !c
    }
    fn above_equal(self) -> bool {
        !self.eval().1
    }
    fn below(self) -> bool {
        self.eval().1
    }
    fn below_equal(self) -> bool {
        let (z, c, _) = self.eval();
        z || c
    }
    fn less(self) -> bool {
        self.eval().2 < 0
    }
    fn less_equal(self) -> bool {
        self.eval().2 <= 0
    }
    fn greater(self) -> bool {
        self.eval().2 > 0
    }
    fn greater_equal(self) -> bool {
        self.eval().2 >= 0
    }
}

pub(super) fn ln(x: f64) -> f64 {
    unsafe { ln_stub(x, 0.0) }
}
pub(super) fn log10(x: f64) -> f64 {
    unsafe { log10_stub(x, 0.0) }
}
pub(super) fn exp(x: f64) -> f64 {
    unsafe { exp_stub(x, 0.0) }
}
pub(super) fn pow(x: f64, y: f64) -> f64 {
    unsafe { pow_stub(x, y) }
}

'''

def main():
    stubs = sys.argv[1]  # dir with cpp files
    tabs = read_tables([stubs + '/' + f for f in ('stubGenerator_x86_64_log.cpp','stubGenerator_x86_64_exp.cpp','stubGenerator_x86_64_pow.cpp','stubGenerator_x86_64_constants.cpp')])
    res = [PRELUDE.rstrip('\n'), '']
    used = set()
    for cpp, gen, fname in (('log','generate_libmLog','ln_stub'),('log','generate_libmLog10','log10_stub'),('exp','generate_libmExp','exp_stub'),('pow','generate_libmPow','pow_stub')):
        src = open('%s/stubGenerator_x86_64_%s.cpp' % (stubs, cpp)).read()
        b = body(src, gen)
        # address NAME = (address)_TAB; plus globals ONE, ZERO, SHIFTER, ...
        sym = {}
        for m in re.finditer(r'address\s+(\w+)\s*=\s*\(address\)(_\w+);', b):
            sym[m.group(1)] = 'T%s_%s' % (fname.upper(), m.group(2).strip('_').upper())
            used.add((sym[m.group(1)], m.group(2)))
        for g in ('ONE','ZERO','SHIFTER','NEG_ZERO','ONEHALF'):
            if g not in sym and re.search(r'ExternalAddress\(%s\b' % g, b):
                sym[g] = 'TC_' + g; used.add(('TC_' + g, '_' + g))
        t = T(fname, sym, {})
        t.run(b)
        res.append(t.rust()); res.append('')
    for rn, tn in sorted(used):
        v = tabs[tn]
        res.append('#[rustfmt::skip]')
        res.append('static %s: [u32; %d] = [%s];' % (rn, len(v), ', '.join('0x%08x' % x for x in v)))
    print('\n'.join(res))
main()
