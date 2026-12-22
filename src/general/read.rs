//! Aligned read representation used by the general caller, plus GATK default
//! HaplotypeCaller read filters and per-start downsampling.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    M,
    I,
    D,
    N,
    S,
    H,
    P,
    Eq,
    X,
}

impl Op {
    pub fn consumes_ref(self) -> bool {
        matches!(self, Op::M | Op::D | Op::N | Op::Eq | Op::X)
    }
    pub fn consumes_read(self) -> bool {
        matches!(self, Op::M | Op::I | Op::S | Op::Eq | Op::X)
    }
    pub fn is_match(self) -> bool {
        matches!(self, Op::M | Op::Eq | Op::X)
    }
    pub fn char(self) -> char {
        match self {
            Op::M => 'M',
            Op::I => 'I',
            Op::D => 'D',
            Op::N => 'N',
            Op::S => 'S',
            Op::H => 'H',
            Op::P => 'P',
            Op::Eq => '=',
            Op::X => 'X',
        }
    }
}

pub mod flag {
    pub const PAIRED: u16 = 0x1;
    pub const PROPER: u16 = 0x2;
    pub const UNMAPPED: u16 = 0x4;
    pub const MATE_UNMAPPED: u16 = 0x8;
    pub const REVERSE: u16 = 0x10;
    pub const MATE_REVERSE: u16 = 0x20;
    pub const FIRST: u16 = 0x40;
    pub const SECOND: u16 = 0x80;
    pub const SECONDARY: u16 = 0x100;
    pub const QC_FAIL: u16 = 0x200;
    pub const DUPLICATE: u16 = 0x400;
    pub const SUPPLEMENTARY: u16 = 0x800;
}

#[derive(Clone, Debug)]
pub struct Read {
    pub name: Vec<u8>,
    pub flags: u16,
    pub tid: usize,
    /// 0-based reference position of the first reference-consuming base.
    pub start: i64,
    pub mapq: u8,
    pub cigar: Vec<(Op, u32)>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub mate_tid: Option<usize>,
    pub mate_start: i64,
    pub tlen: i64,
    /// Bases hard clipped from the start/end of the original read so far
    /// (GATK keeps these as H operators; read-position annotations count them).
    pub hard_left: u32,
    pub hard_right: u32,
}

impl Read {
    pub fn is_reverse(&self) -> bool {
        self.flags & flag::REVERSE != 0
    }
    pub fn ref_len(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|(o, _)| o.consumes_ref())
            .map(|(_, l)| *l as i64)
            .sum()
    }
    /// Exclusive 0-based end.
    pub fn end(&self) -> i64 {
        self.start + self.ref_len()
    }
    pub fn leading_soft_clip(&self) -> usize {
        let mut n = 0;
        for &(o, l) in &self.cigar {
            match o {
                Op::H => continue,
                Op::S => n += l as usize,
                _ => break,
            }
        }
        n
    }
    pub fn trailing_soft_clip(&self) -> usize {
        let mut n = 0;
        for &(o, l) in self.cigar.iter().rev() {
            match o {
                Op::H => continue,
                Op::S => n += l as usize,
                _ => break,
            }
        }
        n
    }
    /// Start position as if leading soft clips were aligned.
    pub fn unclipped_start(&self) -> i64 {
        self.start - self.leading_soft_clip() as i64
    }
    pub fn unclipped_end(&self) -> i64 {
        self.end() + self.trailing_soft_clip() as i64
    }

    /// GATK HaplotypeCaller default read filters.
    pub fn passes_default_filters(&self, min_mapq: u8) -> bool {
        let f = self.flags;
        if f & (flag::UNMAPPED | flag::SECONDARY | flag::DUPLICATE | flag::QC_FAIL) != 0 {
            return false;
        }
        if self.mapq == 255 || self.mapq < min_mapq {
            return false;
        }
        if self.cigar.is_empty() || self.ref_len() == 0 {
            return false;
        }
        if self.seq.is_empty() || self.seq.len() != self.qual.len() {
            return false;
        }
        let read_len: usize = self
            .cigar
            .iter()
            .filter(|(o, _)| o.consumes_read())
            .map(|(_, l)| *l as usize)
            .sum();
        if read_len != self.seq.len() {
            return false;
        }
        good_cigar(&self.cigar)
    }

    /// Replace soft clips by aligned bases (GATK revertSoftClippedBases).
    pub fn revert_soft_clips(&mut self) {
        let lead = self.leading_soft_clip();
        let trail = self.trailing_soft_clip();
        if lead == 0 && trail == 0 {
            return;
        }
        let mut ops: Vec<(Op, u32)> = Vec::new();
        for &(o, l) in &self.cigar {
            if o == Op::H {
                continue;
            }
            let o = if o == Op::S { Op::M } else { o };
            match ops.last_mut() {
                Some((p, pl)) if *p == o => *pl += l,
                _ => ops.push((o, l)),
            }
        }
        self.start -= lead as i64;
        self.cigar = ops;
    }

    /// GATK `ReadClipper.hardClipToRegion` to the reference interval
    /// [lo, hi) (0-based, half-open). Returns false if nothing remains.
    pub fn clip_to(&mut self, lo: i64, hi: i64) -> bool {
        if self.seq.is_empty() {
            return false;
        }
        let a0 = self.start;
        let a1 = self.end() - 1;
        if !(a0 <= hi - 1 && a1 >= lo) {
            return false;
        }
        if a0 < lo && a1 > hi - 1 {
            let (left, right) = (lo - 1, hi);
            if left == right {
                return false;
            }
            if !self.clip_right_tail(right) {
                return false;
            }
            if left > self.end() - 1 {
                return false;
            }
            self.clip_left_tail(left)
        } else if a0 < lo {
            self.clip_left_tail(lo - 1)
        } else if a1 > hi - 1 {
            self.clip_right_tail(hi)
        } else {
            true
        }
    }

    /// GATK `ReadUtils.getReadIndexForReferenceCoordinate` (from the soft
    /// start; soft clips consume reference positions).
    pub fn index_for_ref(&self, coord: i64) -> Option<(usize, Op)> {
        let mut rf = self.start - self.leading_soft_clip() as i64;
        if coord < rf {
            return None;
        }
        let mut rd = 0usize;
        for &(o, l) in &self.cigar {
            let (frd, frf) = (rd, rf);
            if o.consumes_read() {
                rd += l as usize;
            }
            if o.consumes_ref() || o == Op::S {
                rf += i64::from(l);
            }
            if frf <= coord && coord < rf {
                return Some((
                    frd + if o.consumes_read() {
                        (coord - frf) as usize
                    } else {
                        0
                    },
                    o,
                ));
            }
        }
        None
    }

    /// Hard clip from reference coordinate `coord` (0-based) to the read end.
    fn clip_right_tail(&mut self, coord: i64) -> bool {
        let Some((start, _)) = self.index_for_ref(coord) else {
            return true;
        };
        let stop = self.seq.len() - 1;
        self.hard_clip(start, stop)
    }

    /// Hard clip from the read start through reference coordinate `coord`.
    fn clip_left_tail(&mut self, coord: i64) -> bool {
        let Some((idx, op)) = self.index_for_ref(coord) else {
            return true;
        };
        let stop = idx as i64 - if op.consumes_read() { 0 } else { 1 };
        if stop < 0 {
            return true;
        }
        self.hard_clip(0, stop as usize)
    }

    /// GATK `ClippingOp.applyHardClipBases` on read indices [start, stop].
    fn hard_clip(&mut self, start: usize, stop: usize) -> bool {
        let len = self.seq.len();
        let stop = stop.min(len - 1);
        if start > stop {
            return true;
        }
        let new_len = len - (stop - start + 1);
        if new_len == 0 {
            self.seq.clear();
            self.qual.clear();
            return false;
        }
        let clip_left = start == 0;
        let (cigar, lead_h, trail_h) = clip_cigar(&self.cigar, start, stop + 1, clip_left);
        if clip_left {
            self.start += alignment_start_shift(&self.cigar, stop + 1);
            self.hard_left += (stop + 1) as u32;
            self.seq.drain(..=stop);
            self.qual.drain(..=stop);
        } else {
            self.hard_right += (stop - start + 1) as u32;
            self.seq.truncate(start);
            self.qual.truncate(start);
        }
        let _ = (lead_h, trail_h);
        self.cigar = cigar;
        !self.seq.is_empty() && !self.cigar.is_empty()
    }
    /// Hard clip low-quality bases (<= min_q) from both read ends.
    pub fn clip_low_qual_ends(&mut self, min_q: u8) -> bool {
        let n = self.seq.len();
        let mut a = 0;
        while a < n && self.qual[a] <= min_q {
            a += 1;
        }
        let mut b = n;
        while b > a && self.qual[b - 1] <= min_q {
            b -= 1;
        }
        if a == 0 && b == n {
            return true;
        }
        if a >= b {
            return false;
        }
        self.clip_read_bases(a, b)
    }

    /// Keep read bases [a, b) adjusting cigar/start.
    pub fn clip_read_bases(&mut self, a: usize, b: usize) -> bool {
        let mut new_cigar: Vec<(Op, u32)> = Vec::new();
        let mut qi = 0usize;
        let mut rpos = self.start;
        let mut new_start = None;
        for &(o, l) in &self.cigar {
            for _ in 0..l {
                let reads = o.consumes_read();
                let refs = o.consumes_ref();
                let keep = if reads {
                    qi >= a && qi < b
                } else {
                    qi > a && qi < b && new_start.is_some()
                };
                if keep {
                    if new_start.is_none() && refs {
                        new_start = Some(rpos);
                    }
                    if new_start.is_none() && o.consumes_read() && !refs {
                        // leading insertion/softclip: convert to soft clip
                        match new_cigar.last_mut() {
                            Some((Op::S, l)) => *l += 1,
                            _ => new_cigar.push((Op::S, 1)),
                        }
                    } else if o != Op::H {
                        match new_cigar.last_mut() {
                            Some((p, pl)) if *p == o => *pl += 1,
                            _ => new_cigar.push((o, 1)),
                        }
                    }
                }
                if reads {
                    qi += 1;
                }
                if refs {
                    rpos += 1;
                }
            }
        }
        let Some(s) = new_start else { return false };
        while let Some((o, l)) = new_cigar.last().copied() {
            if matches!(o, Op::D | Op::N) {
                new_cigar.pop();
            } else if o == Op::I {
                new_cigar.pop();
                match new_cigar.last_mut() {
                    Some((Op::S, x)) => *x += l,
                    _ => new_cigar.push((Op::S, l)),
                }
                break;
            } else {
                break;
            }
        }
        self.hard_left += a as u32;
        self.hard_right += (self.seq.len() - b) as u32;
        self.seq = self.seq[a..b].to_vec();
        self.qual = self.qual[a..b].to_vec();
        self.cigar = new_cigar;
        self.start = s;
        true
    }

    /// Walk the alignment: callback(ref_pos, read_index) for aligned bases.
    pub fn aligned_pairs(&self) -> Vec<(i64, usize)> {
        let mut out = Vec::with_capacity(self.seq.len());
        let mut r = self.start;
        let mut q = 0usize;
        for &(o, l) in &self.cigar {
            match o {
                o if o.is_match() => {
                    for i in 0..l as usize {
                        out.push((r + i as i64, q + i));
                    }
                    r += l as i64;
                    q += l as usize;
                }
                Op::I | Op::S => q += l as usize,
                Op::D | Op::N => r += l as i64,
                _ => {}
            }
        }
        out
    }
}

fn good_cigar(c: &[(Op, u32)]) -> bool {
    // GATK GoodCigarReadFilter: no adjacent indels, does not start/end with deletion,
    // no zero-length elements, at most one leading/trailing clip run.
    if c.iter().any(|(_, l)| *l == 0) {
        return false;
    }
    let core: Vec<&(Op, u32)> = c
        .iter()
        .filter(|(o, _)| !matches!(o, Op::H | Op::S))
        .collect();
    if core.is_empty() {
        return false;
    }
    if matches!(core.first().unwrap().0, Op::D | Op::N)
        || matches!(core.last().unwrap().0, Op::D | Op::N)
    {
        return false;
    }
    for w in core.windows(2) {
        let a = w[0].0;
        let b = w[1].0;
        if matches!(a, Op::I | Op::D) && matches!(b, Op::I | Op::D) {
            return false;
        }
    }
    true
}

/// Deterministic per-alignment-start downsampling (GATK default: 50 reads/start).
pub fn downsample_per_start(reads: Vec<Read>, max_per_start: usize) -> Vec<Read> {
    if max_per_start == 0 {
        return reads;
    }
    let mut out = Vec::with_capacity(reads.len());
    let mut i = 0;
    while i < reads.len() {
        let mut j = i;
        while j < reads.len() && reads[j].start == reads[i].start {
            j += 1;
        }
        if j - i <= max_per_start {
            out.extend_from_slice(&reads[i..j]);
        } else {
            let mut keyed: Vec<(u64, usize)> = (i..j)
                .map(|k| (hash(&reads[k].name, reads[k].flags), k))
                .collect();
            keyed.sort();
            let mut keep: Vec<usize> = keyed[..max_per_start].iter().map(|x| x.1).collect();
            keep.sort();
            for k in keep {
                out.push(reads[k].clone());
            }
        }
        i = j;
    }
    out
}

fn hash(name: &[u8], flags: u16) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in name {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h ^= flags as u64;
    h.wrapping_mul(0x100000001b3)
}

/// GATK `CigarUtils.clipCigar` with a hard-clipping operator on a cigar
/// without hard clips, followed by `CigarBuilder` clean-up (deletions next
/// to the clip are dropped). Returns the cigar without its hard clips.
fn clip_cigar(
    cigar: &[(Op, u32)],
    start: usize,
    stop: usize,
    clip_left: bool,
) -> (Vec<(Op, u32)>, u32, u32) {
    // Elements as GATK would emit them, with H for the clipped part.
    let mut out: Vec<(Op, u32)> = Vec::new();
    let mut es = 0usize;
    for &(op, l) in cigar {
        if op == Op::H {
            continue;
        }
        let l = l as usize;
        let ee = es + if op.consumes_read() { l } else { 0 };
        if ee <= start || es >= stop {
            if op.consumes_read() || (es != start && es != stop) {
                out.push((op, l as u32));
            }
        } else {
            let unclipped = if clip_left {
                ee as i64 - stop as i64
            } else {
                start as i64 - es as i64
            };
            let clipped = l as i64 - unclipped;
            if unclipped <= 0 {
                if op.consumes_read() {
                    out.push((Op::H, l as u32));
                }
            } else if clip_left {
                out.push((Op::H, clipped as u32));
                out.push((op, unclipped as u32));
            } else {
                out.push((op, unclipped as u32));
                out.push((Op::H, clipped as u32));
            }
        }
        es = ee;
    }
    // CigarBuilder: merge runs; drop deletions right after a leading clip
    // (or after a leading insertion) and right before a trailing clip.
    let mut b: Vec<(Op, u32)> = Vec::new();
    for (op, l) in out {
        if l == 0 {
            continue;
        }
        let last = b.last().map(|x| x.0);
        if op == Op::D {
            let lead_ins =
                last == Some(Op::I) && (b.len() == 1 || matches!(b[b.len() - 2].0, Op::H | Op::S));
            if last.is_none() || matches!(last, Some(Op::H | Op::S)) || lead_ins {
                continue;
            }
        }
        if Some(op) == last {
            b.last_mut().unwrap().1 += l;
            continue;
        }
        if matches!(op, Op::H | Op::S) && last.is_some() {
            let lo = last.unwrap();
            if !lo.consumes_read() && !matches!(lo, Op::H | Op::S) {
                b.pop();
                if b.last().map(|x| x.0) == Some(op) {
                    b.last_mut().unwrap().1 += l;
                } else {
                    b.push((op, l));
                }
                continue;
            }
            let n = b.len();
            if n >= 2 && b[n - 2].0 == Op::D && b[n - 1].0 == Op::I {
                b.remove(n - 2);
                b.push((op, l));
                continue;
            }
        }
        if op == Op::D && last == Some(Op::I) {
            let n = b.len();
            if n > 1 && b[n - 2].0 == Op::D {
                b[n - 2].1 += l;
            } else {
                b.insert(n - 1, (op, l));
            }
            continue;
        }
        b.push((op, l));
    }
    let lead: u32 = b.iter().take_while(|x| x.0 == Op::H).map(|x| x.1).sum();
    let trail: u32 = b
        .iter()
        .rev()
        .take_while(|x| x.0 == Op::H)
        .map(|x| x.1)
        .sum();
    let cig: Vec<(Op, u32)> = b.into_iter().filter(|x| x.0 != Op::H).collect();
    (cig, lead, trail)
}

/// GATK `CigarUtils.alignmentStartShift`.
fn alignment_start_shift(cigar: &[(Op, u32)], clipped: usize) -> i64 {
    let mut shift = 0i64;
    let mut es = 0usize;
    for &(op, l) in cigar {
        if op == Op::H {
            continue;
        }
        let ee = es + if op.consumes_read() { l as usize } else { 0 };
        if ee <= clipped {
            if op.consumes_ref() {
                shift += i64::from(l);
            }
        } else if es < clipped {
            if op.consumes_ref() {
                shift += (clipped - es) as i64;
            }
            break;
        }
        es = ee;
    }
    shift
}
