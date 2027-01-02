//! The records of a GVCF. Reference sites become GQ-banded blocks on the thread that
//! called them, and [`Gvcf`] only joins the blocks where two chunks meet.
use super::HcConfig;
use crate::calling::caller::VarRecord;
use crate::calling::io::Error;
use crate::calling::pileup::{RefSite, bare_site};
use crate::calling::vcfout::{VcfWriter, format_qual, join, push_number, variant_line};

/// GATK `GVCFBlockCombiner.parsePartitions`: the GQ bands [lower, upper)
/// that `--gvcf-gq-bands` (increasing upper bounds, at most 100) makes,
/// the last one up to 100.
pub fn gq_bands(upper: &[i32]) -> Vec<(i32, i32)> {
    let mut bands = Vec::new();
    let mut last = 0;
    for &u in upper {
        bands.push((last, u));
        last = u;
    }
    if last <= 99 {
        bands.push((last, 100));
    }
    bands
}

/// The lower bound of the band of each GQ from 0 to 99.
fn band_table(upper: &[i32]) -> [i32; 100] {
    let mut table = [0; 100];
    for (lo, hi) in gq_bands(upper) {
        for x in &mut table[lo.max(0) as usize..hi.min(100) as usize] {
            *x = lo;
        }
    }
    table
}

struct Block {
    start: i64,
    /// Its last position.
    end: i64,
    ref_base: u8,
    band: i32,
    dps: Depths,
    pl: Vec<i32>,
    /// QUAL of a called site without an alternate allele that it starts with.
    qual: Option<f64>,
}

impl Block {
    /// Whether positions from `pos` on, with a GQ in `band`, belong to it.
    fn takes(&self, pos: i64, band: i32) -> bool {
        self.end + 1 == pos && self.band == band
    }

    fn lower_pls(&mut self, pl: &[i32]) {
        for (x, &y) in self.pl.iter_mut().zip(pl) {
            *x = (*x).min(y);
        }
    }

    /// Add its line to `line`. With `floor` (`--floor-blocks`) it gets the lower bound
    /// of its band as GQ, and neither PL nor MIN_DP.
    fn write(&mut self, name: &str, floor: bool, line: &mut Vec<u8>) {
        let (dp, min_dp) = self.dps.median_min();
        let gq = self.pl[1..].iter().copied().min().unwrap_or(0).min(99);
        line.extend_from_slice(name.as_bytes());
        line.push(b'\t');
        push_number(line, self.start + 1);
        line.extend_from_slice(b"\t.\t");
        line.push(self.ref_base);
        line.extend_from_slice(b"\t<NON_REF>\t");
        match self.qual {
            Some(qual) => line.extend_from_slice(format_qual(qual).as_bytes()),
            None => line.push(b'.'),
        }
        line.extend_from_slice(b"\t.\tEND=");
        push_number(line, self.end + 1);
        line.extend_from_slice(if floor {
            b"\tGT:DP:GQ\t"
        } else {
            b"\tGT:DP:GQ:MIN_DP:PL\t"
        });
        for i in 0..self.pl.len() - 1 {
            line.extend_from_slice(if i == 0 { b"0" } else { b"/0" });
        }
        line.push(b':');
        push_number(line, dp.into());
        line.push(b':');
        push_number(line, if floor { self.band } else { gq }.into());
        if !floor {
            line.push(b':');
            push_number(line, min_dp.into());
            for (i, &pl) in self.pl.iter().enumerate() {
                line.push(if i == 0 { b':' } else { b',' });
                push_number(line, pl.into());
            }
        }
        line.push(b'\n');
    }
}

/// The depths of a block's sites, for its median and minimum. A long block
/// keeps counts per depth instead of every depth, so a block over a long
/// uncovered stretch does not grow with its length.
enum Depths {
    List(Vec<u32>),
    Counts { counts: Vec<u64>, n: u64 },
}

impl Depths {
    const LIST_MAX: usize = 4096;

    /// Add `sites` sites of depth `dp`.
    fn push(&mut self, dp: u32, sites: usize) {
        match self {
            Depths::List(v) if v.len() + sites <= Self::LIST_MAX => {
                v.resize(v.len() + sites, dp);
            }
            Depths::List(v) => {
                let v = std::mem::take(v);
                let (counts, n) = (Vec::new(), 0);
                *self = Depths::Counts { counts, n };
                for d in v {
                    self.push(d, 1);
                }
                self.push(dp, sites);
            }
            Depths::Counts { counts, n } => {
                let d = dp as usize;
                if d >= counts.len() {
                    counts.resize(d + 1, 0);
                }
                counts[d] += sites as u64;
                *n += sites as u64;
            }
        }
    }

    /// Add all of `other`.
    fn extend(&mut self, other: Depths) {
        match other {
            Depths::List(v) => v.into_iter().for_each(|d| self.push(d, 1)),
            Depths::Counts { counts, .. } => (counts.into_iter().enumerate())
                .filter(|&(_, n)| n > 0)
                .for_each(|(d, n)| self.push(d as u32, n as usize)),
        }
    }

    /// The median depth, as GATK rounds it, and the smallest depth. Puts the
    /// depths in order.
    fn median_min(&mut self) -> (u32, u32) {
        let n = self.len();
        match self {
            Depths::List(d) => {
                d.sort_unstable();
                ((d[(n - 1) / 2] + d[n / 2]).div_ceil(2), d[0])
            }
            Depths::Counts { .. } => (
                (self.kth((n - 1) / 2) + self.kth(n / 2)).div_ceil(2),
                self.kth(0),
            ),
        }
    }

    /// The `k`-th smallest depth (from 0), from the counts.
    fn kth(&self, k: usize) -> u32 {
        match self {
            Depths::List(v) => {
                let mut d = v.clone();
                d.sort_unstable();
                d[k]
            }
            Depths::Counts { counts, .. } => {
                let mut seen = 0u64;
                for (d, &c) in counts.iter().enumerate() {
                    seen += c;
                    if seen > k as u64 {
                        return d as u32;
                    }
                }
                unreachable!("k is below the number of depths")
            }
        }
    }

    fn len(&self) -> usize {
        match self {
            Depths::List(v) => v.len(),
            Depths::Counts { n, .. } => *n as usize,
        }
    }
}

/// What consecutive regions come to.
#[derive(Default)]
pub(super) struct Piece {
    /// The block it starts with, which can go on from the piece before.
    first: Option<Block>,
    /// Whole lines, and for each of them its start, its end (exclusive), and where
    /// it ends in the text.
    text: Vec<u8>,
    lines: Vec<(i64, i64, usize)>,
    /// The block after them, which the next piece can go on with.
    last: Option<Block>,
}

/// Makes a [`Piece`].
pub(super) struct Builder<'a> {
    name: &'a str,
    cfg: &'a HcConfig,
    bands: [i32; 100],
    piece: Piece,
    /// The last block written, for its room.
    spare: Option<Block>,
    /// End (exclusive) of the last variant record.
    pub record_end: i64,
    /// What a position without reads gets.
    bare: (RefSite, Vec<i32>),
}

impl<'a> Builder<'a> {
    /// For the contig `name`. The last variant record before ends at `record_end`.
    pub fn new(name: &'a str, cfg: &'a HcConfig, record_end: i64) -> Self {
        Self {
            name,
            cfg,
            bands: band_table(&cfg.gq_bands),
            piece: Piece::default(),
            spare: None,
            record_end,
            bare: bare_site(cfg.ploidy),
        }
    }

    pub fn finish(self) -> Piece {
        self.piece
    }

    fn line(&mut self, start: i64, end: i64) {
        self.piece.lines.push((start, end, self.piece.text.len()));
    }

    fn flush(&mut self) {
        let Some(mut b) = self.piece.last.take() else {
            return;
        };
        if self.piece.lines.is_empty() && self.piece.first.is_none() {
            self.piece.first = Some(b);
            return;
        }
        b.write(self.name, self.cfg.floor_blocks, &mut self.piece.text);
        self.line(b.start, b.end + 1);
        // The next block takes its place.
        self.spare = Some(b);
    }

    /// Add a reference site with the PLs `pl`.
    pub fn add_ref(&mut self, site: &RefSite, pl: &[i32], ref_base: u8) {
        if self.cfg.bp_resolution {
            let line = format!(
                "{}\t{}\t.\t{}\t<NON_REF>\t.\t.\t.\tGT:AD:DP:GQ:PL\t{}:{},{}:{}:{}:{}\n",
                self.name,
                site.pos + 1,
                ref_base as char,
                vec!["0"; self.cfg.ploidy].join("/"),
                site.ad.0,
                site.ad.1,
                site.dp,
                site.gq.min(99),
                join(pl, ",")
            );
            self.piece.text.extend_from_slice(line.as_bytes());
            self.line(site.pos, site.pos + 1);
        } else if site.pos >= self.record_end {
            // GATK leaves out reference blocks under a variant record (a deletion).
            self.add_sites(site.pos, 1, (site, pl), ref_base, None);
        }
    }

    /// Add positions without reads from `pos` on, one for each of `bases`.
    pub fn add_bare(&mut self, mut pos: i64, bases: &[u8]) {
        let (mut site, pl) = self.bare.clone();
        if self.cfg.bp_resolution {
            for &base in bases {
                site.pos = pos;
                self.add_ref(&site, &pl, base);
                pos += 1;
            }
            return;
        }
        // As in `add_ref`, nothing under a variant record.
        let under = (self.record_end - pos).max(0) as usize;
        if let Some(bases @ &[first, ..]) = bases.get(under..) {
            self.add_sites(pos + under as i64, bases.len(), (&site, &pl), first, None);
        }
    }

    /// Add `n` positions from `pos` on that are all like `site`; the first has
    /// the base `ref_base`. A block that starts here gets `qual`.
    fn add_sites(
        &mut self,
        pos: i64,
        n: usize,
        (site, pl): (&RefSite, &[i32]),
        ref_base: u8,
        qual: Option<f64>,
    ) {
        let end = pos + n as i64 - 1;
        let band = self.bands[site.gq.clamp(0, 99) as usize];
        if let Some(b) = self.piece.last.as_mut().filter(|b| b.takes(pos, band)) {
            b.end = end;
            b.dps.push(site.dp, n);
            b.lower_pls(pl);
            return;
        }
        self.flush();
        let (mut depths, mut pls) = (Vec::new(), Vec::new());
        if let Some(Block { dps, pl, .. }) = self.spare.take() {
            pls = pl;
            if let Depths::List(list) = dps {
                depths = list;
            }
        }
        depths.clear();
        pls.clear();
        pls.extend_from_slice(pl);
        let mut dps = Depths::List(depths);
        dps.push(site.dp, n);
        self.piece.last = Some(Block {
            start: pos,
            end,
            ref_base,
            band,
            dps,
            pl: pls,
            qual,
        });
    }

    pub fn add_var(&mut self, r: &VarRecord) {
        if r.alts.is_empty() && !self.cfg.bp_resolution {
            // GATK puts a record with <NON_REF> alone into a block.
            if r.pos >= self.record_end {
                let site = RefSite {
                    pos: r.pos,
                    dp: r.dp,
                    gq: r.gq,
                    ad: (0, 0),
                };
                let sites = (&site, &r.pl[..]);
                self.add_sites(r.pos, 1, sites, r.ref_allele[0], Some(r.qual));
            }
            return;
        }
        self.flush();
        let end = r.pos + r.ref_allele.len() as i64;
        // GATK remembers only the last record's end, even when an earlier
        // deletion reaches further (`GVCFBlockCombiner.nextAvailableStart`).
        self.record_end = end;
        let line = variant_line(self.name, r, self.cfg.ploidy, true);
        self.piece.text.extend_from_slice(line.as_bytes());
        self.line(r.pos, end);
    }
}

/// Writes pieces one after the other.
pub(super) struct Gvcf {
    out: VcfWriter,
    names: Vec<String>,
    floor: bool,
    /// The block that the next piece can go on with, and its contig.
    open: Option<(usize, Block)>,
    line: Vec<u8>,
}

impl Gvcf {
    pub fn new(out: VcfWriter, names: Vec<String>, cfg: &HcConfig) -> Self {
        Self {
            out,
            names,
            floor: cfg.floor_blocks,
            open: None,
            line: Vec::new(),
        }
    }

    /// Write a piece of the contig `tid`.
    pub fn append(&mut self, tid: usize, piece: Piece) -> Result<(), Error> {
        let Piece {
            first,
            text,
            lines,
            last,
        } = piece;
        // A piece without a line can be a block alone.
        let (mut first, mut last) = (first, last);
        if first.is_none() && lines.is_empty() {
            first = last.take();
        }
        if let Some(b) = first {
            match &mut self.open {
                Some((t, open)) if *t == tid && open.takes(b.start, b.band) => {
                    open.end = b.end;
                    open.lower_pls(&b.pl);
                    open.dps.extend(b.dps);
                }
                _ => {
                    self.flush()?;
                    self.open = Some((tid, b));
                }
            }
        }
        if !lines.is_empty() {
            self.flush()?;
        }
        let mut from = 0;
        for (start, end, to) in lines {
            self.out.record(tid, start, end, &text[from..to])?;
            from = to;
        }
        if let Some(b) = last {
            self.flush()?;
            self.open = Some((tid, b));
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<(), Error> {
        let Some((tid, mut b)) = self.open.take() else {
            return Ok(());
        };
        self.line.clear();
        b.write(&self.names[tid], self.floor, &mut self.line);
        self.out.record(tid, b.start, b.end + 1, &self.line)
    }

    pub fn finish(mut self) -> Result<(), Error> {
        self.flush()?;
        self.out.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::io::Contig;
    use crate::calling::vcfout::Shape;

    fn record(pos: i64, r: &[u8], a: &[u8]) -> VarRecord {
        VarRecord {
            pos,
            ref_allele: r.to_vec(),
            alts: vec![a.to_vec()],
            qual: 50.0,
            info: Vec::new(),
            gt: vec![0, 1],
            ad: vec![5, 5, 0],
            dp: 10,
            gq: 99,
            pl: vec![100, 0, 100, 110, 110, 200],
            sb: [3, 2, 3, 2],
            phase: None,
            draws_qd: false,
            low: false,
        }
    }

    fn text(name: &str, pieces: impl IntoIterator<Item = Piece>) -> String {
        let path = std::env::temp_dir().join(format!("gatkrs-{name}-{}.g.vcf", std::process::id()));
        let out = VcfWriter::create(
            &path,
            "",
            &[Contig::new("c", 10_000)],
            true,
            &Shape::default(),
        )
        .unwrap();
        let mut w = Gvcf::new(out, vec!["c".into()], &HcConfig::default());
        for piece in pieces {
            w.append(0, piece).unwrap();
        }
        w.finish().unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        text
    }

    fn site(pos: i64, dp: u32, gq: i32) -> RefSite {
        RefSite {
            pos,
            dp,
            gq,
            ad: (dp, 0),
        }
    }

    /// GATK writes reference blocks again right after the last record, also
    /// where an earlier, longer deletion still reaches.
    #[test]
    fn reference_blocks_resume_after_a_record_inside_a_deletion() {
        let cfg = HcConfig::default();
        let mut w = Builder::new("c", &cfg, 0);
        w.add_var(&record(10, b"ACGTACGTAC", b"A"));
        for pos in 11..13 {
            w.add_ref(&site(pos, 10, 30), &[0, 30, 300], b'A');
        }
        w.add_var(&record(13, b"T", b"G"));
        for pos in 14..25 {
            w.add_ref(&site(pos, 10, 30), &[0, 30, 300], b'A');
        }
        let text = text("blocks", [w.finish()]);
        let starts: Vec<&str> = text
            .lines()
            .map(|l| l.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(starts, ["11", "14", "15"]);
        assert!(text.contains("END=25\t"));
    }

    /// A called site that lost all its alternate alleles goes into a block, as in GATK.
    #[test]
    fn a_record_without_alternate_alleles_starts_a_block() {
        let mut bare = record(11, b"C", b"G");
        bare.alts.clear();
        (bare.qual, bare.gt) = (0.0, vec![0, 0]);
        (bare.pl, bare.gq) = (vec![0, 30, 300], 30);
        let write = |bp: bool| {
            let cfg = HcConfig {
                bp_resolution: bp,
                ..HcConfig::default()
            };
            let mut w = Builder::new("c", &cfg, 0);
            w.add_ref(&site(10, 10, 99), &[0, 120, 1200], b'A');
            w.add_var(&bare);
            w.add_ref(&site(12, 10, 30), &[0, 30, 300], b'A');
            let text = text(&format!("no-alt-{bp}"), [w.finish()]);
            let columns = text.lines().map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                format!("{} {} {}", c[1], c[4], c[5])
            });
            columns.collect::<Vec<_>>()
        };
        assert_eq!(write(false), ["11 <NON_REF> .", "12 <NON_REF> 0"]);
        let each = ["11 <NON_REF> .", "12 <NON_REF> 0", "13 <NON_REF> ."];
        assert_eq!(write(true), each);
    }

    /// A stretch without reads added at once is written as position by position.
    #[test]
    fn a_bare_stretch_is_its_positions() {
        let bases = b"ACGTACGTACGTACGTACGT".repeat(300);
        let write = |bp: bool, at_once: bool| {
            let cfg = HcConfig {
                bp_resolution: bp,
                ..HcConfig::default()
            };
            let mut w = Builder::new("c", &cfg, 0);
            // The deletion hides the first positions of the stretch.
            w.add_var(&record(10, b"ACGTACGTAC", b"A"));
            if at_once {
                w.add_bare(11, &bases[..4]);
                w.add_bare(15, &bases[4..]);
            } else {
                for (pos, &base) in (11..).zip(&bases) {
                    let (bare, pl) = bare_site(2);
                    w.add_ref(&RefSite { pos, ..bare }, &pl, base);
                }
            }
            text(&format!("bare-{bp}-{at_once}"), [w.finish()])
        };
        for bp in [false, true] {
            assert_eq!(write(bp, true), write(bp, false));
        }
    }

    /// Where the pieces are cut makes no difference.
    #[test]
    fn pieces_join_as_if_never_cut() {
        let cfg = HcConfig::default();
        let write = |cuts: &[i64]| {
            let mut pieces = Vec::new();
            let mut w = Builder::new("c", &cfg, 0);
            for pos in 0..9_000 {
                if cuts.contains(&pos) {
                    let next = Builder::new("c", &cfg, w.record_end);
                    pieces.push(std::mem::replace(&mut w, next).finish());
                }
                match pos {
                    50 | 51 | 300 => w.add_var(&record(pos, b"ACGTAC", b"A")),
                    _ => {
                        let gq = if pos < 500 {
                            20 + (pos / 7 % 3) as i32
                        } else {
                            9
                        };
                        let dp = (pos * 31 % 17) as u32;
                        let pl = [0, gq + (pos % 5) as i32, 200 - (pos % 11) as i32];
                        w.add_ref(&site(pos, dp, gq), &pl, b'A');
                    }
                }
            }
            pieces.push(w.finish());
            text(&format!("cut-{}", cuts.len()), pieces)
        };
        let whole = write(&[]);
        assert!(whole.lines().count() > 60);
        assert_eq!(whole, write(&[50]));
        assert_eq!(
            whole,
            write(&[3, 7, 52, 53, 300, 301, 306, 400, 4_000, 5_000, 8_999])
        );
        assert_eq!(whole, write(&(1..9_000).collect::<Vec<_>>()));
    }
}
