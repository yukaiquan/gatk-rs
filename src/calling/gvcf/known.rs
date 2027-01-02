//! Known variants, as GATK's `--dbsnp` takes them: a variant that is among them gets
//! their ID and the flag `DB` (`VariantOverlapAnnotator`).
use super::{Contigs, Index, Lines, digits, index_of, open_source, parse_int, seeker};
use crate::calling::files::check_whole;
use crate::calling::header;
use crate::calling::io::{Contig, Error};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// So much is read at once of a file with an index.
const TILE: i64 = 100_000;

/// A record without a filter.
struct Known {
    id: Vec<u8>,
    /// Each ALT as an event of its own.
    events: Vec<Event>,
}

/// A change of the reference: start, REF and ALT without what they share at the end.
#[derive(Clone, Debug, PartialEq)]
pub struct Event {
    pub start: i64,
    pub reference: Vec<u8>,
    pub alt: Vec<u8>,
}

/// A file of known variants, asked for places that come in order.
pub struct KnownSites {
    path: PathBuf,
    lines: Lines,
    contigs: Arc<Contigs>,
    /// `None` if the whole file is held.
    index: Option<Index>,
    /// What is held: the contig, from where to where, and the records by their starts.
    tile: (usize, i64, i64),
    held: BTreeMap<(usize, i64), Vec<Known>>,
}

/// Opens a VCF of sites and reads its header, which has to fit the `contigs`.
fn open(path: &Path, contigs: &[Contig]) -> Result<(Lines, Arc<Contigs>), Error> {
    check_whole(path)?;
    let names: HashSet<&[u8]> = contigs.iter().map(|c| c.name.as_bytes()).collect();
    let mut lines = Lines {
        path: path.display().to_string(),
        source: open_source(path, 1)?,
    };
    let (mut meta, mut buf) = (Vec::new(), Vec::new());
    loop {
        if !lines.read(&mut buf)? || !buf.starts_with(b"#") {
            return Err(format!("{}: not a VCF: no #CHROM line", path.display()).into());
        }
        if !buf.starts_with(b"##") {
            break;
        }
        meta.push(String::from_utf8_lossy(&buf).into_owned());
    }
    if let Some(own) = header::contigs(&meta).filter(|x| !x.is_empty()) {
        let mut shared = (own.iter())
            .filter(|x| names.contains(x.name.as_bytes()))
            .peekable();
        let path = path.display();
        if shared.peek().is_none() {
            return Err(format!("{path}: none of its contigs is in the reference").into());
        }
        let lengths: HashMap<&str, i64> = contigs.iter().map(|c| (&c.name[..], c.len)).collect();
        for Contig { name, len, .. } in shared {
            let there = lengths[&name[..]];
            if there != *len {
                return Err(format!(
                    "{path}: contig {name} has {len} bases there and {there} in the reference"
                )
                .into());
            }
        }
    }
    Ok((lines, Contigs::new(contigs, &names)))
}

/// The alleles to call in any case (GATK `--alleles`), by contig, sorted.
pub struct GivenAlleles(Vec<Vec<Given>>);

/// A record: where it starts and ends, from 0 and exclusive, and its events.
struct Given {
    start: i64,
    end: i64,
    events: Vec<Event>,
}

impl GivenAlleles {
    /// Filtered records count only if `all` do.
    pub fn read(path: &Path, contigs: &[Contig], all: bool) -> Result<Self, Error> {
        let (mut lines, names) = open(path, contigs)?;
        let mut given: Vec<Vec<Given>> = contigs.iter().map(|_| Vec::new()).collect();
        let mut buf = Vec::new();
        while lines.read(&mut buf)? {
            let bad = || -> Error {
                let line = String::from_utf8_lossy(&buf);
                format!("{}: not a VCF record: {line}", path.display()).into()
            };
            let columns: Vec<&[u8]> = buf.split(|&b| b == b'\t').take(7).collect();
            let [name, pos, _, reference, alt, rest @ ..] = &columns[..] else {
                if buf.is_empty() {
                    continue;
                }
                return Err(bad());
            };
            let passed = rest.get(1).is_none_or(|x| matches!(*x, b"." | b"PASS"));
            let Some(&tid) = names.by_name.get(*name) else {
                continue;
            };
            let pos = parse_int(pos).ok_or_else(bad)?;
            if !passed && !all {
                continue;
            }
            let of_bases = |x: &[u8]| x == b"*" || x.iter().all(|b| b"ACGTNacgtn".contains(b));
            if *alt != b"." && !alt.split(|&b| b == b',').all(of_bases) {
                return Err(format!(
                    "{}:{pos} in {}: only alleles made of bases can be given",
                    String::from_utf8_lossy(name),
                    path.display()
                )
                .into());
            }
            let start = pos - 1;
            if given[tid].last().is_some_and(|x| x.start > start) {
                return Err(format!("{}: not sorted", path.display()).into());
            }
            given[tid].push(Given {
                start,
                end: start + reference.len() as i64,
                events: events(start, reference, alt, false),
            });
        }
        Ok(Self(given))
    }

    /// The records that overlap [from, to).
    fn over(&self, tid: usize, from: i64, to: i64) -> impl Iterator<Item = &Given> {
        let all = &self.0[tid];
        let all = &all[..all.partition_point(|x| x.start < to)];
        // Alleles are short, compared to this.
        let first = all.partition_point(|x| x.start < from - 100_000);
        all[first..].iter().filter(move |x| x.end > from)
    }

    /// The positions within [from, to) that they cover, in order.
    pub fn places(&self, tid: usize, from: i64, to: i64) -> Vec<i64> {
        let spans = self.over(tid, from, to);
        let mut places: Vec<i64> = spans
            .flat_map(|x| x.start.max(from)..x.end.min(to))
            .collect();
        places.sort_unstable();
        places.dedup();
        places
    }

    /// The events from `first` on, of the records that overlap [from, to).
    pub fn events(&self, tid: usize, (from, to): (i64, i64), first: i64) -> Vec<Event> {
        let events = self.over(tid, from, to).flat_map(|x| &x.events);
        events.filter(|x| x.start >= first).cloned().collect()
    }
}

impl KnownSites {
    /// The places are on `contigs`.
    pub fn open(path: &Path, contigs: &[Contig]) -> Result<Self, Error> {
        let (lines, contigs) = open(path, contigs)?;
        let index = lines.seekable().then(|| index_of(path)).flatten();
        let mut all = Self {
            path: path.to_owned(),
            lines,
            contigs,
            index,
            tile: (0, 0, 0),
            held: BTreeMap::new(),
        };
        if all.index.is_none() {
            all.read(None)?;
        }
        Ok(all)
    }

    /// Reads on, to the end of the file or to the end of a stretch.
    fn read(&mut self, stretch: Option<(usize, i64, i64)>) -> Result<(), Error> {
        let mut buf = Vec::new();
        let mut last: Option<usize> = None;
        while self.lines.read(&mut buf)? {
            let Some(tab) = memchr::memchr(b'\t', &buf) else {
                continue;
            };
            let name = &buf[..tab];
            let tid = match last {
                Some(tid) if self.contigs.names[tid].as_bytes() == name => Some(tid),
                _ => self.contigs.by_name.get(name).copied(),
            };
            last = tid;
            let Some((pos, rest)) = digits(&buf[tab + 1..]) else {
                let path = self.path.display();
                let line = String::from_utf8_lossy(&buf);
                return Err(format!("{path}: bad POS in line: {line}").into());
            };
            if let Some((t, from, to)) = stretch {
                if tid == Some(t) && pos > to {
                    break;
                }
                if tid != Some(t) || pos <= from {
                    continue;
                }
            }
            let Some(tid) = tid else { continue };
            if let Some(known) = known(pos, rest) {
                self.held.entry((tid, pos)).or_default().push(known);
            }
        }
        Ok(())
    }

    /// The records that start at a 1-based position.
    fn at(&mut self, tid: usize, pos: i64) -> Result<&[Known], Error> {
        let (own, from, to) = self.tile;
        if let Some(index) = &self.index
            && (own != tid || pos <= from || pos > to)
        {
            self.held.clear();
            self.tile = (tid, pos - 1, pos - 1 + TILE);
            let found = seeker(index, &self.contigs, &[self.tile]);
            let found = found.ok_or_else(|| {
                let path = self.path.display();
                format!("{path}: its index cannot be used. gatkrs IndexFeatureFile -I makes one")
            })?;
            if let Some(start) = found.starts[0] {
                self.lines.seek(start)?;
                self.read(Some(self.tile))?;
            }
        }
        Ok(self.held.get(&(tid, pos)).map_or(&[], Vec::as_slice))
    }

    /// Gives the record `line` of a VCF on the contig `tid` the IDs of the known variants
    /// that it has. `false` if there are none.
    pub fn mark(&mut self, tid: usize, line: &mut Vec<u8>) -> Result<bool, Error> {
        let tabs: Vec<usize> = memchr::memchr_iter(b'\t', line).take(8).collect();
        let [a, b, c, d, e, _, f, rest @ ..] = &tabs[..] else {
            return Ok(false);
        };
        let Some((pos, _)) = digits(&line[a + 1..]) else {
            return Ok(false);
        };
        let known = self.at(tid, pos)?;
        if known.is_empty() {
            return Ok(false);
        }
        let own = events(pos, &line[c + 1..*d], &line[d + 1..*e], true);
        let shared = |x: &&Known| x.events.iter().any(|x| own.contains(x));
        let ids: Vec<&[u8]> = known.iter().filter(shared).map(|x| &x.id[..]).collect();
        if ids.is_empty() {
            return Ok(false);
        }
        let ids = ids.join(&b';');
        let old = &line[b + 1..*c];
        let id = match old {
            b"." => ids,
            old if memchr::memmem::find(old, &ids).is_some() => old.to_vec(),
            old => [old, &ids].join(&b';'),
        };
        let end = rest.first().copied().unwrap_or(line.len());
        let info = &line[f + 1..end];
        let mut info: Vec<&[u8]> = match info {
            b"." => Vec::new(),
            _ => info.split(|&x| x == b';').collect(),
        };
        let key = |x: &[u8]| x.split(|&x| x == b'=').next().unwrap_or_default().to_vec();
        if let Err(i) = info.binary_search_by(|x| key(x).as_slice().cmp(b"DB")) {
            info.insert(i, b"DB");
        }
        let info = info.join(&b';');
        line.splice(f + 1..end, info);
        line.splice(b + 1..*c, id);
        Ok(true)
    }
}

/// The columns of a line from ID on.
fn known(pos: i64, rest: &[u8]) -> Option<Known> {
    let mut columns = rest.strip_prefix(b"\t")?.split(|&b| b == b'\t');
    let (id, reference, alt) = (columns.next()?, columns.next()?, columns.next()?);
    let filter = columns.nth(1).unwrap_or(b".").trim_ascii_end();
    matches!(filter, b"." | b"PASS").then(|| Known {
        id: id.to_vec(),
        events: events(pos, reference, alt, true),
    })
}

/// `GATKVariantContextUtils.splitVariantContextToEvents`. With `left` several ALTs lose
/// what they share with REF at their start too.
fn events(start: i64, reference: &[u8], alts: &[u8], left: bool) -> Vec<Event> {
    if alts == b"." {
        return Vec::new();
    }
    let symbolic = |a: &[u8]| a == b"*" || a.iter().any(|b| b"<>[].".contains(b));
    let alts: Vec<&[u8]> = alts.split(|&b| b == b',').collect();
    let several = alts.len() > 1;
    let one = |alt: &&[u8]| {
        let upper = |x: &[u8]| x.to_ascii_uppercase();
        if symbolic(alt) {
            // GATK trims REF alone then, if there is anything to split.
            let kept = if several { 1 } else { reference.len() };
            return Event {
                start,
                reference: upper(&reference[..kept]),
                alt: alt.to_vec(),
            };
        }
        let (r, a) = (upper(reference), upper(alt));
        let shorter = r.len().min(a.len());
        if shorter == 1 {
            return Event {
                start,
                reference: r,
                alt: a,
            };
        }
        // What they share at the end goes first, then at the start; a base stays.
        let same = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y);
        let tail = same.count().min(shorter - 1);
        let (r, a) = (&r[..r.len() - tail], &a[..a.len() - tail]);
        let head = match several && left {
            true => {
                let same = r.iter().zip(a).take_while(|(x, y)| x == y).count();
                same.min(r.len().min(a.len()) - 1)
            }
            false => 0,
        };
        Event {
            start: start + head as i64,
            reference: r[head..].to_vec(),
            alt: a[head..].to_vec(),
        }
    };
    alts.iter().map(one).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn event(start: i64, reference: &str, alt: &str) -> Event {
        Event {
            start,
            reference: reference.into(),
            alt: alt.into(),
        }
    }

    #[test]
    fn alleles_lose_what_they_share() {
        let get = |r: &str, a: &str, left| events(10, r.as_bytes(), a.as_bytes(), left);
        assert_eq!(get("a", "C", true), [event(10, "A", "C")]);
        assert_eq!(get("ACT", "GCT", true), [event(10, "A", "G")]);
        let several = [event(10, "AC", "A"), event(11, "C", "G")];
        assert_eq!(get("ACT", "AT,AGT", true), several);
        // One alone keeps its start, as do all without `left`.
        assert_eq!(get("ACT", "AGT", true), [event(10, "AC", "AG")]);
        assert_eq!(get("ACT", "AT,AGT", false)[1], event(10, "AC", "AG"));
        assert_eq!(get("ACT", "A,*", true)[1], event(10, "A", "*"));
        assert_eq!(get("A", ".", true), []);
    }

    /// A file of sites without an index.
    struct Sites(PathBuf);

    impl Sites {
        fn new(name: &str, records: &str) -> Self {
            let path = std::env::temp_dir();
            let path = path.join(format!("gatkrs-{}-{name}.vcf", std::process::id()));
            let head = "##fileformat=VCFv4.2\n##contig=<ID=b,length=90>\n\
                        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
            std::fs::write(&path, format!("{head}{records}")).unwrap();
            Self(path)
        }
    }

    impl Drop for Sites {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    const RECORDS: &str = "b\t5\tx\tACG\tA,T\t.\t.\t.\nb\t7\ty\tG\tT\t.\tlow\t.\n\
                           b\t7\tz\tG\tC\t.\tPASS\t.\nb\t30\tw\tG\tC\t.\t.\t.\n";

    #[test]
    fn given_alleles_are_found_by_what_they_cover() {
        let contigs = [Contig::new("a", 50), Contig::new("b", 90)];
        let sites = Sites::new("given", RECORDS);
        let all = GivenAlleles::read(&sites.0, &contigs, true).unwrap();
        assert_eq!(all.places(1, 0, 90), [4, 5, 6, 29]);
        assert_eq!(all.places(1, 6, 29), [6]);
        assert!(all.places(0, 0, 50).is_empty());
        let passed = GivenAlleles::read(&sites.0, &contigs, false).unwrap();
        assert_eq!(all.events(1, (0, 20), 0).len(), 4);
        assert_eq!(passed.events(1, (0, 20), 0).len(), 3);
        assert_eq!(passed.events(1, (5, 20), 5), [event(6, "G", "C")]);
        // The contig has another length.
        let contigs = [Contig::new("b", 91)];
        assert!(GivenAlleles::read(&sites.0, &contigs, true).is_err());
    }

    #[test]
    fn a_known_variant_gets_its_id_and_db() {
        let contigs = [Contig::new("b", 90)];
        let sites = Sites::new("known", RECORDS);
        let mut known = KnownSites::open(&sites.0, &contigs).unwrap();
        let mut mark = |line: &str| {
            let mut line = line.as_bytes().to_vec();
            let found = known.mark(0, &mut line).unwrap();
            (found, String::from_utf8(line).unwrap())
        };
        let (found, line) = mark("b\t5\t.\tAC\tTC,ACC\t9\t.\tAC=1;DP=3\tGT\t0/1");
        assert!(!found, "{line}");
        let (found, line) = mark("b\t5\t.\tACG\tT\t9\t.\tAC=1;DP=3\tGT\t0/1");
        assert!(found);
        assert_eq!(line, "b\t5\tx\tACG\tT\t9\t.\tAC=1;DB;DP=3\tGT\t0/1");
        // Neither the filtered record nor one with another base counts.
        assert!(!mark("b\t7\t.\tG\tT\t9\t.\t.").0);
        assert!(mark("b\t7\t.\tG\tA,C\t9\t.\t.").0);
        assert_eq!(
            mark("b\t30\tq\tG\tC\t9\t.\t.").1,
            "b\t30\tq;w\tG\tC\t9\t.\tDB"
        );
    }
}
