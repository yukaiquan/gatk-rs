//! Known variants, as GATK's `--dbsnp` takes them: a variant that is among them gets
//! their ID and the flag `DB` (`VariantOverlapAnnotator`).
use super::{Contigs, Index, Lines, digits, index_of, open_source, seeker};
use crate::calling::files::check_whole;
use crate::calling::header;
use crate::calling::io::{Contig, Error};
use std::collections::{BTreeMap, HashSet};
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

/// A change of the reference: 1-based start, REF and ALT without what they share.
#[derive(PartialEq)]
struct Event {
    start: i64,
    reference: Vec<u8>,
    alt: Vec<u8>,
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

impl KnownSites {
    /// The places are on `contigs`.
    pub fn open(path: &Path, contigs: &[Contig]) -> Result<Self, Error> {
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
            let shared: Vec<&Contig> = (own.iter())
                .filter(|x| names.contains(x.name.as_bytes()))
                .collect();
            if shared.is_empty() {
                let path = path.display();
                return Err(format!("{path}: none of its contigs is in the reference").into());
            }
            for x in shared {
                if let Some(y) = contigs.iter().find(|y| y.name == x.name && y.len != x.len) {
                    return Err(format!(
                        "{}: contig {} has {} bases there and {} in the reference",
                        path.display(),
                        x.name,
                        x.len,
                        y.len
                    )
                    .into());
                }
            }
        }
        let index = lines.seekable().then(|| index_of(path)).flatten();
        let mut all = Self {
            path: path.to_owned(),
            lines,
            contigs: Contigs::new(contigs, &names),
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
        let own = events(pos, &line[c + 1..*d], &line[d + 1..*e]);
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
        events: events(pos, reference, alt),
    })
}

/// `GATKVariantContextUtils.splitVariantContextToEvents`.
fn events(start: i64, reference: &[u8], alts: &[u8]) -> Vec<Event> {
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
        let head = match several {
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
