//! Several input files, read as one: HTSJDK's `SamFileHeaderMerger` and
//! `MergingSamRecordIterator`.
use super::header::{Header, Record as Line, bytes, get, put};
use super::options::Order;
use super::record::{FLAG_FIRST, FLAG_PAIRED, FLAG_REVERSE, FLAG_SECONDARY, FLAG_SUPPLEMENTARY};
use super::record::{Fields, Record, Value, tag};
use super::source::{Input, Visitor};
use super::validate::{self, Stringency};
use crate::Failure;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::thread;

const FLAG_SECOND: u16 = 0x80;

type Ids = HashMap<Vec<u8>, Vec<u8>>;

/// What the read groups and programs of a file are called in the merged header. Empty
/// when no file's had to change: the records then stay as they are.
#[derive(Default)]
pub(super) struct Renamed {
    pub groups: Option<Ids>,
    pub programs: Option<Ids>,
}

/// Gives the lines of all files with one ID new IDs, unless they are the same.
struct Names {
    taken: HashSet<String>,
    counter: i32,
    collided: bool,
    /// For each file.
    renamed: Vec<HashMap<String, String>>,
}

impl Names {
    fn new(files: usize) -> Self {
        Self {
            taken: HashSet::new(),
            counter: 0,
            collided: false,
            renamed: vec![HashMap::new(); files],
        }
    }

    /// `mergeHeaderRecords`.
    fn merge(&mut self, lines: &[(usize, Line)], out: &mut Vec<Line>) {
        let same = |a: &Line, b: &Line| {
            let sorted = |x: &Line| {
                let mut all = x.attributes.clone();
                all.sort();
                all
            };
            sorted(a) == sorted(b)
        };
        // Each ID, with its different lines and the files that have them.
        type Found<'a> = (&'a str, Vec<(&'a Line, Vec<usize>)>);
        let mut ids: Vec<Found> = Vec::new();
        for (file, line) in lines {
            let at = ids.iter().position(|x| x.0 == line.id);
            let at = at.unwrap_or_else(|| {
                ids.push((&line.id, Vec::new()));
                ids.len() - 1
            });
            let found = &mut ids[at].1;
            match found.iter_mut().find(|x| same(x.0, line)) {
                Some(x) => x.1.push(*file),
                None => found.push((line, vec![*file])),
            }
        }
        for (id, found) in ids {
            for (line, files) in found {
                let mut new = id.to_owned();
                if self.taken.insert(new.clone()) {
                    self.counter += 1;
                } else {
                    self.collided = true;
                    while !self.taken.insert(new.clone()) {
                        new = format!("{id}.{}", super::header::base36(self.counter));
                        self.counter += 1;
                    }
                }
                for file in files {
                    self.renamed[file].insert(id.to_owned(), new.clone());
                }
                out.push(Line {
                    id: new,
                    attributes: line.attributes.clone(),
                });
            }
        }
        out.sort_by(|a, b| a.id.cmp(&b.id));
    }

    /// `translateIds`.
    fn translate(&self, lines: &mut [(usize, Line)], previous_too: bool) {
        for (file, line) in lines {
            let renamed = &self.renamed[*file];
            let previous = get(&line.attributes, "PP").and_then(|x| renamed.get(x));
            if let Some(previous) = previous.filter(|_| previous_too) {
                put(&mut line.attributes, "PP", previous.clone());
            }
            if let Some(id) = renamed.get(&line.id) {
                line.id.clone_from(id);
            }
        }
    }

    fn table(&self, file: usize) -> Option<Ids> {
        let all = self.renamed[file].iter();
        (self.collided).then(|| all.map(|(k, v)| (bytes(k), bytes(v))).collect())
    }
}

/// `SamFileHeaderMerger`, for files in the order of the first.
pub(super) fn header(headers: &[Header]) -> Result<(Header, Vec<Renamed>), Failure> {
    let bad = |text: String| Err(Failure::malformed(text));
    let first = &headers[0];
    for other in &headers[1..] {
        if other.sequences.len() != first.sequences.len() {
            return bad("the input files have reference lists of different sizes".to_owned());
        }
        for (a, b) in first.sequences.iter().zip(&other.sequences) {
            if !a.same_as(b) {
                return bad(format!(
                    "the input files have different references: {} and {}",
                    a.name, b.name
                ));
            }
        }
    }
    let lines = |of: fn(&Header) -> &Vec<Line>| -> Vec<(usize, Line)> {
        let all = headers.iter().enumerate();
        all.flat_map(|(i, h)| of(h).iter().map(move |x| (i, x.clone())))
            .collect()
    };
    let mut programs = Vec::new();
    let mut program_names = Names::new(headers.len());
    let (mut now, mut left): (Vec<_>, Vec<_>) = (lines(|h| &h.programs).into_iter())
        .partition(|(_, line)| get(&line.attributes, "PP").is_none());
    while !now.is_empty() {
        program_names.merge(&now, &mut programs);
        program_names.translate(&mut now, false);
        program_names.translate(&mut left, true);
        let follows = |(file, line): &(usize, Line)| {
            let previous = get(&line.attributes, "PP");
            now.iter()
                .any(|(other, x)| other == file && Some(x.id.as_str()) == previous)
        };
        (now, left) = left.into_iter().partition(follows);
    }
    if let Some((_, line)) = left.first() {
        return bad(format!(
            "@PG {}: no program has the ID that its PP field names; GATK cannot merge such files",
            line.id
        ));
    }
    let mut read_groups = Vec::new();
    let mut group_names = Names::new(headers.len());
    group_names.merge(&lines(|h| &h.read_groups), &mut read_groups);
    let merged = Header {
        hd: vec![
            ("VN".into(), "1.6".into()),
            ("GO".into(), "none".into()),
            ("SO".into(), first.sort_order().into()),
        ],
        sequences: first.sequences.clone(),
        read_groups,
        programs,
        comments: headers.iter().flat_map(|h| h.comments.clone()).collect(),
    };
    let renamed = (0..headers.len()).map(|i| Renamed {
        groups: group_names.table(i),
        programs: program_names.table(i),
    });
    Ok((merged, renamed.collect()))
}

/// Records of a file: their bytes one after the other, and where each ends.
#[derive(Default)]
struct Batch {
    data: Vec<u8>,
    ends: Vec<usize>,
}

enum Message {
    Header(Box<Header>),
    Records(Batch),
    Failed(Failure),
}

/// Reads a file on its own thread.
struct Feeder {
    to: SyncSender<Message>,
    batch: Batch,
    check: Option<Stringency>,
    header: Option<Header>,
    records: i64,
}

impl Feeder {
    /// False when nobody listens any more.
    fn send(&mut self) -> bool {
        let batch = std::mem::take(&mut self.batch);
        batch.ends.is_empty() || self.to.send(Message::Records(batch)).is_ok()
    }
}

impl Visitor for Feeder {
    fn header(&mut self, header: Header) -> Result<(), Failure> {
        self.header = Some(header.clone());
        let _ = self.to.send(Message::Header(Box::new(header)));
        Ok(())
    }

    fn record(&mut self, data: &[u8], _: Option<&Renamed>) -> Result<bool, Failure> {
        self.records += 1;
        if let (Some(stringency), Some(header)) = (self.check, &self.header) {
            let record = Record::parse(data)?;
            let (group, _) = record.group_and_program()?;
            validate::check(&record, group, header, self.records, stringency)?;
        }
        self.batch.data.extend_from_slice(data);
        self.batch.ends.push(self.batch.data.len());
        Ok(self.batch.data.len() < 1 << 18 || self.send())
    }
}

/// What orders the next record of a file.
#[derive(Default)]
struct Key {
    /// Reference (none last) and position; 0 in queryname order.
    place: (u32, i32),
    name: Vec<u8>,
    flags: u16,
    /// Mapping quality, mate and template length.
    rest: (u8, i32, i32, i32),
    hit: Option<i64>,
}

impl Key {
    fn set(&mut self, record: &Record, order: Order) -> Result<(), Failure> {
        self.name.clear();
        self.name.extend_from_slice(record.name());
        self.flags = record.flags();
        match order {
            Order::Coordinate => {
                // -1 becomes the greatest.
                let reference = record.reference() as u32;
                let start = if reference == u32::MAX {
                    0
                } else {
                    record.position()
                };
                self.place = (reference, start);
                self.rest = (
                    record.mapping_quality(),
                    record.mate_reference(),
                    record.mate_position(),
                    record.template_length(),
                );
            }
            Order::Queryname => {
                self.hit = None;
                for field in Fields::new(record.aux()) {
                    let field = field?;
                    if field.tag == tag(b"HI") {
                        self.hit = field.integer();
                    }
                }
            }
        }
        Ok(())
    }

    /// `SAMRecordCoordinateComparator` or `SAMRecordQueryNameComparator`.
    fn compare(&self, other: &Self, order: Order) -> Ordering {
        let has = |x: &Self, flag: u16| x.flags & flag != 0;
        let by = |flag: u16| has(self, flag).cmp(&has(other, flag));
        match order {
            Order::Coordinate => (self.place.cmp(&other.place))
                .then_with(|| by(FLAG_REVERSE))
                .then_with(|| self.name.cmp(&other.name))
                .then_with(|| self.flags.cmp(&other.flags))
                .then_with(|| self.rest.cmp(&other.rest)),
            Order::Queryname => (self.name.cmp(&other.name))
                .then_with(|| by(FLAG_PAIRED).reverse())
                .then_with(|| {
                    if !has(self, FLAG_PAIRED) {
                        Ordering::Equal
                    } else if has(self, FLAG_FIRST) && has(other, FLAG_SECOND) {
                        Ordering::Less
                    } else if has(self, FLAG_SECOND) && has(other, FLAG_FIRST) {
                        Ordering::Greater
                    } else {
                        Ordering::Equal
                    }
                })
                .then_with(|| by(FLAG_REVERSE))
                .then_with(|| by(FLAG_SECONDARY))
                .then_with(|| by(FLAG_SUPPLEMENTARY))
                .then_with(|| self.hit.cmp(&other.hit)),
        }
    }
}

/// A file with its next record.
struct Head {
    from: Receiver<Message>,
    batch: Batch,
    next: usize,
    key: Key,
}

impl Head {
    fn record(&self) -> &[u8] {
        let start = match self.next {
            0 => 0,
            n => self.batch.ends[n - 1],
        };
        &self.batch.data[start..self.batch.ends[self.next]]
    }

    /// Makes `next` point to a record. False at the end of the file.
    fn ready(&mut self, order: Order) -> Result<bool, Failure> {
        while self.next == self.batch.ends.len() {
            match self.from.recv() {
                Ok(Message::Records(batch)) => (self.batch, self.next) = (batch, 0),
                Ok(Message::Failed(e)) => return Err(e),
                Ok(Message::Header(_)) => {}
                Err(_) => return Ok(false),
            }
        }
        let mut key = std::mem::take(&mut self.key);
        key.set(&Record::parse(self.record())?, order)?;
        self.key = key;
        Ok(true)
    }
}

/// The files as they lie in Java's `PriorityQueue`, which decides between equal records.
struct Queue {
    heads: Vec<Head>,
    heap: Vec<usize>,
    order: Order,
}

impl Queue {
    fn compare(&self, a: usize, b: usize) -> Ordering {
        let key = |i: usize| &self.heads[i].key;
        key(a).compare(key(b), self.order)
    }

    fn offer(&mut self, file: usize) {
        let mut k = self.heap.len();
        self.heap.push(file);
        while k > 0 {
            let parent = (k - 1) / 2;
            if self.compare(file, self.heap[parent]).is_ge() {
                break;
            }
            self.heap.swap(k, parent);
            k = parent;
        }
    }

    fn poll(&mut self) -> Option<usize> {
        if self.heap.is_empty() {
            return None;
        }
        let file = self.heap.swap_remove(0);
        let n = self.heap.len();
        let mut k = 0;
        while k < n / 2 {
            let (left, right) = (2 * k + 1, 2 * k + 2);
            let second = right < n && self.compare(self.heap[left], self.heap[right]).is_gt();
            let child = if second { right } else { left };
            if self.compare(self.heap[k], self.heap[child]).is_le() {
                break;
            }
            self.heap.swap(k, child);
            k = child;
        }
        Some(file)
    }
}

/// Hands the records of all `inputs` to `visitor`, merged by `assumed`, or by the order
/// that the headers say. With `check` each is validated first, by its own header.
pub(super) fn read(
    inputs: &[Input],
    assumed: Option<Order>,
    check: Option<Stringency>,
    visitor: &mut impl Visitor,
) -> Result<(), Failure> {
    thread::scope(|scope| {
        let mut heads = Vec::new();
        for input in inputs {
            let (to, from) = sync_channel(4);
            scope.spawn(move || {
                let mut feeder = Feeder {
                    to,
                    batch: Batch::default(),
                    check,
                    header: None,
                    records: 0,
                };
                let read = input.read(&mut feeder);
                feeder.send();
                if let Err(e) = read {
                    let _ = feeder.to.send(Message::Failed(e));
                }
            });
            heads.push(Head {
                from,
                batch: Batch::default(),
                next: 0,
                key: Key::default(),
            });
        }
        let mut headers = Vec::new();
        for head in &heads {
            match head.from.recv() {
                Ok(Message::Header(header)) => headers.push(*header),
                Ok(Message::Failed(e)) => return Err(e),
                _ => return Err(Failure::from("the input has no header")),
            }
        }
        if let Some(order) = assumed {
            headers[0].set("SO", order.name());
        }
        let said = headers[0].sort_order();
        if assumed.is_none() && headers.iter().any(|x| x.sort_order() != said) {
            return Err(Failure::malformed(
                "the input files are not all in one order, according to their headers",
            ));
        }
        let order = match said {
            "queryname" => Order::Queryname,
            _ => Order::Coordinate,
        };
        let (merged, renamed) = header(&headers)?;
        visitor.header(merged)?;
        let mut queue = Queue {
            heads,
            heap: Vec::new(),
            order,
        };
        for file in 0..inputs.len() {
            if queue.heads[file].ready(order)? {
                queue.offer(file);
            }
        }
        while let Some(file) = queue.poll() {
            if !visitor.record(queue.heads[file].record(), Some(&renamed[file]))? {
                return Ok(());
            }
            queue.heads[file].next += 1;
            if queue.heads[file].ready(order)? {
                queue.offer(file);
            }
        }
        Ok(())
    })
}

/// The new name of a read group or program, if files had to change theirs. One that the
/// header does not have is taken away.
pub(super) fn rename<'a>(ids: Option<&'a Ids>, old: Option<&'a [u8]>) -> Option<&'a [u8]> {
    match (ids, old) {
        (Some(ids), Some(old)) => ids.get(old).map(Vec::as_slice),
        (_, old) => old,
    }
}

/// [`rename`] as the value of a tag.
pub(super) fn renamed_tag(ids: &Ids, old: &[u8]) -> Option<Value> {
    ids.get(old).map(|x| Value::text(x))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str) -> Header {
        let text = format!("@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:c\tLN:9\n{text}");
        Header::parse(&text, vec![("c".into(), 9)]).unwrap()
    }

    #[test]
    fn lines_with_one_id_that_differ_get_new_ids() {
        let a = "@RG\tID:x\tSM:s\tPU:1\n@RG\tID:y\tSM:s\n@PG\tID:m\tVN:1\n@PG\tID:n\tPP:m\n";
        let b = "@RG\tID:x\tSM:s\tPU:2\n@RG\tID:y\tSM:s\n@PG\tID:m\tVN:2\n@PG\tID:n\tPP:m\n";
        let (merged, renamed) = header(&[parse(a), parse(b)]).unwrap();
        // What GATK 4.7.0.0 writes.
        assert_eq!(
            merged.text(),
            "@HD\tVN:1.6\tGO:none\tSO:coordinate\n@SQ\tSN:c\tLN:9\n\
             @RG\tID:x\tSM:s\tPU:1\n@RG\tID:x.1\tSM:s\tPU:2\n@RG\tID:y\tSM:s\n\
             @PG\tID:m\tVN:1\n@PG\tID:m.1\tVN:2\n@PG\tID:n\tPP:m\n@PG\tID:n.3\tPP:m.1\n"
        );
        let new = |file: usize, id: &[u8]| -> Option<Vec<u8>> {
            rename(renamed[file].groups.as_ref(), Some(id)).map(<[u8]>::to_vec)
        };
        assert_eq!(new(0, b"x"), Some(b"x".to_vec()));
        assert_eq!(new(1, b"x"), Some(b"x.1".to_vec()));
        assert_eq!(new(1, b"y"), Some(b"y".to_vec()));
        // A read group that the header does not have.
        assert_eq!(new(1, b"z"), None);
    }

    #[test]
    fn headers_that_agree_change_nothing() {
        let text = "@RG\tID:x\tSM:s\n@PG\tID:m\tVN:1\n";
        let (merged, renamed) = header(&[parse(text), parse(text)]).unwrap();
        assert_eq!((merged.read_groups.len(), merged.programs.len()), (1, 1));
        let none = |x: &Renamed| x.groups.is_none() && x.programs.is_none();
        assert!(renamed.iter().all(none));
    }

    #[test]
    fn files_on_other_references_are_refused() {
        let other = "@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:c\tLN:8\n";
        let other = Header::parse(other, vec![("c".into(), 8)]).unwrap();
        assert!(header(&[parse(""), other]).is_err());
        let chain = "@PG\tID:n\tPP:nobody\n";
        assert!(header(&[parse(chain), parse("")]).is_err());
    }
}
