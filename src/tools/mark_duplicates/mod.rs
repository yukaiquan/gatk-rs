//! MarkDuplicates: marks the reads that come from the same DNA fragment as
//! another read, as Picard 3.5.0 inside GATK 4.7.0.0 does.
//!
//! The input is read twice. The first pass collects the 5' end of every read
//! and pair and finds the duplicate sets (`ends.rs`, `optical.rs`); the second
//! writes each record with its duplicate flag and counts the metrics
//! (`metrics.rs`). `record.rs` writes records the way HTSJDK does, and
//! `header.rs` the header.
mod ends;
mod header;
mod java;
mod merge;
mod metrics;
mod optical;
mod options;
mod record;
mod source;
mod validate;
mod write;

use crate::Failure;
use ends::{End, F, Marks, R, Representative, Settings};
use gatk_rust::calling::files;
use header::{Header, UNKNOWN_LIBRARY, latin1};
use java::JavaHashSet;
use merge::Renamed;
use options::{Options, Order, Scoring, Tagging};
use record::{
    FLAG_DUPLICATE, FLAG_FIRST, FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_REVERSE, FLAG_SECONDARY,
    FLAG_SUPPLEMENTARY, FLAG_UNMAPPED, Record, TAG_DI, TAG_DS, TAG_DT, TAG_PG, TAG_RG, Tags, Value,
};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    let command_line = format!("gatkrs MarkDuplicates {}", args.join(" "));
    let read = options.inputs.iter().chain(&options.reference);
    let read: Vec<&Path> = read.map(Path::new).collect();
    files::check_output(Path::new(&options.output), read.iter().copied())?;
    files::check_output(Path::new(&options.metrics), read)?;
    let inputs = options.inputs.iter().map(|path| {
        files::check_whole(Path::new(path))?;
        source::Input::new(path, options.reference.as_deref())
    });
    let inputs = inputs.collect::<Result<Vec<_>, Failure>>()?;
    let started = write::java_date_now();

    let mut first = FirstPass::new(&options);
    match &inputs[..] {
        [input] => input.read(&mut first)?,
        all => {
            let check = Some(options.stringency);
            merge::read(all, options.assume_order, check, &mut first)?;
        }
    }
    let FirstResult {
        header,
        order,
        marks,
        library_ids,
        pg_ids,
    } = first.finish()?;

    // With --ASSUME_SORT_ORDER, Picard first gives the input header that
    // order, then the copy for the output: queryname order is taken to mean
    // grouped by name.
    let mut header = header;
    if let Some(o) = options.assume_order {
        header.set("SO", o.name());
    }
    let mut output_header = header.cloned();
    if options.assume_order == Some(Order::Queryname) {
        output_header.set("GO", "query");
        output_header.set("SO", "unknown");
    }
    // HTSJDK checks the order of what it writes, and indexes only a file in
    // coordinate order.
    let output_order = match output_header.sort_order() {
        "coordinate" => Some(Order::Coordinate),
        "queryname" => Some(Order::Queryname),
        _ => None,
    };
    for c in &options.comments {
        output_header.add_comment(c);
    }
    let chained: Option<HashMap<Option<String>, String>> = options.program_id.as_ref().map(|id| {
        let version = options
            .program_version
            .clone()
            .unwrap_or_else(|| format!("gatkrs-{}", env!("CARGO_PKG_VERSION")));
        let line = options
            .program_command_line
            .clone()
            .unwrap_or_else(|| command_line.clone());
        output_header
            .chain_programs(
                &pg_ids,
                id,
                &version,
                &line,
                options.program_name.as_deref(),
            )
            .into_iter()
            .collect()
    });

    let writer = write::BamWriter::create(
        &options.output,
        options.compression,
        options.create_md5,
        &output_header,
    )?;
    let mut second = SecondPass::new(&options, &header, order, &marks, chained, writer)?;
    second.check_order = output_order.map(|o| OrderCheck::new(o, &options.output));
    match &inputs[..] {
        [input] => input.read(&mut second)?,
        all => merge::read(all, options.assume_order, None, &mut second)?,
    }
    second.writer.finish()?;
    if options.create_index && output_order == Some(Order::Coordinate) {
        write::index(&options.output)?;
    }

    let text = metrics::write(
        &[command_line, format!("Started on: {started}")],
        &second.libraries,
        &library_ids,
        &marks,
    )
    .map_err(Failure::from)?;
    files::write(Path::new(&options.metrics), text.as_bytes())?;
    println!("Tool returned:\n0");
    Ok(())
}

/// The reads of one reference that are still to be grouped into sets.
#[derive(Default)]
struct Bucket {
    /// Pairs whose second end is on this reference.
    pairs: Vec<End>,
    /// Single reads without a mapped mate.
    unpaired: Vec<End>,
    /// (library, strand, 5' position) of the single reads that have a mate,
    /// packed as by [`mate_key`].
    with_mate: Vec<u64>,
}

struct FirstPass<'a> {
    options: &'a Options,
    header: Option<Header>,
    order: Order,
    settings: Settings,
    index: i64,
    group_name: Vec<u8>,
    group_index: i64,
    pg_ids: JavaHashSet,
    library_of_group: HashMap<Vec<u8>, String>,
    library_ids: BTreeMap<String, i16>,
    next_library: i16,
    /// Pairs waiting for their second read: by the reference of that read,
    /// then read group and name.
    pending: HashMap<i32, HashMap<Vec<u8>, End>>,
    /// A read that waits twice for a mate on the reference.
    repeated: HashMap<i32, Vec<u8>>,
    buckets: BTreeMap<i32, Bucket>,
    /// In coordinate order, the reference being read.
    current: i32,
    key: Vec<u8>,
    marks: Marks,
    /// Records read, for the validation messages.
    records: i64,
    /// In coordinate order, the unplaced reads at the end have begun; Picard
    /// stops collecting there, and the rest are only checked.
    stopped: bool,
}

impl source::Visitor for FirstPass<'_> {
    fn header(&mut self, header: Header) -> Result<(), Failure> {
        self.start(header)
    }
    fn record(&mut self, data: &[u8], renamed: Option<&Renamed>) -> Result<bool, Failure> {
        self.add(data, renamed)
    }
}

impl source::Visitor for SecondPass<'_> {
    fn header(&mut self, _: Header) -> Result<(), Failure> {
        Ok(())
    }
    fn record(&mut self, data: &[u8], renamed: Option<&Renamed>) -> Result<bool, Failure> {
        self.add(data, renamed)
    }
}

impl<'a> FirstPass<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            options,
            header: None,
            order: Order::Coordinate,
            settings: Settings {
                optical: options.optical,
                distance: options.distance,
                max_optical_set: options.max_optical_set,
                index_optical: options.remove_sequencing_duplicates
                    || options.tagging != Tagging::DontTag,
                tag_sets: options.tag_sets,
            },
            index: 0,
            group_name: Vec::new(),
            group_index: i64::MAX,
            pg_ids: JavaHashSet::default(),
            library_of_group: HashMap::new(),
            library_ids: BTreeMap::new(),
            next_library: 1,
            pending: HashMap::new(),
            repeated: HashMap::new(),
            buckets: BTreeMap::new(),
            current: -1,
            key: Vec::new(),
            marks: Marks::default(),
            records: 0,
            stopped: false,
        }
    }

    fn start(&mut self, header: Header) -> Result<(), Failure> {
        let order = match (self.options.assume_order, header.sort_order()) {
            (Some(o), _) => o,
            (None, "coordinate") => Order::Coordinate,
            (None, "queryname") => Order::Queryname,
            (None, other) => {
                return Err(Failure::malformed(format!(
                    "the input must be sorted by coordinate or queryname (according to the header, \
                     or --ASSUME_SORT_ORDER); the header says {other}"
                )));
            }
        };
        self.order = order;
        for rg in &header.read_groups {
            self.library_of_group
                .insert(header::bytes(&rg.id), Header::library(rg).to_owned());
        }
        self.header = Some(header);
        Ok(())
    }

    fn library(&self, group: Option<&[u8]>) -> &str {
        group
            .and_then(|g| self.library_of_group.get(g))
            .map_or(UNKNOWN_LIBRARY, String::as_str)
    }

    fn add(&mut self, data: &[u8], renamed: Option<&Renamed>) -> Result<bool, Failure> {
        let record = Record::parse(data)?;
        self.records += 1;
        let (mut group, mut program) = record.group_and_program()?;
        match renamed {
            // Merging has checked it.
            Some(new) => {
                group = merge::rename(new.groups.as_ref(), group);
                program = merge::rename(new.programs.as_ref(), program);
            }
            None => {
                let header = self.header.as_ref().expect("header first");
                let (number, stringency) = (self.records, self.options.stringency);
                validate::check(&record, group, header, number, stringency)?;
            }
        }
        if self.stopped {
            return Ok(true);
        }
        let flags = record.flags();
        let name = record.name();
        if self.options.program_id.is_some() && !self.pg_ids.contains_bytes(program) {
            self.pg_ids.insert(program.map(latin1));
        }
        if self.order == Order::Queryname && name != self.group_name.as_slice() {
            self.group_name = name.to_vec();
            self.group_index = self.index;
        }
        if flags & FLAG_UNMAPPED != 0 {
            if record.reference() == -1 && self.order == Order::Coordinate {
                self.stopped = true;
                return Ok(true);
            }
        } else if flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) == 0 {
            self.add_mapped(&record, flags, group)?;
        }
        self.index += 1;
        Ok(true)
    }

    fn add_mapped(
        &mut self,
        record: &Record,
        flags: u16,
        group: Option<&[u8]>,
    ) -> Result<(), Failure> {
        let reference = record.reference();
        // Reads without a reference come last.
        let place = if reference < 0 { i32::MAX } else { reference };
        if self.order == Order::Coordinate && place != self.current {
            if place < self.current {
                return Err(Failure::malformed(
                    "the reads are not sorted by coordinate: a reference comes back after the next one began",
                ));
            }
            self.flush_through(place - 1)?;
            self.current = place;
        }
        let index = if self.order == Order::Queryname {
            self.group_index
        } else {
            self.index
        };
        let reverse = flags & FLAG_REVERSE != 0;
        let mut end = End {
            reference1: reference,
            coordinate1: if reverse {
                record.unclipped_end()
            } else {
                record.unclipped_start()
            },
            orientation: if reverse { R } else { F },
            index1: index,
            score: self.score(record),
            ..End::default()
        };
        let with_mate = flags & FLAG_PAIRED != 0 && flags & FLAG_MATE_UNMAPPED == 0;
        if with_mate {
            end.reference2 = record.mate_reference();
        }
        let library = self.library(group).to_owned();
        end.library = match self.library_ids.get(&library) {
            Some(&id) => id,
            None => {
                let id = self.next_library;
                self.next_library = self.next_library.wrapping_add(1);
                self.library_ids.insert(library, id);
                id
            }
        };
        if self.options.optical
            && let Some((tile, x, y)) = optical::location(record.name())
        {
            end.tile = tile;
            end.x = x;
            end.y = y;
            let header = self.header.as_ref().expect("header first");
            end.read_group = match group {
                None => 0,
                Some(g) => {
                    let g = latin1(g);
                    header
                        .read_groups
                        .iter()
                        .position(|r| r.id == g)
                        .unwrap_or(header.read_groups.len()) as i16
                }
            };
        }
        let bucket = self.buckets.entry(reference).or_default();
        if end.paired() {
            bucket.with_mate.push(mate_key(&end));
        } else {
            bucket.unpaired.push(end);
        }
        if with_mate {
            let header = self.header.as_ref().expect("header first");
            let Some(g) = group.filter(|g| header.read_group(&latin1(g)).is_some()) else {
                return Err(Failure::malformed(format!(
                    "read {} has a mapped mate but no read group of the header; GATK stops on it too",
                    String::from_utf8_lossy(record.name())
                )));
            };
            self.key.clear();
            self.key.extend_from_slice(g);
            self.key.extend_from_slice(record.name());
            if let Some(twice) = self.repeated.get(&reference) {
                return Err(Failure::malformed(format!(
                    "a read whose mate is on {} is in the file twice (read group and name: {}); \
                     GATK stops on it too (\"Value was put into PairInfoMap more than once\"). \
                     The file may hold the same reads twice, for example after merging",
                    usize::try_from(reference)
                        .map_or("no reference", |r| header.sequences[r].name.as_str()),
                    latin1(twice)
                )));
            }
            let unplaced = || {
                Failure::malformed(format!(
                    "read {} or its mate is mapped but has no reference; GATK stops on it too",
                    String::from_utf8_lossy(record.name())
                ))
            };
            if self.order == Order::Queryname && reference < 0 {
                return Err(unplaced());
            }
            let found = self
                .pending
                .get_mut(&reference)
                .and_then(|m| m.remove(self.key.as_slice()));
            match found {
                None => {
                    if self.order == Order::Queryname && end.reference2 < 0 {
                        return Err(unplaced());
                    }
                    let before = self
                        .pending
                        .entry(end.reference2)
                        .or_default()
                        .insert(self.key.clone(), end);
                    // In coordinate order Picard keeps the ends whose mates
                    // are on other references in files, and stops when it
                    // loads one with a repeated key.
                    if before.is_some() && self.order == Order::Coordinate {
                        self.repeated
                            .entry(end.reference2)
                            .or_insert_with(|| self.key.clone());
                    }
                }
                Some(mut pair) => {
                    self.complete(&mut pair, &end, flags, index, record);
                    let second = pair.reference2;
                    self.buckets.entry(second).or_default().pairs.push(pair);
                }
            }
        }
        Ok(())
    }

    fn score(&self, record: &Record) -> i16 {
        match self.options.scoring {
            Scoring::BaseQualities => record.quality_score(),
            Scoring::ReferenceLength => record.length_score(),
            Scoring::Random => record.random_score(),
        }
    }

    /// The second read of a pair arrived: the pair end of `MarkDuplicates`.
    fn complete(&self, pair: &mut End, mate: &End, flags: u16, index: i64, record: &Record) {
        let reverse = flags & FLAG_REVERSE != 0;
        let first_reverse = pair.orientation == R;
        pair.optical_orientation = if flags & FLAG_FIRST != 0 {
            ends::orientation(reverse, first_reverse)
        } else {
            ends::orientation(first_reverse, reverse)
        } as i8;
        let (reference, coordinate) = (mate.reference1, mate.coordinate1);
        if reference > pair.reference1
            || (reference == pair.reference1 && coordinate >= pair.coordinate1)
        {
            pair.reference2 = reference;
            pair.coordinate2 = coordinate;
            pair.index2 = index;
            pair.orientation = ends::orientation(first_reverse, reverse);
            if pair.reference2 == pair.reference1
                && pair.coordinate2 == pair.coordinate1
                && pair.orientation == ends::orientation(true, false)
            {
                pair.orientation = ends::orientation(false, true);
            }
        } else {
            pair.reference2 = pair.reference1;
            pair.coordinate2 = pair.coordinate1;
            pair.index2 = pair.index1;
            pair.reference1 = reference;
            pair.coordinate1 = coordinate;
            pair.index1 = index;
            pair.orientation = ends::orientation(reverse, first_reverse);
        }
        pair.score = pair.score.wrapping_add(self.score(record));
    }

    /// Find the duplicate sets of every reference up to `last`.
    fn flush_through(&mut self, last: i32) -> Result<(), Failure> {
        let done: Vec<i32> = self.buckets.range(..=last).map(|(&k, _)| k).collect();
        for reference in done {
            let bucket = self.buckets.remove(&reference).expect("listed");
            self.marks
                .pairs(bucket.pairs, &self.settings)
                .map_err(Failure::from)?;
            let mut with_mate = bucket.with_mate;
            with_mate.sort_unstable();
            with_mate.dedup();
            self.marks.fragments(bucket.unpaired, |e| {
                with_mate.binary_search(&mate_key(e)).is_ok()
            });
        }
        Ok(())
    }

    fn finish(mut self) -> Result<FirstResult, Failure> {
        self.flush_through(i32::MAX)?;
        let mut marks = self.marks;
        marks.representatives.sort_by_key(|r| r.read);
        Ok(FirstResult {
            header: self.header.ok_or("the input has no header")?,
            order: self.order,
            marks,
            library_ids: self.library_ids,
            pg_ids: self.pg_ids,
        })
    }
}

/// What the first pass found.
struct FirstResult {
    header: Header,
    order: Order,
    marks: Marks,
    /// The number of each library, as Picard numbers them.
    library_ids: BTreeMap<String, i16>,
    /// The `PG` values of the reads, for chaining the new `@PG` line.
    pg_ids: JavaHashSet,
}

/// Library, strand and 5' position of a single read in one number.
fn mate_key(end: &End) -> u64 {
    (u64::from(end.library as u16) << 33)
        | (u64::from(end.orientation) << 32)
        | u64::from(end.coordinate1 as u32 ^ 0x8000_0000)
}

/// `SAMSortOrderChecker` on the records written: HTSJDK stops on one that
/// comes before the record written last.
struct OrderCheck {
    order: Order,
    path: String,
    /// Whether a record was written yet.
    started: bool,
    /// Reference (-1 for none), 1-based start and name of the last record.
    reference: i32,
    start: i32,
    name: Vec<u8>,
}

impl OrderCheck {
    fn new(order: Order, path: &str) -> Self {
        Self {
            order,
            path: path.to_owned(),
            started: false,
            reference: -1,
            start: 0,
            name: Vec::new(),
        }
    }

    fn next(&mut self, record: &Record, names: &[String]) -> Result<(), Failure> {
        let (reference, start, name) = (
            record.reference(),
            record.position().wrapping_add(1),
            record.name(),
        );
        // `fileOrderCompare`: by name, or by reference (none last) and start.
        let before = self.started
            && match self.order {
                Order::Queryname => name < self.name.as_slice(),
                Order::Coordinate => match (self.reference == -1, reference == -1) {
                    (_, true) => false,
                    (true, false) => true,
                    (false, false) => (reference, start) < (self.reference, self.start),
                },
            };
        if before {
            let key = |reference: i32, start: i32, name: &[u8]| match self.order {
                Order::Queryname => latin1(name),
                Order::Coordinate => {
                    let contig = usize::try_from(reference).map_or("*", |r| names[r].as_str());
                    format!("{contig}:{start}")
                }
            };
            return Err(Failure::malformed(format!(
                "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. \
                 Sort order is {}. Offending records are at [{}] and [{}]",
                self.path,
                self.order.name(),
                key(self.reference, self.start, &self.name),
                key(reference, start, name)
            )));
        }
        self.started = true;
        self.reference = reference;
        self.start = start;
        if self.order == Order::Queryname {
            self.name.clear();
            self.name.extend_from_slice(name);
        }
        Ok(())
    }
}

/// `NO_SUCH_INDEX`.
const NONE: i64 = i64::MAX;

/// One of Picard's cursors over the sorted duplicate indexes.
struct Cursor<'a> {
    stream: ends::IndexStream<'a>,
    next: i64,
}

impl<'a> Cursor<'a> {
    fn new(set: &'a ends::IndexSet) -> Self {
        let mut stream = set.stream();
        let next = stream.pull().unwrap_or(NONE);
        Self { stream, next }
    }

    /// `nextIndexIfNeeded`.
    fn advance(&mut self, coordinate: bool, index: i64, name: &[u8], last: &Option<Vec<u8>>) {
        if index > self.next && (coordinate || last.as_deref() != Some(name)) {
            self.next = self.stream.pull().unwrap_or(NONE);
        }
    }
}

struct SecondPass<'a> {
    options: &'a Options,
    coordinate: bool,
    reference_lengths: Vec<i32>,
    reference_names: Vec<String>,
    libraries: BTreeMap<String, metrics::Library>,
    library_of_group: HashMap<Vec<u8>, String>,
    duplicates: Cursor<'a>,
    optical: Option<Cursor<'a>>,
    representatives: std::slice::Iter<'a, Representative>,
    representative: Option<Representative>,
    duplicate_name: Option<Vec<u8>>,
    representative_name: Option<Vec<u8>>,
    /// The allocation of the last record's tags.
    tag_buffer: Vec<(i16, record::Entry<'static>)>,
    chained: Option<HashMap<Option<String>, String>>,
    index: i64,
    buffer: Vec<u8>,
    writer: write::BamWriter,
    check_order: Option<OrderCheck>,
}

impl<'a> SecondPass<'a> {
    fn new(
        options: &'a Options,
        header: &'a Header,
        order: Order,
        marks: &'a Marks,
        chained: Option<HashMap<Option<String>, String>>,
        writer: write::BamWriter,
    ) -> Result<Self, Failure> {
        let mut libraries = BTreeMap::new();
        let mut library_of_group = HashMap::new();
        for rg in &header.read_groups {
            let library = Header::library(rg).to_owned();
            library_of_group.insert(header::bytes(&rg.id), library.clone());
            libraries
                .entry(library)
                .or_insert_with(metrics::Library::default);
        }
        let index_optical =
            options.remove_sequencing_duplicates || options.tagging != Tagging::DontTag;
        let mut representatives = marks.representatives.iter();
        let representative = if options.tag_sets {
            representatives.next().copied()
        } else {
            None
        };
        Ok(Self {
            options,
            coordinate: order == Order::Coordinate,
            reference_lengths: header.sequences.iter().map(|s| s.length).collect(),
            reference_names: header.sequences.iter().map(|s| s.name.clone()).collect(),
            libraries,
            library_of_group,
            duplicates: Cursor::new(&marks.duplicates),
            optical: index_optical.then(|| Cursor::new(&marks.optical)),
            representatives,
            representative,
            duplicate_name: None,
            representative_name: None,
            tag_buffer: Vec::new(),
            chained,
            index: 0,
            buffer: Vec::with_capacity(1 << 16),
            writer,
            check_order: None,
        })
    }

    fn add(&mut self, data: &[u8], renamed: Option<&Renamed>) -> Result<bool, Failure> {
        let record = Record::parse(data)?;
        let name = record.name();
        let mut flags = record.flags();
        let mut tags = Tags::read_into(record.aux(), std::mem::take(&mut self.tag_buffer))?;
        // Whether HTSJDK writes the optional fields again (any change to
        // them does), or copies the record's bytes.
        let mut changed = false;
        if let Some(new) = renamed {
            for (tag, ids) in [(TAG_RG, &new.groups), (TAG_PG, &new.programs)] {
                if let Some(ids) = ids
                    && let Some(old) = tags.text(tag)?
                {
                    let value = merge::renamed_tag(ids, old);
                    tags.set(tag, value);
                    changed = true;
                }
            }
        }
        let library = tags
            .text(TAG_RG)?
            .and_then(|g| self.library_of_group.get(g))
            .map_or(UNKNOWN_LIBRARY, String::as_str);
        let counts = match self.libraries.get_mut(library) {
            Some(c) => c,
            None => self.libraries.entry(library.to_owned()).or_default(),
        };
        counts.add_read(flags);

        let index = self.index;
        let coordinate = self.coordinate;
        self.duplicates
            .advance(coordinate, index, name, &self.duplicate_name);
        let duplicate = index == self.duplicates.next
            || (!coordinate
                && index > self.duplicates.next
                && self.duplicate_name.as_deref() == Some(name));
        if duplicate {
            flags |= FLAG_DUPLICATE;
            counts.add_duplicate(flags);
        } else {
            flags &= !FLAG_DUPLICATE;
        }
        let mut optical = false;
        if let Some(cursor) = &mut self.optical {
            cursor.advance(coordinate, index, name, &self.duplicate_name);
            optical = (!coordinate
                && index > cursor.next
                && self.duplicate_name.as_deref() == Some(name))
                || index == cursor.next;
        }

        if self.options.clear_dt {
            tags.set(TAG_DT, None);
            changed = true;
        }
        if self.options.tagging != Tagging::DontTag && duplicate {
            if optical {
                tags.set(TAG_DT, Some(Value::text(b"SQ")));
                changed = true;
            } else if self.options.tagging == Tagging::All {
                tags.set(TAG_DT, Some(Value::text(b"LB")));
                changed = true;
            }
        }
        if self.options.tag_sets {
            changed |= self.tag_set(flags, index, name, &mut tags);
        }
        if duplicate {
            self.duplicate_name = Some(name.to_vec());
        }
        self.index += 1;
        if (self.options.remove_duplicates && duplicate)
            || (self.options.remove_sequencing_duplicates && optical)
        {
            self.tag_buffer = tags.recycle();
            return Ok(true);
        }
        if let Some(chained) = &self.chained
            && self.options.add_pg_tag
        {
            let current = tags.text(TAG_PG)?.map(latin1);
            let replacement = chained
                .get(&current)
                .map(|id| Value::text(&header::bytes(id)));
            tags.set(TAG_PG, replacement);
            changed = true;
        }
        if let Some(check) = &mut self.check_order {
            check.next(&record, &self.reference_names)?;
        }
        self.buffer.clear();
        let changed_tags = if changed { Some(&mut tags) } else { None };
        record::encode(
            &record,
            flags,
            changed_tags,
            &self.reference_lengths,
            &mut self.buffer,
        )?;
        self.tag_buffer = tags.recycle();
        self.writer.write(&self.buffer)?;
        Ok(true)
    }

    /// The `DS` and `DI` tags of a read in a duplicate set; true if set.
    fn tag_set(&mut self, flags: u16, index: i64, name: &[u8], tags: &mut Tags) -> bool {
        let Some(mut current) = self.representative else {
            return false;
        };
        let need_next = index > i64::from(current.read)
            && (self.coordinate || self.representative_name.as_deref() != Some(name));
        if need_next && let Some(next) = self.representatives.next() {
            current = *next;
            self.representative = Some(current);
        }
        let in_set = index == i64::from(current.read)
            || (!self.coordinate
                && index > i64::from(current.read)
                && self.representative_name.as_deref() == Some(name));
        if in_set && flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY | FLAG_UNMAPPED) == 0 {
            tags.set(
                TAG_DI,
                Some(Value::Integer(i64::from(current.representative))),
            );
            tags.set(TAG_DS, Some(Value::Integer(i64::from(current.size))));
            self.representative_name = Some(name.to_vec());
            return true;
        }
        false
    }
}
