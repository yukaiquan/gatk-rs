use crate::Failure;
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Interval {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    whole_contig: bool,
}
impl Interval {
    pub fn parse(text: &str) -> Result<Self, Failure> {
        let fail = || {
            Failure::from(
                "supported interval syntax is contig or contig:start-end with positive decimal coordinates",
            )
        };
        if !text.contains(':') {
            if text.is_empty()
                || text.contains(['/', '\\'])
                || text.chars().any(char::is_whitespace)
            {
                return Err(fail());
            }
            return Ok(Self {
                contig: text.into(),
                start: 1,
                end: i32::MAX,
                whole_contig: true,
            });
        }
        let (contig, range) = text.split_once(':').ok_or_else(fail)?;
        let (start, end) = range.split_once('-').ok_or_else(fail)?;
        if contig.is_empty()
            || contig.contains(['/', '\\', ':'])
            || !start.bytes().all(|x| x.is_ascii_digit())
            || !end.bytes().all(|x| x.is_ascii_digit())
        {
            return Err(fail());
        }
        let start: i32 = start.parse().map_err(|_| fail())?;
        let end: i32 = end.parse().map_err(|_| fail())?;
        if start < 1 || end < start {
            return Err(fail());
        }
        Ok(Self {
            contig: contig.into(),
            start,
            end,
            whole_contig: false,
        })
    }
    pub fn validate(&self, dictionary: &HashMap<String, i32>) -> Result<(), Failure> {
        let length = dictionary
            .get(&self.contig)
            .ok_or("interval contig absent from VCF dictionary")?;
        if !self.whole_contig && self.end > *length {
            return Err("interval exceeds contig length".into());
        }
        Ok(())
    }
    #[cfg(test)]
    pub fn overlaps(&self, contig: &str, start: i32, end: i32) -> bool {
        self.contig == contig && start <= self.end && end >= self.start
    }
}

/// Union of closed intervals, normalized per contig before record traversal.
#[derive(Debug, Clone)]
pub struct IntervalSet {
    intersection_groups: Option<Vec<Vec<Interval>>>,
    padding: i32,
    exclusions: Vec<Interval>,
    exclusion_padding: i32,
    originals: Vec<Interval>,
    regions: HashMap<String, Vec<Interval>>,
}
impl IntervalSet {
    pub fn new(intervals: Vec<Interval>) -> Self {
        let originals = intervals.clone();
        let mut regions: HashMap<String, Vec<Interval>> = HashMap::new();
        for interval in intervals {
            regions
                .entry(interval.contig.clone())
                .or_default()
                .push(interval);
        }
        for entries in regions.values_mut() {
            entries.sort_by_key(|i| (i.start, i.end));
            let mut merged: Vec<Interval> = Vec::new();
            for interval in entries.drain(..) {
                if let Some(last) = merged.last_mut()
                    && interval.start <= last.end.saturating_add(1)
                {
                    last.end = last.end.max(interval.end);
                } else {
                    merged.push(interval);
                }
            }
            *entries = merged;
        }
        Self {
            intersection_groups: None,
            padding: 0,
            exclusions: Vec::new(),
            exclusion_padding: 0,
            originals,
            regions,
        }
    }
    pub fn with_intersection(mut self, groups: Vec<Vec<Interval>>, enabled: bool) -> Self {
        if enabled {
            self.intersection_groups = Some(groups);
        }
        self
    }
    pub fn ranges(&self, contig: &str) -> impl Iterator<Item = (i32, i32)> {
        self.regions
            .get(contig)
            .into_iter()
            .flatten()
            .map(|i| (i.start, i.end))
    }
    pub fn with_padding(mut self, padding: i32) -> Self {
        self.padding = padding.max(0);
        self
    }
    pub fn with_exclusions(mut self, intervals: Vec<Interval>, padding: i32) -> Self {
        self.exclusions = intervals;
        self.exclusion_padding = padding.max(0);
        self
    }
    // Resolve subtraction on coordinates, not on whole variant records.
    pub fn resolve(&self, dictionary: &HashMap<String, i32>) -> Result<Self, Failure> {
        self.validate(dictionary)?;
        if let Some(groups) = &self.intersection_groups {
            let mut accumulated: Option<Self> = None;
            for group in groups.iter().filter(|g| !g.is_empty()) {
                // Upstream intersects raw lists before sorting. Restrict this
                // slice to ordered, non-overlapping lists on one contig so
                // normalization cannot silently change upstream semantics.
                if group
                    .windows(2)
                    .any(|w| w[0].contig != w[1].contig || w[0].end >= w[1].start)
                {
                    return Err(
                        "intersection groups must be ordered, non-overlapping and on one contig"
                            .into(),
                    );
                }
                let current = Self::new(
                    group
                        .iter()
                        .map(|i| Interval {
                            contig: i.contig.clone(),
                            start: i.start.saturating_sub(self.padding).max(1),
                            end: i
                                .end
                                .saturating_add(self.padding)
                                .min(dictionary[&i.contig]),
                            whole_contig: false,
                        })
                        .collect(),
                );
                accumulated = Some(if let Some(previous) = accumulated {
                    let mut pieces = Vec::new();
                    for (contig, left) in &previous.regions {
                        let Some(right) = current.regions.get(contig) else {
                            continue;
                        };
                        let (mut a, mut b) = (0, 0);
                        while a < left.len() && b < right.len() {
                            let start = left[a].start.max(right[b].start);
                            let end = left[a].end.min(right[b].end);
                            if start <= end {
                                pieces.push(Interval {
                                    contig: contig.clone(),
                                    start,
                                    end,
                                    whole_contig: false,
                                });
                            }
                            if left[a].end < right[b].end {
                                a += 1;
                            } else {
                                b += 1;
                            }
                        }
                    }
                    if pieces.is_empty() {
                        return Err(Failure::cli(
                            "included intervals have an empty intersection",
                        ));
                    }
                    Self::new(pieces)
                } else {
                    current
                });
            }
            return accumulated
                .unwrap_or_else(|| Self::new(Vec::new()))
                .with_exclusions(self.exclusions.clone(), self.exclusion_padding)
                .resolve(dictionary);
        }
        let expand = |set: &Self| {
            Self::new(
                set.originals
                    .iter()
                    .map(|i| Interval {
                        contig: i.contig.clone(),
                        start: i.start.saturating_sub(set.padding).max(1),
                        end: i.end.saturating_add(set.padding).min(dictionary[&i.contig]),
                        whole_contig: false,
                    })
                    .collect(),
            )
        };
        // Materialize padding and whole-contig bounds even without exclusions.
        // Otherwise ranges() and overlaps() describe different coordinate sets.
        // Re-normalize after expansion: padding may join formerly separate cores.
        if self.exclusions.is_empty() {
            return Ok(expand(self));
        }
        let excluded = Self::new(self.exclusions.clone()).with_padding(self.exclusion_padding);
        excluded.validate(dictionary)?;
        let included = if self.originals.is_empty() {
            Self::new(
                dictionary
                    .iter()
                    .map(|(contig, &end)| Interval {
                        contig: contig.clone(),
                        start: 1,
                        end,
                        whole_contig: false,
                    })
                    .collect(),
            )
        } else {
            expand(self)
        };
        let excluded = expand(&excluded);
        let mut pieces = Vec::new();
        for (contig, ranges) in &included.regions {
            let cuts = excluded
                .regions
                .get(contig)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            for range in ranges {
                let mut cursor = i64::from(range.start);
                let end = i64::from(range.end);
                let first = cuts.partition_point(|c| c.end < range.start);
                for cut in &cuts[first..] {
                    if i64::from(cut.start) > end {
                        break;
                    }
                    if i64::from(cut.start) > cursor {
                        pieces.push(Interval {
                            contig: contig.clone(),
                            start: cursor as i32,
                            end: cut.start - 1,
                            whole_contig: false,
                        });
                    }
                    cursor = cursor.max(i64::from(cut.end) + 1);
                    if cursor > end {
                        break;
                    }
                }
                if cursor <= end {
                    pieces.push(Interval {
                        contig: contig.clone(),
                        start: cursor as i32,
                        end: range.end,
                        whole_contig: false,
                    });
                }
            }
        }
        if pieces.is_empty() {
            return Err(Failure::cli(
                "excluded intervals remove all selected territory",
            ));
        }
        Ok(Self::new(pieces))
    }
    pub fn validate(&self, dictionary: &HashMap<String, i32>) -> Result<(), Failure> {
        // Validate original members: a whole-contig union must not hide an
        // invalid explicit interval that was merged into it.
        for interval in &self.originals {
            interval.validate(dictionary)?;
            if dictionary[&interval.contig]
                .checked_add(self.padding)
                .is_none()
            {
                return Err(
                    "padding plus contig length exceeds supported signed coordinate range".into(),
                );
            }
        }
        Ok(())
    }
    pub fn overlaps(&self, contig: &str, start: i32, end: i32) -> bool {
        let Some(intervals) = self.regions.get(contig) else {
            return false;
        };
        // Non-overlapping sorted ranges have increasing ends. Inspect only the
        // first candidate that does not end before this record starts.
        let index = intervals.partition_point(|i| i.end.saturating_add(self.padding) < start);
        intervals
            .get(index)
            .is_some_and(|i| i.start.saturating_sub(self.padding).max(1) <= end)
    }
}

pub fn add_contig(line: &str, dictionary: &mut HashMap<String, i32>) -> Result<(), Failure> {
    let value = line
        .strip_prefix("##contig=<")
        .and_then(|s| s.strip_suffix('>'))
        .ok_or("unsupported contig header")?;
    if value.contains('"') {
        return Err("quoted contig metadata is not supported for interval scans".into());
    }
    let mut id = None;
    let mut length = None;
    for attribute in value.split(',') {
        if let Some(value) = attribute.strip_prefix("ID=")
            && id.replace(value).is_some()
        {
            return Err("duplicate contig ID attribute".into());
        }
        if let Some(value) = attribute.strip_prefix("length=")
            && length
                .replace(value.parse::<i32>().map_err(|_| "invalid contig length")?)
                .is_some()
        {
            return Err("duplicate contig length attribute".into());
        }
    }
    let id = id.filter(|s| !s.is_empty()).ok_or("missing contig ID")?;
    let length = length
        .filter(|n| *n > 0)
        .ok_or("interval scans require positive contig lengths")?;
    if dictionary.insert(id.into(), length).is_some() {
        return Err("duplicate contig definition".into());
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn resolved_window_geometry_is_materialized_and_idempotent() {
        let d = HashMap::from([("b".to_owned(), 100), ("a".to_owned(), 50)]);
        let set = IntervalSet::new(
            ["b:14-14", "a", "b:10-10"]
                .iter()
                .map(|s| Interval::parse(s).unwrap())
                .collect(),
        )
        .with_padding(2)
        .resolve(&d)
        .unwrap();
        assert_eq!(set.ranges("b").collect::<Vec<_>>(), [(8, 16)]);
        assert_eq!(set.ranges("a").collect::<Vec<_>>(), [(1, 50)]);
        assert!(!set.overlaps("a", 51, 51));
        assert!(set.ranges("absent").next().is_none());
        let again = set.resolve(&d).unwrap();
        assert_eq!(again.ranges("b").collect::<Vec<_>>(), [(8, 16)]);
        assert_eq!(again.ranges("a").collect::<Vec<_>>(), [(1, 50)]);
    }
    #[test]
    fn resolved_windows_match_integer_membership() {
        let d = HashMap::from([("x".to_owned(), 20), ("y".to_owned(), 12)]);
        for a in 1..=20 {
            for b in 1..=20 {
                for pad in [0, 1, 3, 20] {
                    let s = IntervalSet::new(
                        [format!("x:{b}-{b}"), format!("x:{a}-{a}"), "y".into()]
                            .iter()
                            .map(|s| Interval::parse(s).unwrap())
                            .collect(),
                    )
                    .with_padding(pad)
                    .resolve(&d)
                    .unwrap();
                    let ranges: Vec<_> = s.ranges("x").collect();
                    assert!(ranges.windows(2).all(|w| w[0].1 + 1 < w[1].0));
                    for n in 1i32..=21 {
                        let expected = n <= 20 && ((n - a).abs() <= pad || (n - b).abs() <= pad);
                        assert_eq!(ranges.iter().any(|&(l, r)| l <= n && n <= r), expected);
                        assert_eq!(s.overlaps("x", n, n), expected);
                    }
                    assert_eq!(s.ranges("y").collect::<Vec<_>>(), [(1, 12)]);
                }
            }
        }
    }
    #[test]
    fn coordinate_limits_retain_strict_refusal() {
        let d = HashMap::from([("x".to_owned(), i32::MAX)]);
        let make = |text| IntervalSet::new(vec![Interval::parse(text).unwrap()]);
        let s = make("x:2147483647-2147483647").resolve(&d).unwrap();
        assert_eq!(s.ranges("x").collect::<Vec<_>>(), [(i32::MAX, i32::MAX)]);
        assert!(make("x:1-1").with_padding(1).resolve(&d).is_err());
        assert!(Interval::parse("x:2147483648-2147483648").is_err());
        assert!(Interval::parse("x:0-1").is_err());
        assert!(Interval::parse("x:3-2").is_err());
        assert!(make("missing").resolve(&d).is_err());
        let short = HashMap::from([("x".to_owned(), 10)]);
        // Reject bad cores before padding/clipping could conceal them.
        assert!(make("x:9-11").with_padding(2).resolve(&short).is_err());
    }
    #[test]
    fn exclusion_matches_per_base_subtraction() {
        let dictionary = HashMap::from([("1".to_owned(), 30), ("2".to_owned(), 30)]);
        for include in [vec![], vec!["1:5-15", "1:20-25", "2:3-8"]] {
            for pad in [0, 2] {
                for exclusion_pad in [0, 2] {
                    let intervals: Vec<_> = include
                        .iter()
                        .map(|s| Interval::parse(s).unwrap())
                        .collect();
                    let excluded: Vec<_> = ["1:10-12", "1:12-18", "2:1-3"]
                        .iter()
                        .map(|s| Interval::parse(s).unwrap())
                        .collect();
                    let resolved = IntervalSet::new(intervals.clone())
                        .with_padding(pad)
                        .with_exclusions(excluded.clone(), exclusion_pad)
                        .resolve(&dictionary)
                        .unwrap();
                    for contig in ["1", "2"] {
                        for start in 1..=30 {
                            for end in start..=30 {
                                let expected = (start..=end).any(|p| {
                                    (intervals.is_empty()
                                        || intervals.iter().any(|i| {
                                            i.contig == contig
                                                && p >= (i.start - pad).max(1)
                                                && p <= (i.end + pad).min(30)
                                        }))
                                        && !excluded.iter().any(|i| {
                                            i.contig == contig
                                                && p >= (i.start - exclusion_pad).max(1)
                                                && p <= (i.end + exclusion_pad).min(30)
                                        })
                                });
                                assert_eq!(resolved.overlaps(contig, start, end), expected);
                            }
                        }
                    }
                }
            }
        }
    }
    #[test]
    fn exclusion_empty_and_max_coordinate() {
        let dictionary = HashMap::from([("1".to_owned(), i32::MAX)]);
        let set = IntervalSet::new(vec![Interval::parse("1:2147483645-2147483647").unwrap()])
            .with_exclusions(vec![Interval::parse("1:2147483647-2147483647").unwrap()], 0)
            .resolve(&dictionary)
            .unwrap();
        assert!(set.overlaps("1", i32::MAX - 1, i32::MAX));
        assert!(!set.overlaps("1", i32::MAX, i32::MAX));
        let all = IntervalSet::new(vec![]).with_exclusions(vec![Interval::parse("1").unwrap()], 0);
        assert_eq!(all.resolve(&dictionary).unwrap_err().code, 1);
        assert!(
            all.with_exclusions(vec![Interval::parse("2").unwrap()], 0)
                .resolve(&dictionary)
                .is_err()
        );
    }
    #[test]
    fn closed_overlap_and_invalid_syntax() {
        let i = Interval::parse("1:20-30").unwrap();
        assert!(i.overlaps("1", 10, 20));
        assert!(i.overlaps("1", 30, 40));
        assert!(!i.overlaps("1", 31, 40));
        assert!(!i.overlaps("2", 20, 30));
        for s in ["1:20", "1:0-5", "1:20-10", "1:1-2147483648", "1:1,000-2000"] {
            assert!(Interval::parse(s).is_err());
        }
    }
    #[test]
    fn dictionary_validation() {
        let mut d = HashMap::new();
        add_contig("##contig=<ID=1,length=100>", &mut d).unwrap();
        assert!(Interval::parse("1:1-100").unwrap().validate(&d).is_ok());
        assert!(Interval::parse("2:1-2").unwrap().validate(&d).is_err());
        assert!(Interval::parse("1:1-101").unwrap().validate(&d).is_err());
        assert!(add_contig("##contig=<ID=1,length=100>", &mut d).is_err());
    }
    #[test]
    fn union_deduplicates_ranges_not_records() {
        let set = IntervalSet::new(
            ["1:20-20", "1:24-24", "1:20-20", "2:10-10"]
                .into_iter()
                .map(|s| Interval::parse(s).unwrap())
                .collect(),
        );
        assert!(set.overlaps("1", 20, 24));
        assert!(!set.overlaps("1", 21, 23));
        assert!(set.overlaps("2", 10, 10));
        assert!(!set.overlaps("3", 10, 10));
    }
    #[test]
    fn intersection_matches_coordinate_membership() {
        let dictionary = HashMap::from([("1".to_string(), 100)]);
        for a in 1..12 {
            for b in 1..12 {
                let groups = vec![
                    vec![Interval::parse(&format!("1:{a}-{}", a + 3)).unwrap()],
                    vec![Interval::parse(&format!("1:{b}-{}", b + 4)).unwrap()],
                ];
                let result = IntervalSet::new(groups.iter().flatten().cloned().collect())
                    .with_intersection(groups, true)
                    .with_padding(2)
                    .resolve(&dictionary);
                let expected: Vec<_> = (1..30)
                    .filter(|&p| {
                        p >= (a - 2).max(1) && p <= a + 5 && p >= (b - 2).max(1) && p <= b + 6
                    })
                    .collect();
                if expected.is_empty() {
                    assert!(result.is_err());
                } else {
                    let set = result.unwrap();
                    for p in 1..30 {
                        assert_eq!(set.overlaps("1", p, p), expected.contains(&p));
                    }
                }
            }
        }
    }

    #[test]
    fn normalization_matches_naive_union() {
        let input = [
            "1:20-30", "1:5-10", "1:10-20", "1:50-60", "1:45-49", "2:1-5",
        ];
        let original: Vec<_> = input.iter().map(|s| Interval::parse(s).unwrap()).collect();
        let set = IntervalSet::new(input.iter().map(|s| Interval::parse(s).unwrap()).collect());
        for contig in ["1", "2", "3"] {
            for start in 1..=70 {
                for end in start..=70 {
                    assert_eq!(
                        set.overlaps(contig, start, end),
                        original.iter().any(|i| i.overlaps(contig, start, end))
                    );
                }
            }
        }
    }
    #[test]
    fn padding_union_negative_and_overflow() {
        let make = |pad| {
            IntervalSet::new(vec![
                Interval::parse("1:9-9").unwrap(),
                Interval::parse("1:11-11").unwrap(),
            ])
            .with_padding(pad)
        };
        assert!(make(1).overlaps("1", 10, 10));
        assert!(!make(0).overlaps("1", 10, 10));
        assert!(!make(-1).overlaps("1", 10, 10));
        let mut d = HashMap::new();
        d.insert("1".into(), 100);
        assert!(make(1000).validate(&d).is_ok());
        assert!(make(i32::MAX).validate(&d).is_err());
    }
    #[test]
    fn whole_contig_does_not_hide_invalid_member() {
        let mut d = HashMap::new();
        d.insert("1".into(), 100);
        let whole = IntervalSet::new(vec![Interval::parse("1").unwrap()]);
        assert!(whole.validate(&d).is_ok());
        assert!(whole.overlaps("1", 1, 100));
        let invalid = IntervalSet::new(vec![
            Interval::parse("1").unwrap(),
            Interval::parse("1:90-101").unwrap(),
        ]);
        assert!(invalid.validate(&d).is_err());
    }
}

/// Local BED3–BED6 only; no compressed files or block interpretation.
pub fn from_argument(value: &str) -> Result<Vec<Interval>, Failure> {
    if value.ends_with(".interval_list") {
        let file = std::fs::File::open(value)
            .map_err(|e| format!("cannot read interval_list {value}: {e}"))?;
        let result = parse_interval_list(file)?;
        if result.is_empty() {
            eprintln!("INFO: empty interval_list adds no intervals");
        }
        return Ok(result);
    }
    if value.ends_with(".bed") {
        let file =
            std::fs::File::open(value).map_err(|e| format!("cannot read BED {value}: {e}"))?;
        let result = parse_bed(file)?;
        if result.is_empty() {
            eprintln!("INFO: empty BED adds no intervals");
        }
        return Ok(result);
    }
    if std::path::Path::new(value).is_file()
        || value.ends_with(".bed.gz")
        || value.ends_with(".interval_list.gz")
        || value.ends_with(".list")
    {
        return Err("only local uncompressed .bed and .interval_list files are supported".into());
    }
    Ok(vec![Interval::parse(value)?])
}

fn parse_bed<R: std::io::Read>(reader: R) -> Result<Vec<Interval>, Failure> {
    use std::io::Read;
    const MAX_BYTES: u64 = 8 * 1024 * 1024;
    let mut data = Vec::new();
    reader
        .take(MAX_BYTES + 1)
        .read_to_end(&mut data)
        .map_err(|e| e.to_string())?;
    if data.len() as u64 > MAX_BYTES {
        return Err("BED exceeds supported 8 MiB limit".into());
    }
    let text =
        std::str::from_utf8(&data).map_err(|_| Failure::from("BED must be uncompressed UTF-8"))?;
    let mut intervals = Vec::new();
    for (number, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let fields: Vec<_> = line.split_whitespace().collect();
        if !(3..=6).contains(&fields.len()) {
            return Err(format!("BED line {}: only BED3–BED6 is supported", number + 1).into());
        }
        let start = fields[1]
            .parse::<i64>()
            .map_err(|_| Failure::malformed(format!("BED line {}: invalid start", number + 1)))?;
        let end = fields[2]
            .parse::<i64>()
            .map_err(|_| Failure::malformed(format!("BED line {}: invalid end", number + 1)))?;
        if start < 0 || end <= start || end > i32::MAX as i64 {
            return Err(format!(
                "BED line {}: invalid or unsupported coordinate range",
                number + 1
            )
            .into());
        }
        intervals.push(Interval {
            contig: fields[0].into(),
            start: (start + 1) as i32,
            end: end as i32,
            whole_contig: false,
        });
        if intervals.len() > 100_000 {
            return Err("BED exceeds supported 100000 interval limit".into());
        }
    }
    Ok(intervals)
}

#[cfg(test)]
mod bed_tests {
    use super::*;
    #[test]
    fn conversion_comments_crlf_and_empty() {
        let regions =
            parse_bed(b"# hi\r\ntrack name=t\r\n1\t9\t10\tname\t0\t+\r\n".as_slice()).unwrap();
        assert_eq!((regions[0].start, regions[0].end), (10, 10));
        assert!(
            parse_bed(b"# only comments\n".as_slice())
                .unwrap()
                .is_empty()
        );
    }
    #[test]
    fn invalid_ranges_and_unsupported_columns() {
        for data in [
            "1\t-1\t10",
            "1\t10\t10",
            "1\t20\t10",
            "1\t0\t2147483648",
            "1\t0\t10\tx\t0\t+\t0",
        ] {
            assert_eq!(parse_bed(data.as_bytes()).unwrap_err().code, 2);
        }
        assert_eq!(parse_bed(b"1\tx\t10".as_slice()).unwrap_err().code, 3);
    }
}

// Explicit canonical SAM-header/five-column subset; no lenient row dropping.
fn parse_interval_list<R: std::io::Read>(reader: R) -> Result<Vec<Interval>, Failure> {
    use std::io::Read;
    let mut data = Vec::new();
    reader
        .take(8 * 1024 * 1024 + 1)
        .read_to_end(&mut data)
        .map_err(|e| e.to_string())?;
    if data.len() > 8 * 1024 * 1024 {
        return Err("interval_list exceeds supported 8 MiB limit".into());
    }
    let text = std::str::from_utf8(&data)
        .map_err(|_| Failure::from("interval_list requires uncompressed UTF-8"))?;
    let mut dictionary = HashMap::new();
    let mut intervals = Vec::new();
    let mut records_started = false;
    for line in text.lines() {
        if line.is_empty() {
            return Err(Failure::malformed(
                "blank interval_list lines are unsupported",
            ));
        }
        if line.starts_with('@') {
            if records_started {
                return Err(Failure::malformed("interval_list header after records"));
            }
            let mut fields = line.split('\t');
            let kind = fields.next().expect("nonempty line");
            if kind == "@CO" {
                continue;
            }
            if !matches!(kind, "@HD" | "@SQ" | "@PG") {
                return Err("unsupported interval_list header record".into());
            }
            let mut tags = HashMap::new();
            for field in fields {
                let (key, value) = field
                    .split_once(':')
                    .ok_or("malformed interval_list header tag")?;
                if key.len() != 2
                    || !key.bytes().all(|b| b.is_ascii_alphanumeric())
                    || tags.insert(key, value).is_some()
                {
                    return Err(
                        "unsupported duplicate or malformed interval_list header tag".into(),
                    );
                }
            }
            if kind == "@SQ" {
                let name = tags
                    .get("SN")
                    .filter(|s| !s.is_empty())
                    .ok_or("SQ requires a sequence name")?;
                let length = tags
                    .get("LN")
                    .and_then(|s| s.parse::<i32>().ok())
                    .filter(|n| *n > 0)
                    .ok_or("SQ requires positive i32 length")?;
                if dictionary.insert((*name).to_owned(), length).is_some() {
                    return Err("duplicate interval_list sequence name".into());
                }
                if dictionary.len() > 100_000 {
                    return Err("interval_list exceeds 100000 sequence limit".into());
                }
            }
            continue;
        }
        records_started = true;
        let fields: Vec<_> = line.splitn(6, '\t').collect();
        if fields.len() != 5 || fields[4].is_empty() {
            return Err(Failure::malformed(
                "interval_list requires five nonempty-ending tab-separated columns",
            ));
        }
        let length = dictionary.get(fields[0]).ok_or(
            "interval_list contig missing from its own dictionary; refusing to drop the interval",
        )?;
        let start = fields[1]
            .parse::<i32>()
            .map_err(|_| Failure::malformed("invalid interval_list start"))?;
        let end = fields[2]
            .parse::<i32>()
            .map_err(|_| Failure::malformed("invalid interval_list end"))?;
        if start < 1 || end < start || end > *length || !matches!(fields[3], "+" | "-") {
            return Err("invalid interval_list range or strand".into());
        }
        intervals.push(Interval {
            contig: fields[0].to_owned(),
            start,
            end,
            whole_contig: false,
        });
        if intervals.len() > 100_000 {
            return Err("interval_list exceeds 100000 interval limit".into());
        }
    }
    if dictionary.is_empty() {
        return Err("interval_list requires a nonempty SQ dictionary".into());
    }
    Ok(intervals)
}
