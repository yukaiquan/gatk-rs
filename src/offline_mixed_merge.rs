//! Bounded offline single-sample gVCF merge. Not public source admission.
//! Only hash-locked artificial Caller inputs are exercised by the audit driver.
use crate::{
    mixed_ploidy_input::{Sample, project},
    reference_session::RecordWindow,
};
use std::collections::BTreeMap;
type Result<T> = std::result::Result<T, String>;
struct Row {
    pos: u64,
    end: u64,
    reference: String,
    alt: Option<String>,
    sample: Sample,
    values: BTreeMap<String, String>,
    info: BTreeMap<String, String>,
}
fn number(s: &str) -> Result<u32> {
    s.parse().map_err(|_| "invalid unsigned count".into())
}
fn nums(v: &[u32]) -> String {
    v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}
fn parse(
    text: &str,
    w: &RecordWindow,
    contig: &str,
    length: u64,
    start: u64,
    end: u64,
    profile: (&str, bool),
) -> Result<(String, Vec<Row>)> {
    let (expected_source, insertion) = profile;
    if text.len() > 1 << 20 {
        return Err("single input budget".into());
    }
    let mut name = None;
    let mut rows = Vec::new();
    let mut next = start;
    let mut source = 0;
    let mut dictionary = 0;
    let mut headers = 0;
    for line in text.lines() {
        if line.len() > 65536 {
            return Err("single line budget".into());
        }
        if line.starts_with('#') {
            headers += 1;
            if headers > 128 || !rows.is_empty() {
                return Err("header order/budget".into());
            }
            if line.starts_with("##source=") {
                if line != format!("##source={expected_source}") {
                    return Err("offline Caller source required".into());
                }
                source += 1;
            }
            if line.starts_with("##contig=") {
                if line != format!("##contig=<ID={contig},length={length}>") {
                    return Err("dictionary mismatch".into());
                }
                dictionary += 1;
            }
            if line.starts_with("#CHROM") {
                let f: Vec<_> = line.split('\t').collect();
                if name.is_some()
                    || f.len() != 10
                    || f[..9]
                        != [
                            "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                        ]
                {
                    return Err("single sample header".into());
                }
                if f[9].is_empty()
                    || !f[9]
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                {
                    return Err("sample name".into());
                }
                name = Some(f[9].to_owned());
            }
            continue;
        }
        if name.is_none() || rows.len() >= 64 {
            return Err("single record budget/header".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 10 || f[0] != contig || f[2] != "." || f[6] != "." {
            return Err("single record schema".into());
        }
        let pos: u64 = f[1].parse().map_err(|_| "POS")?;
        if pos != next {
            return Err("single coverage/order".into());
        }
        let mut info = BTreeMap::new();
        for item in f[7].split(';') {
            let (k, v) = item.split_once('=').ok_or("INFO shape")?;
            if ![
                "END",
                "DP",
                "MLEAC",
                "MLEAF",
                "BaseQRankSum",
                "MQRankSum",
                "ReadPosRankSum",
                "RAW_MQandDP",
                "ExcessHet",
            ]
            .contains(&k)
                || info.insert(k.to_owned(), v.to_owned()).is_some()
            {
                return Err("unsupported/duplicate INFO".into());
            }
        }
        let stop = info
            .get("END")
            .map(|v| v.parse::<u64>().map_err(|_| "END"))
            .transpose()?;
        w.validate(contig, pos, f[3].as_bytes(), stop)
            .map_err(|e| e.to_string())?;
        let alleles: Vec<_> = f[4].split(',').collect();
        let alt = if alleles == ["<NON_REF>"] {
            if f[3].len() != 1 || stop.is_none() || info.len() != 1 || f[5] != "." {
                return Err("reference block schema".into());
            }
            None
        } else {
            if alleles.len() != 2 || alleles[1] != "<NON_REF>" || stop.is_some() {
                return Err("one concrete event required".into());
            }
            let a = alleles[0];
            if !(f[3].len() == 1 && a.len() == 1 && a != f[3] && b"ACGT".contains(&a.as_bytes()[0])
                || (2..=9).contains(&f[3].len()) && a.len() == 1 && f[3].starts_with(a)
                || insertion
                    && f[3].len() == 1
                    && (2..=3).contains(&a.len())
                    && a.starts_with(f[3])
                    && a.bytes().all(|b| b"ACGT".contains(&b)))
            {
                return Err("unsupported event".into());
            }
            let q: f64 = f[5].parse().map_err(|_| "QUAL")?;
            if !q.is_finite() || q < 0.0 {
                return Err("QUAL range".into());
            }
            Some(a.to_owned())
        };
        let expected = if alt.is_none() {
            "GT:DP:GQ:MIN_DP:PL"
        } else {
            "GT:AD:DP:GQ:PL:SB"
        };
        if f[8] != expected {
            return Err("single FORMAT schema".into());
        }
        let s = Sample::parse(f[8], f[9], alleles.len() + 1).map_err(str::to_owned)?;
        let vals: Vec<_> = f[9].split(':').collect();
        if vals.len() != expected.split(':').count()
            || s.gt.iter().any(|x| x.is_none_or(|a| a == alleles.len()))
            || s.pl.is_none()
        {
            return Err("incomplete single evidence".into());
        }
        let values: BTreeMap<_, _> = expected
            .split(':')
            .zip(vals)
            .map(|(k, v)| (k.to_owned(), v.to_owned()))
            .collect();
        let dp = number(&values["DP"])?;
        let gq = number(&values["GQ"])?;
        if dp > 1_000_000
            || gq > 99
            || s.pl.as_ref().unwrap().iter().any(|&x| x > 1_000_000)
            || !s.pl.as_ref().unwrap().contains(&0)
        {
            return Err("single evidence budget".into());
        }
        if alt.is_none() {
            if s.gt.iter().any(|&x| x != Some(0)) || number(&values["MIN_DP"])? > dp {
                return Err("reference evidence".into());
            }
        } else {
            let ad = s.ad.as_ref().ok_or("variant AD required")?;
            if dp == 0
                || ad[1] == 0
                || ad
                    .iter()
                    .try_fold(0u32, |a, b| a.checked_add(*b))
                    .ok_or("AD overflow")?
                    != dp
                || number(info.get("DP").ok_or("variant INFO DP")?)? != dp
            {
                return Err("variant depth mismatch".into());
            }
            // Caller MLE fields are discarded, but malformed vectors must not
            // become silently acceptable merely because they are not transferred.
            for key in ["MLEAC", "MLEAF"] {
                if let Some(value) = info.get(key) {
                    let v = value
                        .split(',')
                        .map(|x| x.parse::<f64>().map_err(|_| "invalid Caller MLE vector"))
                        .collect::<std::result::Result<Vec<_>, _>>()?;
                    if v.len() != alleles.len()
                        || v.iter().any(|x| {
                            !x.is_finite()
                                || *x < 0.0
                                || if key == "MLEAF" {
                                    *x > 1.0
                                } else {
                                    *x > s.ploidy as f64 || x.fract() != 0.0
                                }
                        })
                    {
                        return Err("Caller MLE cardinality/range".into());
                    }
                }
            }
            crate::sample_strand_bias::from_columns(&f).map_err(str::to_owned)?;
        }
        let last = stop.unwrap_or(
            pos.checked_add(f[3].len() as u64 - 1)
                .ok_or("span overflow")?,
        );
        if last > end {
            return Err("span past window".into());
        }
        next = last.checked_add(1).ok_or("end overflow")?;
        rows.push(Row {
            pos,
            end: last,
            reference: f[3].to_owned(),
            alt,
            sample: s,
            values,
            info,
        });
    }
    if source != 1 || dictionary != 1 || rows.is_empty() || next != end + 1 {
        return Err("source/dictionary/incomplete coverage".into());
    }
    if rows
        .iter()
        .any(|r| r.sample.ploidy != rows[0].sample.ploidy)
    {
        return Err("ploidy changed".into());
    }
    Ok((name.ok_or("missing sample")?, rows))
}
/// A fully audited reference window plus its bases. Caller checks Session stability
/// before publishing. All inputs parse before any result is returned.
pub fn merge(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
) -> Result<String> {
    merge_with_sources(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        &["HaplotypeCaller"; 3],
    )
}
pub(crate) fn merge_with_sources(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::None),
    )
}
pub(crate) fn merge_deletion_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::Deletion(2)),
    )
}
pub(crate) fn merge_six_deletion_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    if sources
        .iter()
        .filter(|s| **s == "gatk-rust-absolute-six-deletion-development-v1")
        .count()
        != 1
        || sources
            .iter()
            .filter(|s| **s == "gatk-rust-absolute-six-reference-development-v1")
            .count()
            != 1
    {
        return Err("one verified deletion and one reference source required".into());
    }
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::Deletion(6)),
    )
}
pub(crate) fn merge_six_insertion_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    for marker in [
        "gatk-rust-absolute-six-insertion-development-v1",
        "gatk-rust-absolute-six-reference-development-v1",
    ] {
        if sources.iter().filter(|s| **s == marker).count() != 1 {
            return Err("one verified insertion and reference source required".into());
        }
    }
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::Insertion),
    )
}
pub(crate) fn merge_six_deletion_overlap(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::DeletionOverlap),
    )
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum Pair {
    None,
    Deletion(usize),
    DeletionOverlap,
    Insertion,
    Snp,
    HexaploidSnp,
    TwoSnps,
    EmptyTrio,
    DosageTrio,
    Distinct,
}
pub(crate) fn merge_absolute_snp_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::Snp),
    )
}
pub(crate) fn merge_absolute_hexaploid_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::HexaploidSnp),
    )
}
pub(crate) fn merge_absolute_two_snp_pair(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::TwoSnps),
    )
}
pub(crate) fn merge_absolute_empty_trio(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::EmptyTrio),
    )
}
pub(crate) fn merge_absolute_dosage_trio(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    sources: &[&str],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (sources, Pair::DosageTrio),
    )
}
pub(crate) fn merge_distinct_replayed(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
) -> Result<String> {
    merge_profile(
        texts,
        w,
        contig,
        length,
        interval,
        bases,
        (&["gatk-rust-isolated-snp-development"; 2], Pair::Distinct),
    )
}
fn merge_profile(
    texts: &[String],
    w: &RecordWindow,
    contig: &str,
    length: u64,
    interval: (u64, u64),
    bases: &[u8],
    profile: (&[&str], Pair),
) -> Result<String> {
    let (sources, kind) = profile;
    let pair = kind != Pair::None;
    let (start, end) = interval;
    if end == u64::MAX {
        return Err("window overflow".into());
    }
    if texts.len()
        != if pair && !matches!(kind, Pair::EmptyTrio | Pair::DosageTrio) {
            2
        } else {
            3
        }
        || sources.len() != texts.len()
        || start == 0
        || end < start
        || end - start >= 4096
        || bases.len() as u64 != end - start + 1
    {
        return Err("offline merge budget".into());
    }
    w.validate(contig, start, bases, None)
        .map_err(|e| e.to_string())?;
    let replay = sources.iter().all(|s| *s != "HaplotypeCaller");
    let mut inputs = texts
        .iter()
        .zip(sources)
        .map(|(t, source)| {
            parse(
                t,
                w,
                contig,
                length,
                start,
                end,
                (source, kind == Pair::Insertion),
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let distinct_order = if kind == Pair::Distinct {
        let mut events = Vec::new();
        for (_, rs) in &inputs {
            if rs.iter().any(|r| r.sample.ploidy != 2) {
                return Err("distinct replay requires diploid samples".into());
            }
            let vs = rs.iter().filter(|r| r.alt.is_some()).collect::<Vec<_>>();
            if vs.len() != 1 || vs[0].reference.len() != 1 || vs[0].alt.as_ref().unwrap().len() != 1
            {
                return Err("one simple SNP per contributor required".into());
            }
            events.push(vs[0]);
        }
        if events[0].pos != events[1].pos
            || events[0].reference != events[1].reference
            || events[0].alt == events[1].alt
        {
            return Err("distinct SNPs must share one reference position".into());
        }
        // Same-start pending contexts close in reverse arrival order (existing native distinct contract).
        Some(vec![
            events[1].alt.clone().unwrap(),
            events[0].alt.clone().unwrap(),
        ])
    } else {
        None
    };
    if kind == Pair::DeletionOverlap {
        let mut deletion = None;
        let mut snp = None;
        for ((_, rs), source) in inputs.iter().zip(sources) {
            if rs.iter().any(|r| r.sample.ploidy != 6) {
                return Err("overlap requires six-ploid products".into());
            }
            let variants = rs.iter().filter(|r| r.alt.is_some()).collect::<Vec<_>>();
            if variants.len() != 1 {
                return Err("one event per overlap product required".into());
            }
            let v = variants[0];
            match *source {
                "gatk-rust-absolute-six-deletion-development-v1"
                    if deletion.is_none()
                        && (2..=3).contains(&v.reference.len())
                        && v.alt
                            .as_ref()
                            .is_some_and(|a| a.len() == 1 && v.reference.starts_with(a)) =>
                {
                    deletion = Some(v)
                }
                "gatk-rust-absolute-hexaploid-snp-development-v1"
                    if snp.is_none()
                        && v.reference.len() == 1
                        && v.alt.as_ref().is_some_and(|a| a.len() == 1) =>
                {
                    snp = Some(v)
                }
                _ => return Err("one genuine deletion and one genuine SNP product required".into()),
            }
        }
        let (d, s) = deletion.zip(snp).ok_or("missing overlap roles")?;
        if !terminal_deletion_overlap(
            d.pos,
            d.end,
            d.reference.as_bytes(),
            s.pos,
            s.reference.as_bytes(),
        ) {
            return Err(
                "SNP must occupy the terminal base of a verified one/two-base deletion".into(),
            );
        }
    }
    if pair && !matches!(kind, Pair::Distinct | Pair::DeletionOverlap) {
        let variants: Vec<_> = inputs
            .iter()
            .flat_map(|(_, rs)| rs)
            .filter(|r| r.alt.is_some())
            .collect();
        if inputs.iter().zip(sources).any(|((_, rs), source)| {
            let expected = match (kind, *source) {
                (
                    Pair::TwoSnps | Pair::EmptyTrio | Pair::DosageTrio,
                    "gatk-rust-absolute-hexaploid-two-snp-development-v1"
                    | "gatk-rust-absolute-six-reference-development-v1",
                ) => 6,
                (Pair::EmptyTrio, "gatk-rust-absolute-empty-six-development-v1") => 6,
                (Pair::DosageTrio, "gatk-rust-absolute-hexaploid-two-dosage-development-v1") => 6,
                (Pair::Snp, "gatk-rust-absolute-snp-development-v1") => 2,
                (Pair::Snp | Pair::HexaploidSnp, "gatk-rust-absolute-reference-development-v1") => {
                    2
                }
                (
                    Pair::HexaploidSnp,
                    "gatk-rust-absolute-hexaploid-snp-development-v1"
                    | "gatk-rust-absolute-six-reference-development-v1",
                ) => 6,
                (
                    Pair::Insertion,
                    "gatk-rust-absolute-six-insertion-development-v1"
                    | "gatk-rust-absolute-six-reference-development-v1",
                ) => 6,
                (
                    Pair::Deletion(6),
                    "gatk-rust-absolute-six-deletion-development-v1"
                    | "gatk-rust-absolute-six-reference-development-v1",
                ) => 6,
                (
                    Pair::Deletion(2),
                    "gatk-rust-single-deletion-development"
                    | "gatk-rust-reference-only-development",
                ) => 2,
                _ => return true,
            };
            rs.iter().any(|r| r.sample.ploidy != expected)
        }) || variants.len()
            != if kind == Pair::DosageTrio {
                4
            } else if matches!(kind, Pair::TwoSnps | Pair::EmptyTrio) {
                2
            } else {
                1
            }
            || variants.iter().any(|r| {
                let reference_length_ok = if kind == Pair::Deletion(6) {
                    (2..=3).contains(&r.reference.len())
                } else {
                    r.reference.len()
                        == if matches!(
                            kind,
                            Pair::Insertion
                                | Pair::Snp
                                | Pair::HexaploidSnp
                                | Pair::TwoSnps
                                | Pair::EmptyTrio
                                | Pair::DosageTrio
                        ) {
                            1
                        } else {
                            2
                        }
                };
                !reference_length_ok
                    || r.alt.as_ref().is_none_or(|a| {
                        if kind == Pair::Insertion {
                            !(2..=3).contains(&a.len())
                        } else {
                            a.len() != 1
                        }
                    })
            })
        {
            return Err(if kind == Pair::EmptyTrio {
                "two six-ploid SNPs, covered reference and empty sample required"
            } else if kind == Pair::TwoSnps {
                "two six-ploid SNPs plus validated reference required"
            } else if kind == Pair::HexaploidSnp {
                "one six-ploid SNP plus validated reference required"
            } else if kind == Pair::Snp {
                "one diploid SNP plus reference required"
            } else if kind == Pair::Insertion {
                "one six-ploid single insertion plus reference required"
            } else if kind == Pair::Deletion(6) {
                "one six-ploid single deletion plus reference required"
            } else {
                "one diploid single deletion plus reference required"
            }
            .into());
        }
        if kind == Pair::EmptyTrio {
            for marker in [
                "gatk-rust-absolute-empty-six-development-v1",
                "gatk-rust-absolute-six-reference-development-v1",
                "gatk-rust-absolute-hexaploid-two-snp-development-v1",
            ] {
                if sources.iter().filter(|s| **s == marker).count() != 1 {
                    return Err("trio role sources must be unique".into());
                }
            }
            let empty = &inputs[sources
                .iter()
                .position(|s| *s == "gatk-rust-absolute-empty-six-development-v1")
                .unwrap()]
            .1;
            if empty.len() != 1
                || empty[0].pos != start
                || empty[0].end != end
                || empty[0].alt.is_some()
                || ["DP", "GQ", "MIN_DP"]
                    .iter()
                    .any(|k| empty[0].values[*k] != "0")
                || empty[0]
                    .sample
                    .pl
                    .as_ref()
                    .is_none_or(|pl| pl.iter().any(|v| *v != 0))
            {
                return Err("empty sample must have one complete zero-evidence block".into());
            }
        }
        if kind == Pair::DosageTrio {
            let markers = [
                "gatk-rust-absolute-hexaploid-two-snp-development-v1",
                "gatk-rust-absolute-hexaploid-two-dosage-development-v1",
                "gatk-rust-absolute-six-reference-development-v1",
            ];
            for marker in markers {
                if sources.iter().filter(|s| **s == marker).count() != 1 {
                    return Err("dosage trio sources must be unique".into());
                }
            }
            let mut signatures = Vec::new();
            for marker in &markers[..2] {
                let rs = &inputs[sources.iter().position(|s| s == marker).unwrap()].1;
                let sig = rs
                    .iter()
                    .filter(|r| r.alt.is_some())
                    .map(|r| (r.pos, r.reference.clone(), r.alt.clone()))
                    .collect::<Vec<_>>();
                if sig.len() != 2 {
                    return Err("each contributor must have two SNPs".into());
                }
                signatures.push(sig);
            }
            if signatures[0] != signatures[1] {
                return Err("contributors must support the same two SNP alleles".into());
            }
            let rs = &inputs[sources.iter().position(|s| *s == markers[2]).unwrap()].1;
            if rs.iter().any(|r| r.alt.is_some()) {
                return Err("reference role contains variant".into());
            }
        }
        for variant in &variants {
            let position = variant.pos;
            let reference_rows: Vec<_> = inputs
                .iter()
                .flat_map(|(_, rs)| rs)
                .filter(|r| r.alt.is_none() && r.pos <= position && position <= r.end)
                .collect();
            let covered = reference_rows
                .iter()
                .map(|r| number(&r.values["MIN_DP"]))
                .collect::<Result<Vec<_>>>()?;
            if reference_rows.len() != if kind == Pair::EmptyTrio { 2 } else { 1 }
                || covered.iter().filter(|&&d| d > 0).count() != 1
            {
                return Err(if matches!(
                    kind,
                    Pair::Snp
                        | Pair::HexaploidSnp
                        | Pair::TwoSnps
                        | Pair::EmptyTrio
                        | Pair::DosageTrio
                ) {
                    "covered reference contributor required at SNP"
                } else {
                    "covered reference contributor required at deletion"
                }
                .into());
            }
        }
    }
    inputs.sort_by(|a, b| a.0.cmp(&b.0));
    if inputs.windows(2).any(|p| p[0].0 == p[1].0) {
        return Err("duplicate sample".into());
    }
    let mut header =
        String::from("##fileformat=VCFv4.2\n##source=gatkrs-offline-mixed-merge-development\n");
    for l in texts[0].lines().filter(|l| {
        l.starts_with("##FORMAT=")
            || l.starts_with("##INFO=")
            || l.starts_with("##ALT=")
            || l.starts_with("##contig=")
    }) {
        header.push_str(l);
        header.push('\n');
    }
    header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for (n, _) in &inputs {
        header.push('\t');
        header.push_str(n)
    }
    header.push('\n');
    let mut pos = start;
    let mut events = 0;
    while pos <= end {
        let active = inputs
            .iter()
            .map(|(_, rs)| {
                rs.iter()
                    .find(|r| r.pos <= pos && pos <= r.end)
                    .ok_or("uncovered sample")
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let concrete: Vec<_> = active
            .iter()
            .filter(|r| r.pos == pos && r.alt.is_some())
            .collect();
        let shadow = active.iter().any(|r| r.alt.is_some() && r.pos < pos);
        if concrete.len() > 1
            && (concrete.len()
                > if sources.iter().all(|s| *s != "HaplotypeCaller") {
                    3
                } else {
                    2
                }
                || shadow
                || concrete.iter().any(|r| {
                    r.reference.len() != 1
                        || r.alt.as_ref().is_none_or(|a| a.len() != 1)
                        || r.reference != concrete[0].reference
                        || (kind != Pair::Distinct && r.alt != concrete[0].alt)
                }))
        {
            return Err(
                "multiple contributors require identical simple SNP without deletion shadow".into(),
            );
        }
        if !concrete.is_empty() {
            events += 1;
            if events > 2 {
                return Err("event budget".into());
            }
        }
        let reference = if let Some(r) = concrete.first() {
            r.reference.clone()
        } else {
            String::from_utf8(vec![bases[(pos - start) as usize]]).map_err(|_| "REF")?
        };
        let mut alts = Vec::new();
        if let Some(r) = concrete.first() {
            if let Some(order) = &distinct_order {
                alts.extend(order.iter().cloned());
            } else {
                alts.push(r.alt.clone().unwrap());
            }
        }
        if shadow {
            alts.push("*".into())
        }
        alts.push("<NON_REF>".into());
        let variant = alts.len() > 1;
        let stop = if variant {
            pos
        } else {
            active.iter().map(|r| r.end).min().unwrap()
        };
        let mut info = BTreeMap::new();
        if !variant {
            if !replay || stop != pos {
                info.insert("END".to_owned(), stop.to_string());
            }
        } else {
            let dp = active
                .iter()
                .try_fold(0u32, |a, r| a.checked_add(number(&r.values["DP"]).ok()?))
                .ok_or("DP overflow")?;
            info.insert("DP".into(), dp.to_string());
            let mut scalars: BTreeMap<String, Vec<f64>> = BTreeMap::new();
            let mut raw_sum = None::<[u32; 2]>;
            if concrete.len() > 1 && concrete.iter().any(|r| !r.info.contains_key("RAW_MQandDP")) {
                return Err("multiple contributor raw MQ evidence missing".into());
            }
            for r in &concrete {
                for (k, v) in &r.info {
                    match k.as_str() {
                        "BaseQRankSum" | "MQRankSum" | "ReadPosRankSum" | "ExcessHet" => scalars
                            .entry(k.clone())
                            .or_default()
                            .push(v.parse::<f64>().map_err(|_| "annotation scalar")?),
                        "RAW_MQandDP" => {
                            let raw: Vec<_> = v.split(',').map(number).collect::<Result<_>>()?;
                            if raw.len() != 2 || raw[1] != number(&r.values["DP"])? {
                                return Err("raw MQ shape/depth".into());
                            }
                            let sum = raw_sum.get_or_insert([0, 0]);
                            for i in 0..2 {
                                sum[i] = sum[i]
                                    .checked_add(raw[i])
                                    .ok_or("raw MQ aggregation overflow")?;
                            }
                        }
                        "DP" | "MLEAC" | "MLEAF" => {}
                        _ => return Err("unsupported annotation".into()),
                    }
                }
            }
            for (k, v) in scalars {
                info.insert(
                    k,
                    crate::bounded_annotations::merged_median(&v).map_err(str::to_owned)?,
                );
            }
            if let Some(raw) = raw_sum {
                info.insert("RAW_MQandDP".into(), nums(&raw));
            }
        }
        let min_dp = !replay || active.iter().any(|r| r.values.contains_key("MIN_DP"));
        let format = if variant {
            if min_dp {
                "GT:AD:DP:GQ:MIN_DP:PL:SB"
            } else {
                "GT:AD:DP:GQ:PL:SB"
            }
        } else {
            "GT:DP:GQ:MIN_DP:PL"
        };
        let mut columns = Vec::new();
        for r in active {
            let source = if r.alt.is_some() { 3 } else { 2 };
            let mut map = vec![0];
            let mut ad = vec![r.sample.ad.as_ref().map_or(0, |v| v[0])];
            for a in &alts {
                let matched = r
                    .alt
                    .as_ref()
                    .is_some_and(|old| if r.pos < pos { a == "*" } else { a == old });
                map.push(if matched { 1 } else { source - 1 });
                ad.push(if matched {
                    r.sample.ad.as_ref().unwrap()[1]
                } else if a == "<NON_REF>" {
                    r.sample.ad.as_ref().map_or(0, |v| v[source - 1])
                } else {
                    0
                });
            }
            let pl = project(r.sample.pl.as_deref(), r.sample.ploidy, source, &map)
                .map_err(str::to_owned)?
                .ok_or("missing PL")?;
            let mut fields = vec![vec!["."; r.sample.ploidy].join("/")];
            if variant {
                fields.push(if r.sample.ad.is_some() {
                    nums(&ad)
                } else {
                    ".".into()
                });
            }
            fields.push(r.values["DP"].clone());
            fields.push(r.values["GQ"].clone());
            if min_dp {
                fields.push(r.values.get("MIN_DP").cloned().unwrap_or(".".into()));
            }
            fields.push(nums(&pl));
            if variant {
                fields.push(r.values.get("SB").cloned().unwrap_or(".".into()));
                while fields.last().is_some_and(|v| v == ".") {
                    fields.pop();
                }
            }
            columns.push(fields.join(":"));
        }
        header.push_str(&format!(
            "{contig}\t{pos}\t.\t{reference}\t{}\t.\t.\t{}\t{format}\t{}\n",
            alts.join(","),
            if info.is_empty() {
                ".".to_owned()
            } else {
                info.into_iter()
                    .map(|(k, v)| format!("{k}={v}"))
                    .collect::<Vec<_>>()
                    .join(";")
            },
            columns.join("\t")
        ));
        pos = stop + 1;
    }
    if header.len() > 1 << 20 {
        return Err("merged output budget".into());
    }
    if kind == Pair::Insertion {
        crate::combined_block_input::parse_insertion_output(&header, w, start, end)?;
    } else if kind == Pair::Distinct {
        crate::combined_block_input::parse_distinct_output(&header, w, start, end)?;
    } else if replay {
        crate::combined_block_input::parse_with_singletons(&header, w, start, end)?;
    } else {
        crate::combined_block_input::parse(&header, w, start, end)?;
    }
    Ok(header)
}

fn terminal_deletion_overlap(
    pos: u64,
    end: u64,
    reference: &[u8],
    snp_pos: u64,
    snp_ref: &[u8],
) -> bool {
    (2..=3).contains(&reference.len())
        && snp_ref.len() == 1
        && pos.checked_add((reference.len() - 1) as u64) == Some(end)
        && end == snp_pos
        && reference.last() == snp_ref.first()
}
#[cfg(test)]
mod overlap_tests {
    use super::terminal_deletion_overlap;
    #[test]
    fn only_the_deleted_reference_base_is_admitted() {
        for pos in [10, (1 << 29) + 71] {
            assert!(terminal_deletion_overlap(
                pos,
                pos + 1,
                b"AC",
                pos + 1,
                b"C"
            ));
            for outside in [pos - 1, pos, pos + 2] {
                assert!(!terminal_deletion_overlap(
                    pos,
                    pos + 1,
                    b"AC",
                    outside,
                    b"C"
                ));
            }
            assert!(!terminal_deletion_overlap(
                pos,
                pos + 1,
                b"AC",
                pos + 1,
                b"G"
            ));
            assert!(!terminal_deletion_overlap(
                pos,
                pos + 2,
                b"ACG",
                pos + 1,
                b"C"
            ));
            assert!(terminal_deletion_overlap(
                pos,
                pos + 2,
                b"ACG",
                pos + 2,
                b"G"
            ));
            assert!(!terminal_deletion_overlap(
                pos,
                pos + 1,
                b"ACG",
                pos + 1,
                b"G"
            ));
            assert!(!terminal_deletion_overlap(
                pos,
                pos + 2,
                b"ACG",
                pos + 2,
                b"C"
            ));
            assert!(!terminal_deletion_overlap(
                pos,
                pos + 3,
                b"ACGT",
                pos + 3,
                b"T"
            ));
        }
        assert!(!terminal_deletion_overlap(u64::MAX, 0, b"AC", 0, b"C"));
    }
}
