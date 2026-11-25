//! Internal hand-authored single-SNP shard contract, never a native producer claim.
#[allow(dead_code)]
#[path = "depth_annotations.rs"]
mod depth;
#[allow(dead_code)]
#[path = "../examples/joint_genotype_projection_dev.rs"]
mod projection;
use gatk_rust::{
    allele_frequency as af, bounded_annotations as ann,
    reference_session::{Session, View},
};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
struct Record {
    start: u64,
    end: u64,
    alt: Option<u8>,
    dp: u32,
    gq: u32,
    pl: Vec<u32>,
    ad: Option<[u32; 3]>,
}
struct Track {
    name: String,
    records: Vec<Record>,
}
fn num(s: &str, max: u64) -> Result<u64> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("unsigned number".into());
    }
    let n: u64 = s.parse()?;
    if n > max {
        return Err("numeric bound".into());
    }
    Ok(n)
}
fn vector(s: &str, n: usize) -> Result<Vec<u32>> {
    let v = s
        .split(',')
        .map(|s| Ok(num(s, 10000)? as u32))
        .collect::<Result<Vec<_>>>()?;
    if v.len() != n || !v.contains(&0) {
        return Err("PL cardinality/normalization".into());
    }
    Ok(v)
}
fn parse(text: &str, view: &mut View<'_>, target: usize) -> Result<Track> {
    if text.len() > 1 << 20 || !text.starts_with("##fileformat=VCFv4.2\n") {
        return Err("input budget/version".into());
    }
    let contigs = view.contigs();
    let (contig, length) = (contigs[target].0.to_owned(), contigs[target].1);
    let mut required = include_str!("artificial-long-schema.txt")
        .lines()
        .map(str::to_owned)
        .collect::<BTreeSet<_>>();
    for (name, len) in &contigs {
        required.insert(format!("##contig=<ID={name},length={len}>"));
    }
    let mut lines = text.lines();
    let name = loop {
        let line = lines.next().ok_or("header")?;
        if let Some(name) =
            line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        {
            if !required.is_empty()
                || name.is_empty()
                || name.len() > 40
                || !name.bytes().all(|b| b.is_ascii_alphanumeric())
            {
                return Err("sample/schema".into());
            }
            break name.to_owned();
        } else if !required.remove(line) {
            return Err("unknown/duplicate schema or source".into());
        }
    };
    let mut records: Vec<Record> = Vec::new();
    for line in lines {
        let f = line.split('\t').collect::<Vec<_>>();
        if f.len() != 10 || f[0] != contig || f[2] != "." || f[5] != "." || f[6] != "." {
            return Err("record layout".into());
        }
        let start = num(f[1], length)?;
        if start == 0 || f[3].len() != 1 || view.fetch(target, start, start)? != f[3].as_bytes() {
            return Err("absolute REF mismatch".into());
        }
        let v = f[9].split(':').collect::<Vec<_>>();
        let site = f[4] != "<NON_REF>";
        let (end, alt, dp, gq, pl, ad) = if site {
            if f[8] != "GT:AD:DP:GQ:PL" || v.len() != 5 || v[0] != "0/1" {
                return Err("SNP format".into());
            }
            let alt = f[4].strip_suffix(",<NON_REF>").ok_or("ALT")?;
            if alt.len() != 1 || !b"ACGT".contains(&alt.as_bytes()[0]) || alt == f[3] {
                return Err("one real SNP ALT".into());
            }
            let dp = num(v[2], 200)? as u32;
            let gq = num(v[3], 99)? as u32;
            let pl = vector(v[4], 6)?;
            let ad = v[1]
                .split(',')
                .map(|x| Ok(num(x, 200)? as u32))
                .collect::<Result<Vec<_>>>()?;
            let ad: [u32; 3] = ad.try_into().map_err(|_| "AD cardinality")?;
            if f[7] != format!("DP={dp}")
                || ad[2] != 0
                || ad[0] == 0
                || ad[1] == 0
                || ad[0] + ad[1] != dp
            {
                return Err("SNP depth".into());
            }
            let projected = projection::project_fields_capped(&[
                dp.to_string(),
                gq.to_string(),
                ".".into(),
                v[4].into(),
                v[1].into(),
            ])?;
            if !projected.starts_with("0/1\t") {
                return Err("heterozygous evidence".into());
            }
            (start, Some(alt.as_bytes()[0]), dp, gq, pl, Some(ad))
        } else {
            if f[8] != "GT:DP:GQ:MIN_DP:PL" || v.len() != 5 || v[0] != "0/0" {
                return Err("block format".into());
            }
            let end = num(f[7].strip_prefix("END=").ok_or("END")?, length)?;
            let dp = num(v[1], 200)? as u32;
            let gq = num(v[2], 99)? as u32;
            let pl = vector(v[4], 3)?;
            if end < start || v[1] != v[3] || pl[0] != 0 || pl[1].min(99) != gq || pl[2] <= pl[1] {
                return Err("nonflat reference evidence".into());
            }
            (end, None, dp, gq, pl, None)
        };
        if dp == 0 || gq == 0 || records.last().is_some_and(|r| r.end + 1 != start) {
            return Err("positive contiguous track required".into());
        }
        records.push(Record {
            start,
            end,
            alt,
            dp,
            gq,
            pl,
            ad,
        });
        if records.len() > 3 {
            return Err("single SNP shard only".into());
        }
    }
    if records.is_empty() {
        return Err("empty track".into());
    }
    Ok(Track { name, records })
}
fn csv(v: &[u32]) -> String {
    v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}
fn expanded(r: &Record) -> Vec<u32> {
    if r.alt.is_some() {
        r.pl.clone()
    } else {
        vec![r.pl[0], r.pl[1], r.pl[2], r.pl[1], r.pl[2], r.pl[2]]
    }
}
/// One request = one isolated SNP, not multi-site traversal or a public mode.
/// Both complete unpublished strings are returned only after the session postcheck.
pub fn run(session: &mut Session, target: usize, a: &str, b: &str) -> Result<(String, String)> {
    session.request(|view| compute(view, target, a, b, false))
}
/// Separate internal high-coordinate experiment; never changes public CLI admission.
pub fn run_high(session: &mut Session, a: &str, b: &str) -> Result<(String, String)> {
    session.request(|view| compute(view, 0, a, b, true))
}
fn reference_contract(contigs: &[(&str, u64)], target: usize, high: bool) -> bool {
    let shape = if high {
        contigs.len() == 1
            && target == 0
            && contigs[0].1 > (1 << 29)
            && contigs[0].1 <= (1 << 29) + 4096
    } else {
        contigs.len() == 2 && target < 2 && contigs.iter().all(|(_, n)| (20000..=50000).contains(n))
    };
    shape
        && contigs.iter().all(|(name, _)| {
            !name.is_empty()
                && name.len() <= 100
                && name
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
        })
}
fn compute(
    view: &mut View<'_>,
    target: usize,
    a: &str,
    b: &str,
    high: bool,
) -> Result<(String, String)> {
    let contigs = view.contigs();
    if !reference_contract(&contigs, target, high) || !view.all_acgt() {
        return Err("artificial reference contract".into());
    }
    let (name, length) = (contigs[target].0.to_owned(), contigs[target].1);
    let mut tracks = [parse(a, view, target)?, parse(b, view, target)?];
    tracks.sort_by(|a, b| a.name.cmp(&b.name));
    if tracks[0].name == tracks[1].name {
        return Err("duplicate sample".into());
    }
    let sites = tracks
        .iter()
        .flat_map(|t| t.records.iter())
        .filter(|r| r.alt.is_some())
        .collect::<Vec<_>>();
    if sites.len() != 1 {
        return Err("one SNP contributor required".into());
    }
    let site = sites[0];
    let pos = site.start;
    if high && pos <= (1 << 29) {
        return Err("high-coordinate site required".into());
    }
    let alt = site.alt.unwrap();
    for t in &tracks {
        if !((t.records.len() == 3 && t.records[1].alt.is_some())
            || (t.records.len() == 1 && t.records[0].alt.is_none()))
            || t.records[0].start >= pos
            || t.records.last().unwrap().end <= pos
        {
            return Err("bracketed overlapping shard required".into());
        }
    }
    let mut boundaries = BTreeSet::new();
    for r in tracks.iter().flat_map(|t| &t.records) {
        boundaries.insert(r.start);
        boundaries.insert(r.end + 1);
    }
    let header = format!(
        "##fileformat=VCFv4.2\n##source=gatkrs-artificial-long-shard-merge\n##contig=<ID={name},length={length}>\n"
    );
    let definitions = include_str!("artificial-long-schema.txt")
        .lines()
        .filter(|l| !l.starts_with("##fileformat=") && !l.starts_with("##source="))
        .map(|l| format!("{l}\n"))
        .collect::<String>();
    let columns = format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\t{}\n",
        tracks[0].name, tracks[1].name
    );
    let mut merged = header + &definitions + &columns;
    let boundaries = boundaries.into_iter().collect::<Vec<_>>();
    for w in boundaries.windows(2) {
        let p = w[0];
        let end = w[1] - 1;
        let is_site = p == pos;
        let active = tracks
            .each_ref()
            .map(|t| t.records.iter().find(|r| r.start <= p && r.end >= p));
        if active.iter().all(Option::is_none) {
            return Err("union gap".into());
        }
        let mut values = Vec::new();
        for r in active {
            values.push(match r {
                None => "./.".into(),
                Some(r) => {
                    if is_site {
                        format!(
                            "./.:{}:{}:{}:{}:{}",
                            r.ad.map(|a| csv(&a)).unwrap_or(".".into()),
                            r.dp,
                            r.gq,
                            if r.alt.is_some() {
                                ".".into()
                            } else {
                                r.dp.to_string()
                            },
                            csv(&expanded(r))
                        )
                    } else {
                        format!("./.:{}:{}:{}:{}", r.dp, r.gq, r.dp, csv(&r.pl))
                    }
                }
            });
        }
        let info = if is_site {
            format!("DP={}", active.iter().flatten().map(|r| r.dp).sum::<u32>())
        } else if p == end {
            ".".into()
        } else {
            format!("END={end}")
        };
        let allele = if is_site {
            format!("{},<NON_REF>", alt as char)
        } else {
            "<NON_REF>".into()
        };
        let base = view.fetch(target, p, p)?[0] as char;
        merged.push_str(&format!(
            "{name}\t{p}\t.\t{base}\t{allele}\t.\t.\t{info}\t{}\t{}\n",
            if is_site {
                "GT:AD:DP:GQ:MIN_DP:PL"
            } else {
                "GT:DP:GQ:MIN_DP:PL"
            },
            values.join("\t")
        ));
    }
    let active = tracks.each_ref().map(|t| {
        t.records
            .iter()
            .find(|r| r.start <= pos && r.end >= pos)
            .unwrap()
    });
    let final_vcf = render_site(
        view,
        target,
        &name,
        length,
        pos,
        alt,
        active,
        [&tracks[0].name, &tracks[1].name],
    )?;
    Ok((merged, final_vcf))
}
#[allow(clippy::too_many_arguments)]
fn render_site(
    view: &mut View<'_>,
    target: usize,
    name: &str,
    length: u64,
    pos: u64,
    alt: u8,
    active: [&Record; 2],
    names: [&str; 2],
) -> Result<String> {
    let definitions = include_str!("artificial-long-schema.txt");
    let columns = format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\t{}\n",
        names[0], names[1]
    );
    let evidence = active.map(|r| af::Evidence::Present {
        depth: r.dp,
        pl: expanded(r).try_into().unwrap(),
    });
    let q = af::calculate(&evidence)?;
    if q.qual < 30.0 || q.snp_qual < 30.0 {
        return Err("low confidence unsupported".into());
    }
    let mut projected = Vec::new();
    let mut pls = Vec::new();
    let mut ads = Vec::new();
    let mut gts = Vec::new();
    let mut ac = 0;
    for r in active {
        let p = projection::project_fields_capped(&[
            r.dp.to_string(),
            r.gq.to_string(),
            if r.alt.is_some() {
                ".".into()
            } else {
                r.dp.to_string()
            },
            csv(&expanded(r)),
            r.ad.map(|a| csv(&a)).unwrap_or(".".into()),
        ])?;
        let f = p.split('\t').collect::<Vec<_>>();
        match f[0] {
            "0/1" => ac += 1,
            "0/0" => (),
            _ => return Err("unverified GT".into()),
        };
        pls.push(vector(f[3], 3)?.try_into().unwrap());
        ads.push(
            f[4].split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<u32>, _>>()?
                .try_into()
                .map_err(|_| "AD")?,
        );
        gts.push(f[0].to_owned());
        projected.push(format!("{}:{}:{}:{}:{}", f[0], f[4], f[1], f[2], f[3]));
    }
    let ds = [
        depth::Sample {
            gt: &gts[0],
            ad: ads[0],
        },
        depth::Sample {
            gt: &gts[1],
            ad: ads[1],
        },
    ];
    let mut info = BTreeMap::new();
    info.insert("AC", ac.to_string());
    info.insert("AF", ann::vcf_double(ac as f64 / 4.0)?);
    info.insert("AN", "4".into());
    info.insert("DP", active.iter().map(|r| r.dp).sum::<u32>().to_string());
    info.insert("MLEAC", q.mle_snp_count.to_string());
    info.insert("MLEAF", ann::vcf_double(q.mle_snp_count as f64 / 4.0)?);
    info.insert("QD", depth::qd(q.qual, &ds)?);
    info.insert("ExcessHet", ann::excess_het(&pls.try_into().unwrap())?);
    let mut final_header = format!(
        "##fileformat=VCFv4.2\n##source=gatkrs-artificial-long-shard-joint\n##contig=<ID={name},length={length}>\n"
    );
    for key in info.keys() {
        final_header.push_str(&format!("##INFO=<ID={key},Number={},Type={},Description=\"Artificial diagnostic annotation\">\n",if ["AC","AF","MLEAC","MLEAF"].contains(key){"A"}else{"1"},if ["AC","AN","DP","MLEAC"].contains(key){"Integer"}else{"Float"}));
    }
    for line in definitions
        .lines()
        .filter(|l| l.starts_with("##FORMAT=") && !l.starts_with("##FORMAT=<ID=MIN_DP,"))
    {
        final_header.push_str(line);
        final_header.push('\n');
    }
    final_header.push_str(&columns);
    let final_row = format!(
        "{name}\t{pos}\t.\t{}\t{}\t{:.2}\t.\t{}\tGT:AD:DP:GQ:PL\t{}\n",
        view.fetch(target, pos, pos)?[0] as char,
        alt as char,
        q.qual,
        info.into_iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(";"),
        projected.join("\t")
    );
    Ok(final_header + &final_row)
}

#[allow(dead_code)]
#[path = "schema.rs"]
mod schema;
#[derive(Clone, Copy)]
pub enum MergedSource {
    Original,
    Rust,
}
/// Independently validates the entire reopened merged file. No Track or Combine
/// state is supplied; FORMAT/INFO are the sole inference evidence.
pub fn genotype_merged(
    session: &mut Session,
    target: usize,
    text: &str,
    source: MergedSource,
) -> Result<String> {
    genotype_merged_contract(session, target, text, source, false)
}
fn genotype_merged_contract(
    session: &mut Session,
    target: usize,
    text: &str,
    source: MergedSource,
    high: bool,
) -> Result<String> {
    session.request(|view| {
        let contigs = view.contigs();
        if !reference_contract(&contigs, target, high) || !view.all_acgt() {
            return Err("artificial reference contract".into());
        }
        let (name, length) = (contigs[target].0.to_owned(), contigs[target].1);
        if text.len() > 1 << 20 || !text.starts_with("##fileformat=VCFv4.2\n") {
            return Err("merged input budget/version".into());
        }
        let mut expected = match source {
            MergedSource::Original => include_str!("artificial-long-original-merged-schema.txt")
                .lines()
                .map(str::to_owned)
                .collect::<BTreeSet<_>>(),
            MergedSource::Rust => include_str!("artificial-long-schema.txt")
                .lines()
                .map(|l| {
                    if l.starts_with("##source=") {
                        "##source=gatkrs-artificial-long-shard-merge".to_owned()
                    } else {
                        l.to_owned()
                    }
                })
                .collect::<BTreeSet<_>>(),
        };
        match source {
            MergedSource::Original => {
                for (n, l) in &contigs {
                    expected.insert(format!("##contig=<ID={n},length={l}>"));
                }
            }
            MergedSource::Rust => {
                expected.insert(format!("##contig=<ID={name},length={length}>"));
            }
        }
        let mut command = false;
        let mut lines = text.lines();
        let names = loop {
            let line = lines.next().ok_or("merged header")?;
            if let Some(names) =
                line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            {
                let names = names.split('\t').collect::<Vec<_>>();
                if names.len() != 2
                    || names[0] >= names[1]
                    || names.iter().any(|n| {
                        n.is_empty()
                            || n.len() > 40
                            || !n.bytes().all(|b| b.is_ascii_alphanumeric())
                    })
                    || !expected.is_empty()
                    || command != matches!(source, MergedSource::Original)
                {
                    return Err("merged sample/schema contract".into());
                }
                break names;
            }
            if matches!(source, MergedSource::Original) && line.starts_with("##GATKCommandLine=") {
                if command {
                    return Err("duplicate provenance".into());
                }
                schema::validate_command_provenance(line, "CombineGVCFs")?;
                command = true;
            } else if !expected.remove(line) {
                return Err("unknown/duplicate merged schema".into());
            }
        };
        let rows = lines
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .collect::<Vec<_>>();
        if rows.len() != 5 || rows.iter().any(|r| r.len() != 11) {
            return Err("five complete merged rows required".into());
        }
        let mut decoded: Vec<[Option<Record>; 2]> = Vec::new();
        let mut last = 0;
        let mut position = 0;
        let mut alternative = 0;
        for (i, f) in rows.iter().enumerate() {
            let start = num(f[1], length)?;
            if start == 0
                || f[0] != name
                || f[2] != "."
                || f[5] != "."
                || f[6] != "."
                || f[3].len() != 1
                || view.fetch(target, start, start)? != f[3].as_bytes()
                || (i > 0 && start != last + 1)
            {
                return Err("merged reference/order".into());
            }
            let site = i == 2;
            let end = if site {
                let alt = f[4].strip_suffix(",<NON_REF>").ok_or("site ALT")?;
                if alt.len() != 1
                    || !b"ACGT".contains(&alt.as_bytes()[0])
                    || alt == f[3]
                    || f[8] != "GT:AD:DP:GQ:MIN_DP:PL"
                {
                    return Err("site schema".into());
                }
                position = start;
                alternative = alt.as_bytes()[0];
                start
            } else {
                if f[4] != "<NON_REF>" || f[8] != "GT:DP:GQ:MIN_DP:PL" {
                    return Err("block schema".into());
                }
                let end = if f[7] == "." {
                    start
                } else {
                    num(f[7].strip_prefix("END=").ok_or("END")?, length)?
                };
                if end < start {
                    return Err("block endpoint".into());
                }
                end
            };
            last = end;
            let mut samples = [None, None];
            let mut total = 0;
            for (j, value) in f[9..].iter().enumerate() {
                if *value == "./." {
                    if i != 0 && i != 4 {
                        return Err("internal missing sample".into());
                    }
                    continue;
                }
                let v = value.split(':').collect::<Vec<_>>();
                if v.len() != if site { 6 } else { 5 } || v[0] != "./." {
                    return Err("merged FORMAT".into());
                }
                let k = usize::from(site);
                let dp = num(v[1 + k], 200)? as u32;
                let gq = num(v[2 + k], 99)? as u32;
                let pl = vector(v[4 + k], if site { 6 } else { 3 })?;
                if dp == 0 || gq == 0 {
                    return Err("zero/flat unsupported".into());
                }
                let (alt, ad, pl) = if site && v[1] != "." {
                    let ad = v[1]
                        .split(',')
                        .map(|x| Ok(num(x, 200)? as u32))
                        .collect::<Result<Vec<_>>>()?;
                    let ad: [u32; 3] = ad.try_into().map_err(|_| "AD cardinality")?;
                    if v[4] != "." || ad[2] != 0 || ad[0] == 0 || ad[1] == 0 || ad[0] + ad[1] != dp
                    {
                        return Err("SNP depth/MIN_DP".into());
                    }
                    let call = projection::project_fields_capped(&[
                        dp.to_string(),
                        gq.to_string(),
                        ".".into(),
                        v[5].into(),
                        v[1].into(),
                    ])?;
                    if !call.starts_with("0/1\t") {
                        return Err("SNP evidence".into());
                    }
                    (Some(alternative), Some(ad), pl)
                } else {
                    if v[3 + k] != dp.to_string()
                        || pl[0] != 0
                        || pl[1].min(99) != gq
                        || pl[2] <= pl[1]
                        || (site && pl != vec![pl[0], pl[1], pl[2], pl[1], pl[2], pl[2]])
                    {
                        return Err("reference sample evidence".into());
                    }
                    (None, None, pl[..3].to_vec())
                };
                total += dp;
                samples[j] = Some(Record {
                    start,
                    end,
                    alt,
                    ad,
                    dp,
                    gq,
                    pl,
                });
            }
            if site && f[7] != format!("DP={total}") {
                return Err("site INFO depth".into());
            }
            if samples.iter().all(Option::is_none) {
                return Err("empty merged block".into());
            }
            decoded.push(samples);
        }
        let contributors = decoded[2]
            .iter()
            .enumerate()
            .filter_map(|(i, r)| r.as_ref().filter(|r| r.alt.is_some()).map(|_| i))
            .collect::<Vec<_>>();
        if contributors.len() != 1 {
            return Err("one contributor".into());
        }
        // Validate the known unequal-overlap shape, keeping absence separate from DP0.
        for sample in 0..2 {
            let present0 = decoded[0][sample].is_some();
            let present4 = decoded[4][sample].is_some();
            if present0 == present4 {
                return Err("outer coverage shape".into());
            }
            let blocks = [0, 1, 3, 4]
                .into_iter()
                .filter_map(|i| decoded[i][sample].as_ref())
                .collect::<Vec<_>>();
            if blocks
                .iter()
                .any(|r| r.dp != blocks[0].dp || r.gq != blocks[0].gq || r.pl != blocks[0].pl)
            {
                return Err("varying reference blocks unverified".into());
            }
            let site = decoded[2][sample].as_ref().ok_or("missing site sample")?;
            if site.dp != blocks[0].dp
                || (site.alt.is_none() && (site.gq != blocks[0].gq || site.pl != blocks[0].pl))
            {
                return Err("block/site evidence mismatch".into());
            }
        }
        if high && position <= (1 << 29) {
            return Err("high-coordinate site required".into());
        }
        render_site(
            view,
            target,
            &name,
            length,
            position,
            alternative,
            [
                decoded[2][0].as_ref().unwrap(),
                decoded[2][1].as_ref().unwrap(),
            ],
            [names[0], names[1]],
        )
    })
}

/// Opens only the merged file; no single-sample sources or combine results passed.
pub fn genotype_file(
    session: &mut Session,
    target: usize,
    path: &std::path::Path,
    source: MergedSource,
    csi: bool,
) -> Result<String> {
    let text = gatk_rust::diagnostic_gvcf_input::read(path, csi)?;
    genotype_merged(session, target, &text, source)
}

/// Independent high-coordinate file experiment, not the default small contract.
pub fn genotype_high_file(
    session: &mut Session,
    path: &std::path::Path,
    source: MergedSource,
    csi: bool,
) -> Result<String> {
    let text = gatk_rust::diagnostic_gvcf_input::read(path, csi)?;
    genotype_merged_contract(session, 0, &text, source, true)
}
