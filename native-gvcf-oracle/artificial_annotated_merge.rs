//! Internal honest artificial 6/12-sample positive-depth single-SNP merger.
//! No native producer admission; pinned GATK evidence in COHORT-ANNOTATIONS.md.
#[path = "block_partition.rs"]
mod partition;
use gatk_rust::bounded_annotations;
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn integer(s: &str, max: u32) -> Result<u32> {
    if s.is_empty() || !s.bytes().all(|x| x.is_ascii_digit()) {
        return Err("unsigned number".into());
    }
    let v: u32 = s.parse()?;
    if v > max {
        return Err("number budget".into());
    }
    Ok(v)
}
fn nums(s: &str, n: usize, max: u32) -> Result<Vec<u32>> {
    let a = s
        .split(',')
        .map(|s| integer(s, max))
        .collect::<Result<Vec<_>>>()?;
    if a.len() != n {
        return Err("numeric cardinality".into());
    }
    Ok(a)
}
fn ident(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && s.bytes()
            .all(|x| x.is_ascii_alphanumeric() || b"_.-".contains(&x))
}
/// Fully covered bounded tracks with one shared inner SNP; partitions may differ.
pub fn merge(reference: &str, inputs: &[String]) -> Result<String> {
    if ![6, 12].contains(&inputs.len()) || reference.len() > 8192 {
        return Err("artificial budget".into());
    }
    let mut f = reference.lines();
    let name = f.next().and_then(|x| x.strip_prefix('>')).ok_or("FASTA")?;
    let bases = f.collect::<String>();
    if !ident(name)
        || !(3..=4096).contains(&bases.len())
        || !bases.bytes().all(|x| b"ACGT".contains(&x))
    {
        return Err("reference".into());
    }
    let contig = format!("##contig=<ID={name},length={}>", bases.len());
    let expected = include_str!("artificial-annotated-input-schema.txt")
        .lines()
        .collect::<BTreeSet<_>>();
    let mut samples = BTreeMap::new();
    let mut sites = BTreeSet::new();
    for input in inputs {
        if input.len() > 65536 {
            return Err("track budget".into());
        }
        for line in input.lines().filter(|x| !x.starts_with('#')) {
            let f = line.split('\t').collect::<Vec<_>>();
            if f.len() != 10 {
                return Err("record width".into());
            }
            if f[4] != "<NON_REF>" {
                sites.insert(integer(f[1], bases.len() as u32)? as usize);
            }
        }
    }
    if sites.len() != 1 {
        return Err("exact single SNP".into());
    }
    let site = *sites.first().unwrap();
    if !(2..bases.len()).contains(&site) {
        return Err("inner SNP".into());
    }
    let mut boundaries = BTreeSet::from([1, site, site + 1, bases.len() + 1]);
    let mut alt = None;
    let mut ranks: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    let mut raw = [0u32; 2];
    let mut depth = 0u32;
    let mut contributors = 0;
    for input in inputs {
        if input.len() > 65536 {
            return Err("track budget".into());
        }
        let mut remaining = expected.clone();
        let mut has_contig = false;
        let mut sample = None;
        let mut rows = Vec::new();
        for line in input.lines() {
            if sample.is_none() {
                if let Some(x) =
                    line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
                {
                    if !remaining.is_empty() || !has_contig || !ident(x) {
                        return Err("artificial input schema".into());
                    }
                    sample = Some(x);
                } else if line == contig && !has_contig {
                    has_contig = true;
                } else if !remaining.remove(line) {
                    return Err("unknown/duplicate metadata".into());
                }
            } else {
                rows.push(line.split('\t').collect::<Vec<_>>());
            }
        }
        let sample = sample.ok_or("samples")?;
        let spans = partition::spans(&rows, bases.len(), 10)?;
        let mut out = Vec::new();
        for (row, &(pos, end)) in rows.iter().zip(&spans) {
            boundaries.insert(pos);
            boundaries.insert(end + 1);
            if row[0] != name
                || row[2] != "."
                || row[3].as_bytes() != [bases.as_bytes()[pos - 1]]
                || row[6] != "."
            {
                return Err("record identity".into());
            }
            let v = row[9].split(':').collect::<Vec<_>>();
            if row[4] == "<NON_REF>" {
                if row[5] != "." || row[8] != "GT:DP:GQ:MIN_DP:PL" || v.len() != 5 || v[0] != "0/0"
                {
                    return Err("reference block".into());
                }
                let dp = integer(v[1], 200)?;
                let gq = integer(v[2], 99)?;
                let pl = nums(v[4], 3, 10000)?;
                if dp == 0 || gq == 0 || v[3] != v[1] || pl[0] != 0 || pl[1] != gq || pl[2] <= pl[1]
                {
                    return Err("nonflat reference evidence".into());
                }
                let block = format!("./.:{}", v[1..].join(":"));
                let projected = if pos <= site && site <= end {
                    depth += dp;
                    format!(
                        "./.:.:{dp}:{gq}:{dp}:0,{},{},{},{},{}",
                        pl[1], pl[2], pl[1], pl[2], pl[2]
                    )
                } else {
                    block.clone()
                };
                out.push((pos, end, block, projected));
            } else {
                let a = row[4].strip_suffix(",<NON_REF>").ok_or("ALT")?;
                if pos != site
                    || a.len() != 1
                    || !b"ACGT".contains(&a.as_bytes()[0])
                    || a == row[3]
                    || alt.is_some_and(|old| old != a)
                    || row[8] != "GT:AD:DP:GQ:PL:SB"
                    || v.len() != 6
                    || v[0] != "0/1"
                {
                    return Err("variant contract".into());
                }
                alt = Some(a);
                let qual: f64 = row[5].parse()?;
                if !qual.is_finite() || qual < 30.0 {
                    return Err("site confidence".into());
                }
                let dp = integer(v[2], 200)?;
                let gq = integer(v[3], 99)?;
                let pl = nums(v[4], 6, 10000)?;
                let ad = nums(v[1], 3, 200)?;
                let sb = nums(v[5], 4, 200)?;
                if dp == 0
                    || gq == 0
                    || pl[1] != 0
                    || pl[0].min(pl[2]) != gq
                    || ad[2] != 0
                    || ad.iter().sum::<u32>() != dp
                    || sb.iter().sum::<u32>() != dp
                    || sb[0] + sb[1] != ad[0]
                    || sb[2] + sb[3] != ad[1]
                {
                    return Err("variant depth/likelihood".into());
                }
                let mut info = BTreeMap::new();
                for s in row[7].split(';') {
                    let (k, v) = s.split_once('=').ok_or("INFO")?;
                    if info.insert(k, v).is_some() {
                        return Err("duplicate INFO".into());
                    }
                }
                if info.keys().copied().collect::<Vec<_>>()
                    != [
                        "BaseQRankSum",
                        "DP",
                        "MQRankSum",
                        "RAW_MQandDP",
                        "ReadPosRankSum",
                    ]
                    || info["DP"] != v[2]
                {
                    return Err("INFO contract".into());
                }
                for k in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
                    let x: f64 = info[k].parse()?;
                    if !x.is_finite() || x.abs() > 12.0 {
                        return Err("rank budget".into());
                    }
                    ranks.entry(k).or_default().push(x);
                }
                let mq = nums(info["RAW_MQandDP"], 2, 1000000)?;
                if mq[1] != dp || mq[0] > dp * 254 * 254 {
                    return Err("raw MQ".into());
                }
                for j in 0..2 {
                    raw[j] += mq[j];
                }
                contributors += 1;
                depth += dp;
                let value = format!("./.:{}:{dp}:{gq}:.:{}:{}", v[1], v[4], v[5]);
                out.push((pos, end, value.clone(), value));
            }
        }
        if samples.insert(sample, out).is_some() {
            return Err("duplicate samples".into());
        }
    }
    if contributors == 0 || contributors > inputs.len() / 2 || raw[1] > 200 || raw[0] > 1000000 {
        return Err("contributor/statistic budget".into());
    }
    let alt = alt.ok_or("missing SNP")?;
    let mut info = BTreeMap::new();
    for (k, v) in ranks {
        info.insert(k, bounded_annotations::merged_median(&v)?);
    }
    info.insert("DP", depth.to_string());
    info.insert("RAW_MQandDP", format!("{},{}", raw[0], raw[1]));
    let mut out = include_str!("artificial-annotated-schema.txt").replace(
        "##source=CombineGVCFs\n",
        "##source=gatkrs-artificial-merge-internal\n",
    );
    out.push_str(&format!(
        "{contig}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.keys().copied().collect::<Vec<_>>().join("\t")
    ));
    let inf = info
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(";");
    if boundaries.len() > 257 {
        return Err("merged record budget".into());
    }
    let boundaries = boundaries.into_iter().collect::<Vec<_>>();
    for edge in boundaries.windows(2) {
        let pos = edge[0];
        let end = edge[1] - 1;
        let (a, meta, fmt) = if pos == site {
            (
                format!("{alt},<NON_REF>"),
                inf.clone(),
                "GT:AD:DP:GQ:MIN_DP:PL:SB",
            )
        } else {
            (
                "<NON_REF>".into(),
                if end == pos {
                    ".".into()
                } else {
                    format!("END={end}")
                },
                "GT:DP:GQ:MIN_DP:PL",
            )
        };
        out.push_str(&format!(
            "{name}\t{pos}\t.\t{}\t{a}\t.\t.\t{meta}\t{fmt}\t{}\n",
            bases.as_bytes()[pos - 1] as char,
            samples
                .values()
                .map(|v| {
                    let r = v
                        .iter()
                        .find(|r| r.0 <= pos && pos <= r.1)
                        .expect("validated complete coverage");
                    if pos == site {
                        r.3.as_str()
                    } else {
                        r.2.as_str()
                    }
                })
                .collect::<Vec<_>>()
                .join("\t")
        ));
    }
    Ok(out)
}
