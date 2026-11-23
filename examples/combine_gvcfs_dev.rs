//! Experimental plain-text gVCF merger for two bounded, single-contig inputs.
use gatk_rust::output_pair::write_new_file;
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    io::{self, Read, Write},
    path::Path,
};

const LIMIT: u64 = 1 << 20;
const MAX_BASES: usize = 4096;
const REQUIRED: [&str; 9] = [
    "##fileformat=VCFv4.2",
    "##ALT=<ID=NON_REF,",
    "##INFO=<ID=END,Number=1,Type=Integer,",
    "##FORMAT=<ID=GT,Number=1,Type=String,",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,",
    "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,",
];
const BANDS: [&str; 2] = [
    "##GVCFBlock0-1=minGQ=0(inclusive),maxGQ=1(exclusive)",
    "##GVCFBlock1-100=minGQ=1(inclusive),maxGQ=100(exclusive)",
];
const HEADER: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Debug)]
struct Record {
    end: usize,
    alt: Option<char>,
    dp: u32,
    gq: u32,
    min_dp: Option<u32>,
    ad: Option<Vec<u32>>,
    pl: Vec<u32>,
}

impl Record {
    fn sample(&self, keys: &[&str], snp: bool) -> String {
        let mut fields = Vec::with_capacity(keys.len());
        for key in keys {
            fields.push(match *key {
                "GT" => "./.".into(),
                "AD" => self.ad.as_deref().map(csv).unwrap_or_else(|| ".".into()),
                "DP" => self.dp.to_string(),
                "GQ" => self.gq.to_string(),
                "MIN_DP" => self
                    .min_dp
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| ".".into()),
                "PL" if snp && self.alt.is_none() => {
                    let p = &self.pl;
                    csv(&[p[0], p[1], p[2], p[1], p[2], p[2]])
                }
                "PL" => csv(&self.pl),
                _ => unreachable!(),
            });
        }
        fields.join(":")
    }
}

struct Track {
    sample: String,
    metadata: Vec<String>,
    records: BTreeMap<usize, Record>,
}

pub fn read_small(path: &Path) -> Result<String> {
    if !fs::metadata(path)?.is_file() {
        return Err("input must be a regular file".into());
    }
    let file = fs::File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err("input must be a regular file".into());
    }
    let mut text = Vec::new();
    file.take(LIMIT + 1).read_to_end(&mut text)?;
    if text.len() as u64 > LIMIT {
        return Err("input exceeds 1 MiB".into());
    }
    Ok(String::from_utf8(text)?)
}
fn id(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && s.bytes()
            .all(|x| x.is_ascii_alphanumeric() || b"_.-".contains(&x))
}
fn csv(ns: &[u32]) -> String {
    ns.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}
fn parse_ref(text: &str) -> Result<(&str, Vec<u8>)> {
    let (name, bases) = text
        .split_once('\n')
        .ok_or("FASTA needs header and bases")?;
    let name = name
        .strip_prefix('>')
        .filter(|x| id(x))
        .ok_or("invalid simple FASTA name")?;
    let bases: Vec<u8> = bases.lines().flat_map(str::bytes).collect();
    if bases.is_empty() || bases.len() > MAX_BASES || !bases.iter().all(|b| b"ACGT".contains(b)) {
        return Err("FASTA must be one nonempty ACGT contig of at most 4096 bases".into());
    }
    Ok((name, bases))
}

fn scalar(v: &str) -> Result<u32> {
    if v.is_empty() || !v.bytes().all(|b| b.is_ascii_digit()) {
        return Err("expected decimal unsigned FORMAT value".into());
    }
    let n: u32 = v.parse()?;
    if n > 1_000_000 {
        return Err("FORMAT value out of bounds".into());
    }
    Ok(n)
}
fn vector(v: &str, len: usize) -> Result<Vec<u32>> {
    let x = v.split(',').map(scalar).collect::<Result<Vec<_>>>()?;
    if x.len() != len {
        return Err("unsupported FORMAT cardinality".into());
    }
    Ok(x)
}

fn read_track(text: &str, contig: &str, bases: &[u8]) -> Result<Track> {
    let mut lines = text.lines();
    let mut metadata = Vec::new();
    let mut known = BTreeSet::new();
    let mut bands = BTreeSet::new();
    let contig_meta = format!("##contig=<ID={contig},length={}>", bases.len());
    let sample = loop {
        let line = lines.next().ok_or("missing gVCF header")?;
        if metadata.is_empty() && line != REQUIRED[0] {
            return Err("only explicit VCFv4.2 is supported".into());
        }
        if let Some(sample) = line.strip_prefix(HEADER) {
            if !id(sample) || known.len() != REQUIRED.len() + 1 || bands.len() != BANDS.len() {
                return Err("missing required header or invalid sample name".into());
            }
            break sample.to_owned();
        }
        if line == contig_meta
            || REQUIRED.iter().any(|k| {
                if k.ends_with(',') {
                    line.strip_prefix(k)
                        .and_then(|s| s.strip_prefix("Description=\""))
                        .and_then(|s| s.strip_suffix("\">"))
                        .is_some_and(|s| {
                            s.bytes()
                                .all(|b| (b' '..=b'~').contains(&b) && !b"\"\\".contains(&b))
                        })
                } else {
                    line == *k
                }
            })
        {
            let key = line.split_once(',').map_or(line, |(k, _)| k);
            if !known.insert(key) {
                return Err("duplicate metadata declaration".into());
            }
        } else if BANDS.contains(&line) {
            if !bands.insert(line) {
                return Err("duplicate GQ band declaration".into());
            }
        } else {
            return Err("unsupported metadata declaration".into());
        }
        if metadata.len() >= 100 {
            return Err("too many metadata lines".into());
        }
        metadata.push(line.to_owned());
    };

    let mut records = BTreeMap::new();
    let mut last = 0;
    for line in lines {
        let fields: Vec<_> = line.split('\t').collect();
        let [chrom, p, ".", r, alt, ".", ".", info, fmt, val] = fields.as_slice() else {
            return Err("unsupported record structure".into());
        };
        let p = scalar(p)? as usize;
        if *chrom != contig || p <= last || p > bases.len() || r.as_bytes() != &bases[p - 1..p] {
            return Err("record contig/reference/boundary mismatch or overlap".into());
        }
        let values: Vec<_> = val.split(':').collect();
        let rec = match (*alt, *fmt, values.as_slice()) {
            ("<NON_REF>", "GT:DP:GQ:MIN_DP:PL", ["0/0", dp, gq, min_dp, pl]) => {
                let end = scalar(info.strip_prefix("END=").ok_or("block must have END")?)? as usize;
                let (dp, gq, min_dp, pl) =
                    (scalar(dp)?, scalar(gq)?, scalar(min_dp)?, vector(pl, 3)?);
                if end < p
                    || end > bases.len()
                    || min_dp != dp
                    || pl[0] != 0
                    || (dp == 0 && (gq != 0 || pl != [0, 0, 0]))
                    || (dp != 0 && (gq == 0 || pl[1] == 0 || pl[2] == 0))
                {
                    return Err("unsupported reference block".into());
                }
                Record {
                    end,
                    alt: None,
                    dp,
                    gq,
                    min_dp: Some(min_dp),
                    ad: None,
                    pl,
                }
            }
            (alt, "GT:AD:DP:GQ:PL", ["0/1", ad, dp, gq, pl]) => {
                let alt = alt
                    .strip_suffix(",<NON_REF>")
                    .ok_or("SNP must have NON_REF")?
                    .as_bytes();
                let (ad, dp, gq, pl) = (vector(ad, 3)?, scalar(dp)?, scalar(gq)?, vector(pl, 6)?);
                if alt.len() != 1
                    || !b"ACGT".contains(&alt[0])
                    || alt[0] == bases[p - 1]
                    || *info != "."
                    || ad[2] != 0
                    || ad[0] == 0
                    || ad[1] == 0
                    || ad[0] + ad[1] != dp
                    || gq == 0
                    || pl[1] != 0
                    || pl.iter().enumerate().any(|(i, &x)| i != 1 && x == 0)
                {
                    return Err("unsupported SNP evidence".into());
                }
                Record {
                    end: p,
                    alt: Some(alt[0] as char),
                    dp,
                    gq,
                    min_dp: None,
                    ad: Some(ad),
                    pl,
                }
            }
            _ => return Err("unsupported ALT, FORMAT, or genotype".into()),
        };
        if rec.gq > 99 {
            return Err("GQ must be 0..99".into());
        }
        last = rec.end;
        records.insert(p, rec);
    }
    if records.is_empty() {
        return Err("empty track is unsupported".into());
    }
    Ok(Track {
        sample,
        metadata,
        records,
    })
}

pub fn merge(reference: &str, a: &str, b: &str) -> Result<String> {
    let (contig, bases) = parse_ref(reference)?;
    let mut tracks = [
        read_track(a, contig, &bases)?,
        read_track(b, contig, &bases)?,
    ];
    tracks.sort_by(|a, b| a.sample.cmp(&b.sample));
    if tracks[0].sample == tracks[1].sample || tracks[0].metadata != tracks[1].metadata {
        return Err("sample names must be distinct and input metadata identical".into());
    }
    let mut boundaries = BTreeSet::new();
    for track in &tracks {
        for (start, record) in &track.records {
            boundaries.insert(*start);
            boundaries.insert(record.end + 1);
        }
    }
    let mut output = tracks[0].metadata.join("\n");
    output.push_str(
        "\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth\">\n",
    );
    output.push_str(&format!(
        "{HEADER}{}\t{}\n",
        tracks[0].sample, tracks[1].sample
    ));
    let events = boundaries.into_iter().collect::<Vec<_>>();
    for window in events.windows(2) {
        let p = window[0];
        let end = window[1] - 1;
        let active = tracks.each_ref().map(|t| {
            t.records
                .range(..=p)
                .next_back()
                .map(|(_, r)| r)
                .filter(|r| r.end >= p)
        });
        let present = active.iter().flatten().copied().collect::<Vec<_>>();
        if present.is_empty() {
            continue;
        }
        let snps = present.iter().filter_map(|r| r.alt).collect::<Vec<_>>();
        if snps.len() > 1 {
            return Err("coincident SNPs are unsupported".into());
        }
        let snp = !snps.is_empty();
        let (alt, info) = if let Some(alt) = snps.first() {
            (
                format!("{alt},<NON_REF>"),
                format!("DP={}", present.iter().map(|r| r.dp).sum::<u32>()),
            )
        } else {
            (
                "<NON_REF>".into(),
                if end == p {
                    ".".into()
                } else {
                    format!("END={end}")
                },
            )
        };
        let mut fmt = vec!["GT"];
        if snp {
            fmt.push("AD");
        }
        fmt.extend(["DP", "GQ"]);
        if present.iter().any(|r| r.min_dp.is_some()) {
            fmt.push("MIN_DP");
        }
        fmt.push("PL");
        let [left, right] = active.map(|r| {
            r.map(|r| r.sample(&fmt, snp))
                .unwrap_or_else(|| "./.".into())
        });
        let r = bases[p - 1] as char;
        output.push_str(&format!(
            "{contig}\t{p}\t.\t{r}\t{alt}\t.\t.\t{info}\t{}\t{left}\t{right}\n",
            fmt.join(":")
        ));
    }
    Ok(output)
}

fn validate_output(path: &Path) -> Result<()> {
    const SUFFIX: &str = ".g.vcf";
    let raw_path = path.to_str().ok_or("output path must be UTF-8")?;
    let stem = path
        .file_name()
        .and_then(|name| name.to_str())
        .and_then(|name| name.strip_suffix(SUFFIX))
        .filter(|stem| !stem.is_empty())
        .ok_or("output must have a nonempty stem followed by .g.vcf")?;
    if !raw_path.ends_with(SUFFIX) || stem.trim().is_empty() {
        return Err("output must have a nonempty stem followed by .g.vcf".into());
    }
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut sidecar = path.as_os_str().to_os_string();
        sidecar.push(suffix);
        match fs::symlink_metadata(Path::new(&sidecar)) {
            Ok(_) => {
                return Err(format!(
                    "conflicting index sidecar: {}",
                    Path::new(&sidecar).display()
                )
                .into());
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
    }
    Ok(())
}

fn run() -> Result<()> {
    let args = env::args_os().collect::<Vec<_>>();
    let [_, r, a, b, o] = args.as_slice() else {
        return Err("usage: combine_gvcfs_dev REF.fa A.g.vcf B.g.vcf NEW.g.vcf".into());
    };
    let dest = Path::new(o);
    validate_output(dest)?;
    let output = merge(
        &read_small(Path::new(r))?,
        &read_small(Path::new(a))?,
        &read_small(Path::new(b))?,
    )?;
    write_new_file(dest, output.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        let _ = writeln!(io::stderr(), "combine_gvcfs_dev: {e}");
        std::process::exit(2);
    }
}
