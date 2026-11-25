//! Internal final-row path for honestly labeled artificial merged single-SNP data.
//! No CLI admission. Original source/biological caller contracts are untouched.
#[allow(dead_code)]
#[path = "depth_annotations.rs"]
mod depth;
use depth as depth_annotations;
#[allow(dead_code)]
#[path = "qd_annotation.rs"]
mod qd_annotation;
#[path = "qd_rng.rs"]
mod qd_rng;
#[path = "block_partition.rs"]
mod partition;
#[allow(dead_code)]
#[path = "../examples/joint_genotype_projection_dev.rs"]
mod projection;
#[allow(dead_code)]
#[path = "schema.rs"]
mod schema;
#[allow(dead_code)]
#[path = "strand_annotations.rs"]
mod strand;
use gatk_rust::{allele_frequency as af, bounded_annotations as info, inbreeding_coeff as ic};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn number(s: &str, max: u32) -> Result<u32> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("unsigned scalar".into());
    }
    let n: u32 = s.parse()?;
    if n > max {
        return Err("scalar budget".into());
    }
    Ok(n)
}
fn vector(s: &str, size: usize) -> Result<Vec<u32>> {
    let v = s
        .split(',')
        .map(|x| number(x, 10000))
        .collect::<Result<Vec<_>>>()?;
    if v.len() != size || !v.contains(&0) {
        return Err("normalized PL cardinality".into());
    }
    Ok(v)
}
fn id(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}

/// Validates all input first, infers AF from merged PL, projects each sample,
/// then computes IC and other INFO from that new evidence and renders one VCF.
pub fn generate(reference: &str, merged: &str) -> Result<String> {
    generate_profile(reference, merged, false)
}
/// Internal positive-depth annotated artificial profile, not native admission.
pub fn generate_annotated(reference: &str, merged: &str) -> Result<String> {
    generate_profile(reference, merged, true)
}
fn generate_profile(reference: &str, merged: &str, annotated: bool) -> Result<String> {
    if !merged.starts_with("##fileformat=VCFv4.2\n")
        || merged.len() > 1 << 20
        || reference.len() > 8192
    {
        return Err("input budget".into());
    }
    let mut fasta = reference.lines();
    let name = fasta
        .next()
        .and_then(|x| x.strip_prefix('>'))
        .ok_or("FASTA")?;
    let bases = fasta.collect::<String>();
    if !id(name)
        || bases.len() < 3
        || bases.len() > 4096
        || !bases.bytes().all(|b| b"ACGT".contains(&b))
    {
        return Err("bounded reference".into());
    }
    let contig = format!("##contig=<ID={name},length={}>", bases.len());
    let mut required = if annotated {
        include_str!("artificial-annotated-schema.txt")
    } else {
        include_str!("artificial-merged-schema.txt")
    }
    .lines()
    .collect::<BTreeSet<_>>();
    let mut seen = BTreeSet::new();
    let mut cmd = false;
    let mut rust_source = false;
    let mut has_contig = false;
    let mut names = Vec::new();
    let mut rows = Vec::new();
    for line in merged.lines() {
        if names.is_empty() {
            if let Some(h) =
                line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            {
                names = h.split('\t').collect();
                if !required.is_empty()
                    || !cmd
                    || !has_contig
                    || ![6, 12, 32].contains(&names.len())
                    || (annotated && ![6, 12].contains(&names.len()))
                    || names.iter().any(|x| !id(x))
                    || names.windows(2).any(|x| x[0] >= x[1])
                {
                    return Err("artificial header/count/order".into());
                }
            } else {
                if line.len() > 65536 || seen.len() > 64 || !seen.insert(line) {
                    return Err("metadata budget/duplicate".into());
                }
                if line == contig {
                    has_contig = true;
                } else if line.starts_with("##GATKCommandLine=") {
                    if cmd {
                        return Err("duplicate original merge metadata".into());
                    }
                    if rust_source {
                        return Err("mixed provenance".into());
                    }
                    schema::validate_command_provenance(line, "CombineGVCFs")?;
                    cmd = true;
                } else if annotated && line == "##source=gatkrs-artificial-merge-internal" {
                    if cmd || !required.remove("##source=CombineGVCFs") {
                        return Err("mixed provenance".into());
                    }
                    rust_source = true;
                    cmd = true;
                } else if !required.remove(line) {
                    return Err("unknown artificial schema/source".into());
                }
            }
        } else {
            rows.push(line.split('\t').collect::<Vec<_>>());
        }
    }
    if !annotated && rows.len() != 3 {
        return Err("unannotated three-row contract".into());
    }
    let spans = partition::spans(&rows, bases.len(), 9 + names.len())?;
    let sites = rows
        .iter()
        .enumerate()
        .filter(|(_, f)| f[4] != "<NON_REF>")
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    if sites.len() != 1 {
        return Err("exact single SNP".into());
    }
    let site_index = sites[0];
    let site = spans[site_index].0;
    if site < 2 || site >= bases.len() {
        return Err("internal SNP required".into());
    }
    let mut evidence = Vec::new();
    let mut arguments = Vec::new();
    let mut total = 0;
    let mut sb = Vec::new();
    let mut annotations = BTreeMap::new();
    for (i, f) in rows.iter().enumerate() {
        let pos = number(f[1], bases.len() as u32)? as usize;
        if pos == 0
            || f[0] != name
            || f[2] != "."
            || f[3].as_bytes() != [bases.as_bytes()[pos - 1]]
            || f[5] != "."
            || f[6] != "."
        {
            return Err("record identity/REF".into());
        }
        let is_site = i == site_index;
        if is_site {
            let alt = f[4]
                .strip_suffix(",<NON_REF>")
                .ok_or("single concrete ALT")?;
            if alt.len() != 1
                || !b"ACGT".contains(&alt.as_bytes()[0])
                || alt == f[3]
                || f[8]
                    != if annotated {
                        "GT:AD:DP:GQ:MIN_DP:PL:SB"
                    } else {
                        "GT:AD:DP:GQ:MIN_DP:PL"
                    }
            {
                return Err("single SNP format".into());
            }
        } else if f[4] != "<NON_REF>" || f[8] != "GT:DP:GQ:MIN_DP:PL" {
            return Err("contiguous reference blocks".into());
        }
        for s in &f[9..] {
            let v = s.split(':').collect::<Vec<_>>();
            if (v.len() != if is_site { 6 } else { 5 } && !(annotated && is_site && v.len() == 7))
                || v[0] != "./."
            {
                return Err("merged FORMAT/GT".into());
            }
            let offset = usize::from(is_site);
            let dp = number(v[1 + offset], 200)?;
            let gq = number(v[2 + offset], 99)?;
            if dp == 0 || gq == 0 {
                return Err("positive nonflat evidence only".into());
            }
            let pl = vector(v[4 + offset], if is_site { 6 } else { 3 })?;
            if pl.iter().all(|x| *x == 0) {
                return Err("flat unsupported".into());
            }
            if !is_site {
                if v[3] != v[1] || pl[0] != 0 || pl[1] != gq || pl[2] <= pl[1] {
                    return Err("reference block evidence".into());
                }
            } else {
                let args = vec![
                    v[2].into(),
                    v[3].into(),
                    v[4].into(),
                    v[5].into(),
                    v[1].into(),
                ];
                // Validate every sample's projection before any output is built.
                projection::project_fields_capped(&args)?;
                total += dp;
                evidence.push(af::Evidence::Present {
                    depth: dp,
                    pl: pl.try_into().unwrap(),
                });
                if annotated && v.len() == 7 {
                    let counts = v[6]
                        .split(',')
                        .map(|x| number(x, 200))
                        .collect::<Result<Vec<_>>>()?;
                    if counts.len() != 4 || counts.iter().sum::<u32>() != dp || v[4] != "." {
                        return Err("artificial SB/depth contract".into());
                    }
                    let ad = v[1]
                        .split(',')
                        .map(|x| number(x, 200))
                        .collect::<Result<Vec<_>>>()?;
                    if ad.len() != 3
                        || ad[2] != 0
                        || counts[0] + counts[1] != ad[0]
                        || counts[2] + counts[3] != ad[1]
                    {
                        return Err("SB versus AD inconsistent".into());
                    }
                    sb.push(<[u32; 4]>::try_from(counts).map_err(|_| "SB cardinality")?);
                } else if annotated && (v[1] != "." || v[4] != v[2]) {
                    return Err(
                        "reference contributor must have absent SB/AD and matching MIN_DP".into(),
                    );
                }
                arguments.push(args);
            }
        }
        if is_site {
            if annotated {
                for field in f[7].split(';') {
                    let (key, value) = field.split_once('=').ok_or("INFO scalar")?;
                    if annotations.insert(key, value).is_some() {
                        return Err("duplicate INFO".into());
                    }
                }
                if annotations.keys().copied().collect::<Vec<_>>()
                    != [
                        "BaseQRankSum",
                        "DP",
                        "MQRankSum",
                        "RAW_MQandDP",
                        "ReadPosRankSum",
                    ]
                    || annotations["DP"] != total.to_string()
                {
                    return Err("annotated INFO contract".into());
                }
                for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
                    let x: f64 = annotations[key].parse()?;
                    if !x.is_finite() || x.abs() > 12.0 {
                        return Err("RankSum budget".into());
                    }
                }
            } else if f[7] != format!("DP={total}") {
                return Err("site depth inconsistent".into());
            }
        }
    }
    let q = af::calculate_artificial(&evidence)?;
    if q.qual < 30.0 || q.snp_qual < 30.0 {
        return Err("low-confidence emission unverified".into());
    }
    let mut values = Vec::new();
    let mut pls = Vec::new();
    let mut depths = Vec::new();
    let mut ic_samples = Vec::new();
    let mut ac = 0_u32;
    for args in arguments {
        let text = projection::project_fields_capped(&args)?;
        let p = text.split('\t').collect::<Vec<_>>();
        let call = match p[0] {
            "0/0" => ic::Call::Reference,
            "0/1" => {
                ac += 1;
                ic::Call::Heterozygous
            }
            _ => return Err("only ref/het artificial evidence verified".into()),
        };
        let pl: [u32; 3] = vector(p[3], 3)?.try_into().unwrap();
        let ad = p[4]
            .split(',')
            .map(|x| number(x, 200))
            .collect::<Result<Vec<_>>>()?;
        depths.push((p[0].to_owned(), <[u32; 2]>::try_from(ad).map_err(|_| "AD")?));
        pls.push(pl);
        ic_samples.push(ic::Sample {
            call,
            pl: Some(pl),
            gq: Some(number(p[2], 99)?),
        });
        values.push(format!("{}:{}:{}:{}:{}", p[0], p[4], p[1], p[2], p[3]));
    }
    let an = 2 * names.len() as u32;
    if ac == 0 || ac > names.len() as u32 / 2 {
        return Err("artificial contributor range".into());
    }
    let samples = depths
        .iter()
        .map(|(gt, ad)| depth::Sample { gt, ad: *ad })
        .collect::<Vec<_>>();
    let mut fields = BTreeMap::new();
    fields.insert("AC", ac.to_string());
    fields.insert("AN", an.to_string());
    fields.insert("DP", total.to_string());
    fields.insert("AF", info::vcf_double(f64::from(ac) / f64::from(an))?);
    fields.insert("MLEAC", q.mle_snp_count.to_string());
    fields.insert(
        "MLEAF",
        info::vcf_double((f64::from(q.mle_snp_count) / f64::from(an)).min(1.0))?,
    );
    // This function has validated exactly one site. One fresh invocation stream
    // is therefore correct; it must be lifted if the single-site contract changes.
    let qd = if annotated {
        qd_annotation::annotate_artificial(q.qual, &samples, &mut qd_rng::QdStream::default())?
    } else {
        depth::qd_artificial(q.qual, &samples)?
    };
    fields.insert("QD", qd);
    fields.insert("ExcessHet", info::excess_het_artificial(&pls)?);
    if annotated {
        let (fs, sor) = strand::annotations_by_sample(&sb)?;
        fields.insert("FS", fs);
        fields.insert("SOR", sor);
        let (_, count) = annotations["RAW_MQandDP"]
            .split_once(',')
            .ok_or("raw MQ cardinality")?;
        if number(count, 200)? != sb.iter().flatten().sum::<u32>() {
            return Err("raw MQ contributor depth inconsistent".into());
        }
        fields.insert("MQ", depth::mq(annotations["RAW_MQandDP"])?);
        for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
            fields.insert(key, info::vcf_double(annotations[key].parse()?)?);
        }
    }
    let ic = ic::annotate(&ic_samples)?;
    if let Some(value) = ic.value {
        fields.insert("InbreedingCoeff", value);
    }
    let mut out =
        format!("##fileformat=VCFv4.2\n##source=gatkrs-artificial-joint-internal\n{contig}\n");
    for key in fields.keys() {
        let count = if ["AC", "AF", "MLEAC", "MLEAF"].contains(key) {
            "A"
        } else {
            "1"
        };
        let ty = if ["AC", "AN", "DP", "MLEAC"].contains(key) {
            "Integer"
        } else {
            "Float"
        };
        out.push_str(&format!("##INFO=<ID={key},Number={count},Type={ty},Description=\"Internal artificial cohort annotation\">\n"));
    }
    for (key, count, ty) in [
        ("GT", "1", "String"),
        ("AD", "R", "Integer"),
        ("DP", "1", "Integer"),
        ("GQ", "1", "Integer"),
        ("PL", "G", "Integer"),
    ] {
        out.push_str(&format!(
            "##FORMAT=<ID={key},Number={count},Type={ty},Description=\"Genotype evidence\">\n"
        ));
    }
    out.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        names.join("\t")
    ));
    let info = fields
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(";");
    out.push_str(&format!(
        "{name}\t{site}\t.\t{}\t{}\t{}\t.\t{info}\tGT:AD:DP:GQ:PL\t{}\n",
        rows[site_index][3],
        rows[site_index][4].split(',').next().unwrap(),
        depth::cohort_qual(q.qual)?,
        values.join("\t")
    ));
    Ok(out)
}
