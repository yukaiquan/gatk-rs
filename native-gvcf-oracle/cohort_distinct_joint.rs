//! Only canonical merge_cohort_distinct output, confident full real-ALT retention.
use crate::distinct::retained::{af, projection};
use crate::joint::depth_annotations as depth;
use gatk_rust::bounded_annotations::{excess_het_cohort, excess_het_three, vcf_double};
use std::collections::BTreeMap;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn vector<const N: usize>(s: &str) -> Result<[u32; N]> {
    s.split(',')
        .map(str::parse)
        .collect::<std::result::Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "cohort cardinality".into())
}
fn csv<T: ToString>(v: &[T]) -> String {
    v.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
pub fn joint(merged: &str) -> Result<String> {
    joint_mode(merged, Some(false))
}
/// Separate profile: exactly one real ALT survives default confidence30.
pub fn joint_trim(merged: &str) -> Result<String> {
    joint_mode(merged, Some(true))
}
/// Mixed multi-site orchestration selects retention from the posterior, not errors.
pub fn joint_auto(merged: &str) -> Result<String> {
    joint_mode(merged, None)
}
fn joint_mode(merged: &str, expected_trim: Option<bool>) -> Result<String> {
    let header = merged
        .lines()
        .find(|l| l.starts_with("#CHROM\t"))
        .ok_or("sample header")?;
    let count = header
        .split('\t')
        .count()
        .checked_sub(9)
        .ok_or("header width")?;
    if !(3..=5).contains(&count) {
        return Err("three to five samples required".into());
    }
    let rows: Vec<Vec<_>> = merged
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    if rows.iter().any(|r| r.len() != 9 + count) {
        return Err("row width".into());
    }
    let sites: Vec<_> = rows.iter().filter(|r| r[4] != "<NON_REF>").collect();
    if sites.len() != 1 {
        return Err("one distinct SNP required".into());
    }
    let f = sites[0];
    let alt: Vec<_> = f[4].split(',').collect();
    if alt.len() != 3
        || alt[2] != "<NON_REF>"
        || alt[0] == alt[1]
        || alt[..2]
            .iter()
            .any(|x| x.len() != 1 || !b"ACGT".contains(&x.as_bytes()[0]))
        || f[8] != "GT:AD:DP:GQ:MIN_DP:PL:SB"
    {
        return Err("distinct cohort layout".into());
    }
    let mut evidence = Vec::new();
    let mut likelihoods = Vec::new();
    let mut allele_depths = Vec::new();
    let mut dps = Vec::new();
    let mut sb = [0_u32; 4];
    let mut donors = 0;
    for value in &f[9..] {
        let v: Vec<_> = value.split(':').collect();
        if !(6..=7).contains(&v.len()) {
            return Err("sample layout".into());
        }
        let pl = vector::<10>(v[5])?;
        let dp: u32 = v[2].parse()?;
        let (ad, depth) = if v[1] == "." {
            if v.len() != 6 || v[4] == "." || pl[0] != 0 || pl[1..].contains(&0) {
                return Err("reference evidence contract".into());
            }
            let min: u32 = v[4].parse()?;
            if min > dp {
                return Err("MIN_DP exceeds DP".into());
            }
            ([min, 0, 0, 0], min)
        } else {
            donors += 1;
            if v.len() != 7 || v[4] != "." {
                return Err("contributor evidence contract".into());
            }
            let ad = vector::<4>(v[1])?;
            if ad.iter().sum::<u32>() != dp {
                return Err("AD/DP mismatch".into());
            }
            let strand = vector::<4>(v[6])?;
            for i in 0..4 {
                sb[i] = sb[i].checked_add(strand[i]).ok_or("SB overflow")?;
            }
            (ad, dp)
        };
        if !(1..=200).contains(&depth) || dp > 200 {
            return Err("covered depth required".into());
        }
        evidence.push(af::Evidence::Present { depth, pl });
        likelihoods.push(pl);
        allele_depths.push(ad);
        dps.push(depth);
    }
    if donors != 2 {
        return Err("two variant contributors required".into());
    }
    let q = af::calculate_cohort_real_alts(&evidence)?;
    let keep: Vec<_> = std::iter::once(0)
        .chain(
            q.allele_qual
                .iter()
                .enumerate()
                .filter(|(_, q)| **q >= 30.0)
                .map(|(i, _)| i + 1),
        )
        .collect();
    let trim = keep.len() == 2;
    if q.qual < 30.0 || keep.len() < 2 || expected_trim.is_some_and(|expected| expected != trim) {
        return Err(match expected_trim {
            Some(true) => "trim cohort requires exactly one confident ALT",
            Some(false) => "cohort requires confident full ALT retention",
            None => "mixed cohort low-confidence or no-retained-ALT site unsupported",
        }
        .into());
    }
    let projected = likelihoods
        .iter()
        .zip(&allele_depths)
        .map(|(pl, ad)| projection::project(*pl, *ad, &keep))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let mut ac = vec![0_u32; keep.len() - 1];
    let mut best_pl = Vec::new();
    let mut depths = Vec::new();
    let mut genotypes = Vec::new();
    for (i, p) in projected.iter().enumerate() {
        if p.gt[0] != 0 || p.gt[1] >= keep.len() || (!trim && p.gt[1] > 0 && p.ad[3 - p.gt[1]] != 0)
        {
            return Err("unsupported cohort genotype".into());
        }
        if p.gt[1] > 0 {
            ac[p.gt[1] - 1] += 1;
        }
        let best = if !trim && p.pl[3] < p.pl[1] { 2 } else { 1 };
        best_pl.push([
            p.pl[0],
            p.pl[best * (best + 1) / 2],
            p.pl[best * (best + 1) / 2 + best],
        ]);
        depths.push(depth::Sample {
            gt: if p.gt == [0, 0] { "0/0" } else { "0/1" },
            ad: [p.ad[0], p.ad[1..].iter().sum()],
        });
        genotypes.push(format!(
            "0/{}:{}:{}:{}:{}",
            p.gt[1],
            csv(&p.ad),
            dps[i],
            p.gq.min(99),
            csv(&p.pl)
        ));
    }
    if ac != vec![1; keep.len() - 1] {
        return Err("distinct cohort contributors required".into());
    }
    let inputs: BTreeMap<_, _> = f[7]
        .split(';')
        .map(|s| s.split_once('=').ok_or("INFO value"))
        .collect::<std::result::Result<_, _>>()?;
    let mut info = BTreeMap::<String, String>::new();
    let an = (2 * count) as f64;
    let mle: Vec<_> = keep[1..].iter().map(|i| q.mle_snp_counts[i - 1]).collect();
    for (key, values) in [("AC", &ac), ("MLEAC", &mle)] {
        info.insert(key.into(), csv(values));
    }
    for (key, values) in [("AF", &ac), ("MLEAF", &mle)] {
        info.insert(
            key.into(),
            values
                .iter()
                .map(|x| vcf_double(f64::from(*x) / an))
                .collect::<std::result::Result<Vec<_>, _>>()?
                .join(","),
        );
    }
    info.insert("AN".into(), (2 * count).to_string());
    info.insert("DP".into(), dps.iter().sum::<u32>().to_string());
    let (fs, sor) = crate::joint::strands::annotations(sb)?;
    info.insert("FS".into(), fs);
    info.insert("SOR".into(), sor);
    let eh = if count == 3 {
        excess_het_three(best_pl.as_slice().try_into()?)?
    } else {
        excess_het_cohort(&best_pl)?
    };
    info.insert("ExcessHet".into(), eh);
    let qd = if count == 3 {
        depth::qd_three(q.qual, depths.as_slice().try_into()?)?
    } else {
        depth::qd_cohort(q.qual, &depths)?
    };
    info.insert("QD".into(), qd);
    info.insert(
        "MQ".into(),
        depth::mq(inputs.get("RAW_MQandDP").ok_or("raw MQ")?)?,
    );
    for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
        if let Some(v) = inputs.get(key) {
            info.insert(key.into(), vcf_double(v.parse()?)?);
        }
    }
    let mut output = crate::distinct::output_header(merged, header)?;
    output.push_str(&format!(
        "{}\t{}\t.\t{}\t{}\t{}\t.\t{}\tGT:AD:DP:GQ:PL\t{}\n",
        f[0],
        f[1],
        f[3],
        keep[1..]
            .iter()
            .map(|i| alt[i - 1])
            .collect::<Vec<_>>()
            .join(","),
        depth::cohort_qual(q.qual)?,
        info.iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(";"),
        genotypes.join("\t")
    ));
    Ok(output)
}
