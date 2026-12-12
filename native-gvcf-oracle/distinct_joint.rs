//! Full or single-ALT-retention native distinct-ALT slice. Caller supplies strict merge_distinct output.
use super::joint::depth_annotations as depth;
#[path = "retained_call.rs"]
pub(crate) mod retained;
use super::joint::strands as strand;
use gatk_rust::bounded_annotations::{excess_het, vcf_double};
use std::collections::BTreeMap;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn vector<const N: usize>(s: &str) -> Result<[u32; N]> {
    s.split(',')
        .map(str::parse)
        .collect::<std::result::Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "distinct joint cardinality".into())
}
fn csv<T: ToString>(v: &[T]) -> String {
    v.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
pub fn joint(merged: &str) -> Result<String> {
    joint_mode::<2>(merged, None, false)
}
/// Explicit multi-site entry only; all retained ALT sites share the invocation's QD state.
pub fn joint_with_qd_stream(
    merged: &str,
    state: &mut super::joint::qd_rng::QdStream,
) -> Result<String> {
    joint_mode::<2>(merged, Some(state), false)
}
/// Only a validated deletion/SNP pair may supply this interior row.
pub fn joint_star(merged: &str) -> Result<String> {
    joint_mode::<2>(merged, None, true)
}
/// Full independent overlap-trio validation must precede this interior-row calculation.
pub fn joint_star_three(merged: &str) -> Result<String> {
    joint_mode::<3>(merged, None, true)
}
fn joint_mode<const N: usize>(
    merged: &str,
    state: Option<&mut super::joint::qd_rng::QdStream>,
    star: bool,
) -> Result<String> {
    let header = merged
        .lines()
        .find(|l| l.starts_with("#CHROM\t"))
        .ok_or("missing samples")?;
    if header.split('\t').count() != 9 + N {
        return Err("sample count outside selected joint contract".into());
    }
    let rows: Vec<_> = merged
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    if rows.iter().any(|r| r.len() != 9 + N) {
        return Err("invalid merged row".into());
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
        || alt[..2].iter().enumerate().any(|(i, a)| {
            a.len() != 1 || !(b"ACGT".contains(&a.as_bytes()[0]) || (star && i == 1 && *a == "*"))
        })
        || f[8]
            != if N == 3 {
                "GT:AD:DP:GQ:MIN_DP:PL:SB"
            } else {
                "GT:AD:DP:GQ:PL:SB"
            }
    {
        return Err("distinct SNP layout".into());
    }
    let mut pls = [[0; 10]; N];
    let mut ads = [[0; 4]; N];
    let mut dps = [0; N];
    let mut sb = Vec::new();
    for i in 0..N {
        let mut s: Vec<_> = f[9 + i].split(':').collect();
        if N == 3 && s.len() == 6 && s[1] == "." {
            dps[i] = s[2].parse()?;
            if dps[i] == 0 || s[2] != s[4] {
                return Err("covered reference MIN_DP".into());
            }
            // Broad hom-ref missing-AD completion: only the validated covered reference
            // track reaches here. No strand counts or ALT observations are invented.
            ads[i] = [dps[i], 0, 0, 0];
            pls[i] = vector(s[5])?;
            continue;
        }
        if N == 3 {
            if s.len() != 7 || s[4] != "." {
                return Err("variant MIN_DP".into());
            }
            s.remove(4);
        }
        if s.len() != 6 {
            return Err("sample layout".into());
        }
        ads[i] = vector(s[1])?;
        dps[i] = s[2].parse::<u32>()?;
        pls[i] = vector(s[4])?;
        if !(1..=200).contains(&dps[i]) || ads[i].iter().sum::<u32>() != dps[i] {
            return Err("bounded sample depth required".into());
        }
        let counts: [u32; 4] = vector(s[5])?;
        if counts
            .iter()
            .try_fold(0_u32, |a, &b| a.checked_add(b))
            .ok_or("SB overflow")?
            <= 2
        {
            return Err("small SB contributor unverified".into());
        }
        sb.push(counts);
    }
    let inputs: BTreeMap<_, _> = f[7]
        .split(';')
        .map(|t| t.split_once('=').ok_or("INFO value"))
        .collect::<std::result::Result<_, _>>()?;
    // Validate shared annotation/input bounds even when inference produces no data row.
    let (fs, sor) = strand::annotations_by_sample(&sb)?;
    let mq = depth::mq(inputs.get("RAW_MQandDP").ok_or("raw MQ required")?)?;
    let mut ranks = BTreeMap::new();
    for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
        if let Some(value) = inputs.get(key) {
            ranks.insert(key.to_string(), vcf_double(value.parse()?)?);
        }
    }
    if star && alt[1] != "*" {
        return Err("star layout required".into());
    }
    let call = if star && N == 3 {
        retained::call_star_three(pls.as_slice().try_into()?, ads.as_slice().try_into()?)?
    } else if star {
        retained::call_star(pls.as_slice().try_into()?, ads.as_slice().try_into()?)?
    } else {
        retained::call(pls.as_slice().try_into()?, ads.as_slice().try_into()?)?
    };
    if star && call.as_ref().is_none_or(|c| c.keep != [0, 1, 2]) {
        return Err("star requires confident full retention".into());
    }
    let Some(call) = call else {
        // Strict native source validation has succeeded. No confident retained ALT is a
        // valid default GenotypeGVCFs outcome, not a generic fallback for errors.
        return output_header(merged, header);
    };
    if !matches!(call.keep.as_slice(), [0, 1, 2] | [0, 1] | [0, 2]) {
        return Err("unverified retention shape".into());
    }
    let trimmed = call.keep.len() == 2;
    let mut ac = vec![0_u32; call.keep.len() - 1];
    let mut genotypes = Vec::new();
    let mut best_pl = [[0; 3]; N];
    let mut qd_ad = [[0; 2]; N];
    for (i, p) in call.samples.iter().enumerate() {
        if trimmed {
            if !matches!(p.gt, [0, 0] | [0, 1]) {
                return Err("unverified trimmed genotype".into());
            }
            if p.gt == [0, 1] {
                ac[0] += 1;
            }
            best_pl[i] =
                p.pl.clone()
                    .try_into()
                    .map_err(|_| "trimmed likelihood count")?;
            qd_ad[i] = p.ad.clone().try_into().map_err(|_| "trimmed depth count")?;
        } else {
            if p.gt[0] != 0
                || (!(1..=2).contains(&p.gt[1]) && !(N == 3 && star && p.gt == [0, 0]))
                || (p.gt[1] > 0 && p.ad[3 - p.gt[1]] != 0)
            {
                return Err("only ref/unique-ALT heterozygotes verified".into());
            }
            if p.gt[1] > 0 {
                ac[p.gt[1] - 1] += 1;
            }
            // GenotypeUtils best-ALT normalization for reference-containing genotypes.
            let best = if p.pl[3] < p.pl[1] { 2 } else { 1 };
            if p.gt[1] > 0 && best != p.gt[1] {
                return Err("ambiguous best ALT".into());
            }
            best_pl[i] = [
                p.pl[0],
                p.pl[best * (best + 1) / 2],
                p.pl[best * (best + 1) / 2 + best],
            ];
            qd_ad[i] = [p.ad[0], p.ad[1] + p.ad[2]];
        }
        genotypes.push(format!(
            "0/{}:{}:{}:{}:{}",
            p.gt[1],
            csv(&p.ad),
            dps[i],
            p.gq.min(99),
            csv(&p.pl)
        ));
    }
    if (!trimmed && ac != [1, 1]) || (trimmed && ac != [1]) {
        return Err("distinct contributors required".into());
    }
    let mut info = BTreeMap::<String, String>::new();
    info.insert("AC".into(), csv(&ac));
    info.insert("AN".into(), (2 * N).to_string());
    info.insert(
        "AF".into(),
        ac.iter()
            .map(|x| vcf_double(f64::from(*x) / (2 * N) as f64))
            .collect::<std::result::Result<Vec<_>, _>>()?
            .join(","),
    );
    info.insert("DP".into(), dps.iter().sum::<u32>().to_string());
    info.insert("MLEAC".into(), csv(&call.mle));
    info.insert(
        "MLEAF".into(),
        call.mle
            .iter()
            .map(|x| vcf_double((f64::from(*x) / (2 * N) as f64).min(1.0)))
            .collect::<std::result::Result<Vec<_>, _>>()?
            .join(","),
    );
    info.insert("FS".into(), fs);
    info.insert("SOR".into(), sor);
    info.insert(
        "ExcessHet".into(),
        if N == 3 {
            gatk_rust::bounded_annotations::excess_het_three(best_pl.as_slice().try_into()?)?
        } else {
            excess_het(best_pl.as_slice().try_into()?)?
        },
    );
    let samples: [depth::Sample; N] = std::array::from_fn(|i| depth::Sample {
        gt: if call.samples[i].gt == [0, 0] {
            "0/0"
        } else {
            "0/1"
        },
        ad: qd_ad[i],
    });
    let qd = if let Some(state) = state {
        let raw = depth::raw_qd(call.qual, samples.as_slice().try_into()?)?;
        depth::decimal_two(state.adjust(raw)?)?
    } else {
        if N == 3 {
            depth::qd_three(call.qual, samples.as_slice().try_into()?)?
        } else {
            depth::qd(call.qual, samples.as_slice().try_into()?)?
        }
    };
    info.insert("QD".into(), qd);
    info.insert("MQ".into(), mq);
    info.extend(ranks);
    let mut output = output_header(merged, header)?;
    output.push_str(&format!(
        "{}\t{}\t.\t{}\t{}\t{:.2}\t.\t{}\tGT:AD:DP:GQ:PL\t{}\n",
        f[0],
        f[1],
        f[3],
        call.keep[1..]
            .iter()
            .map(|&i| alt[i - 1])
            .collect::<Vec<_>>()
            .join(","),
        call.qual,
        info.iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(";"),
        genotypes.join("\t")
    ));
    Ok(output)
}

pub(crate) fn output_header(merged: &str, header: &str) -> Result<String> {
    let contig = merged
        .lines()
        .find(|l| l.starts_with("##contig="))
        .ok_or("contig required")?;
    let mut output =
        format!("##fileformat=VCFv4.2\n##source=gatk-rust-native-distinct-joint-dev\n{contig}\n");
    for (key, number, ty, description) in [
        ("AC", "A", "Integer", "Allele counts in called genotypes"),
        ("AF", "A", "Float", "Called allele frequencies"),
        ("AN", "1", "Integer", "Called allele number"),
        ("DP", "1", "Integer", "Total input depth"),
        ("MLEAC", "A", "Integer", "AF model allele counts"),
        ("MLEAF", "A", "Float", "Model allele frequencies"),
        (
            "ExcessHet",
            "1",
            "Float",
            "Phred exact excess heterozygosity test",
        ),
        ("FS", "1", "Float", "Fisher strand bias"),
        ("SOR", "1", "Float", "Symmetric strand odds ratio"),
        ("QD", "1", "Float", "Confidence per variant depth"),
        ("MQ", "1", "Float", "Root mean square mapping quality"),
    ] {
        output.push_str(&format!(
            "##INFO=<ID={key},Number={number},Type={ty},Description=\"{description}\">\n"
        ));
    }
    for l in merged.lines().filter(|l| {
        (l.starts_with("##FORMAT=")
            && !l.starts_with("##FORMAT=<ID=MIN_DP,")
            && !l.starts_with("##FORMAT=<ID=SB,"))
            || ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"]
                .iter()
                .any(|k| l.starts_with(&format!("##INFO=<ID={k},")))
    }) {
        output.push_str(l);
        output.push('\n');
    }
    output.push_str(header);
    output.push('\n');
    Ok(output)
}
