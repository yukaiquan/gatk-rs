//! Restricted standalone finalization of a persisted absolute SNP/reference merge.
use crate::{
    absolute_pair_replay::{self, Product},
    auto_mixed_calls, called_frequencies, combined_block_input,
    reference_session::Session,
};
use std::{fs::File, io::Read, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn nums(v: &[u32]) -> String {
    v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}
fn vcf_floats(v: &[f64]) -> std::result::Result<String, &'static str> {
    v.iter()
        .map(|&x| crate::bounded_annotations::vcf_double(x))
        .collect::<std::result::Result<Vec<_>, _>>()
        .map(|v| v.join(","))
}

fn snapshot(path: &Path) -> Result<Vec<u8>> {
    let f = File::open(path)?;
    if !f.metadata()?.is_file() {
        return Err("regular input required".into());
    }
    let mut b = Vec::new();
    f.take((1 << 20) + 1).read_to_end(&mut b)?;
    if b.len() > 1 << 20 {
        return Err("input budget".into());
    }
    Ok(b)
}
fn read(path: &Path, csi: bool) -> Result<String> {
    if !csi {
        return crate::diagnostic_gvcf_input::read(path, false);
    }
    let n = path.to_str().ok_or("path")?;
    if !n.ends_with(".g.vcf.gz") {
        return Err("explicit CSI requires .g.vcf.gz".into());
    }
    for suffix in [".tbi", ".idx"] {
        match std::fs::symlink_metadata(format!("{n}{suffix}")) {
            Ok(_) => return Err("ambiguous sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    crate::csi_association::read_checked(File::open(path)?, File::open(format!("{n}.csi"))?)
}
pub fn genotype(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    merged: &Path,
    csi: bool,
    products: &[Product],
) -> Result<String> {
    genotype_profile(
        reference,
        contig,
        window,
        merged,
        csi,
        products,
        ([2, 2], 1),
    )
}
/// Balanced six-ploid SNP plus covered diploid reference; explicit development only.
pub fn genotype_hexaploid_reference(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    merged: &Path,
    csi: bool,
    products: &[Product],
) -> Result<String> {
    genotype_profile(
        reference,
        contig,
        window,
        merged,
        csi,
        products,
        ([6, 2], 1),
    )
}
/// Explicit homogeneous six-ploid single-SNP/reference development pair.
pub fn genotype_six_pair(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    merged: &Path,
    csi: bool,
    products: &[Product],
) -> Result<String> {
    genotype_profile(
        reference,
        contig,
        window,
        merged,
        csi,
        products,
        ([6, 6], 1),
    )
}
/// Standalone persisted two-SNP finalization, not default CLI admission.
pub fn genotype_two_snp_pair(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    merged: &Path,
    csi: bool,
    products: &[Product],
) -> Result<String> {
    genotype_profile(
        reference,
        contig,
        window,
        merged,
        csi,
        products,
        ([6, 6], 2),
    )
}
fn genotype_profile(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    merged: &Path,
    csi: bool,
    products: &[Product],
    profile: ([usize; 2], usize),
) -> Result<String> {
    let (ploidies, count) = profile;
    if count != 1 && !(count == 2 && ploidies == [6, 6]) {
        return Err("unsupported final event count".into());
    }
    if !matches!(ploidies, [2, 2] | [6, 2] | [6, 6]) {
        return Err("unsupported final pair ploidies".into());
    }
    let hexaploid = ploidies[0] == 6;
    let original = snapshot(merged)?;
    let index = if csi {
        Some(snapshot(Path::new(&format!("{}.csi", merged.display())))?)
    } else {
        None
    };
    let text = read(merged, csi)?;
    let mut session = Session::open(reference)?;
    let expected = absolute_pair_replay::merge_profile(
        reference,
        contig,
        window.0,
        window.1,
        products,
        &mut session,
        profile,
    )?;
    if text != expected {
        return Err("persisted absolute merge/replay mismatch".into());
    }
    // Parse the independently read file bytes, never the replay result.
    // Transport already checked full EOF/CRC and association once.
    let parsed = session.request(|v| {
        let w = v.record_window(contig, window.0, window.1)?;
        combined_block_input::parse_with_singletons(&text, &w, window.0, window.1)
            .map_err(Into::into)
    })?;
    let mut observed_ploidies = parsed.ploidies.clone();
    observed_ploidies.sort_unstable();
    let mut expected_ploidies = ploidies;
    expected_ploidies.sort_unstable();
    if observed_ploidies != expected_ploidies
        || parsed
            .records
            .iter()
            .filter(|r| r.kind == combined_block_input::Kind::Variant)
            .count()
            != count
        || parsed
            .records
            .iter()
            .any(|r| r.kind == combined_block_input::Kind::DeletionShadow)
    {
        return Err(if count == 2 {
            "two six-ploid SNPs/reference pair only"
        } else if ploidies == [6, 6] {
            "one six-ploid SNP/reference pair only"
        } else if hexaploid {
            "one six-ploid SNP/diploid reference pair only"
        } else {
            "one diploid SNP/reference pair only"
        }
        .into());
    }
    let contigs = session.request(|v| {
        Ok(v.contigs()
            .iter()
            .map(|(n, l)| (n.to_string(), *l))
            .collect::<Vec<_>>())
    })?;
    let source = if count == 2 {
        "gatk-rust-absolute-two-snp-final-development-v1"
    } else if ploidies == [6, 6] {
        "gatk-rust-absolute-six-pair-final-development-v1"
    } else if hexaploid {
        "gatk-rust-absolute-six-reference-final-development-v1"
    } else {
        "gatk-rust-absolute-snp-final-development-v1"
    };
    let report = render(&text, &parsed, &contigs, source, false)?;
    session.check_unchanged()?;
    if original != snapshot(merged)?
        || index
            != if csi {
                Some(snapshot(Path::new(&format!("{}.csi", merged.display())))?)
            } else {
                None
            }
    {
        return Err("merged file/CSI changed".into());
    }
    if report.len() > 1 << 20 {
        return Err("output budget".into());
    }
    Ok(report)
}
pub(crate) fn render(
    text: &str,
    parsed: &combined_block_input::Combined,
    contigs: &[(String, u64)],
    source: &str,
    omit_trailing_missing: bool,
) -> Result<String> {
    let mut report = format!("##fileformat=VCFv4.2\n##source={source}\n");
    for (n, l) in contigs {
        report.push_str(&format!("##contig=<ID={n},length={l}>\n"));
    }
    for (key, num, ty) in [
        ("AC", "A", "Integer"),
        ("AF", "A", "Float"),
        ("AN", "1", "Integer"),
        ("MLEAC", "A", "Integer"),
        ("MLEAF", "A", "Float"),
        ("DP", "1", "Integer"),
        ("MQ", "1", "Float"),
        ("QD", "1", "Float"),
        ("ExcessHet", "1", "Float"),
        ("FS", "1", "Float"),
        ("SOR", "1", "Float"),
        ("BaseQRankSum", "1", "Float"),
        ("MQRankSum", "1", "Float"),
        ("ReadPosRankSum", "1", "Float"),
    ] {
        report.push_str(&format!("##INFO=<ID={key},Number={num},Type={ty},Description=\"Offline computed or validated {key}\">\n"));
    }
    for (key, num, ty) in [
        ("GT", "1", "String"),
        ("AD", "R", "Integer"),
        ("DP", "1", "Integer"),
        ("GQ", "1", "Integer"),
        ("PL", "G", "Integer"),
    ] {
        report.push_str(&format!(
            "##FORMAT=<ID={key},Number={num},Type={ty},Description=\"Offline {key}\">\n"
        ));
    }
    report.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        parsed.names.join("\t")
    ));
    for d in auto_mixed_calls::calculate(parsed)? {
        let Some(calls) = d.calls else {
            return Err("non-emitted record report not implemented".into());
        };
        let r = parsed
            .records
            .iter()
            .find(|r| r.pos == d.pos)
            .ok_or("record")?;
        let gt: Vec<_> = calls.samples.iter().map(|c| c.gt.clone()).collect();
        let (an, mleaf) = called_frequencies::calculate(&d.mle, &gt)?;
        let (ac_an, af) = called_frequencies::calculate(&calls.ac, &gt)?;
        if an != calls.an || ac_an != an {
            return Err("inconsistent called AN".into());
        }
        let alt = d.keep[1..]
            .iter()
            .map(|&i| r.alternates[i - 1].as_str())
            .collect::<Vec<_>>()
            .join(",");

        let line = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .find(|l| l.split('\t').nth(1).and_then(|p| p.parse::<u64>().ok()) == Some(r.pos))
            .ok_or("input INFO record")?;
        let columns: Vec<_> = line.split('\t').collect();
        let (dp, mq) = crate::narrow_vcf_info::finalize(columns[7])?;
        let retained_all = r
            .alternates
            .iter()
            .enumerate()
            .all(|(i, a)| a == "<NON_REF>" || d.keep.contains(&(i + 1)));
        let ranks = crate::narrow_vcf_info::rank_sums(columns[7], retained_all)?;
        let strand = crate::sample_strand_bias::from_columns(&columns)?;
        let strand_text = match strand {
            Some((fs, sor)) => format!(";FS={fs:.3};SOR={sor:.3}"),
            None => String::new(),
        };
        if strand.is_some() && !retained_all {
            return Err("SB allele-subset boundary unverified".into());
        }
        let ads: Vec<_> = r
            .samples
            .iter()
            .map(|s| {
                s.format
                    .ad
                    .as_ref()
                    .map(|v| d.keep.iter().map(|&i| v[i]).collect::<Vec<_>>())
            })
            .collect();
        let annotation_samples: Vec<_> = calls
            .samples
            .iter()
            .zip(&r.samples)
            .zip(&ads)
            .map(|((c, s), ad)| crate::final_quality_annotations::Sample {
                gt: &c.gt,
                ad: ad.as_deref(),
                dp: Some(s.dp),
                pl: c.pl.as_deref(),
            })
            .collect();
        let qd = crate::final_quality_annotations::qd(d.af.qual, &annotation_samples)?
            .ok_or("QD unavailable")?;
        let eh = crate::final_quality_annotations::excess_het(d.keep.len(), &annotation_samples)?;
        let quality_text = match eh {
            Some(eh) => format!(";QD={qd:.2};ExcessHet={eh}"),
            None => format!(";QD={qd:.2}"),
        };
        report.push_str(&format!("{}\t{}\t.\t{}\t{}\t{:.2}\t.\tAC={};AF={};AN={};DP={};MLEAC={};MLEAF={};MQ={:.2}{}{}{}\tGT:AD:DP:GQ:PL",columns[0],r.pos,r.reference,alt,d.af.qual,nums(&calls.ac),vcf_floats(&af)?,an,dp,nums(&d.mle),vcf_floats(&mleaf)?,mq,ranks,strand_text,quality_text));
        for (c, s) in calls.samples.iter().zip(&r.samples) {
            let g =
                c.gt.iter()
                    .map(|a| a.map(|v| v.to_string()).unwrap_or(".".into()))
                    .collect::<Vec<_>>()
                    .join("/");
            if c.pl.is_none() {
                if omit_trailing_missing {
                    report.push_str(&format!("\t{g}"));
                } else {
                    report.push_str(&format!("\t{g}:.:.:.:."));
                }
                continue;
            }
            let ad = s
                .format
                .ad
                .as_ref()
                .map(|v| d.keep.iter().map(|&i| v[i]).collect::<Vec<_>>());
            let depths = crate::genotype_depth_cleanup::cleanup(
                d.keep.len(),
                true,
                ad.as_deref(),
                Some(s.dp),
                s.min_dp,
            )?;
            report.push_str(&format!(
                "\t{g}:{}:{}:{}:{}",
                depths.ad.as_deref().map(nums).unwrap_or(".".into()),
                depths.dp.ok_or("covered DP missing")?,
                c.gq.map(|x| x.to_string()).unwrap_or(".".into()),
                c.pl.as_deref().map(nums).unwrap_or(".".into())
            ));
        }
        report.push('\n');
    }
    Ok(report)
}
