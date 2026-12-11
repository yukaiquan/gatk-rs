//! Offline field report / partial VCF example, not public genotyping admission.
use gatk_rust::{
    auto_mixed_calls, called_frequencies, combined_block_input, reference_session::Session,
};
use std::path::Path;
fn nums(v: &[u32]) -> String {
    v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}
fn floats(v: &[f64]) -> String {
    v.iter()
        .map(|x| format!("{x:.9}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn vcf_floats(v: &[f64]) -> Result<String, &'static str> {
    v.iter()
        .map(|&x| gatk_rust::bounded_annotations::vcf_double(x))
        .collect::<Result<Vec<_>, _>>()
        .map(|v| v.join(","))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    // Strict deletion-pair opt-in: verify the actual persisted input against
    // independently replayed Caller products, then parse that file below.
    let mut deletion_input = None;
    if args.first().is_some_and(|a| a == "--vcf-deletion-pair-v1") {
        if args.len() != 13 {
            return Err("--vcf-deletion-pair-v1 REF CONTIG START END MERGED (deletion|reference BAM GVCF)x2 NEW_OUTPUT".into());
        }
        if std::fs::symlink_metadata(&args[12]).is_ok() {
            return Err("output exists".into());
        }
        use std::io::Read;
        let mut bytes = Vec::new();
        std::fs::File::open(&args[5])?
            .take(1_048_577)
            .read_to_end(&mut bytes)?;
        if bytes.len() > 1_048_576 {
            return Err("input byte budget".into());
        }
        let text = String::from_utf8(bytes)?;
        let products = args[6..12]
            .chunks(3)
            .map(|p| {
                Ok(gatk_rust::deletion_pair_replay::Product {
                    deletion: match p[0].as_str() {
                        "deletion" => true,
                        "reference" => false,
                        _ => return Err("unknown replay role"),
                    },
                    bam: p[1].clone().into(),
                    gvcf: p[2].clone().into(),
                })
            })
            .collect::<Result<Vec<_>, &str>>()?;
        let expected = gatk_rust::deletion_pair_replay::merge(
            Path::new(&args[1]),
            &args[2],
            args[3].parse()?,
            args[4].parse()?,
            &products,
        )?;
        if text != expected {
            return Err("persisted deletion merge/replay mismatch".into());
        }
        deletion_input = Some((args[5].clone(), text));
        args = vec![
            "--vcf-window-v1".into(),
            args[1].clone(),
            args[2].clone(),
            args[3].clone(),
            args[4].clone(),
            args[5].clone(),
            args[12].clone(),
        ];
    }
    let explicit_window = args.first().is_some_and(|a| a == "--vcf-window-v1");
    let mut window = ("artificialHigh".to_owned(), 1145u64, 1190u64);
    if args.first().is_some_and(|a| a == "--vcf-window-v1") {
        if args.len() != 7 {
            return Err("--vcf-window-v1 REF CONTIG START END MERGED NEW_OUTPUT".into());
        }
        window = (args[2].clone(), args[3].parse()?, args[4].parse()?);
        if window.1 == 0 || window.2 < window.1 || window.2 - window.1 >= 4096 {
            return Err("window budget".into());
        }
        args = vec![
            "--vcf".to_owned(),
            args[1].clone(),
            args[5].clone(),
            args[6].clone(),
        ];
    }
    let output = if args.first().is_some_and(|a| a == "--vcf") {
        if args.len() != 4 {
            return Err("--vcf REF MERGED NEW_OUTPUT".into());
        }
        args.remove(0);
        Some(args.pop().unwrap())
    } else {
        None
    };
    if let Some(path) = &output
        && std::fs::symlink_metadata(path).is_ok()
    {
        return Err("output exists".into());
    }
    if args == ["--numeric"] {
        for (k, first, middle) in [
            (0, vec![Some(0), Some(1)], vec![None; 4]),
            (1, vec![Some(0), None], vec![None; 4]),
            (2, vec![Some(0), Some(1)], vec![Some(0); 4]),
        ] {
            let counts = if k == 1 { vec![9, 3] } else { vec![1, 3] };
            let (an, f) = called_frequencies::calculate(
                &counts,
                &[
                    first,
                    middle,
                    vec![Some(0), Some(0), Some(0), Some(2), Some(2), Some(2)],
                ],
            )?;
            println!("{k}\t{an}\t{}", floats(&f));
        }
        return Ok(());
    }
    if args.len() < 2 {
        return Err("REF MERGED... (use the hash-locked runner)".into());
    }
    let mut session = Session::open(Path::new(&args[0]))?;
    let mut report = String::new();
    for file in &args[1..] {
        if std::fs::metadata(file)?.len() > 1_048_576 {
            return Err("input byte budget".into());
        }
        let text = std::fs::read_to_string(file)?;
        if let Some((path, expected)) = &deletion_input
            && (file != path || &text != expected)
        {
            return Err("verified deletion input changed".into());
        }

        if explicit_window {
            if !text.starts_with("##fileformat=VCFv4.2\n")
                || text
                    .lines()
                    .filter(|l| l.starts_with("##source="))
                    .collect::<Vec<_>>()
                    != ["##source=gatkrs-offline-mixed-merge-development"]
            {
                return Err("v1 merged source/schema required".into());
            }
            let expected = session.request(|v| {
                Ok(v.contigs()
                    .iter()
                    .map(|(n, l)| format!("##contig=<ID={n},length={l}>"))
                    .collect::<Vec<_>>())
            })?;
            if text
                .lines()
                .filter(|l| l.starts_with("##contig="))
                .collect::<Vec<_>>()
                != expected
            {
                return Err("v1 merged dictionary mismatch".into());
            }
        }
        let parsed = session.request(|v| {
            let w = v.record_window(&window.0, window.1, window.2)?;
            if explicit_window {
                combined_block_input::parse_with_singletons(&text, &w, window.1, window.2)
                    .map_err(Into::into)
            } else {
                combined_block_input::parse(&text, &w, window.1, window.2).map_err(Into::into)
            }
        })?;
        if output.is_some() {
            if parsed.names.iter().any(|n| {
                !n.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
            }) {
                return Err("sample name serialization boundary".into());
            }
            report.push_str("##fileformat=VCFv4.2\n##source=gatkrs-offline-mixed-fields-development\n##gatkrs_scope=hash_locked_synthetic_partial_annotations\n");
            let contigs = session.request(|v| {
                Ok(v.contigs()
                    .iter()
                    .map(|(n, l)| (n.to_string(), *l))
                    .collect::<Vec<_>>())
            })?;
            for (n, l) in contigs {
                if !n
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                {
                    return Err("contig serialization boundary".into());
                }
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
        }
        for d in auto_mixed_calls::calculate(&parsed)? {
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
            if output.is_some() {
                let line = text
                    .lines()
                    .filter(|l| !l.starts_with('#'))
                    .find(|l| {
                        l.split('\t').nth(1).and_then(|p| p.parse::<u64>().ok()) == Some(r.pos)
                    })
                    .ok_or("input INFO record")?;
                let columns: Vec<_> = line.split('\t').collect();
                let (dp, mq) = gatk_rust::narrow_vcf_info::finalize(columns[7])?;
                let retained_all = r
                    .alternates
                    .iter()
                    .enumerate()
                    .all(|(i, a)| a == "<NON_REF>" || d.keep.contains(&(i + 1)));
                let ranks = gatk_rust::narrow_vcf_info::rank_sums(columns[7], retained_all)?;
                let strand = gatk_rust::sample_strand_bias::from_columns(&columns)?;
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
                    .map(
                        |((c, s), ad)| gatk_rust::final_quality_annotations::Sample {
                            gt: &c.gt,
                            ad: ad.as_deref(),
                            dp: Some(s.dp),
                            pl: c.pl.as_deref(),
                        },
                    )
                    .collect();
                let qd = gatk_rust::final_quality_annotations::qd(d.af.qual, &annotation_samples)?
                    .ok_or("QD unavailable")?;
                let eh = gatk_rust::final_quality_annotations::excess_het(
                    d.keep.len(),
                    &annotation_samples,
                )?;
                let quality_text = match eh {
                    Some(eh) => format!(";QD={qd:.2};ExcessHet={eh}"),
                    None if explicit_window => format!(";QD={qd:.2}"),
                    None => return Err("EH unavailable".into()),
                };
                report.push_str(&format!("{}\t{}\t.\t{}\t{}\t{:.2}\t.\tAC={};AF={};AN={};DP={};MLEAC={};MLEAF={};MQ={:.2}{}{}{}\tGT:AD:DP:GQ:PL",columns[0],r.pos,r.reference,alt,d.af.qual,nums(&calls.ac),vcf_floats(&af)?,an,dp,nums(&d.mle),vcf_floats(&mleaf)?,mq,ranks,strand_text,quality_text));
            } else {
                report.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{:.2}\tAC={};AF={};AN={};MLEAC={};MLEAF={}",
                    Path::new(file).file_name().ok_or("name")?.to_string_lossy(),
                    r.pos,
                    r.reference,
                    alt,
                    d.af.qual,
                    nums(&calls.ac),
                    floats(&af),
                    an,
                    nums(&d.mle),
                    floats(&mleaf)
                ));
            }
            for (c, s) in calls.samples.iter().zip(&r.samples) {
                let g =
                    c.gt.iter()
                        .map(|a| a.map(|v| v.to_string()).unwrap_or(".".into()))
                        .collect::<Vec<_>>()
                        .join("/");
                if c.pl.is_none() {
                    report.push_str(&format!("\t{g}:.:.:.:."));
                    continue;
                }
                let ad = s
                    .format
                    .ad
                    .as_ref()
                    .map(|v| d.keep.iter().map(|&i| v[i]).collect::<Vec<_>>());
                let depths = gatk_rust::genotype_depth_cleanup::cleanup(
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
    }
    if output.is_some() && report.len() > 1_048_576 {
        return Err("output byte budget".into());
    }
    session.check_unchanged()?;
    if let Some((path, expected)) = &deletion_input {
        use std::io::Read;
        let mut bytes = Vec::new();
        std::fs::File::open(path)?
            .take(1_048_577)
            .read_to_end(&mut bytes)?;
        if bytes != expected.as_bytes() {
            return Err("verified deletion input changed".into());
        }
    }

    if let Some(path) = output {
        gatk_rust::output_pair::write_new_file(Path::new(&path), report.as_bytes())?;
    } else {
        print!("{report}");
    }
    Ok(())
}
