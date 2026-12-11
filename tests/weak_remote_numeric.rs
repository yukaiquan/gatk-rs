//! Numeric-only comparison using actual synthetic Broad merged PL and independent final oracle.
//! This does not admit these records through the production/experimental file guards.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/depth_annotations.rs"]
mod depth;
#[allow(dead_code)]
#[path = "../examples/joint_genotype_projection_dev.rs"]
mod projection;
use gatk_rust::{bounded_annotations as annotations, mixed_af};
use std::collections::BTreeMap;

#[test]
#[ignore = "requires independently run synthetic Broad merged and final files"]
fn actual_weak_cohort_numeric_comparison() {
    let merged = std::fs::read_to_string(std::env::var("WEAK_MERGED").unwrap()).unwrap();
    assert!(merged.len() <= 1 << 20);
    let header = merged.lines().find(|l| l.starts_with("#CHROM\t")).unwrap();
    let names: Vec<_> = header.split('\t').skip(9).collect();
    assert!((3..=12).contains(&names.len()));
    let mut computed = Vec::new();
    for row in merged.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<_> = row.split('\t').collect();
        assert_eq!(f.len(), 9 + names.len());
        if f[4] == "<NON_REF>" {
            continue;
        }
        assert_eq!(f[3].len(), 1);
        let alt = f[4].strip_suffix(",<NON_REF>").unwrap();
        assert_eq!(alt.len(), 1);
        let keys: Vec<_> = f[8].split(':').collect();
        let mut pls = Vec::new();
        let mut calls = Vec::new();
        let mut called_pls = Vec::new();
        let mut ads = Vec::new();
        let mut gts = Vec::new();
        let (mut ac, mut an, mut dp) = (0_u32, 0_u32, 0_u32);
        for value in &f[9..] {
            let sample: BTreeMap<_, _> = keys.iter().copied().zip(value.split(':')).collect();
            let raw: Vec<u32> = sample["PL"]
                .split(',')
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(raw.len(), 6);
            pls.push(raw[..3].to_vec());
            let args = ["DP", "GQ", "MIN_DP", "PL", "AD"].map(|k| sample[k].to_owned());
            let projected = projection::project_fields_capped(&args).unwrap();
            let p: Vec<_> = projected.split('\t').collect();
            dp += sample["DP"].parse::<u32>().unwrap();
            if p[0] == "./." {
                assert_eq!(sample["DP"], "0");
                assert!(raw.iter().all(|p| *p == 0));
                calls.push("./.".to_owned());
                continue;
            }
            let alleles: Vec<u32> = p[0].split('/').map(|x| x.parse().unwrap()).collect();
            assert_eq!(alleles.len(), 2);
            ac += alleles.iter().sum::<u32>();
            an += 2;
            let ad: [u32; 2] = p[4]
                .split(',')
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let pl: [u32; 3] = p[3]
                .split(',')
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            ads.push(ad);
            gts.push(p[0].to_owned());
            called_pls.push(pl);
            calls.push(format!("{}:{}:{}:{}:{}", p[0], p[4], p[1], p[2], p[3]));
        }
        let input: Vec<_> = pls
            .iter()
            .map(|p| mixed_af::Input {
                ploidy: 2,
                pl: Some(p),
            })
            .collect();
        let posterior = mixed_af::calculate_remote_diploid_snp(&input).unwrap();
        let evidence: Vec<_> = gts
            .iter()
            .zip(&ads)
            .map(|(gt, ad)| depth::Sample { gt, ad: *ad })
            .collect();
        let mut fields = BTreeMap::new();
        fields.insert("AC", ac.to_string());
        fields.insert("AN", an.to_string());
        fields.insert("DP", dp.to_string());
        fields.insert(
            "AF",
            annotations::vcf_double(f64::from(ac) / f64::from(an)).unwrap(),
        );
        fields.insert("MLEAC", posterior.mle[0].to_string());
        fields.insert(
            "MLEAF",
            annotations::vcf_double((f64::from(posterior.mle[0]) / f64::from(an)).min(1.0))
                .unwrap(),
        );
        fields.insert("QD", depth::qd_remote(posterior.qual, &evidence).unwrap());
        fields.insert(
            "ExcessHet",
            annotations::excess_het_remote(&called_pls).unwrap(),
        );
        computed.push((
            f[0].to_owned(),
            f[1].to_owned(),
            f[3].to_owned(),
            alt.to_owned(),
            depth::cohort_qual(posterior.qual).unwrap(),
            fields,
            calls,
        ));
    }
    // The final oracle is opened only after all Rust calculations have completed.
    let oracle = std::fs::read_to_string(std::env::var("WEAK_FINAL").unwrap()).unwrap();
    assert_eq!(
        oracle.lines().find(|l| l.starts_with("#CHROM\t")).unwrap(),
        header
    );
    let rows: Vec<_> = oracle.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), computed.len());
    for (row, (chrom, pos, reference, alt, qual, info, calls)) in rows.iter().zip(computed) {
        let f: Vec<_> = row.split('\t').collect();
        assert_eq!(
            [f[0], f[1], f[3], f[4], f[5]],
            [
                chrom.as_str(),
                pos.as_str(),
                reference.as_str(),
                alt.as_str(),
                qual.as_str()
            ]
        );
        let expected: BTreeMap<_, _> = f[7]
            .split(';')
            .map(|s| s.split_once('=').unwrap())
            .collect();
        for (key, value) in &info {
            assert_eq!(value, expected[key], "{pos} {key}");
        }
        assert_eq!(
            &f[9..],
            calls.iter().map(String::as_str).collect::<Vec<_>>()
        );
        println!("{pos}\tQUAL={qual}\t{info:?}\t{calls:?}");
    }
}
