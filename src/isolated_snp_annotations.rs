//! Strict isolated heterozygous SNP gVCF development profile.
use crate::{
    allele_frequency::{self, Evidence},
    bounded_annotations,
    bounded_caller::{self, Config},
    nonref_likelihoods,
};
use std::{collections::HashMap, fs::File};
/// Original FIRST_DOMINATES normal approximation, with tie/continuity rules.
/// Small groups use a bounded exact label-permutation distribution (mid-p).
pub fn rank_sum(alt: &[u32], reference: &[u32]) -> Result<f64, &'static str> {
    if alt.is_empty() || reference.is_empty() || alt.len() + reference.len() > 128 {
        return Err("rank sum requires nonempty groups and at most 128 observations");
    }
    if alt.len().max(reference.len()) < 10 {
        return Ok(exact_small_rank_sum(alt, reference));
    }
    let mut ranks: Vec<_> = alt
        .iter()
        .map(|&x| (x, true))
        .chain(reference.iter().map(|&x| (x, false)))
        .collect();
    ranks.sort_unstable_by_key(|x| x.0);
    let n = ranks.len();
    let mut i = 0;
    let mut sum = 0.0;
    let mut ties = 0.0;
    while i < n {
        let mut j = i + 1;
        while j < n && ranks[j].0 == ranks[i].0 {
            j += 1;
        }
        let count = (j - i) as f64;
        let rank = (i + 1 + j) as f64 / 2.0;
        sum += rank * ranks[i..j].iter().filter(|x| x.1).count() as f64;
        if j - i != n {
            ties += count.powi(3) - count;
        }
        i = j;
    }
    let a = alt.len() as f64;
    let b = reference.len() as f64;
    let u = sum - a * (a + 1.0) / 2.0;
    let sigma = (a * b / 12.0 * ((a + b + 1.0) - ties / ((a + b) * (a + b - 1.0)))).sqrt();
    Ok((u - a * b / 2.0 + if ties == 0.0 { 0.0 } else { 0.5 }) / sigma)
}
// Both lengths are 1..=9: at most C(18,9)=48,620 label assignments.
// Integer doubled ranks keep tied and observed histogram bins exact.
fn exact_small_rank_sum(alt: &[u32], reference: &[u32]) -> f64 {
    let mut values: Vec<_> = alt
        .iter()
        .map(|&v| (v, true))
        .chain(reference.iter().map(|&v| (v, false)))
        .collect();
    values.sort_unstable_by_key(|v| v.0);
    let mut ranks = vec![0u32; values.len()];
    let mut i = 0;
    while i < values.len() {
        let mut j = i + 1;
        while j < values.len() && values[j].0 == values[i].0 {
            j += 1;
        }
        ranks[i..j].fill((i + 1 + j) as u32);
        i = j;
    }
    let observed: u32 = ranks
        .iter()
        .zip(&values)
        .filter(|(_, v)| v.1)
        .map(|(r, _)| *r)
        .sum();
    let (mut below, mut equal, mut total) = (0u32, 0u32, 0u32);
    for mask in 0u32..(1u32 << values.len()) {
        if mask.count_ones() as usize != alt.len() {
            continue;
        }
        let sum: u32 = ranks
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
            .map(|(_, r)| *r)
            .sum();
        below += u32::from(sum < observed);
        equal += u32::from(sum == observed);
        total += 1;
    }
    inverse_normal_mid_p((f64::from(below) + 0.5 * f64::from(equal)) / f64::from(total))
}

// In this bounded distribution p is in [1/(2*C(18,9)),1-1/(2*C(18,9))].
// Invert the normal CDF by bisection; evaluate erf by its convergent power series.
// This numerical evaluation is tested against the pinned Java API to 1e-8 in Z.
fn inverse_normal_mid_p(p: f64) -> f64 {
    if p == 0.5 {
        return 0.0;
    }
    let target = p.min(1.0 - p);
    let (mut lo, mut hi) = (0.0, 5.0);
    for _ in 0..60 {
        let z = (lo + hi) * 0.5;
        let x = z / std::f64::consts::SQRT_2;
        let mut term = x;
        let mut sum = x;
        for k in 1..100 {
            term *= -x * x / f64::from(k);
            sum += term / f64::from(2 * k + 1);
        }
        let tail = 0.5 - sum / std::f64::consts::PI.sqrt();
        if tail > target {
            lo = z;
        } else {
            hi = z;
        }
    }
    (lo + hi) * 0.5 * if p < 0.5 { -1.0 } else { 1.0 }
}

#[cfg(test)]
mod small_rank_tests {
    use super::rank_sum;
    #[test]
    fn pinned_broad_small_groups() {
        let cases: &[(&[u32], &[u32], f64)] = &[
            (&[1, 2], &[3, 4], -1.3829941271006383),
            (&[1, 3], &[2, 4], -0.6744897501960816),
            (&[1, 1], &[1, 2], -0.6744897501960816),
            (&[40, 40], &[40, 40], 0.0),
            (&[3, 4], &[1, 2], 1.382994127100638),
            (&[1], &[1], 0.0),
            (&[1], &[2, 3, 4], -1.150349380376008),
            (&[1, 2, 3], &[2, 2], 0.0),
            (
                &[1, 1, 2, 3, 5, 8, 13, 21, 34],
                &[2, 3, 5, 7, 11, 13, 17, 19, 23],
                -0.8240818572460437,
            ),
        ];
        for &(a, b, z) in cases {
            assert!((rank_sum(a, b).unwrap() - z).abs() < 1e-8);
        }
        assert!(rank_sum(&[], &[1, 2]).is_err());
        assert!(rank_sum(&[1, 2], &[]).is_err());
        assert!(rank_sum(&[], &[]).is_err());
    }
}
/// Returns a candidate variant data row for comparison only. Entire BAM is
/// revalidated against one discovered SNP; no supplied variant coordinates.
pub fn variant_row(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    Ok(variant_rows(config, false, false, None, None, SiteMode::Existing)?.concat())
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum SiteMode {
    Existing,
    Shared,
    OverlapDiagnostic,
    Experimental,
}
#[derive(Hash, PartialEq, Eq)]
enum ReadKey {
    Single(Vec<u8>),
    Paired(crate::paired_evidence::Identity),
}
fn variant_rows(
    config: &Config,
    multi: bool,
    paired: bool,
    polyploid: Option<usize>,
    prepared: Option<(
        Vec<bounded_caller::AlleleEvidence>,
        &bounded_caller::absolute_window::Bases,
        u32,
    )>,
    mode: SiteMode,
) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    variant_rows_profile(config, multi, paired, polyploid, prepared, mode).map(|(rows, _)| rows)
}
fn variant_rows_profile(
    config: &Config,
    multi: bool,
    paired: bool,
    polyploid: Option<usize>,
    prepared: Option<(
        Vec<bounded_caller::AlleleEvidence>,
        &bounded_caller::absolute_window::Bases,
        u32,
    )>,
    mode: SiteMode,
) -> Result<(Vec<String>, bool), Box<dyn std::error::Error>> {
    use bounded_caller::{Clipping, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess};
    let separated_scan =
        multi && !paired && polyploid.is_none() && prepared.is_none() && mode == SiteMode::Existing;
    if config.pcr_model != PcrModel::Conservative
        || config.evidence != EvidenceProfile::QuietInterval
        || config.read_access
            != if prepared.is_some() {
                ReadAccess::Indexed
            } else {
                ReadAccess::Scan
            }
        || config.clipping != Clipping::DisjointIndel
        || config.inactive != InactivePolicy::CoveredReference
    {
        return Err("isolated SNP requires the verified quiet-interval scan profile".into());
    }
    let pairs = if paired {
        if multi {
            return Err("paired multi-site unsupported".into());
        }
        let (_, range) = config
            .intervals
            .as_deref()
            .and_then(|x| x.split_once(':'))
            .ok_or("paired interval")?;
        let (a, z) = range.split_once('-').ok_or("paired range")?;
        Some(if mode == SiteMode::OverlapDiagnostic {
            crate::paired_evidence::PairedEvidence::load_overlap_diagnostic(
                &config.bam,
                a.parse()?,
                z.parse()?,
            )?
        } else {
            crate::paired_evidence::PairedEvidence::load(&config.bam, a.parse()?, z.parse()?)?
        })
    } else {
        None
    };
    if let Some(p) = &pairs {
        let groups: std::collections::HashSet<_> =
            p.identities().map(|id| &id.read_group).collect();
        if groups.len() != 1 {
            return Err(
                "paired annotations require one read group; cross-RG fragment semantics unverified"
                    .into(),
            );
        }
    }
    let (prepared_sites, prepared_reference) = match prepared {
        Some((e, b, n)) => (Some(e), Some((b, n))),
        None => (None, None),
    };
    let mut joint_trace = None;
    let (sites, keys) = if paired {
        let d = if mode == SiteMode::OverlapDiagnostic {
            bounded_caller::diagnose_overlap_assembly(config)?
        } else {
            bounded_caller::diagnose_paired_assembly(config)?
        };
        let mut sites = Vec::new();
        let mut keys = Vec::new();
        for s in d.sites {
            if s.covers_site.iter().any(|v| !v) {
                return Err("paired nonspanning matrix columns unsupported".into());
            }
            keys.push(
                s.identities
                    .into_iter()
                    .map(ReadKey::Paired)
                    .collect::<Vec<_>>(),
            );
            sites.push(bounded_caller::AlleleEvidence {
                position: s.position,
                reference: s.reference,
                alternate: s.alternate,
                matrix: s.matrix,
                read_names: Vec::new(),
            });
        }
        (sites, keys)
    } else {
        let sites = if let Some(s) = prepared_sites {
            s
        } else {
            let (output, sites) = if multi {
                bounded_caller::call_with_allele_evidence(config)?
            } else {
                bounded_caller::call_with_q20_q40_evidence(config)?
            };
            if mode != SiteMode::Existing {
                joint_trace = Some(output.trace);
            }
            sites
        };
        let keys = sites
            .iter()
            .map(|s| {
                s.read_names
                    .iter()
                    .cloned()
                    .map(ReadKey::Single)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        (sites, keys)
    };
    let separated = mode == SiteMode::Experimental
        && sites.len() == 2
        && joint_trace
            .as_deref()
            .is_some_and(|t| t.lines().filter(|l| l.starts_with("WINDOW\t")).count() == 2);
    if separated {
        validate_separated_evidence(
            joint_trace.as_deref().ok_or("assembly trace missing")?,
            &sites,
        )?;
    }
    let separated_scan = separated_scan || separated;
    let shared = mode == SiteMode::Shared
        || (mode == SiteMode::Experimental && sites.len() == 2 && !separated);
    let multi = multi || shared || separated;
    if sites.is_empty()
        || sites.len() > if multi { 2 } else { 1 }
        || sites
            .iter()
            .any(|s| s.reference.len() != 1 || s.alternate.len() != 1)
        || (!shared
            && sites
                .windows(2)
                .any(|w| w[1].position.saturating_sub(w[0].position) < 250))
    {
        return Err(if multi {
            "one or two separated SNPs required"
        } else {
            "one isolated SNP required"
        }
        .into());
    }
    let phase = if shared {
        shared_phase(
            joint_trace.as_deref().ok_or("joint trace required")?,
            &sites,
        )?
    } else {
        None
    };
    let mut input = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let owned;
    let (bases, len) = if let Some((b, n)) = prepared_reference {
        (b, n as usize)
    } else {
        let mut reference = crate::reference::Reference::open(&config.fasta)?;
        let len = reference.entries[0].length;
        owned = bounded_caller::absolute_window::Bases::new(1, reference.fetch(0, 1, len)?)?;
        (&owned, len as usize)
    };
    let mut all = HashMap::new();
    let mut starts = HashMap::new();
    let mut adjusted = pairs
        .as_ref()
        .filter(|_| mode == SiteMode::OverlapDiagnostic)
        .map(|p| p.source_records().into_iter());
    while let Some(r) = if let Some(a) = &mut adjusted {
        a.next()
    } else {
        input.next_record()?
    } {
        if mode != SiteMode::OverlapDiagnostic
            && (!multi || shared)
            && (r.qualities.is_empty() || r.qualities.iter().any(|q| !(20..=40).contains(q)))
        {
            return Err("single SNP requires BQ20..=BQ40".into());
        }
        if all.len() >= 128
            || (!paired && r.flags & !16 != 0)
            || r.reference != 0
            || r.position < 0
            || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || (multi
                && !shared
                && if separated_scan {
                    !separated_annotation_qualities(&r.qualities)
                } else {
                    r.qualities.iter().any(|&q| q != 40)
                })
            || r.position as usize + r.bases.len() > len
        {
            return Err("single-M unpaired Q40 SNP diagnostic evidence required".into());
        }
        if shared
            && sites.iter().any(|s| {
                i64::from(r.position) >= i64::from(s.position)
                    || i64::from(r.position) + (r.bases.len() as i64) < i64::from(s.position)
            })
        {
            return Err("shared SNP profile requires every read to span both events".into());
        }
        if multi
            && !shared
            && sites
                .iter()
                .filter(|s| {
                    (r.position as i64) < s.position as i64
                        && r.position as i64 + r.bases.len() as i64 >= s.position as i64
                })
                .count()
                > 1
        {
            return Err("read spanning two discovered sites remains unsupported".into());
        }
        let count = starts.entry(r.position).or_insert(0);
        *count += 1;
        if *count > 50 {
            return Err("downsampling unsupported".into());
        }
        for (i, &b) in r.bases.iter().enumerate() {
            let p = r.position as usize + i;
            if b != bases.at(p)?
                && !sites
                    .iter()
                    .any(|s| p + 1 == s.position as usize && b == s.alternate[0])
            {
                return Err("other mismatch unsupported".into());
            }
        }
        let key = if let Some(p) = &pairs {
            ReadKey::Paired(
                p.identity_for(&r)
                    .ok_or("paired annotation identity lost")?
                    .clone(),
            )
        } else {
            ReadKey::Single(r.read_name.clone())
        };
        if all.insert(key, r).is_some() {
            return Err("duplicate read name".into());
        }
    }
    let remote_reference = mode == SiteMode::Experimental
        && sites.len() == 1
        && all.values().any(|r| {
            !(i64::from(r.position) < i64::from(sites[0].position)
                && i64::from(r.position) + r.bases.len() as i64 >= i64::from(sites[0].position))
        });
    if remote_reference {
        validate_remote_reference_evidence(
            joint_trace.as_deref().ok_or("assembly trace missing")?,
            &sites[0],
            &all,
        )?;
    }
    let mut results = Vec::new();
    for (s, site_keys) in sites.iter().zip(&keys) {
        let n = nonref_likelihoods::from_biallelic(&s.matrix)?;
        if n.genotype != Some([0, 1])
            || n.evidence_count
                != if multi || paired || remote_reference {
                    all.values()
                        .filter(|r| {
                            (r.position as i64) < s.position as i64
                                && r.position as i64 + r.bases.len() as i64 >= s.position as i64
                        })
                        .count()
                } else {
                    all.len()
                }
        {
            return Err("heterozygous site with all reads selected required".into());
        }
        let ad = n.ad.ok_or("missing AD")?;
        let mut sb = [0u32; 4];
        let mut mq = 0u64;
        let mut bqs = [Vec::new(), Vec::new()];
        let mut mqs = [Vec::new(), Vec::new()];
        let mut positions = [Vec::new(), Vec::new()];
        for (i, name) in site_keys.iter().enumerate() {
            let r = all.get(name).ok_or("read metadata missing")?;
            let offset = s.position as i64 - 1 - i64::from(r.position);
            if offset < 0 || offset as usize >= r.bases.len() {
                return Err("nonspanning evidence unsupported".into());
            }
            let offset = offset as usize;
            mq += u64::from(r.mapping_quality).pow(2);
            let difference = s.matrix[0][i] - s.matrix[1][i];
            let allele = if difference > 0.2 {
                0
            } else if difference < -0.2 {
                1
            } else {
                return Err("uninformative evidence unsupported".into());
            };
            sb[2 * allele + usize::from(r.flags & 16 != 0)] += 1;
            bqs[allele].push(u32::from(r.qualities[offset]));
            mqs[allele].push(u32::from(r.mapping_quality));
            positions[allele].push(offset.min(r.bases.len() - 1 - offset) as u32);
        }
        if let Some(ploidy) = polyploid {
            let c = crate::tetraploid_caller_likelihoods::calculate_for_ploidy(&s.matrix, ploidy)?;
            if !matches!(
                (ploidy, c.gt.iter().filter(|&&a| a == 1).count()),
                (4, 1 | 2) | (6, 2 | 3)
            ) {
                return Err("development ALT dosage outside verified bounds".into());
            }
            let af = crate::mixed_af::calculate(
                &[crate::mixed_af::Input {
                    ploidy,
                    pl: Some(&c.pl),
                }],
                &[10.0, 0.01, 0.00125],
                None,
            )?;
            let info = format!(
                "BaseQRankSum={:.3};DP={};MLEAC={},{};MLEAF={},{};MQRankSum={:.3};RAW_MQandDP={},{};ReadPosRankSum={:.3}",
                rank_sum(&bqs[1], &bqs[0])?,
                n.evidence_count,
                af.mle[0],
                af.mle[1],
                bounded_annotations::vcf_double(f64::from(af.mle[0]) / ploidy as f64)?,
                bounded_annotations::vcf_double(f64::from(af.mle[1]) / ploidy as f64)?,
                rank_sum(&mqs[1], &mqs[0])?,
                mq,
                n.evidence_count,
                rank_sum(&positions[1], &positions[0])?
            );
            results.push(format!("{}\t{}\t.\t{}\t{},<NON_REF>\t{:.2}\t.\t{}\tGT:AD:DP:GQ:PL:SB\t{}:{},{},{}:{}:{}:{}:{},{},{},{}\n",input.references[0].name,s.position,s.reference[0] as char,s.alternate[0] as char,af.qual,info,c.gt.iter().map(usize::to_string).collect::<Vec<_>>().join("/"),c.ad[0],c.ad[1],c.ad[2],n.evidence_count,c.gq,c.pl.iter().map(u32::to_string).collect::<Vec<_>>().join(","),sb[0],sb[1],sb[2],sb[3]));
            continue;
        }
        let p = allele_frequency::calculate_single(&Evidence::Present {
            depth: n.evidence_count as u32,
            pl: n.pl.map(|x| x as u32),
        })?;
        let eh = bounded_annotations::excess_het_single(&[
            n.pl[0] as u32,
            n.pl[1] as u32,
            n.pl[2] as u32,
        ])?;
        let info = format!(
            "BaseQRankSum={:.3};DP={};ExcessHet={};MLEAC={},{};MLEAF={},{};MQRankSum={:.3};RAW_MQandDP={},{};ReadPosRankSum={:.3}",
            rank_sum(&bqs[1], &bqs[0])?,
            n.evidence_count,
            eh,
            p.mle_snp_count,
            p.mle_nonref_count,
            bounded_annotations::vcf_double(p.mle_snp_count as f64 / 2.0)?,
            bounded_annotations::vcf_double(p.mle_nonref_count as f64 / 2.0)?,
            rank_sum(&mqs[1], &mqs[0])?,
            mq,
            n.evidence_count,
            rank_sum(&positions[1], &positions[0])?
        );
        let contig = &input.references[0].name;
        results.push(format!(
        "{contig}\t{}\t.\t{}\t{},<NON_REF>\t{:.2}\t.\t{info}\tGT:AD:DP:GQ:PL:SB\t0/1:{},{},{}:{}:{}:{}:{},{},{},{}\n",
        s.position,
        s.reference[0] as char,
        s.alternate[0] as char,
        p.qual,
        ad[0],
        ad[1],
        ad[2],
        n.evidence_count,
        n.gq.min(99),
        n.pl.iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        sb[0],
        sb[1],
        sb[2],
        sb[3]
    ));
    }
    if let Some(trans) = phase {
        for (i, row) in results.iter_mut().enumerate() {
            let mut fields: Vec<String> = row.trim_end().split('\t').map(str::to_owned).collect();
            let keys: Vec<_> = fields[8].split(':').collect();
            let values: Vec<_> = fields[9].split(':').collect();
            let mut sample: std::collections::BTreeMap<String, String> = keys
                .into_iter()
                .zip(values)
                .map(|(k, v)| (k.into(), v.into()))
                .collect();
            let gt = if trans && i == 1 { "1|0" } else { "0|1" };
            sample.insert("GT".into(), gt.into());
            sample.insert("PGT".into(), gt.into());
            sample.insert(
                "PID".into(),
                format!(
                    "{}_{}_{}",
                    sites[0].position, sites[0].reference[0] as char, sites[0].alternate[0] as char
                ),
            );
            sample.insert("PS".into(), sites[0].position.to_string());
            // VCF requires GT first; the remaining FORMAT keys use lexical order.
            let genotype = sample.remove("GT").ok_or("GT required")?;
            fields[8] = "GT:".to_owned() + &sample.keys().cloned().collect::<Vec<_>>().join(":");
            fields[9] = genotype + ":" + &sample.values().cloned().collect::<Vec<_>>().join(":");
            *row = fields.join("\t") + "\n";
        }
    }
    Ok((results, separated || remote_reference))
}

// Admission is determined from actual assembly/evidence, never coordinate identity.
fn validate_separated_evidence(
    trace: &str,
    sites: &[bounded_caller::AlleleEvidence],
) -> Result<(), Box<dyn std::error::Error>> {
    let windows: Vec<_> = trace
        .lines()
        .filter(|l| l.starts_with("WINDOW\t"))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    let active: Vec<_> = trace
        .lines()
        .filter(|l| l.starts_with("REGION\t") && l.ends_with("\t1"))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    if sites.len() != 2
        || windows.len() != 2
        || active.len() != 2
        || windows.iter().any(|w| w.len() != 5)
        || active.iter().any(|w| w.len() != 6)
    {
        return Err("exactly two separated active windows required".into());
    }
    let mut previous_pad_end = None;
    for ((site, window), region) in sites.iter().zip(&windows).zip(&active) {
        let left: u32 = window[2].parse()?;
        let right: u32 = window[3].parse()?;
        let active_left: u32 = region[1].parse()?;
        let active_right: u32 = region[2].parse()?;
        let pad_left: u32 = region[3].parse()?;
        let pad_right: u32 = region[4].parse()?;
        if previous_pad_end.is_some_and(|e| pad_left <= e)
            || !(active_left..=active_right).contains(&site.position)
            || !(left..=right).contains(&site.position)
            || left < pad_left
            || right > pad_right
            || site.read_names.is_empty()
        {
            return Err("overlapping or inconsistent separated windows".into());
        }
        previous_pad_end = Some(pad_right);
        let names: std::collections::BTreeSet<_> = trace
            .lines()
            .filter(|l| l.starts_with("READ\t"))
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .filter(|f| f.len() >= 3 && f[1] == window[1])
            .map(|f| f[2].as_bytes())
            .collect();
        let actual: std::collections::BTreeSet<_> =
            site.read_names.iter().map(Vec::as_slice).collect();
        if actual.len() != site.read_names.len() || actual != names {
            return Err("separated evidence membership mismatch".into());
        }
    }
    if sites[0]
        .read_names
        .iter()
        .any(|n| sites[1].read_names.contains(n))
    {
        return Err("shared evidence across separated windows".into());
    }
    Ok(())
}

// Only the existing diploid separated-scan development adapter uses this contract.
// One real active window plus a disjoint, connected exact-reference cluster.
// The full BAM mismatch scan precedes this check; reference confidence still
// receives every original read over the complete request.
fn validate_remote_reference_evidence(
    trace: &str,
    site: &bounded_caller::AlleleEvidence,
    reads: &HashMap<ReadKey, crate::bam::Record>,
) -> Result<(), Box<dyn std::error::Error>> {
    let windows: Vec<Vec<_>> = trace
        .lines()
        .filter(|l| l.starts_with("WINDOW\t"))
        .map(|l| l.split('\t').collect())
        .collect();
    let active: Vec<Vec<_>> = trace
        .lines()
        .filter(|l| l.starts_with("REGION\t") && l.ends_with("\t1"))
        .map(|l| l.split('\t').collect())
        .collect();
    if windows.len() != 1 || active.len() != 1 || windows[0].len() != 5 || active[0].len() != 6 {
        return Err("one SNP active window and remote reference cluster required".into());
    }
    let w = &windows[0];
    let region = &active[0];
    let left: u32 = w[2].parse()?;
    let right: u32 = w[3].parse()?;
    let pad_left: u32 = region[3].parse()?;
    let pad_right: u32 = region[4].parse()?;
    if !(left..=right).contains(&site.position) || left < pad_left || right > pad_right {
        return Err("SNP window outside assembly padding".into());
    }
    let traced: std::collections::BTreeSet<_> = trace
        .lines()
        .filter(|l| l.starts_with("READ\t"))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f.len() >= 3 && f[1] == w[1])
        .map(|f| f[2].as_bytes())
        .collect();
    let evidence: std::collections::BTreeSet<_> =
        site.read_names.iter().map(Vec::as_slice).collect();
    if traced != evidence || evidence.len() != site.read_names.len() || evidence.is_empty() {
        return Err("SNP assembly evidence identity mismatch".into());
    }
    let mut remote = Vec::new();
    let mut local = std::collections::BTreeSet::new();
    for r in reads.values() {
        if r.mapping_quality != 60 || !separated_annotation_qualities(&r.qualities) {
            return Err("remote reference profile requires MAPQ60 and uniform Q39/Q40".into());
        }
        let start = u32::try_from(r.position)?
            .checked_add(1)
            .ok_or("read start overflow")?;
        let end = u32::try_from(r.position)?
            .checked_add(u32::try_from(r.bases.len())?)
            .ok_or("read end overflow")?;
        if (start..=end).contains(&site.position) {
            local.insert(r.read_name.as_slice());
        } else {
            if !(end < pad_left || start > pad_right) {
                return Err("reference-only reads overlap active SNP padding".into());
            }
            remote.push((start, end));
        }
    }
    if local != evidence || remote.is_empty() {
        return Err("remote reference or SNP evidence membership mismatch".into());
    }
    remote.sort_unstable();
    let mut end = remote[0].1;
    for &(start, stop) in &remote[1..] {
        if start > end {
            return Err("multiple remote reference clusters unsupported".into());
        }
        end = end.max(stop);
    }
    Ok(())
}

fn separated_annotation_qualities(q: &[u8]) -> bool {
    q.first()
        .is_some_and(|first| matches!(*first, 39 | 40) && q.iter().all(|v| v == first))
}

/// Compute complete data rows without publication. Native-merger producer schema
/// admission is a separate boundary.
pub fn diagnostic_records(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    records_profile(config, false, false)
}
/// Strict paired diagnostic, no producer admission or joint entry opening.
pub fn paired_diagnostic_records(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    records_profile(config, false, true)
}
/// Diagnostic rows only. No producer header or admission; full comparisons required.
/// The same validated overlap preparation supplies reference-confidence evidence.
pub fn overlap_diagnostic_records(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    let variants = variant_rows(config, false, true, None, None, SiteMode::OverlapDiagnostic)?;
    let (_, range) = config
        .intervals
        .as_deref()
        .and_then(|s| s.split_once(':'))
        .ok_or("paired interval")?;
    let (a, z) = range.split_once('-').ok_or("paired range")?;
    let reads = crate::paired_evidence::PairedEvidence::load_overlap_diagnostic(
        &config.bam,
        a.parse()?,
        z.parse()?,
    )?
    .reference_reads();
    records_from_variants_profile(config, variants, Some(reads))
}
fn records_profile(
    config: &Config,
    multi: bool,
    paired: bool,
) -> Result<String, Box<dyn std::error::Error>> {
    let variants = variant_rows(config, multi, paired, None, None, SiteMode::Existing)?;
    records_from_variants(config, variants)
}
fn records_from_variants(
    config: &Config,
    variants: Vec<String>,
) -> Result<String, Box<dyn std::error::Error>> {
    records_from_variants_profile(config, variants, None)
}
fn records_from_variants_profile(
    config: &Config,
    variants: Vec<String>,
    overlap_reads: Option<Vec<crate::reference_confidence::ReferenceRead>>,
) -> Result<String, Box<dyn std::error::Error>> {
    let mut events = Vec::new();
    let mut rows = std::collections::BTreeMap::new();
    let mut contig = String::new();
    for row in variants {
        let fields: Vec<_> = row.trim_end().split('\t').collect();
        let position: usize = fields[1].parse()?;
        events.push((position, fields[4].as_bytes()[0]));
        contig = fields[0].to_owned();
        rows.insert(position, row);
    }
    let interval = config.intervals.as_ref().ok_or("one explicit interval")?;
    let (_, range) = interval.split_once(':').ok_or("interval")?;
    let (a, z) = range.split_once('-').ok_or("interval")?;
    let start: usize = a.parse()?;
    let end: usize = z.parse()?;
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let len = reference.entries[0].length;
    let bases = reference.fetch(0, 1, len)?;
    let mut input = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reads = Vec::new();
    while let Some(r) = input.next_record()? {
        if reads.len() >= 128 {
            return Err("read budget".into());
        }
        reads.push(crate::reference_confidence::ReferenceRead {
            start: r.position as usize,
            bases: r.bases,
            qualities: r.qualities,
        });
    }
    let sites = if let Some(prepared) = overlap_reads {
        crate::reference_confidence::overlap_snps_flanking_sites(
            &bases, &prepared, start, end, &events,
        )?
    } else {
        crate::reference_confidence::snps_flanking_sites(&bases, &reads, start, end, &events)?
    };
    let blocks = crate::reference_confidence::reference_blocks(&sites)?;
    for b in blocks {
        rows.insert(b.start,format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",contig,b.start,bases[b.start-1] as char,b.end,b.dp,b.gq,b.min_dp,b.pl[0],b.pl[1],b.pl[2]));
    }
    Ok(rows.values().cloned().collect())
}

/// Complete development gVCF with truthful Rust provenance, never an upstream
/// HaplotypeCaller provenance claim. Native producer schema admission is separate.
pub fn call(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    call_profile(config, false)
}
/// One whole-interval calling pass and one reference-block aggregation, not joined per-site calls.
pub fn call_separated(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    call_profile(config, true)
}
fn call_profile(config: &Config, multi: bool) -> Result<String, Box<dyn std::error::Error>> {
    let records = records_profile(config, multi, false)?;
    let source = if multi {
        "gatk-rust-separated-snps-development"
    } else {
        "gatk-rust-isolated-snp-development"
    };
    serialize(config, &records, source)
}
pub(crate) fn serialize(
    config: &Config,
    records: &str,
    source: &str,
) -> Result<String, Box<dyn std::error::Error>> {
    let bam = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let sample = bam
        .text
        .lines()
        .filter(|l| l.starts_with("@RG\t"))
        .flat_map(|l| l.split('\t'))
        .find_map(|s| s.strip_prefix("SM:"))
        .ok_or("sample required")?;
    let contig = &bam.references[0];
    let mut out = format!(
        "##fileformat=VCFv4.2\n##source={source}\n##contig=<ID={},length={}>\n##ALT=<ID=NON_REF,Description=\"Any non-reference allele\">\n",
        contig.name, contig.length
    );
    for (id, number, kind, description) in [
        ("END", "1", "Integer", "End position of reference block"),
        (
            "BaseQRankSum",
            "1",
            "Float",
            "ALT versus REF base quality rank sum",
        ),
        ("DP", "1", "Integer", "Read depth"),
        (
            "ExcessHet",
            "1",
            "Float",
            "Phred scaled excess heterozygosity probability",
        ),
        ("MLEAC", "A", "Integer", "Maximum likelihood allele counts"),
        (
            "MLEAF",
            "A",
            "Float",
            "Maximum likelihood allele frequencies",
        ),
        (
            "MQRankSum",
            "1",
            "Float",
            "ALT versus REF mapping quality rank sum",
        ),
        (
            "RAW_MQandDP",
            "2",
            "Integer",
            "Sum of squared mapping qualities and read count",
        ),
        (
            "ReadPosRankSum",
            "1",
            "Float",
            "ALT versus REF read position rank sum",
        ),
    ] {
        out += &format!(
            "##INFO=<ID={id},Number={number},Type={kind},Description=\"{description}\">\n"
        );
    }
    for (id, number, kind, description) in [
        ("GT", "1", "String", "Genotype"),
        ("AD", "R", "Integer", "Allelic depths"),
        ("DP", "1", "Integer", "Read depth"),
        ("GQ", "1", "Integer", "Genotype quality"),
        ("MIN_DP", "1", "Integer", "Minimum block depth"),
        ("PL", "G", "Integer", "Phred scaled genotype likelihoods"),
        (
            "SB",
            "4",
            "Integer",
            "REF forward, REF reverse, ALT forward, ALT reverse counts",
        ),
    ] {
        out += &format!(
            "##FORMAT=<ID={id},Number={number},Type={kind},Description=\"{description}\">\n"
        );
    }
    let mut lower = 0;
    for upper in (1..=60).chain([70, 80, 90, 99, 100]) {
        out += &format!(
            "##GVCFBlock{lower}-{upper}=minGQ={lower}(inclusive),maxGQ={upper}(exclusive)\n"
        );
        lower = upper;
    }
    out += &format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n");
    out += records;
    Ok(out)
}

/// Internal bounded 4/6-ploid annotation branch; no public CLI admission.
pub(crate) fn polyploid_variant(
    config: &Config,
    ploidy: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    Ok(variant_rows(config, false, false, Some(ploidy), None, SiteMode::Existing)?.concat())
}

/// Single-window diploid development producer; default CLI remains unchanged.
pub fn absolute_snp_gvcf(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run(config, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (2, false))
    })
}
/// Restricted six-ploid SNP development producer using an audited absolute window.
/// This does not admit the product to the diploid replay or public CLI.
pub fn absolute_hexaploid_snp_gvcf(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run(config, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (6, false))
    })
}
pub(crate) fn absolute_snp_in_session(
    config: &Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_in_session(config, session, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (2, false))
    })
}
pub(crate) fn absolute_hexaploid_snp_in_session(
    config: &Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_in_session(config, session, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (6, false))
    })
}
/// Development-only two separated SNPs; shared reads and nonunique assembly remain rejected.
pub fn absolute_hexaploid_two_snp_gvcf(
    config: &Config,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_two(config, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (6, true))
    })
}
pub(crate) fn absolute_two_snp_in_session(
    config: &Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_two_in_session(config, session, |e, b, n, a, z| {
        absolute_snp_fields(config, e, b, n, a, z, (6, true))
    })
}
/// Isolated 2/6 dosage probe. Separate source and API; not admitted by old replay contracts.
pub fn absolute_hexaploid_two_dosage_gvcf(
    config: &Config,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_two(config, |e, b, n, a, z| {
        absolute_snp_fields_with_dosage(config, e, b, n, a, z, (6, true, 2))
    })
}
pub(crate) fn absolute_two_dosage_in_session(
    config: &Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    bounded_caller::absolute_window::run_two_in_session(config, session, |e, b, n, a, z| {
        absolute_snp_fields_with_dosage(config, e, b, n, a, z, (6, true, 2))
    })
}
fn absolute_snp_fields(
    config: &Config,
    e: Vec<bounded_caller::AlleleEvidence>,
    bases: &bounded_caller::absolute_window::Bases,
    len: u32,
    start: u32,
    end: u32,
    profile: (usize, bool),
) -> Result<String, Box<dyn std::error::Error>> {
    absolute_snp_fields_with_dosage(config, e, bases, len, start, end, (profile.0, profile.1, 3))
}
fn absolute_snp_fields_with_dosage(
    config: &Config,
    e: Vec<bounded_caller::AlleleEvidence>,
    bases: &bounded_caller::absolute_window::Bases,
    len: u32,
    start: u32,
    end: u32,
    profile: (usize, bool, usize),
) -> Result<String, Box<dyn std::error::Error>> {
    let (ploidy, multi, dosage) = profile;
    if !matches!(ploidy, 2 | 6) {
        return Err("absolute SNP development ploidy must be 2 or 6".into());
    }
    let variants = variant_rows(
        config,
        multi,
        false,
        (ploidy == 6).then_some(6),
        Some((e, bases, len)),
        SiteMode::Existing,
    )?;
    let mut rows = std::collections::BTreeMap::new();
    let mut events = Vec::new();
    let mut contig = String::new();
    for row in variants {
        let f: Vec<_> = row.trim_end().split('\t').collect();
        if ploidy == 6 && !supported_absolute_dosage(f[9].split(':').next(), dosage) {
            return Err(if dosage == 3 {
                "absolute six-ploid producer requires balanced SNP dosage"
            } else {
                "absolute six-ploid dosage producer requires two ALT copies"
            }
            .into());
        }
        let pos: usize = f[1].parse()?;
        events.push((
            pos.checked_sub(bases.start).ok_or("event before window")?,
            f[4].as_bytes()[0],
        ));
        contig = f[0].to_owned();
        rows.insert(pos, row);
    }
    let mut input = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reads = Vec::new();
    while let Some(r) = input.next_record()? {
        if reads.len() >= 128 {
            return Err("read budget".into());
        }
        // Local array offsets only; raw BAM, event POS and serialized coordinates remain absolute.
        let absolute = usize::try_from(r.position)?;
        bases.slice(
            absolute,
            absolute.checked_add(r.bases.len()).ok_or("read overflow")?,
        )?;
        reads.push(crate::reference_confidence::ReferenceRead {
            start: absolute
                .checked_sub(bases.start)
                .ok_or("read before window")?,
            bases: r.bases,
            qualities: r.qualities,
        });
    }
    if ploidy == 6 {
        let sites = crate::tetraploid_reference::sites_for_ploidy(
            &bases.data,
            &reads,
            start as usize - bases.start,
            end as usize - bases.start,
            &events,
            ploidy,
        )?;
        for b in crate::tetraploid_reference::blocks(&sites)? {
            let a = b.start.checked_add(bases.start).ok_or("POS overflow")?;
            let z = b.end.checked_add(bases.start).ok_or("END overflow")?;
            let gt = vec!["0"; ploidy].join("/");
            let pl =
                b.pl.iter()
                    .map(u32::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
            rows.insert(
                a,
                format!(
                    "{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t{}:{}:{}:{}:{}\n",
                    contig,
                    a,
                    bases.at(a - 1)? as char,
                    z,
                    gt,
                    b.dp,
                    b.gq,
                    b.min_dp,
                    pl
                ),
            );
        }
    } else {
        let sites = crate::reference_confidence::snps_flanking_sites(
            &bases.data,
            &reads,
            start as usize - bases.start,
            end as usize - bases.start,
            &events,
        )?;
        for b in crate::reference_confidence::reference_blocks(&sites)? {
            let a = b.start.checked_add(bases.start).ok_or("POS overflow")?;
            let z = b.end.checked_add(bases.start).ok_or("END overflow")?;
            rows.insert(a,format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",contig,a,bases.at(a-1)? as char,z,b.dp,b.gq,b.min_dp,b.pl[0],b.pl[1],b.pl[2]));
        }
    }
    serialize(
        config,
        &rows.values().cloned().collect::<String>(),
        if multi && dosage == 2 {
            "gatk-rust-absolute-hexaploid-two-dosage-development-v1"
        } else if multi {
            "gatk-rust-absolute-hexaploid-two-snp-development-v1"
        } else if ploidy == 6 {
            "gatk-rust-absolute-hexaploid-snp-development-v1"
        } else {
            "gatk-rust-absolute-snp-development-v1"
        },
    )
}

fn supported_absolute_dosage(gt: Option<&str>, dosage: usize) -> bool {
    matches!(
        (dosage, gt),
        (2, Some("0/0/0/0/1/1")) | (3, Some("0/0/0/1/1/1"))
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn absolute_dosage_profiles_do_not_fall_back() {
        assert!(supported_absolute_dosage(Some("0/0/0/0/1/1"), 2));
        assert!(supported_absolute_dosage(Some("0/0/0/1/1/1"), 3));
        for gt in [
            None,
            Some("./././././."),
            Some("0/0/0/0/0/1"),
            Some("0/0/0/1/1/1"),
        ] {
            assert!(!supported_absolute_dosage(gt, 2));
        }
        assert!(!supported_absolute_dosage(Some("0/0/0/0/1/1"), 3));
    }
    #[test]
    fn separated_quality_boundary() {
        assert!(separated_annotation_qualities(&[39; 110]));
        assert!(separated_annotation_qualities(&[40; 110]));
        for q in [vec![], vec![38; 110], vec![41; 110], vec![39, 40]] {
            assert!(!separated_annotation_qualities(&q));
        }
    }
    #[test]
    fn rank_sum_direction_and_ties() {
        assert_eq!(rank_sum(&[40; 12], &[40; 12]).unwrap(), 0.0);
        let a: Vec<_> = (0..10).collect();
        let b: Vec<_> = (10..20).collect();
        assert!(rank_sum(&a, &b).unwrap() < 0.0);
        assert_eq!(rank_sum(&a, &b).unwrap(), -rank_sum(&b, &a).unwrap());
        assert!((rank_sum(&[0; 9], &[1; 9]).unwrap() + 4.258637516143461).abs() < 1e-8);
        assert!(rank_sum(&[], &[1; 10]).is_err());
        assert!(rank_sum(&[0; 65], &[1; 64]).is_err());
    }
}

// Isolated development route: never selected by public Caller or producer replay.
pub fn shared_diagnostic_gvcf(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    let variants = variant_rows(config, true, false, None, None, SiteMode::Shared)?;
    shared_serialize(config, variants)
}
/// Existing experimental CLI only: choose from discovered event count, never catch-and-fallback.
/// Two-site variants must pass their shared or disjoint evidence contract and genotype validation.
pub fn experimental_call(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    // Dispatch on original metadata, never on a failed unpaired calculation.
    // The paired loader subsequently validates every record and complete mate.
    let input = File::open(&config.bam)?;
    let metadata = input.metadata()?;
    if !metadata.is_file() || metadata.len() > 64 * 1024 * 1024 {
        return Err("input must be a regular file <=64 MiB".into());
    }
    let mut bam = crate::bam::Bam::new(input)?;
    if bam.next_record()?.is_some_and(|r| r.flags & 1 != 0) {
        let (_, range) = config
            .intervals
            .as_deref()
            .and_then(|s| s.split_once(':'))
            .ok_or("paired interval")?;
        let (start, end) = range.split_once('-').ok_or("paired range")?;
        if crate::paired_evidence::PairedEvidence::experimental_overlap_profile(
            &config.bam,
            start.parse()?,
            end.parse()?,
        )? {
            let records = overlap_diagnostic_records(config)?;
            return serialize(
                config,
                &records,
                "gatk-rust-overlapping-paired-snp-development-v1",
            );
        }
        let records = paired_diagnostic_records(config)?;
        return serialize(
            config,
            &records,
            "gatk-rust-nonoverlapping-paired-snp-development-v1",
        );
    }
    let (variants, separated) =
        variant_rows_profile(config, false, false, None, None, SiteMode::Experimental)?;
    if separated {
        let source = if variants.len() == 1 {
            "gatk-rust-snp-remote-reference-development-v1"
        } else {
            "gatk-rust-separated-snps-development"
        };
        serialize(config, &records_from_variants(config, variants)?, source)
    } else if variants.len() == 2 {
        shared_serialize(config, variants)
    } else {
        serialize(
            config,
            &records_from_variants(config, variants)?,
            "gatk-rust-isolated-snp-development",
        )
    }
}
fn shared_serialize(
    config: &Config,
    variants: Vec<String>,
) -> Result<String, Box<dyn std::error::Error>> {
    let records = records_from_variants(config, variants)?;
    let mut text = serialize(config, &records, "gatk-rust-joint-snps-diagnostic-v1")?;
    let declarations = "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing genotype\">\n##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing identifier\">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n";
    text = text.replace("#CHROM\t", &(declarations.to_owned() + "#CHROM\t"));
    Ok(text)
}
fn shared_phase(
    trace: &str,
    sites: &[bounded_caller::AlleleEvidence],
) -> Result<Option<bool>, Box<dyn std::error::Error>> {
    if sites.len() != 2 {
        return Err("exactly two shared SNPs required".into());
    }
    let windows: Vec<_> = trace
        .lines()
        .filter(|l| l.starts_with("WINDOW\t"))
        .collect();
    if windows.len() != 1 {
        return Err("one joint assembly window required".into());
    }
    let w: Vec<_> = windows[0].split('\t').collect();
    let left: u32 = w[2].parse()?;
    let reference = w[4].as_bytes();
    let haps: Vec<_> = trace
        .lines()
        .filter(|l| l.starts_with("HAP\t"))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    let mut sets = [
        std::collections::BTreeSet::new(),
        std::collections::BTreeSet::new(),
    ];
    for (id, h) in haps.iter().enumerate() {
        let bases = h[2].as_bytes();
        if h[1] != w[1] || bases.len() != reference.len() {
            return Err("candidate geometry".into());
        }
        for (offset, (&a, &b)) in reference.iter().zip(bases).enumerate() {
            if a != b
                && !sites.iter().any(|s| {
                    s.position == left + offset as u32 && s.reference == [a] && s.alternate == [b]
                })
            {
                return Err("unrepresented candidate event".into());
            }
        }
        for (i, site) in sites.iter().enumerate() {
            let offset = site
                .position
                .checked_sub(left)
                .ok_or("site before window")? as usize;
            if bases.get(offset) == site.alternate.first() {
                sets[i].insert(id);
            }
        }
    }
    if sets[0] != sets[1] && (sets[0].is_subset(&sets[1]) || sets[1].is_subset(&sets[0])) {
        return Err("proper subset phasing not verified in this probe".into());
    }
    let direction = if sets.iter().any(|s| s.is_empty()) {
        None
    } else if sets[0] == sets[1] {
        Some(false)
    } else if sets[0].is_disjoint(&sets[1]) {
        Some(true)
    } else {
        None
    };
    Ok(direction)
}

#[cfg(test)]
mod shared_phase_tests {
    use super::*;
    #[test]
    fn incomplete_or_ambiguous_candidate_sets_do_not_gain_phase() {
        let sites: Vec<_> = [2, 3]
            .into_iter()
            .map(|position| bounded_caller::AlleleEvidence {
                position,
                reference: vec![b'A'],
                alternate: vec![b'C'],
                matrix: [Vec::new(), Vec::new()],
                read_names: vec![],
            })
            .collect();
        let trace = |h: &[&str]| {
            format!(
                "WINDOW\tw\t1\t3\tAAA\n{}",
                h.iter()
                    .map(|x| format!("HAP\tw\t{x}\n"))
                    .collect::<String>()
            )
        };
        assert_eq!(
            shared_phase(&trace(&["AAA", "ACC"]), &sites).unwrap(),
            Some(false)
        );
        assert_eq!(
            shared_phase(&trace(&["AAA", "ACA", "AAC"]), &sites).unwrap(),
            Some(true)
        );
        assert_eq!(
            shared_phase(&trace(&["AAA", "ACA", "AAC", "ACC"]), &sites).unwrap(),
            None
        );
        assert!(shared_phase(&trace(&["AAA", "ACA", "ACC"]), &sites).is_err());
        assert!(shared_phase(&trace(&["AAA", "CCC"]), &sites).is_err());
        assert!(shared_phase("", &sites).is_err());
    }
}
