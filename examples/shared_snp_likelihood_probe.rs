//! Joint-assembly likelihood and candidate-set phase diagnostic; never emits a VCF.
use gatk_rust::{
    bounded_caller::{
        self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
    },
    nonref_likelihoods,
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("BAM FASTA INTERVAL".into());
    }
    let config = Config {
        bam: a[0].clone().into(),
        fasta: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let (output, sites) = bounded_caller::call_with_allele_evidence(&config)?;
    if sites.len() != 2
        || sites
            .iter()
            .any(|s| s.reference.len() != 1 || s.alternate.len() != 1)
    {
        return Err("two biallelic substitutions required".into());
    }
    let mut result = String::new();
    for site in &sites {
        let n = nonref_likelihoods::from_biallelic(&site.matrix)?;
        result += &format!(
            "SITE\t{}\t{}\t{}\t{:?}\t{}\t{:?}\t{}\n",
            site.position,
            String::from_utf8_lossy(&site.reference),
            String::from_utf8_lossy(&site.alternate),
            n.genotype,
            n.gq.min(99),
            n.ad,
            n.pl.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        );
    }
    // Diagnostic-only use of the exact candidate sequences from this joint run.
    // Require one equal-length SNP window; never infer phase from read IDs.
    let windows: Vec<_> = output
        .trace
        .lines()
        .filter(|l| l.starts_with("WINDOW\t"))
        .collect();
    if windows.len() != 1 {
        return Err("one joint assembly window required".into());
    }
    let w: Vec<_> = windows[0].split('\t').collect();
    let left: u32 = w[2].parse()?;
    let reference = w[4].as_bytes();
    let haps: Vec<_> = output
        .trace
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
    for (i, site) in sites.iter().enumerate() {
        let n = nonref_likelihoods::from_biallelic(&site.matrix)?;
        if n.genotype != Some([0, 1]) {
            return Err("phase probe requires diploid heterozygotes".into());
        }
        if let Some(trans) = direction {
            let gt = if trans && i == 1 { "1|0" } else { "0|1" };
            result += &format!(
                "PHASE\t{}\t{}\t{}\t{}_{}_{}\t{}\n",
                site.position,
                gt,
                gt,
                sites[0].position,
                String::from_utf8_lossy(&sites[0].reference),
                String::from_utf8_lossy(&sites[0].alternate),
                sites[0].position
            );
        } else {
            result += &format!("PHASE\t{}\t0/1\t.\t.\t.\n", site.position);
        }
    }
    // All windows and candidate haplotypes come from the same single assembly run.
    result += &output.trace;
    print!("{result}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
