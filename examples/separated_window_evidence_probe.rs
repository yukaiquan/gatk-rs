//! Whole-request separated-window evidence probe; no public CLI admission.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    let [bam, fasta, interval] = a.as_slice() else {
        return Err("BAM FASTA INTERVAL required".into());
    };
    let c = Config {
        bam: bam.into(),
        fasta: fasta.into(),
        intervals: Some(interval.clone()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let (output, sites) = bounded_caller::call_with_allele_evidence(&c)?;
    if sites.len() != 2
        || sites
            .iter()
            .any(|s| s.reference.len() != 1 || s.alternate.len() != 1)
    {
        return Err("two biallelic substitutions required".into());
    }
    let windows = output
        .trace
        .lines()
        .filter(|l| l.starts_with("WINDOW\t"))
        .count();
    if windows != 2
        || sites[0]
            .read_names
            .iter()
            .any(|n| sites[1].read_names.contains(n))
    {
        return Err("two disjoint local evidence sets required".into());
    }
    let mut result = output.trace;
    for s in sites {
        let n = gatk_rust::nonref_likelihoods::from_biallelic(&s.matrix)?;
        result += &format!(
            "SITE\t{}\t{}\t{}\t{:?}\t{}\t{:?}\t{}\t{}\n",
            s.position,
            String::from_utf8_lossy(&s.reference),
            String::from_utf8_lossy(&s.alternate),
            n.genotype,
            n.gq.min(99),
            n.ad,
            n.pl.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
            s.read_names
                .iter()
                .map(|n| String::from_utf8_lossy(n))
                .collect::<Vec<_>>()
                .join(",")
        );
    }
    print!("{result}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
