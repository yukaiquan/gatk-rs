//! Diagnostic data-row and RankSum comparison.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() == 3 && a[0] == "rank" {
        let parse = |x: &str| {
            x.split(',')
                .map(str::parse::<u32>)
                .collect::<Result<Vec<_>, _>>()
        };
        println!(
            "{:.12}",
            gatk_rust::isolated_snp_annotations::rank_sum(&parse(&a[1])?, &parse(&a[2])?)?
        );
        return Ok(());
    }
    let separated = a.first().is_some_and(|x| x == "separated");
    if separated {
        a.remove(0);
    }
    if a.len() != 3 {
        return Err("BAM FASTA INTERVAL | rank ALT_VALUES REF_VALUES".into());
    }
    let c = Config {
        bam: a[0].clone().into(),
        fasta: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let row = if separated {
        gatk_rust::isolated_snp_annotations::call_separated(&c)?
    } else {
        gatk_rust::isolated_snp_annotations::diagnostic_records(&c)?
    };
    print!("{row}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
