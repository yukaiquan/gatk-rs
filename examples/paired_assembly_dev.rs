//! Identity-preserving single-SNP assembly/matrix diagnostic; no VCF writer.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn run() -> Result<String, Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("BAM FASTA CONTIG:START-END".into());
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
    let d = bounded_caller::diagnose_paired_assembly(&config)?;
    let hex = |x: &[u8]| x.iter().map(|b| format!("{b:02x}")).collect::<String>();
    let mut out = d.trace;
    for s in d.sites {
        out += &format!(
            "EVENT\t{}\t{}\t{}\n",
            s.position,
            String::from_utf8_lossy(&s.reference),
            String::from_utf8_lossy(&s.alternate)
        );
        for (i, id) in s.identities.iter().enumerate() {
            out += &format!(
                "COLUMN\t{}\t{}\t{}\t{}\t{}\t{}\t{:.17e}\t{:.17e}\n",
                i,
                hex(id.source.as_os_str().as_encoded_bytes()),
                hex(&id.read_group),
                hex(&id.qname),
                if id.end == gatk_rust::paired_evidence::End::First {
                    1
                } else {
                    2
                },
                u8::from(s.covers_site[i]),
                s.matrix[0][i],
                s.matrix[1][i]
            );
        }
        for covered in [false, true] {
            let matrix = std::array::from_fn(|a| {
                s.matrix[a]
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !covered || s.covers_site[*i])
                    .map(|(_, x)| *x)
                    .collect()
            });
            let n = gatk_rust::nonref_likelihoods::from_biallelic(&matrix)?;
            if n.genotype != Some([0, 1]) {
                return Err("paired diagnostic genotype outside heterozygous scope".into());
            }
            out += &format!(
                "NONREF_{}\t{}\t{}\t{}\t{}\n",
                if covered { "COVERED" } else { "ALL" },
                n.evidence_count,
                n.pl.iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                n.gq,
                n.ad.map(|x| x
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(","))
                    .unwrap_or_else(|| ".".into())
            );
        }
    }
    Ok(out)
}
fn main() {
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("paired_assembly_dev: {e}");
            std::process::exit(2)
        }
    }
}
