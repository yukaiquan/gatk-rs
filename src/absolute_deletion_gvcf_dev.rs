//! Restricted six-ploid absolute nonrepeat single-indel producer research.
//! Reuses pinned GATK-derived AF, rank sums and reference-confidence kernels.
use crate::{bounded_annotations, bounded_caller, isolated_snp_annotations::rank_sum};
use std::collections::{BTreeMap, HashMap};
/// Complete data rows for independent comparison; not public CLI admission.
pub fn records(config: &bounded_caller::Config) -> Result<String, Box<dyn std::error::Error>> {
    compute(config, false)
}
/// Isolated plain gVCF, only for the verified balanced six-ploid deletion contract.
pub fn call(config: &bounded_caller::Config) -> Result<String, Box<dyn std::error::Error>> {
    compute(config, true)
}
fn compute(
    config: &bounded_caller::Config,
    with_header: bool,
) -> Result<String, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    compute_in_session(config, with_header, &mut session)
}
pub(crate) fn call_in_session(
    config: &bounded_caller::Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    compute_in_session(config, true, session)
}
/// Independently computed insertion data rows for comparison; no file publication.
pub fn insertion_records(
    config: &bounded_caller::Config,
) -> Result<String, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    compute_kind(config, false, &mut session, true)
}
/// Isolated balanced six-ploid nonrepeat 1–2I producer; not public CLI admission.
pub fn insertion_call(
    config: &bounded_caller::Config,
) -> Result<String, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    compute_kind(config, true, &mut session, true)
}
pub(crate) fn insertion_call_in_session(
    config: &bounded_caller::Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    compute_kind(config, true, session, true)
}
fn compute_in_session(
    config: &bounded_caller::Config,
    with_header: bool,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    compute_kind(config, with_header, session, false)
}
fn compute_kind(
    config: &bounded_caller::Config,
    with_header: bool,
    session: &mut crate::reference_session::Session,
    insertion: bool,
) -> Result<String, Box<dyn std::error::Error>> {
    let finish = |sites: Vec<bounded_caller::AlleleEvidence>,
                  reads: Vec<crate::bam::Record>,
                  bases: &bounded_caller::absolute_window::Bases,
                  start: u32,
                  end: u32| {
        let s = &sites[0];
        let n = crate::tetraploid_caller_likelihoods::calculate_for_ploidy(&s.matrix, 6)?;
        if n.gt.iter().filter(|&&a| a == 1).count() != 3 || n.gt.iter().any(|&a| a > 1) {
            return Err(if insertion {
                "verified balanced six-ploid insertion dosage required"
            } else {
                "verified balanced six-ploid deletion dosage required"
            }
            .into());
        }
        let contig = config
            .intervals
            .as_deref()
            .and_then(|s| s.split_once(':'))
            .ok_or("interval")?
            .0;
        let lookup: HashMap<_, _> = reads.iter().map(|r| (&r.read_name, r)).collect();
        let mut bq = [vec![], vec![]];
        let mut mqv = [vec![], vec![]];
        let mut positions = [vec![], vec![]];
        let mut sb = [0u32; 4];
        let mut mq = 0u64;
        for (i, name) in s.read_names.iter().enumerate() {
            let r = lookup.get(name).ok_or("missing read identity")?;
            // Both admitted M(1–2)DM and M(1–2)IM gaps are after the anchor: no earlier query gap.
            let offset = (s.position as usize - 1)
                .checked_sub(r.position as usize)
                .ok_or("anchor before read")?;
            let q = *r.qualities.get(offset).ok_or("anchor query offset")?;
            let delta = s.matrix[0][i] - s.matrix[1][i];
            let allele = if delta > 0.2 {
                0
            } else if delta < -0.2 {
                1
            } else {
                return Err(if insertion {
                    "uninformative insertion evidence"
                } else {
                    "uninformative deletion evidence"
                }
                .into());
            };
            bq[allele].push(u32::from(q));
            mqv[allele].push(u32::from(r.mapping_quality));
            positions[allele].push(offset.min(r.bases.len() - 1 - offset) as u32);
            sb[2 * allele + usize::from(r.flags & 16 != 0)] += 1;
            mq += u64::from(r.mapping_quality).pow(2);
        }
        let af = crate::mixed_af::calculate(
            &[crate::mixed_af::Input {
                ploidy: 6,
                pl: Some(&n.pl),
            }],
            &[10.0, 0.00125, 0.00125],
            None,
        )?;
        let variant = format!(
            "{}\t{}\t.\t{}\t{},<NON_REF>\t{:.2}\t.\tBaseQRankSum={:.3};DP={};MLEAC={},{};MLEAF={},{};MQRankSum={:.3};RAW_MQandDP={},{};ReadPosRankSum={:.3}\tGT:AD:DP:GQ:PL:SB\t{}:{},{},{}:{}:{}:{}:{},{},{},{}\n",
            contig,
            s.position,
            std::str::from_utf8(&s.reference)?,
            std::str::from_utf8(&s.alternate)?,
            af.qual,
            rank_sum(&bq[1], &bq[0])?,
            reads.len(),
            af.mle[0],
            af.mle[1],
            bounded_annotations::vcf_double(f64::from(af.mle[0]) / 6.0)?,
            bounded_annotations::vcf_double(f64::from(af.mle[1]) / 6.0)?,
            rank_sum(&mqv[1], &mqv[0])?,
            mq,
            reads.len(),
            rank_sum(&positions[1], &positions[0])?,
            n.gt.iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join("/"),
            n.ad[0],
            n.ad[1],
            n.ad[2],
            reads.len(),
            n.gq.min(99),
            n.pl.iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(","),
            sb[0],
            sb[1],
            sb[2],
            sb[3]
        );
        let mut aligned = Vec::new();
        for r in &reads {
            let (mut query, mut rb, mut rq) = (0usize, Vec::new(), Vec::new());
            for &(len, op) in &r.cigar {
                let len = len as usize;
                match op {
                    0 => {
                        let qend = query.checked_add(len).ok_or("query overflow")?;
                        rb.extend_from_slice(r.bases.get(query..qend).ok_or("CIGAR bases")?);
                        rq.extend_from_slice(r.qualities.get(query..qend).ok_or("CIGAR quality")?);
                        query = qend;
                    }
                    1 if insertion && (1..=2).contains(&len) => {
                        query = query.checked_add(len).ok_or("query overflow")?;
                    }
                    2 if !insertion && (1..=2).contains(&len) => {
                        rb.extend(std::iter::repeat_n(b'-', len));
                        rq.extend(std::iter::repeat_n(0, len));
                    }
                    _ => return Err("unvalidated deletion CIGAR".into()),
                }
            }
            if query != r.bases.len() {
                return Err("CIGAR length".into());
            }
            aligned.push(crate::reference_confidence::ReferenceRead {
                start: (r.position as usize)
                    .checked_sub(bases.start)
                    .ok_or("read before audited window")?,
                bases: rb,
                qualities: rq,
            });
        }
        let anchor = s.position as usize;
        let event_end = anchor
            .checked_add(s.reference.len() - 1)
            .ok_or("event end overflow")?;
        let sites = if insertion {
            let mut sites = crate::tetraploid_reference::reference_sites_for_ploidy(
                &bases.data,
                &aligned,
                start as usize - bases.start,
                end as usize - bases.start,
                6,
            )?;
            sites.retain(|s| s.position != anchor - bases.start);
            sites
        } else {
            crate::tetraploid_reference::six_ploid_deletion_sites(
                &bases.data,
                &aligned,
                start as usize - bases.start,
                end as usize - bases.start,
                anchor - bases.start,
                s.reference.len() - 1,
            )?
        };
        let mut rows = BTreeMap::new();
        rows.insert(anchor, variant);
        for b in crate::tetraploid_reference::blocks(&sites)? {
            let a = b.start.checked_add(bases.start).ok_or("POS overflow")?;
            let z = b.end.checked_add(bases.start).ok_or("END overflow")?;
            if a <= event_end && z >= anchor {
                return Err(if insertion {
                    "reference block covers insertion span"
                } else {
                    "reference block covers deletion span"
                }
                .into());
            }
            rows.insert(a,format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0/0/0/0/0:{}:{}:{}:{}\n",contig,a,bases.at(a-1)? as char,z,b.dp,b.gq,b.min_dp,b.pl.iter().map(u32::to_string).collect::<Vec<_>>().join(",")));
        }
        let records: String = rows.into_values().collect();
        let text = if with_header {
            crate::isolated_snp_annotations::serialize(
                config,
                &records,
                if insertion {
                    "gatk-rust-absolute-six-insertion-development-v1"
                } else {
                    "gatk-rust-absolute-six-deletion-development-v1"
                },
            )?
        } else {
            records
        };
        if text.len() > 1 << 20 {
            return Err(if insertion {
                "insertion output byte budget"
            } else {
                "deletion output byte budget"
            }
            .into());
        }
        Ok(text)
    };
    if insertion {
        bounded_caller::absolute_window::with_single_insertion_in_session(config, session, finish)
    } else {
        bounded_caller::absolute_window::with_single_deletion_in_session(config, session, finish)
    }
}
