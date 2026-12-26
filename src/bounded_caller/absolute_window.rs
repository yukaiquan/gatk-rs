//! Absolute reference adapter. BAM records and candidate coordinates stay unchanged.
use super::*;
#[derive(Clone, Copy)]
pub(super) struct AuditedWindow<'a> {
    pub name: &'a str,
    pub len: u32,
    pub start: u32,
    pub data: &'a [u8],
    pub single_deletion: bool,
    pub single_insertion: bool,
}
pub(crate) struct Bases {
    pub(crate) start: usize,
    pub(crate) data: Vec<u8>,
}
impl Bases {
    pub(crate) fn new(start: u32, data: Vec<u8>) -> Result<Self, &'static str> {
        if start == 0
            || data.is_empty()
            || data.len() > 4096
            || data.iter().any(|b| !b"ACGT".contains(b))
        {
            return Err("bounded ACGT absolute reference required");
        }
        Ok(Self {
            start: start as usize - 1,
            data,
        })
    }
    pub(crate) fn slice(&self, start: usize, end: usize) -> Result<&[u8], &'static str> {
        let a = start
            .checked_sub(self.start)
            .ok_or("reference before audited window")?;
        let z = end
            .checked_sub(self.start)
            .ok_or("reference before audited window")?;
        self.data
            .get(a..z)
            .ok_or("reference crosses audited window")
    }
    pub(crate) fn at(&self, pos: usize) -> Result<u8, &'static str> {
        Ok(self.slice(pos, pos.checked_add(1).ok_or("coordinate overflow")?)?[0])
    }
    /// One bounded 1–2 base deletion: terminal bases rule out equivalent shifts.
    /// For this restricted case the pinned event-window padding is 75 bases.
    pub(crate) fn single_deletion_window(
        &self,
        events: &[crate::candidate_events::CandidateEvent],
        core: (u32, u32),
        padded: (u32, u32),
    ) -> Result<(u32, u32), &'static str> {
        let [e] = events else {
            return Err("one absolute deletion required");
        };
        if padded.0 == 0
            || padded.0 > core.0
            || core.0 > core.1
            || core.1 > padded.1
            || e.start <= core.0
            || e.end >= core.1
            || !(2..=3).contains(&e.reference.len())
            || e.start.checked_add((e.reference.len() - 1) as u32) != Some(e.end)
            || e.alternate.as_slice() != &e.reference[..1]
            || e.reference.first() == e.reference.last()
            || e.reference[1..].windows(2).any(|w| w[0] == w[1])
        {
            return Err("interior anchored nonrepeat 1-2D required");
        }
        self.slice(padded.0 as usize - 1, padded.1 as usize)?;
        if self.slice(e.start as usize - 1, e.end as usize)? != e.reference
            || self.at(e.end as usize)? == e.reference[1]
        {
            return Err("deletion REF/repeat mismatch");
        }
        // Require complete context, rather than clipping an unverified boundary.
        let left = e
            .start
            .checked_sub(75)
            .ok_or("deletion left padding underflow")?;
        let right = e
            .end
            .checked_add(75)
            .ok_or("deletion right padding overflow")?;
        if left < padded.0 || right > padded.1 {
            return Err("complete deletion padding unavailable");
        }
        Ok((left, right))
    }
    /// Bounded nonrepeat 1–2 base insertion window; public CLI remains unchanged.
    pub(super) fn single_insertion_window(
        &self,
        events: &[crate::candidate_events::CandidateEvent],
        core: (u32, u32),
        padded: (u32, u32),
    ) -> Result<(u32, u32), &'static str> {
        let [e] = events else {
            return Err("one absolute insertion required");
        };
        if padded.0 == 0
            || padded.0 > core.0
            || core.0 > core.1
            || core.1 > padded.1
            || e.start <= core.0
            || e.end >= core.1
            || e.start != e.end
            || e.reference.len() != 1
            || !(2..=3).contains(&e.alternate.len())
            || e.reference[0] != e.alternate[0]
            || e.alternate[1..].iter().any(|b| !b"ACGT".contains(b))
            || e.alternate[1..].windows(2).any(|w| w[0] == w[1])
            || e.alternate.last() == e.reference.first()
        {
            return Err("interior anchored nonrepeat 1-2I required");
        }
        self.slice(padded.0 as usize - 1, padded.1 as usize)?;
        if self.at(e.start as usize - 1)? != e.reference[0]
            || self.at(e.start as usize)? == e.alternate[1]
        {
            return Err("insertion REF/repeat mismatch");
        }
        let left = e
            .start
            .checked_sub(75)
            .ok_or("insertion left padding underflow")?;
        let right = e
            .end
            .checked_add(75)
            .ok_or("insertion right padding overflow")?;
        if left < padded.0 || right > padded.1 {
            return Err("complete insertion padding unavailable");
        }
        Ok((left, right))
    }
    pub(crate) fn event_window(
        &self,
        events: &[crate::candidate_events::CandidateEvent],
        core: (u32, u32),
        padded: (u32, u32),
    ) -> Result<(u32, u32), &'static str> {
        if self.start == 0 {
            return event_window::window(events, &self.data, core, padded);
        }
        // SNP padding requires no repeat context; indel expansion remains unverified.
        if events.is_empty()
            || padded.0 == 0
            || padded.0 > core.0
            || core.0 > core.1
            || core.1 > padded.1
        {
            return Err("invalid absolute SNP window");
        }
        self.slice(padded.0 as usize - 1, padded.1 as usize)?;
        let mut left = u32::MAX;
        let mut right = 0;
        for e in events {
            if e.start < core.0
                || e.end > core.1
                || e.start != e.end
                || e.reference.len() != 1
                || e.alternate.len() != 1
                || !b"ACGT".contains(&e.alternate[0])
                || self.slice(e.start as usize - 1, e.end as usize)? != e.reference
            {
                return Err("absolute window supports validated SNPs only");
            }
            left = left.min(e.start.saturating_sub(20).max(1));
            right = right.max(e.end.checked_add(20).ok_or("coordinate overflow")?);
        }
        Ok((left.max(padded.0), right.min(padded.1)))
    }
}
/// Same assembly/PairHMM pipeline with bounded audited reference and actual CSI records.
/// It deliberately returns evidence only, not a publishable Caller gVCF.
pub fn diagnose(config: &Config) -> Result<Vec<AlleleEvidence>, Box<dyn std::error::Error>> {
    run(config, |e, _, _, _, _| Ok(e))
}
/// Isolated numeric evidence only; does not emit a gVCF or relax SNP admission.
pub fn diagnose_single_deletion(
    config: &Config,
) -> Result<Vec<AlleleEvidence>, Box<dyn std::error::Error>> {
    with_single_deletion(config, |evidence, _, _, _, _| Ok(evidence))
}
pub(crate) fn with_single_deletion<T>(
    config: &Config,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        Vec<bam::Record>,
        &Bases,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    with_single_deletion_in_session(config, &mut session, finish)
}
pub(crate) fn with_single_deletion_in_session<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        Vec<bam::Record>,
        &Bases,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    with_session(config, session, |bases, len, a, z| {
        let name = config
            .intervals
            .as_deref()
            .and_then(|s| s.split_once(':'))
            .ok_or("interval")?
            .0;
        let mut bam = bam::Bam::new(bounded_file(&config.bam)?)?;
        if bam.references.len() != 1
            || bam.references[0].name != name
            || bam.references[0].length as u32 != len
        {
            return Err("deletion BAM dictionary mismatch".into());
        }
        let index = bam_index::BamIndex::adjacent(&config.bam, 1)?;
        let query = interval::IntervalSet::new(vec![interval::Interval::parse(&format!(
            "{name}:{}-{}",
            bases.start + 1,
            bases.start + bases.data.len()
        ))?]);
        let mut reads = Vec::new();
        index.visit(&mut bam, &query, |r| {
            if reads.len() >= 128 {
                return Err("deletion read budget".into());
            }
            reads.push(r.clone());
            Ok(())
        })?;
        let mut anchor = None;
        let mut reference_reads = 0;
        let mut names = std::collections::HashSet::new();
        for r in &reads {
            if r.flags & !16 != 0
                || r.position < 0
                || r.reference != 0
                || r.qualities.len() != r.bases.len()
                || r.qualities.iter().any(|q| !(20..=40).contains(q))
                || !names.insert(r.read_name.clone())
            {
                return Err("bounded unique unpaired deletion reads required".into());
            }
            match r.cigar.as_slice() {
                [(n, 0)] if *n as usize == r.bases.len() => {
                    reference_reads += 1;
                }
                [(l, 0), (deleted, 2), (rlen, 0)]
                    if (1..=2).contains(deleted)
                        && *l > 0
                        && *rlen > 0
                        && (*l as usize + *rlen as usize) == r.bases.len() =>
                {
                    let p = u32::try_from(r.position)?
                        .checked_add(*l)
                        .ok_or("deletion anchor overflow")?;
                    if anchor.is_some_and(|old| old != (p, *deleted)) {
                        return Err("multiple deletion anchors".into());
                    }
                    anchor = Some((p, *deleted));
                }
                _ => return Err("only full M or internal M(1-2)DM accepted".into()),
            }
            let (mut rp, mut qp) = (r.position as usize, 0usize);
            for &(n, op) in &r.cigar {
                let end = rp
                    .checked_add(n as usize)
                    .ok_or("CIGAR reference overflow")?;
                if op == 0 {
                    let qe = qp.checked_add(n as usize).ok_or("CIGAR query overflow")?;
                    if r.bases.get(qp..qe) != Some(bases.slice(rp, end)?) {
                        return Err("other mismatch or out-of-window read".into());
                    }
                    qp = qe;
                }
                rp = end;
            }
            if r.position as u32 + 1 < a || rp > z as usize {
                return Err("read outside request".into());
            }
        }
        let (anchor, deleted) = anchor.ok_or("deletion evidence missing")?;
        let deletion_end = anchor.checked_add(deleted).ok_or("deletion end overflow")?;
        if reference_reads == 0 {
            return Err("reference evidence missing".into());
        }
        for r in &reads {
            let span: usize = r.cigar.iter().map(|(n, _)| *n as usize).sum();
            if r.position as usize >= anchor as usize - 1
                || r.position as usize + span <= deletion_end as usize
            {
                return Err("all reads must span deletion and both flanks".into());
            }
        }
        let rf = bases
            .slice(anchor as usize - 1, deletion_end as usize)?
            .to_vec();
        let expected = crate::candidate_events::CandidateEvent {
            contig: name.into(),
            start: anchor,
            end: deletion_end,
            alternate: vec![rf[0]],
            reference: rf,
        };
        bases.single_deletion_window(std::slice::from_ref(&expected), (a, z), (a, z))?;
        let mut evidence = Vec::new();
        call_impl(
            config,
            Some(&mut evidence),
            true,
            None,
            None,
            Some(AuditedWindow {
                name,
                len,
                start: u32::try_from(bases.start + 1)?,
                data: &bases.data,
                single_deletion: true,
                single_insertion: false,
            }),
        )?;
        if evidence.len() != 1
            || evidence[0].position != anchor
            || evidence[0].reference != expected.reference
            || evidence[0].alternate != expected.alternate
            || evidence[0].matrix.iter().any(|m| m.len() != reads.len())
            || evidence[0].read_names.len() != names.len()
            || evidence[0]
                .read_names
                .iter()
                .collect::<std::collections::HashSet<_>>()
                != names.iter().collect()
        {
            return Err("assembled deletion/evidence disagreement".into());
        }
        finish(evidence, reads, bases, a, z)
    })
}
/// Numeric evidence only. Actual assembly and PairHMM must recover the CIGAR event;
/// CIGAR geometry is an admission check, never a replacement likelihood.
pub fn diagnose_single_insertion(
    config: &Config,
) -> Result<Vec<AlleleEvidence>, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    with_single_insertion_in_session(config, &mut session, |e, _, _, _, _| Ok(e))
}
pub(crate) fn with_single_insertion_in_session<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        Vec<bam::Record>,
        &Bases,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    with_session(config, session, |bases, len, a, z| {
        let name = config
            .intervals
            .as_deref()
            .and_then(|s| s.split_once(':'))
            .ok_or("interval")?
            .0;
        let mut bam = bam::Bam::new(bounded_file(&config.bam)?)?;
        if bam.references.len() != 1
            || bam.references[0].name != name
            || bam.references[0].length as u32 != len
        {
            return Err("insertion BAM dictionary mismatch".into());
        }
        let index = bam_index::BamIndex::adjacent(&config.bam, 1)?;
        let query = interval::IntervalSet::new(vec![interval::Interval::parse(&format!(
            "{name}:{}-{}",
            bases.start + 1,
            bases.start + bases.data.len()
        ))?]);
        let mut reads = Vec::new();
        index.visit(&mut bam, &query, |r| {
            if reads.len() >= 128 {
                return Err("insertion read budget".into());
            }
            reads.push(r.clone());
            Ok(())
        })?;
        let mut event = None;
        let mut reference_reads = 0;
        let mut names = std::collections::HashSet::new();
        for r in &reads {
            if r.flags & !16 != 0
                || r.position < 0
                || r.reference != 0
                || r.qualities.len() != r.bases.len()
                || r.qualities.iter().any(|q| !(20..=40).contains(q))
                || !names.insert(r.read_name.clone())
            {
                return Err("bounded unique unpaired insertion reads required".into());
            }
            match r.cigar.as_slice() {
                [(n, 0)] if *n as usize == r.bases.len() => {
                    reference_reads += 1;
                }
                [(l, 0), (n, 1), (right, 0)]
                    if (1..=2).contains(n)
                        && *l > 0
                        && *right > 0
                        && *l as usize + *n as usize + *right as usize == r.bases.len() =>
                {
                    let anchor = u32::try_from(r.position)?
                        .checked_add(*l)
                        .ok_or("insertion anchor overflow")?;
                    let inserted = r.bases[*l as usize..(*l + *n) as usize].to_vec();
                    if event
                        .as_ref()
                        .is_some_and(|old: &(u32, Vec<u8>)| old.0 != anchor || old.1 != inserted)
                    {
                        return Err("multiple insertion events".into());
                    }
                    event = Some((anchor, inserted));
                }
                _ => return Err("only full M or internal M(1-2)IM accepted".into()),
            }
            let (mut rp, mut qp) = (r.position as usize, 0usize);
            for &(n, op) in &r.cigar {
                if op == 1 {
                    qp = qp.checked_add(n as usize).ok_or("CIGAR query overflow")?;
                    continue;
                }
                let end = rp
                    .checked_add(n as usize)
                    .ok_or("CIGAR reference overflow")?;
                let qe = qp.checked_add(n as usize).ok_or("CIGAR query overflow")?;
                if r.bases.get(qp..qe) != Some(bases.slice(rp, end)?) {
                    return Err("other mismatch or out-of-window insertion read".into());
                }
                rp = end;
                qp = qe;
            }
            if r.position as u32 + 1 < a || rp > z as usize {
                return Err("insertion read outside request".into());
            }
        }
        let (anchor, inserted) = event.ok_or("insertion evidence missing")?;
        if reference_reads == 0 {
            return Err("reference evidence missing".into());
        }
        for r in &reads {
            let span: usize = r
                .cigar
                .iter()
                .filter(|(_, op)| *op == 0)
                .map(|(n, _)| *n as usize)
                .sum();
            if r.position as usize >= anchor as usize - 1
                || r.position as usize + span <= anchor as usize + 1
            {
                return Err("all reads must span insertion and both flanks".into());
            }
        }
        let rf = bases.at(anchor as usize - 1)?;
        let expected = crate::candidate_events::CandidateEvent {
            contig: name.into(),
            start: anchor,
            end: anchor,
            reference: vec![rf],
            alternate: std::iter::once(rf).chain(inserted).collect(),
        };
        bases.single_insertion_window(std::slice::from_ref(&expected), (a, z), (a, z))?;
        let mut evidence = Vec::new();
        call_impl(
            config,
            Some(&mut evidence),
            true,
            None,
            None,
            Some(AuditedWindow {
                name,
                len,
                start: u32::try_from(bases.start + 1)?,
                data: &bases.data,
                single_deletion: false,
                single_insertion: true,
            }),
        )?;
        if evidence.len() != 1
            || evidence[0].position != anchor
            || evidence[0].reference != expected.reference
            || evidence[0].alternate != expected.alternate
            || evidence[0].matrix.iter().any(|m| m.len() != reads.len())
            || evidence[0].read_names.len() != names.len()
            || evidence[0]
                .read_names
                .iter()
                .collect::<std::collections::HashSet<_>>()
                != names.iter().collect()
        {
            return Err("assembled insertion/evidence disagreement".into());
        }
        finish(evidence, reads, bases, a, z)
    })
}
pub(crate) fn run<T>(
    config: &Config,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        &Bases,
        u32,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    run_in_session(config, &mut session, finish)
}
pub(crate) fn run_in_session<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        &Bases,
        u32,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    run_count(config, session, 1, finish)
}
pub(crate) fn run_two<T>(
    config: &Config,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        &Bases,
        u32,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    run_two_in_session(config, &mut session, finish)
}
pub(crate) fn run_two_in_session<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        &Bases,
        u32,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    run_count(config, session, 2, finish)
}
fn run_count<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    count: usize,
    finish: impl FnOnce(
        Vec<AlleleEvidence>,
        &Bases,
        u32,
        u32,
        u32,
    ) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    with_session(config, session, |bases, len, a, z| {
        let name = config
            .intervals
            .as_deref()
            .and_then(|s| s.split_once(':'))
            .ok_or("interval")?
            .0;
        let start = u32::try_from(bases.start + 1)?;
        let data = &bases.data;
        let mut evidence = Vec::new();
        call_impl(
            config,
            Some(&mut evidence),
            true,
            None,
            None,
            Some(AuditedWindow {
                name,
                len,
                start,
                data,
                single_deletion: false,
                single_insertion: false,
            }),
        )?;
        if evidence.len() != count
            || evidence
                .iter()
                .any(|e| e.reference.len() != 1 || e.alternate.len() != 1)
        {
            return Err(if count == 1 {
                "one assembled absolute SNP required"
            } else {
                "two assembled absolute SNPs required"
            }
            .into());
        }
        finish(evidence, bases, len, a, z)
    })
}
pub(crate) fn with_window<T>(
    config: &Config,
    finish: impl FnOnce(&Bases, u32, u32, u32) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    let mut session = crate::reference_session::Session::open(&config.fasta)?;
    with_session(config, &mut session, finish)
}
pub(crate) fn with_session<T>(
    config: &Config,
    session: &mut crate::reference_session::Session,
    finish: impl FnOnce(&Bases, u32, u32, u32) -> Result<T, Box<dyn std::error::Error>>,
) -> Result<T, Box<dyn std::error::Error>> {
    if config.evidence != EvidenceProfile::QuietInterval
        || config.read_access != ReadAccess::Indexed
        || config.pcr_model != PcrModel::Conservative
        || config.clipping != Clipping::DisjointIndel
        || config.inactive != InactivePolicy::CoveredReference
    {
        return Err("absolute diagnostic requires quiet indexed profile".into());
    }
    let (name, range) = config
        .intervals
        .as_deref()
        .and_then(|s| s.split_once(':'))
        .ok_or("one absolute interval required")?;
    let (a, z) = range.split_once('-').ok_or("start-end required")?;
    let (a, z): (u32, u32) = (a.parse()?, z.parse()?);
    if a == 0 || z < a || z - a >= 2000 {
        return Err("absolute request width 1..2000 required".into());
    }
    // Small input snapshots bind subsequent annotation rereads to indexed evidence.
    // No FASTA snapshot is taken; the same-open reference Session audits it.
    let csi = std::path::PathBuf::from(format!("{}.csi", config.bam.display()));
    let paths = [&config.bam, &csi];
    let snapshot = || -> Result<Vec<Vec<u8>>, Box<dyn std::error::Error>> {
        use std::io::Read;
        paths
            .iter()
            .map(|p| {
                let f = bounded_file(p)?;
                let mut b = Vec::new();
                f.take(64 * 1024 * 1024 + 1).read_to_end(&mut b)?;
                if b.len() > 64 * 1024 * 1024 {
                    return Err("input grew beyond snapshot budget".into());
                }
                Ok(b)
            })
            .collect()
    };
    let before = snapshot()?;
    session.request(|view| {
        let entries = view.contigs();
        if entries.len() != 1 || entries[0].0 != name {
            return Err("one matching reference contig required".into());
        }
        let len = u32::try_from(entries[0].1)?;
        if z > len || len > i32::MAX as u32 {
            return Err("absolute interval exceeds supported contig".into());
        }
        let start = a.saturating_sub(100).max(1);
        let end = z.checked_add(100).ok_or("padding overflow")?.min(len);
        let data = view.fetch_acgt_window(0, start as u64, end as u64)?;
        let bases = Bases::new(start, data)?;
        let result = finish(&bases, len, a, z)?;
        if before != snapshot()? {
            return Err("BAM/CSI changed during absolute request".into());
        }
        Ok(result)
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn isolated_insertion_padding_and_reference_contract() {
        let offset = 1 << 29;
        let mut data = vec![b'C'; 300];
        data[149] = b'T';
        data[150] = b'G';
        let local = crate::candidate_events::CandidateEvent {
            contig: "artificial".into(),
            start: 150,
            end: 150,
            reference: b"T".to_vec(),
            alternate: b"TA".to_vec(),
        };
        let expected =
            event_window::window(std::slice::from_ref(&local), &data, (100, 200), (1, 300))
                .unwrap();
        let mut e = local;
        e.start += offset;
        e.end += offset;
        let b = Bases::new(offset + 1, data.clone()).unwrap();
        let core = (offset + 100, offset + 200);
        let padded = (offset + 1, offset + 300);
        assert_eq!(
            b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                .unwrap(),
            (offset + expected.0, offset + expected.1)
        );
        assert!(
            b.event_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        assert!(
            b.single_insertion_window(&[e.clone(), e.clone()], core, padded)
                .is_err()
        );
        assert!(
            b.single_insertion_window(std::slice::from_ref(&e), (e.start, core.1), padded)
                .is_err()
        );
        assert!(
            b.single_insertion_window(std::slice::from_ref(&e), core, (offset + 90, padded.1))
                .is_err()
        );
        data[150] = b'A';
        assert!(
            Bases::new(offset + 1, data)
                .unwrap()
                .single_insertion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        e.alternate = b"TT".to_vec();
        assert!(
            b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        e.alternate = b"TAC".to_vec();
        assert_eq!(
            b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                .unwrap(),
            (e.start - 75, e.start + 75)
        );
        for alt in [b"TACT".as_slice(), b"TAT", b"TGA", b"TAN"] {
            e.alternate = alt.to_vec();
            assert!(
                b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                    .is_err()
            );
        }
        e.alternate = b"TAA".to_vec();
        assert!(
            b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        e.alternate = b"TA".to_vec();
        e.reference = b"G".to_vec();
        assert!(
            b.single_insertion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
    }
    #[test]
    fn isolated_deletion_padding_and_reference_contract() {
        let offset = 1 << 29;
        let mut data = vec![b'A'; 300];
        data[149] = b'T';
        data[150] = b'G';
        data[151] = b'C';
        let local = crate::candidate_events::CandidateEvent {
            contig: "artificial".into(),
            start: 150,
            end: 151,
            reference: b"TG".to_vec(),
            alternate: b"T".to_vec(),
        };
        let expected =
            event_window::window(std::slice::from_ref(&local), &data, (100, 200), (1, 300))
                .unwrap();
        let mut e = local.clone();
        e.start += offset;
        e.end += offset;
        let b = Bases::new(offset + 1, data.clone()).unwrap();
        let core = (offset + 100, offset + 200);
        let padded = (offset + 1, offset + 300);
        assert_eq!(
            b.single_deletion_window(std::slice::from_ref(&e), core, padded)
                .unwrap(),
            (offset + expected.0, offset + expected.1)
        );
        assert!(
            b.single_deletion_window(&[e.clone(), e.clone()], core, padded)
                .is_err()
        );
        assert!(
            b.single_deletion_window(std::slice::from_ref(&e), (e.start, core.1), padded)
                .is_err()
        );
        assert!(
            b.single_deletion_window(std::slice::from_ref(&e), core, (offset + 90, padded.1))
                .is_err()
        );
        data[151] = b'G';
        assert!(
            Bases::new(offset + 1, data)
                .unwrap()
                .single_deletion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        e.reference = b"TGC".to_vec();
        e.end = e.start + 2;
        assert_eq!(
            b.single_deletion_window(std::slice::from_ref(&e), core, padded)
                .unwrap(),
            (e.start - 75, e.end + 75)
        );
        e.reference = b"TGCA".to_vec();
        e.end = e.start + 3;
        assert!(
            b.single_deletion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
        e.end = e.start + 1;
        e.reference = b"TC".to_vec();
        assert!(
            b.single_deletion_window(std::slice::from_ref(&e), core, padded)
                .is_err()
        );
    }
    #[test]
    fn absolute_deletion_stays_rejected_before_likelihood_emission() {
        let p = (1 << 29) + 100;
        let bases = Bases::new(p, b"ATGC".to_vec()).unwrap();
        let event = crate::candidate_events::CandidateEvent {
            contig: "artificial".into(),
            start: p + 1,
            end: p + 2,
            reference: b"TG".to_vec(),
            alternate: b"T".to_vec(),
        };
        assert_eq!(
            bases.event_window(&[event], (p, p + 3), (p, p + 3)),
            Err("absolute window supports validated SNPs only")
        );
    }
    #[test]
    fn absolute_mapping_rejects_crossing_bounds() {
        let p = (1 << 29) + 10;
        let b = Bases::new(p, b"ACGT".to_vec()).unwrap();
        assert_eq!(b.slice(p as usize - 1, p as usize + 3).unwrap(), b"ACGT");
        assert_eq!(b.at(p as usize + 2).unwrap(), b'T');
        assert!(b.slice(p as usize - 2, p as usize).is_err());
        assert!(b.slice(p as usize, p as usize + 4).is_err());
        assert!(b.slice(usize::MAX, 0).is_err());
    }
}
