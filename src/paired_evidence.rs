//! Bounded, immutable complete-pair evidence. Not a paired variant caller.
use crate::{
    bam::{Bam, Record},
    reference_confidence::{self, Block, ReferenceRead},
};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    path::{Path, PathBuf},
};
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum End {
    First,
    Second,
}
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Identity {
    pub source: PathBuf,
    pub read_group: Vec<u8>,
    pub qname: Vec<u8>,
    pub end: End,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Observation {
    pub identity: Identity,
    pub base: u8,
    pub quality: u8,
    pub flags: u16,
    pub offset: usize,
}
/// Immutable original metadata/sequence view for future prepared-read consumers.
pub struct ReadView<'a> {
    pub identity: &'a Identity,
    pub start: usize,
    pub flags: u16,
    pub mapping_quality: u8,
    pub mate_start: i32,
    pub template_length: i32,
    pub bases: &'a [u8],
    pub qualities: &'a [u8],
}
/// Complete records are retained unchanged; a site view never deletes a mate.
pub struct PairedEvidence {
    reads: Vec<(Identity, Record)>,
    contig: String,
    reference_length: usize,
    start: usize,
    end: usize,
}
impl PairedEvidence {
    /// One source/contig/sample, <=128 records, exact proper FR pairs, no overlap,
    /// single-M30..512, MAPQ40..60/BQ20..40, both mates inside the request.
    pub fn load(path: &Path, start: usize, end: usize) -> Result<Self, Box<dyn std::error::Error>> {
        if std::fs::metadata(path)?.len() > 64 * 1024 * 1024 {
            return Err("paired BAM input budget".into());
        }
        let source = std::fs::canonicalize(path)?;
        let mut bam = Bam::new(File::open(path)?)?;
        if bam.references.len() != 1 {
            return Err("paired evidence requires one contig".into());
        }
        let length = usize::try_from(bam.references[0].length)?;
        if length > 2000 || start == 0 || start > end || end > length {
            return Err("paired interval/reference bounds".into());
        }
        let mut groups = HashSet::new();
        let mut sample = None;
        for line in bam.text.lines().filter(|s| s.starts_with("@RG\t")) {
            let ids: Vec<_> = line
                .split('\t')
                .filter_map(|x| x.strip_prefix("ID:"))
                .collect();
            let sms: Vec<_> = line
                .split('\t')
                .filter_map(|x| x.strip_prefix("SM:"))
                .collect();
            if ids.len() != 1
                || sms.len() != 1
                || ids[0].is_empty()
                || sms[0].is_empty()
                || !groups.insert(ids[0].as_bytes().to_vec())
                || sample.is_some_and(|x| x != sms[0])
            {
                return Err("paired evidence requires declared unique RGs and one sample".into());
            }
            sample = Some(sms[0]);
        }
        if groups.is_empty() {
            return Err("paired read group required".into());
        }
        let contig = bam.references[0].name.clone();
        let mut reads = Vec::new();
        let mut unique = HashSet::new();
        let mut pairs: HashMap<(Vec<u8>, Vec<u8>), Vec<usize>> = HashMap::new();
        let mut last = -1;
        while let Some(r) = bam.next_record()? {
            if reads.len() >= 128 {
                return Err("paired record budget128".into());
            }
            if !matches!(r.flags, 99 | 147 | 163 | 83)
                || r.reference != 0
                || r.position < last
                || r.position < 0
                || !r.well_formed(&bam.references)
                || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
                || !(30..=512).contains(&r.bases.len())
                || !(40..=60).contains(&r.mapping_quality)
                || r.qualities.iter().any(|q| !(20..=40).contains(q))
                || r.bases.iter().any(|b| !b"ACGT".contains(b))
                || r.has_indel_quality_tags
            {
                return Err("unsupported paired record".into());
            }
            if (r.position as usize) < start - 1 || (r.alignment_end() as usize) > end {
                return Err("complete mates must lie inside request".into());
            }
            let group = r
                .read_group
                .clone()
                .filter(|g| groups.contains(g))
                .ok_or("undeclared paired RG")?;
            let id = Identity {
                source: source.clone(),
                read_group: group.clone(),
                qname: r.read_name.clone(),
                end: if r.flags & 64 != 0 {
                    End::First
                } else {
                    End::Second
                },
            };
            if !unique.insert(id.clone()) {
                return Err("duplicate paired record identity".into());
            }
            pairs
                .entry((group, r.read_name.clone()))
                .or_default()
                .push(reads.len());
            last = r.position;
            reads.push((id, r));
        }
        if reads.is_empty() {
            return Err("empty paired evidence".into());
        }
        for indices in pairs.values() {
            if indices.len() != 2 {
                return Err("orphan or ambiguous mates".into());
            }
            let (aid, a) = &reads[indices[0]];
            let (bid, b) = &reads[indices[1]];
            if aid.end == bid.end
                || a.mate_reference != b.reference
                || b.mate_reference != a.reference
                || a.mate_position != b.position
                || b.mate_position != a.position
            {
                return Err("nonreciprocal paired metadata".into());
            }
            let (left, right) = if a.position <= b.position {
                (a, b)
            } else {
                (b, a)
            };
            if left.flags & 16 != 0 || right.flags & 16 == 0 {
                return Err("paired FR orientation required".into());
            }
            if left.alignment_end() > right.position {
                return Err("overlapping mates unsupported".into());
            }
            let span = right
                .alignment_end()
                .checked_sub(left.position)
                .ok_or("paired span overflow")?;
            if left.fragment_length != span || right.fragment_length != -span {
                return Err("inconsistent paired TLEN".into());
            }
        }
        Ok(Self {
            reads,
            contig,
            reference_length: length,
            start,
            end,
        })
    }
    pub fn contig(&self) -> &str {
        &self.contig
    }
    pub fn reference_length(&self) -> usize {
        self.reference_length
    }
    pub(crate) fn source_records(&self) -> Vec<Record> {
        self.reads.iter().map(|(_, r)| r.clone()).collect()
    }
    pub(crate) fn identity_for(&self, r: &Record) -> Option<&Identity> {
        self.reads
            .iter()
            .find(|(id, _)| {
                Some(&id.read_group) == r.read_group.as_ref()
                    && id.qname == r.read_name
                    && (id.end == End::First) == (r.flags & 64 != 0)
            })
            .map(|(id, _)| id)
    }
    pub fn record_count(&self) -> usize {
        self.reads.len()
    }
    pub fn fragment_count(&self) -> usize {
        self.reads.len() / 2
    }
    pub fn reads(&self) -> impl Iterator<Item = ReadView<'_>> {
        self.reads.iter().map(|(identity, r)| ReadView {
            identity,
            start: r.position as usize,
            flags: r.flags,
            mapping_quality: r.mapping_quality,
            mate_start: r.mate_position,
            template_length: r.fragment_length,
            bases: &r.bases,
            qualities: &r.qualities,
        })
    }
    pub fn identities(&self) -> impl Iterator<Item = &Identity> {
        self.reads.iter().map(|(id, _)| id)
    }
    /// Actual aligned coverage, not total record/fragment count; no inferred allele assignment.
    pub fn observations(&self, position: usize) -> Result<Vec<Observation>, &'static str> {
        if position < self.start || position > self.end {
            return Err("site outside paired request");
        }
        Ok(self
            .reads
            .iter()
            .filter_map(|(id, r)| {
                let offset = position.checked_sub(r.position as usize + 1)?;
                (offset < r.bases.len()).then(|| Observation {
                    identity: id.clone(),
                    base: r.bases[offset],
                    quality: r.qualities[offset],
                    flags: r.flags,
                    offset,
                })
            })
            .collect())
    }
    /// Preserve every original aligned base and quality for downstream reference evidence.
    pub fn reference_reads(&self) -> Vec<ReferenceRead> {
        self.reads
            .iter()
            .map(|(_, r)| ReferenceRead {
                start: r.position as usize,
                bases: r.bases.clone(),
                qualities: r.qualities.clone(),
            })
            .collect()
    }
    /// Exact-reference component only; any nonreference base is rejected by the shared model.
    pub fn reference_blocks(&self, reference: &[u8]) -> Result<Vec<Block>, &'static str> {
        if reference.len() != self.reference_length {
            return Err("paired reference length mismatch");
        }
        reference_confidence::reference_blocks(&reference_confidence::reference_sites(
            reference,
            &self.reference_reads(),
            self.start,
            self.end,
        )?)
    }
}
/// Diagnostic-only formatter. The site is an inspection coordinate, not a caller hint.
pub fn inspect(
    bam: &Path,
    fasta: &Path,
    start: usize,
    end: usize,
    site: usize,
    reference_only: bool,
) -> Result<String, Box<dyn std::error::Error>> {
    let pairs = PairedEvidence::load(bam, start, end)?;
    let mut reference = crate::reference::Reference::open(fasta)?;
    if reference.entries.len() != 1
        || reference.entries[0].name != pairs.contig
        || reference.entries[0].length != pairs.reference_length as u64
    {
        return Err("paired reference dictionary mismatch".into());
    }
    let observations = pairs.observations(site)?;
    let hex = |x: &[u8]| x.iter().map(|b| format!("{b:02x}")).collect::<String>();
    let mut out = format!(
        "COUNTS\t{}\t{}\t{}\n",
        pairs.record_count(),
        pairs.fragment_count(),
        observations.len()
    );
    for id in pairs.identities() {
        out += &format!(
            "IDENT\t{}\t{}\t{}\t{}\n",
            hex(id.source.as_os_str().as_encoded_bytes()),
            hex(&id.read_group),
            hex(&id.qname),
            if id.end == End::First { 1 } else { 2 }
        );
    }
    for r in pairs.reads() {
        out += &format!(
            "READ\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            hex(&r.identity.read_group),
            hex(&r.identity.qname),
            if r.identity.end == End::First { 1 } else { 2 },
            r.start,
            r.flags,
            r.mapping_quality,
            r.mate_start,
            r.template_length
        );
    }
    for o in observations {
        out += &format!(
            "OBS\t{}\t{}\t{}\t{}\t{}\t{}\n",
            hex(&o.identity.read_group),
            hex(&o.identity.qname),
            if o.identity.end == End::First { 1 } else { 2 },
            o.flags,
            o.base as char,
            o.quality
        );
    }
    if reference_only {
        let bases = reference.fetch(0, 1, pairs.reference_length as u64)?;
        for b in pairs.reference_blocks(&bases)? {
            out += &format!(
                "BLOCK\t{}\t{}\t{}\t{}\t{}\t{},{},{}\n",
                b.start, b.end, b.dp, b.gq, b.min_dp, b.pl[0], b.pl[1], b.pl[2]
            );
        }
    }
    Ok(out)
}
