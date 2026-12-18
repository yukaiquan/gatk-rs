//! Reference and alignment input for the general pipeline (noodles-based).

use super::read::{Op, Read};
use noodles::core::{Position, Region};
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::{bam, fasta, sam};
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};

pub type Error = Box<dyn std::error::Error + Send + Sync>;

#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub len: i64,
}

/// Indexed FASTA reference (requires .fai).
pub struct Reference {
    path: PathBuf,
    pub contigs: Vec<Contig>,
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
}

impl Reference {
    pub fn open(path: &Path) -> Result<Self, Error> {
        let reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| {
                format!(
                    "{}: cannot open indexed FASTA (needs .fai): {e}",
                    path.display()
                )
            })?;
        let contigs = reader
            .index()
            .as_ref()
            .iter()
            .map(|r| Contig {
                name: r.name().to_string(),
                len: r.length() as i64,
            })
            .collect();
        Ok(Self {
            path: path.to_path_buf(),
            contigs,
            reader,
        })
    }
    pub fn reopen(&self) -> Result<Self, Error> {
        Self::open(&self.path)
    }
    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn tid(&self, name: &str) -> Option<usize> {
        self.contigs.iter().position(|c| c.name == name)
    }
    /// Uppercase bases of [start, end) (0-based, clipped to the contig).
    pub fn fetch(&mut self, tid: usize, start: i64, end: i64) -> Result<Vec<u8>, Error> {
        let c = &self.contigs[tid];
        let s = start.max(0);
        let e = end.min(c.len);
        if e <= s {
            return Ok(Vec::new());
        }
        let region = Region::new(
            c.name.as_str(),
            Position::try_from((s + 1) as usize)?..=Position::try_from(e as usize)?,
        );
        let rec = self.reader.query(&region)?;
        let mut v: Vec<u8> = rec.sequence().as_ref().to_vec();
        for b in v.iter_mut() {
            *b = match b.to_ascii_uppercase() {
                x @ (b'A' | b'C' | b'G' | b'T') => x,
                _ => b'N',
            };
        }
        Ok(v)
    }
}

/// Coordinate-sorted, indexed alignment file (BAM with BAI/CSI, or CRAM with CRAI).
pub struct Alignments {
    pub header: sam::Header,
    /// Maps alignment-file reference ids to reference FASTA ids.
    tid_map: Vec<Option<usize>>,
    inner: Inner,
    pub sample: String,
}

enum Inner {
    Bam(bam::io::IndexedReader<noodles::bgzf::io::Reader<File>>),
}

impl Alignments {
    pub fn open(path: &Path, reference: &Reference) -> Result<Self, Error> {
        let name = path.to_string_lossy().to_ascii_lowercase();
        if name.ends_with(".cram") {
            return Err("CRAM input is not supported yet in this build".into());
        }
        let mut reader = bam::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| {
                format!(
                    "{}: cannot open indexed BAM (needs .bai or .csi): {e}",
                    path.display()
                )
            })?;
        let header = reader.read_header()?;
        let tid_map = header
            .reference_sequences()
            .iter()
            .map(|(n, _)| reference.tid(&n.to_string()))
            .collect();
        let sample = sample_name(&header, path)?;
        Ok(Self {
            header,
            tid_map,
            inner: Inner::Bam(reader),
            sample,
        })
    }

    /// Reads overlapping [start, end) on reference contig `tid`, sorted by start.
    pub fn fetch(
        &mut self,
        reference: &Reference,
        tid: usize,
        start: i64,
        end: i64,
    ) -> Result<Vec<Read>, Error> {
        let name = &reference.contigs[tid].name;
        let Some(bam_tid) = self.tid_map.iter().position(|t| *t == Some(tid)) else {
            return Ok(Vec::new());
        };
        let _ = bam_tid;
        let s = start.max(0) + 1;
        let e = end.min(reference.contigs[tid].len).max(s);
        let region = Region::new(
            name.as_str(),
            Position::try_from(s as usize)?..=Position::try_from(e as usize)?,
        );
        let mut out = Vec::new();
        match &mut self.inner {
            Inner::Bam(r) => {
                let mut q = r.query(&self.header, &region)?;
                let mut rec = bam::Record::default();
                while q.read_record(&mut rec)? != 0 {
                    if let Some(read) = convert_bam(&rec, &self.tid_map)? {
                        if read.end() > start && read.start < end {
                            out.push(read);
                        }
                    }
                }
            }
        }
        out.sort_by_key(|r| r.start);
        Ok(out)
    }
}

fn sample_name(header: &sam::Header, path: &Path) -> Result<String, Error> {
    let mut names: Vec<String> = Vec::new();
    for (_, rg) in header.read_groups() {
        if let Some(sm) = rg.other_fields().get(b"SM") {
            let s = sm.to_string();
            if !names.contains(&s) {
                names.push(s);
            }
        }
    }
    match names.len() {
        1 => Ok(names.pop().unwrap()),
        0 => Err(format!("{}: no read group with SM (sample) tag", path.display()).into()),
        _ => Err(format!(
            "{}: multiple samples in read groups ({}); one sample per GVCF",
            path.display(),
            names.join(",")
        )
        .into()),
    }
}

fn convert_bam(rec: &bam::Record, tid_map: &[Option<usize>]) -> io::Result<Option<Read>> {
    let flags = u16::from(rec.flags());
    let Some(rid) = rec.reference_sequence_id().transpose()? else {
        return Ok(None);
    };
    let Some(tid) = tid_map.get(rid).copied().flatten() else {
        return Ok(None);
    };
    let Some(pos) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let mut cigar = Vec::new();
    for op in rec.cigar().iter() {
        let op = op?;
        let o = match op.kind() {
            Kind::Match => Op::M,
            Kind::Insertion => Op::I,
            Kind::Deletion => Op::D,
            Kind::Skip => Op::N,
            Kind::SoftClip => Op::S,
            Kind::HardClip => Op::H,
            Kind::Pad => Op::P,
            Kind::SequenceMatch => Op::Eq,
            Kind::SequenceMismatch => Op::X,
        };
        cigar.push((o, op.len() as u32));
    }
    // Original hard clips are tracked as counts, not CIGAR operators.
    let hard_left = cigar
        .iter()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    let hard_right = cigar
        .iter()
        .rev()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    cigar.retain(|(o, _)| *o != Op::H);
    let seq: Vec<u8> = rec
        .sequence()
        .iter()
        .map(|b| match b.to_ascii_uppercase() {
            x @ (b'A' | b'C' | b'G' | b'T') => x,
            _ => b'N',
        })
        .collect();
    let mut qual: Vec<u8> = rec.quality_scores().as_ref().to_vec();
    if qual.len() != seq.len() || qual.iter().all(|&q| q == 0xff) {
        qual = vec![20; seq.len()];
    }
    let mapq = rec.mapping_quality().map(u8::from).unwrap_or(255);
    let mate_tid = match rec.mate_reference_sequence_id().transpose()? {
        Some(m) => tid_map.get(m).copied().flatten(),
        None => None,
    };
    let mate_start = rec
        .mate_alignment_start()
        .transpose()?
        .map(|p| usize::from(p) as i64 - 1)
        .unwrap_or(-1);
    Ok(Some(Read {
        name: rec.name().map(|n| n.to_vec()).unwrap_or_default(),
        flags,
        tid,
        start: usize::from(pos) as i64 - 1,
        mapq,
        cigar,
        seq,
        qual,
        mate_tid,
        mate_start,
        tlen: rec.template_length() as i64,
        hard_left,
        hard_right,
    }))
}
