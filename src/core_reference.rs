//! Shared bounded absolute-coordinate reference; no core CLI admission implied.
use crate::reference::Reference;
use std::{fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub struct BoundedReference {
    reference: Reference,
}
impl BoundedReference {
    pub fn open(path: &Path) -> Result<Self> {
        let meta = fs::metadata(path)?;
        if !meta.is_file() || meta.len() > 1 << 20 {
            return Err("indexed reference file budget: 1 MiB".into());
        }
        // Full streaming layout, dictionary and optional M5 audit is retained.
        let reference = Reference::open(path).map_err(|e| e.message)?;
        if reference.entries.len() != 1 || reference.entries[0].length > 16384 {
            return Err("indexed reference experiment requires one contig <=16384 bases".into());
        }
        Ok(Self { reference })
    }
    /// Property accumulated during the existing full audit, not a second fetch.
    pub fn require_acgt(&self) -> Result<()> {
        if !self.reference.all_acgt {
            return Err("bounded ACGT reference".into());
        }
        Ok(())
    }
    pub fn contig(&self) -> &str {
        &self.reference.entries[0].name
    }
    pub fn length(&self) -> u64 {
        self.reference.entries[0].length
    }
    /// One-based absolute position on the full contig; never a local window offset.
    pub fn base(&mut self, position: u64) -> Result<u8> {
        let bases = self
            .reference
            .fetch(0, position, position)
            .map_err(|e| e.message)?;
        let base = bases[0];
        if !b"ACGT".contains(&base) {
            return Err("non-ACGT queried REF unsupported".into());
        }
        Ok(base)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    struct Fixture {
        dir: std::path::PathBuf,
        path: std::path::PathBuf,
        bases: Vec<u8>,
    }
    impl Fixture {
        fn new(length: usize) -> Self {
            let dir = std::env::temp_dir().join(format!(
                "gatk-core-reference-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            fs::create_dir(&dir).unwrap();
            let path = dir.join("ref.fa");
            let bases: Vec<_> = (0..length).map(|i| b"ACGT"[(i * 7 + i / 59) % 4]).collect();
            let mut fasta = b">chr1\n".to_vec();
            for row in bases.chunks(60) {
                fasta.extend(row);
                fasta.push(b'\n');
            }
            fs::write(&path, fasta).unwrap();
            fs::write(
                dir.join("ref.fa.fai"),
                format!("chr1\t{length}\t6\t60\t61\n"),
            )
            .unwrap();
            fs::write(
                dir.join("ref.dict"),
                format!(
                    "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{length}\tM5:{:x}\n",
                    md5::compute(&bases)
                ),
            )
            .unwrap();
            Self { dir, path, bases }
        }
    }
    impl Drop for Fixture {
        fn drop(&mut self) {
            fs::remove_dir_all(&self.dir).unwrap();
        }
    }
    #[test]
    fn full_absolute_access_including_new_block_starts_and_line_edges() {
        let f = Fixture::new(10000);
        let mut r = BoundedReference::open(&f.path).unwrap();
        assert_eq!(r.contig(), "chr1");
        assert_eq!(r.length(), 10000);
        // Includes positions not represented by any input record, as required for
        // a future merge-created block start. No record coordinate is rebased.
        for position in 1..=10000 {
            assert_eq!(r.base(position).unwrap(), f.bases[position as usize - 1]);
        }
        for position in [60, 61, 4096, 4097, 4501, 8701, 9999, 10000] {
            assert_eq!(r.base(position).unwrap(), f.bases[position as usize - 1]);
        }
        assert!(r.base(0).is_err());
        assert!(r.base(10001).is_err());
        assert!(r.base(u64::MAX).is_err());
    }
    #[test]
    fn refuses_bad_fai_dictionary_and_late_reference_damage() {
        for mode in 0..5 {
            let f = Fixture::new(6000);
            match mode {
                0 => fs::write(f.dir.join("ref.fa.fai"), "chr1\t6000\t7\t60\t61\n").unwrap(),
                1 => fs::write(f.dir.join("ref.fa.fai"), "chr1\t6000\t6\t59\t60\n").unwrap(),
                2 => fs::write(f.dir.join("ref.dict"), "@SQ\tSN:other\tLN:6000\n").unwrap(),
                3 => fs::write(
                    f.dir.join("ref.dict"),
                    "@SQ\tSN:chr1\tLN:6000\tM5:00000000000000000000000000000000\n",
                )
                .unwrap(),
                _ => {
                    let mut bytes = fs::read(&f.path).unwrap();
                    let n = bytes.len();
                    bytes[n - 2] = b'!';
                    fs::write(&f.path, bytes).unwrap();
                }
            }
            assert!(BoundedReference::open(&f.path).is_err(), "mode {mode}");
        }
    }
    #[test]
    fn bounded_contig_contract() {
        let f = Fixture::new(16384);
        assert!(BoundedReference::open(&f.path).is_ok());
        let f = Fixture::new(16385);
        assert!(BoundedReference::open(&f.path).is_err());
    }
}
