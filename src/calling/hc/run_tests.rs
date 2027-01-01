//! Whole runs on a few made-up reads.
use super::*;
use noodles::{bam, sam};
use std::io::Write as _;

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A sequence that looks random and is always the same.
fn random(seed: u64) -> impl FnMut(usize) -> usize {
    let mut seed = seed;
    move |n| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (seed >> 33) as usize % n
    }
}

impl Dir {
    fn new(name: &str) -> (Self, Vec<u8>) {
        let d = std::env::temp_dir().join(format!("gatkrs-hc-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut rnd = random(7);
        let bases: Vec<u8> = (0..3_000).map(|_| b"ACGT"[rnd(4)]).collect();
        let text = String::from_utf8(bases.clone()).unwrap();
        std::fs::write(d.join("ref.fa"), format!(">c1\n{text}\n")).unwrap();
        std::fs::write(d.join("ref.fa.fai"), "c1\t3000\t4\t3000\t3001\n").unwrap();
        (Self(d), bases)
    }

    /// Writes SAM lines, in this order, as an indexed BAM.
    fn bam(&self, name: &str, lines: &[String]) -> PathBuf {
        let path = self.0.join(name);
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:3000\n@RG\tID:g\tSM:S\n";
        let text = format!("{head}{}", lines.concat());
        let mut reader = sam::io::Reader::new(text.as_bytes());
        let header = reader.read_header().unwrap();
        let mut writer = bam::io::Writer::new(std::fs::File::create(&path).unwrap());
        writer.write_header(&header).unwrap();
        for record in reader.records() {
            use sam::alignment::io::Write as _;
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.get_mut().flush().unwrap();
        writer.try_finish().unwrap();
        drop(writer);
        let index = bam::fs::index(&path).unwrap();
        let to = |kind: &str| self.0.join(format!("{name}.{kind}"));
        match index {
            bam::Index::Bai(x) => bam::bai::fs::write(to("bai"), &x),
            bam::Index::Csi(x) => noodles::csi::fs::write(to("csi"), &x),
        }
        .unwrap();
        path
    }

    fn call(&self, input: &[PathBuf], cfg: &HcConfig) -> Vec<String> {
        let output = self.0.join("out.vcf");
        run(
            &self.0.join("ref.fa"),
            input,
            &output,
            cfg,
            "HaplotypeCaller",
        )
        .unwrap();
        let text = std::fs::read_to_string(output).unwrap();
        text.lines()
            .filter(|l| !l.starts_with("##"))
            .map(str::to_owned)
            .collect()
    }
}

/// Reads of two haplotypes, with more than 50 that start at each of `crowded`.
fn reads(bases: &[u8], crowded: &[usize]) -> Vec<String> {
    let mut rnd = random(11);
    let mut alt = bases.to_vec();
    for at in (60..2_950).step_by(83) {
        alt[at] = if bases[at] == b'A' { b'C' } else { b'A' };
    }
    let spread = (0..2_850).step_by(12);
    let many = crowded.iter().flat_map(|&at| vec![at; 70]);
    let mut starts: Vec<usize> = spread.chain(many).collect();
    starts.sort_unstable();
    let mut out = Vec::new();
    for (i, start) in starts.into_iter().enumerate() {
        // Mostly the changed haplotype, so that QD is high.
        let of = if rnd(5) > 0 { &alt } else { bases };
        let mut seq = of[start..start + 100].to_vec();
        if rnd(3) == 0 {
            let at = rnd(100);
            seq[at] = b"ACGT"[rnd(4)];
        }
        let flags = [0, 16, 1024][if rnd(9) == 0 { 2 } else { rnd(2) }];
        let (name, at) = (format!("r{}x{i}", rnd(1_000)), start + 1);
        let seq = String::from_utf8(seq).unwrap();
        let qual = "I".repeat(100);
        out.push(format!(
            "{name}\t{flags}\tc1\t{at}\t60\t100M\t*\t0\t0\t{seq}\t{qual}\tRG:Z:g\n"
        ));
    }
    out
}

/// In a VCF run a region near the end of an interval can wait for a crowded start that is
/// decided only with the next interval.
#[test]
fn close_intervals_of_a_vcf_go_on_past_a_crowded_start() {
    let (d, bases) = Dir::new("close");
    let bam = d.bam("a.bam", &reads(&bases, &[700, 1_150, 1_400]));
    let spans = [
        (600, 690),
        (695, 760),
        (1_050, 1_065),
        (1_070, 1_090),
        (1_130, 1_145),
    ];
    let mut cfg = HcConfig {
        intervals: Some(spans.iter().map(|&(a, b)| (0, a, b)).collect()),
        ..HcConfig::default()
    };
    cfg.call.variants_only = Some(30.0);
    let found = d.call(std::slice::from_ref(&bam), &cfg);
    let short: Vec<String> = found[1..].iter().map(|l| short(l)).collect();
    // What GATK 4.7.0.0 writes for these files. It draws a QD of 35 or more at random.
    let want = [
        "642 QD=35.63 1/1:0,5:5:15:224,15,0",
        "725 QD=31.57 0/1:12,42:54:99:1712,0,375",
        "1057 QD=30.13 0/1:1,4:5:30:158,0,30",
        "1140 QD=33.12 1/1:0,8:8:24:358,24,0",
    ];
    assert_eq!(short, want);
    for threads in [2, 4] {
        cfg.threads = threads;
        assert_eq!(d.call(std::slice::from_ref(&bam), &cfg), found);
    }
}

/// Position, QD and genotype of a record.
fn short(line: &str) -> String {
    let columns: Vec<&str> = line.split('\t').collect();
    let qd = columns[7].split(';').find(|x| x.starts_with("QD="));
    format!("{} {} {}", columns[1], qd.unwrap_or("-"), columns[9])
}

/// However the reads of a sample are spread over files, they are those of one file that
/// has them in the order of the merge.
#[test]
fn several_files_are_called_as_one() {
    let (d, bases) = Dir::new("several");
    let mut lines = reads(&bases, &[700, 1_150]);
    let key = |line: &String| {
        let columns: Vec<&str> = line.split('\t').collect();
        let (start, flags): (i64, u16) = (columns[3].parse().unwrap(), columns[1].parse().unwrap());
        (start, flags & 16, columns[0].to_owned())
    };
    lines.sort_by_key(key);
    let whole = d.bam("whole.bam", &lines);
    let parts: Vec<PathBuf> = (0..3)
        .map(|i| {
            let own = lines.iter().enumerate().filter(|x| (x.0 * 7 % 11) % 3 == i);
            let own: Vec<String> = own.map(|x| x.1.clone()).collect();
            d.bam(&format!("part{i}.bam"), &own)
        })
        .collect();
    let mut cfg = HcConfig::default();
    for threads in [1, 3] {
        cfg.threads = threads;
        for (variants, max) in [(None, 50), (Some(30.0), 50), (None, 7)] {
            (cfg.call.variants_only, cfg.max_reads_per_start) = (variants, max);
            let want = d.call(std::slice::from_ref(&whole), &cfg);
            assert!(want.len() > 20);
            assert!(d.call(&parts, &cfg) == want);
        }
    }
    let other = d.0.join("other.bam");
    std::fs::copy(&whole, &other).unwrap();
    let error = run(&d.0.join("ref.fa"), &[whole, other], &parts[0], &cfg, "");
    assert!(error.is_err());
}
