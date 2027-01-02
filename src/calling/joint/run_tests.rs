//! Whole runs on small inputs, against what GATK 4.7 wrote for them.
use super::*;
use crate::calling::combine::{self, CombineConfig};

const HEAD: &str = "##fileformat=VCFv4.2\n\
    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n";

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Self {
        let d = std::env::temp_dir().join(format!("gatkrs-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let bases = "ACGT".repeat(500);
        std::fs::write(d.join("ref.fa"), format!(">c1\n{bases}\n>c2\n{bases}\n")).unwrap();
        std::fs::write(
            d.join("ref.fa.fai"),
            "c1\t2000\t4\t2000\t2001\nc2\t2000\t2009\t2000\t2001\n",
        )
        .unwrap();
        Self(d)
    }
    fn write(&self, name: &str, samples: &str, records: &str) -> PathBuf {
        let p = self.0.join(name);
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        std::fs::write(&p, format!("{HEAD}{columns}\t{samples}\n{records}")).unwrap();
        p
    }
    /// The records of a written file.
    fn records(&self, name: &str) -> Vec<String> {
        let f = std::fs::File::open(self.0.join(name)).unwrap();
        let mut text = String::new();
        let read: &mut dyn std::io::Read = if name.ends_with(".gz") {
            &mut flate2::read::MultiGzDecoder::new(f)
        } else {
            &mut { f }
        };
        read.read_to_string(&mut text).unwrap();
        let records = text.lines().filter(|l| !l.starts_with('#'));
        records.map(str::to_string).collect()
    }
    fn combine(
        &self,
        inputs: &[PathBuf],
        output: &str,
        threads: usize,
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> Vec<String> {
        let cfg = CombineConfig {
            reference: self.0.join("ref.fa"),
            inputs: inputs.to_vec(),
            output: self.0.join(output),
            intervals,
            threads,
            index: true,
            ..Default::default()
        };
        combine::run(&cfg, Some("CombineGVCFs")).unwrap();
        self.records(output)
    }
    fn genotype(&self, input: PathBuf, call_conf: f64, threads: usize) -> Vec<String> {
        self.genotype_all(vec![input], call_conf, threads, None)
            .unwrap()
    }
    fn genotype_all(
        &self,
        inputs: Vec<PathBuf>,
        call_conf: f64,
        threads: usize,
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> Result<Vec<String>, Error> {
        let cfg = JointConfig {
            reference: self.0.join("ref.fa"),
            inputs,
            output: self.0.join("joint.vcf"),
            intervals,
            call_conf,
            max_alt_alleles: 6,
            priors: AfPriors::default(),
            threads,
            index: true,
            all_sites: false,
            ..Default::default()
        };
        run(&cfg, Some("GenotypeGVCFs"))?;
        Ok(self.records("joint.vcf"))
    }
    fn all_sites(
        &self,
        inputs: &[PathBuf],
        threads: usize,
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> Vec<String> {
        self.try_all_sites(inputs, threads, intervals).unwrap()
    }
    fn try_all_sites(
        &self,
        inputs: &[PathBuf],
        threads: usize,
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> Result<Vec<String>, Error> {
        let cfg = JointConfig {
            reference: self.0.join("ref.fa"),
            inputs: inputs.to_vec(),
            output: self.0.join("all.vcf.gz"),
            intervals,
            call_conf: 10.0,
            max_alt_alleles: 6,
            priors: AfPriors::default(),
            threads,
            index: true,
            all_sites: true,
            ..Default::default()
        };
        run(&cfg, Some("GenotypeGVCFs"))?;
        Ok(self.records("all.vcf.gz"))
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn samples_without_reads_keep_only_a_no_call() {
    let d = Dir::new("empty");
    let format = "GT:AD:DP:GQ:MIN_DP:PL:SB";
    // A caller, a sample without reads, a block that reaches depth 0, a block with reads.
    let samples = [
        "./.:0,20,0:20:60:.:700,60,0,700,60,700:0,0,10,10",
        "./.:.:0:0:0:0,0,0,0,0,0",
        "./.:.:1:0:0:0,0,0,0,0,0",
        "./.:.:12:36:11:0,36,451,36,451,451",
    ]
    .join("\t");
    let site = |pos: usize, info: &str| {
        format!("c1\t{pos}\t.\tA\tC,<NON_REF>\t.\t.\t{info}\t{format}\t{samples}\n")
    };
    // The second site has no INFO DP: the depth of the samples takes its place.
    let records = site(101, "DP=33") + &site(105, ".");
    let p = d.write("in.g.vcf", "S1\tS2\tS3\tS4", &records);
    let out = d.genotype(p, 30.0, 1);
    assert_eq!(out.len(), 2);
    assert!(out[0].contains(";DP=33;ExcessHet=0.0000;"));
    assert!(out[1].contains(";DP=31;ExcessHet=0.0000;"));
    let f: Vec<&str> = out[0].split('\t').collect();
    assert_eq!(f[1], "101");
    assert_eq!(
        f[8..],
        [
            "GT:AD:DP:GQ:PL",
            "1/1:0,20:20:60:700,60,0",
            "./.",
            "./.:.:0:0:0,0,0",
            "0/0:11,0:11:36:0,36,451"
        ]
    );
    assert!(!f[7].contains("InbreedingCoeff"));
}

#[test]
#[should_panic(expected = "END before POS")]
fn a_block_that_ends_before_it_starts_is_an_error() {
    // CombineGVCFs can write one, as GATK does, and GATK stops at it here.
    let d = Dir::new("end");
    let p = d.write(
        "in.g.vcf",
        "S1",
        "c1\t101\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:DP\t./.:9\n",
    );
    d.genotype(p, 30.0, 1);
}

#[test]
fn dropping_an_allele_trims_the_rest() {
    let d = Dir::new("trim");
    // Nobody carries the deletion, so REF no longer needs its bases.
    let p = d.write(
        "in.g.vcf",
        "S1",
        "c1\t101\t.\tACGT\tA,CCGT,<NON_REF>\t.\t.\tDP=20;ReadPosRankSum=-0.545\t\
         GT:AD:DP:GQ:PL:SB\t./.:0,0,20,0:20:60:\
         700,690,680,60,60,0,700,690,60,700:0,0,10,10\n",
    );
    let out = d.genotype(p, 30.0, 1);
    let f: Vec<&str> = out[0].split('\t').collect();
    assert_eq!((f[1], f[3], f[4]), ("101", "A", "C"));
    // GATK formats the float anew.
    assert!(f[7].contains("ReadPosRankSum=-5.450e-01"), "{}", f[7]);
}

/// Three overlapping samples, one of them covering only a part.
fn cohort(d: &Dir) -> Vec<PathBuf> {
    let mut inputs = Vec::new();
    for (s, first, ploidy) in [(0usize, 1usize, "0/0"), (1, 301, "0/0"), (2, 1, "0/0/0/0")] {
        let pls = |v: usize| {
            let n = if s == 2 { 5 } else { 3 };
            let pl: Vec<String> = (0..n).map(|i| (i * v).to_string()).collect();
            pl.join(",")
        };
        let mut records = String::new();
        for c in ["c1", "c2"] {
            let mut p = first;
            while p < 1900 {
                let end = p + 6 + (p * (s + 3)) % 17;
                let b = b"ACGT"[(p - 1) % 4] as char;
                records.push_str(&format!(
                    "{c}\t{p}\t.\t{b}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t\
                     {ploidy}:9:{}:8:{}\n",
                    9 + s,
                    pls(9 + s)
                ));
                p = end + 1;
            }
        }
        inputs.push(d.write(&format!("S{s}.g.vcf"), &format!("S{s}"), &records));
    }
    inputs
}

#[test]
fn threads_and_intervals_do_not_change_the_merge() {
    let d = Dir::new("threads");
    let inputs = cohort(&d);
    let one = d.combine(&inputs, "one.g.vcf.gz", 1, None);
    assert_eq!(one, d.combine(&inputs, "four.g.vcf.gz", 4, None));
    assert_eq!(one, d.combine(&inputs, "plain.g.vcf", 3, None));
    // A sample without a record takes the highest ploidy at the site.
    assert!(one[0].contains("\t./././.\t"), "{}", one[0]);

    // From an indexed file, an interval gives the same records as from
    // the start of the file. As in GATK, the first is not cut at the interval.
    let whole = vec![d.0.join("one.g.vcf.gz")];
    let at = |r: &String| -> (String, i64) {
        let f: Vec<&str> = r.split('\t').take(2).collect();
        (f[0].to_string(), f[1].parse().unwrap())
    };
    let iv = vec![(0, 501, 700), (1, 99, 150), (1, 140, 160)];
    let part = d.combine(&whole, "part.g.vcf", 1, Some(iv.clone()));
    let plain = d.combine(&[d.0.join("plain.g.vcf")], "part2.g.vcf", 1, Some(iv));
    assert_eq!(part, plain);
    let first = one.iter().rfind(|r| at(r) <= ("c1".to_string(), 502));
    assert_eq!(Some(&part[0]), first);
    assert_ne!(at(&part[0]).1, 502);
    let inside: Vec<&String> = one
        .iter()
        .filter(|r| {
            let (c, p) = at(r);
            (c == "c1" && (502..=680).contains(&p)) || (c == "c2" && (100..=140).contains(&p))
        })
        .collect();
    assert!(inside.len() > 10 && inside.iter().skip(1).all(|r| part.contains(r)));
}

/// A site with `alts` insertions, all in one sample's PLs, and one ALT called.
fn crowded_site(pos: usize, alts: usize) -> String {
    let base = |i: usize| char::from(b"ACGT"[i % 4]);
    let names: Vec<String> = (0..alts)
        .map(|i| format!("A{}{}{}C", base(i), base(i / 4), base(i / 16)))
        .collect();
    let n = alts + 2;
    // 1/1 is the likeliest genotype.
    let all = genotypes(2, n);
    let pl = all
        .iter()
        .map(|g| match g.iter().filter(|&&a| a == 1).count() {
            2 => "0",
            1 => "90",
            _ => "900",
        });
    let ad = (0..n).map(|a| if a == 1 { "20" } else { "0" });
    format!(
        "c1\t{pos}\t.\tA\t{},<NON_REF>\t.\t.\tDP=20\tGT:AD:DP:GQ:PL:SB\t./.:{}:20:90:{}:0,0,10,10\n",
        names.join(","),
        ad.collect::<Vec<_>>().join(","),
        pl.collect::<Vec<_>>().join(",")
    )
}

#[test]
fn a_site_with_more_than_50_alleles_is_passed_over() {
    let d = Dir::new("crowded");
    // 50 alleles with REF, then 51, then a site whose QD is replaced: its
    // random value is the second one, since the site left out draws none.
    let last = "c1\t301\t.\tA\tC,<NON_REF>\t.\t.\tDP=20\tGT:AD:DP:GQ:PL:SB\t\
                ./.:0,20,0:20:90:900,90,0,900,90,900:0,0,10,10\n";
    let records = crowded_site(101, 49) + &crowded_site(201, 50) + last;
    let p = d.write("in.g.vcf", "S1", &records);
    for threads in [1, 3] {
        let out = d.genotype(p.clone(), 30.0, threads);
        let sites: Vec<(&str, bool)> = out
            .iter()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .map(|f| (f[1], f[7].contains("QD=28.73")))
            .collect();
        assert_eq!(sites, [("101", false), ("301", true)]);
        assert!(out[0].contains("QD=25.36"), "{}", out[0]);
    }
}

#[test]
#[should_panic(expected = "<NON_REF>")]
fn a_record_without_non_ref_is_an_error() {
    // GATK stops too: the file is not a GVCF.
    let d = Dir::new("plain");
    let p = d.write(
        "in.g.vcf",
        "S1",
        "c1\t101\t.\tA\tC\t50\t.\tDP=9\tGT:DP:GQ:PL\t0/1:9:50:50,0,50\n",
    );
    d.genotype(p, 30.0, 1);
}

#[test]
#[should_panic(expected = "multi-nucleotide variant")]
fn combining_an_mnp_is_an_error() {
    let d = Dir::new("mnp");
    let p = d.write(
        "in.g.vcf",
        "S1",
        "c1\t101\t.\tAC\tGT,<NON_REF>\t50\t.\tDP=9\tGT:DP:GQ:PL\t\
         0/1:9:50:50,0,50,60,60,70\n",
    );
    d.combine(&[p], "out.g.vcf", 1, None);
}

#[test]
fn contigs_go_in_the_order_of_the_input() {
    let d = Dir::new("order");
    let contigs = "##contig=<ID=c2,length=2000>\n##contig=<ID=c1,length=2000>\n";
    let record = |c: &str| format!("{c}\t1\t.\tA\t<NON_REF>\t.\t.\tEND=9\tGT:DP\t0/0:3\n");
    let p = d.0.join("in.g.vcf");
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1";
    let text = |contigs: &str| {
        let records = record("c2") + &record("c1");
        format!("{HEAD}{contigs}{columns}\n{records}")
    };
    std::fs::write(&p, text(contigs)).unwrap();
    let out = d.combine(std::slice::from_ref(&p), "out.g.vcf", 1, None);
    let order: Vec<&str> = out.iter().map(|l| &l[..2]).collect();
    assert_eq!(order, ["c2", "c1"]);
    // Another length than the reference has.
    std::fs::write(
        &p,
        text(&contigs.replace("c1,length=2000", "c1,length=1999")),
    )
    .unwrap();
    let cfg = CombineConfig {
        reference: d.0.join("ref.fa"),
        inputs: vec![p],
        output: d.0.join("out.g.vcf"),
        intervals: None,
        threads: 1,
        index: true,
        progress: None,
        ..Default::default()
    };
    let error = combine::run(&cfg, Some("")).unwrap_err().to_string();
    assert!(error.contains("contig c1 has 1999 bases there and 2000 in the reference"));
}

#[test]
fn a_call_stays_when_the_likelihoods_of_the_kept_alleles_say_nothing() {
    let d = Dir::new("called");
    let format = "GT:AD:DP:GQ:PL";
    // S2 before S1, and a sample whose PLs differ only in alleles that go.
    let p = d.write(
        "in.g.vcf",
        "S2\tS1\tS3",
        &format!(
            "c1\t101\t.\tA\tC,G,<NON_REF>\t.\t.\tDP=40\t{format}\t\
             0/1:5,5,0,0:10:3:0,0,0,3,3,3,3,3,3,3\t\
             1/1:0,20,0,0:20:60:700,60,0,700,60,700,700,60,700,700\t\
             ./.:5,5,0,0:10:3:0,0,0,3,3,3,3,3,3,3\n"
        ),
    );
    let out = d.genotype(p, 30.0, 1);
    let f: Vec<&str> = out[0].split('\t').collect();
    assert_eq!(f[4], "C");
    assert!(f[7].starts_with("AC=3;AF=0.750;AN=4;"), "{}", f[7]);
    let calls: Vec<&str> = f[9..].iter().map(|s| &s[..3]).collect();
    // GATK writes the samples in the order of their names.
    assert_eq!(calls, ["1/1", "0/1", "./."]);
}

#[test]
fn haploid_no_calls_stay_haploid() {
    let d = Dir::new("haploid");
    let block = "c1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=9\tGT:DP:GQ\t.:3:9\t0:2:6\n";
    let p = d.write("in.g.vcf", "S1\tS2", block);
    let out = d.combine(&[p], "out.g.vcf", 1, None);
    assert!(out[0].ends_with("\t.:3:9\t.:2:6"), "{}", out[0]);
}

#[test]
fn records_at_one_place_are_merged_as_in_gatk() {
    // Lines of GATK 4.7.0.0. The sample is that of the first record; the alleles, the depth
    // and the keys of FORMAT come from both.
    let d = Dir::new("one-place");
    let block = |sample: &str| {
        format!("c1\t101\t.\tA\t<NON_REF>\t.\t.\tEND=103\tGT:DP:GQ:MIN_DP:PL\t{sample}\n")
    };
    let call = "c1\t101\t.\tA\tC,<NON_REF>\t500\t.\tDP=30\tGT:AD:DP:GQ:PL\t\
                0/1:15,15,0:30:99:400,0,400,445,445,890\n";
    let one = block("0/0:20:60:18:0,60,900") + call;
    let one = d.write("one.g.vcf", "S1", &one);
    let two = d.write("two.g.vcf", "S2", &block("0/0:9:27:9:0,27,300"));
    let want = [
        "c1\t101\t.\tA\tC,<NON_REF>\t.\t.\tDP=57\tGT:AD:DP:GQ:MIN_DP:PL\t\
         ./.:.:20:60:18:0,60,900,60,900,900\t./.:.:9:27:9:0,27,300,27,300,300",
        "c1\t102\t.\tC\t<NON_REF>\t.\t.\tEND=103\tGT:DP:GQ:MIN_DP:PL\t\
         ./.:20:60:18:0,60,900\t./.:9:27:9:0,27,300",
    ];
    assert_eq!(d.combine(&[one, two], "out.g.vcf", 1, None), want);
}

#[test]
fn the_star_of_gatk_3_brings_one_of_today() {
    // QUAL and QD as GATK 4.7.0.0 gives them, from PLs of a `*` that is not in the record.
    let d = Dir::new("old-star");
    let site = |pos: i64, sample: &str| {
        format!("c1\t{pos}\t.\tA\tC,<*:DEL>,<NON_REF>\t500\t.\tDP=30\tGT:AD:DP:GQ:PL\t{sample}\n")
    };
    let records = site(165, "0/1:9,8,10,2:30:60:116,37,73,90,0,39,108,97,65,24")
        + &site(205, "0/1:9,8,10,2:30:60:58,21,0,100,102,46,37,73,12,56");
    let out = d.genotype(d.write("in.g.vcf", "S1", &records), 30.0, 1);
    let quals: Vec<&str> = (out.iter())
        .map(|line| line.split('\t').nth(5).unwrap())
        .collect();
    assert_eq!(quals, ["67.06", "43.03"]);
    // Alone it is no variant.
    let alone = "c1\t301\t.\tA\t<*:DEL>,<NON_REF>\t500\t.\tDP=30\tGT:AD:DP:GQ:PL\t\
                 0/1:9,8,0:30:60:90,0,90,99,99,99\n";
    let out = d.genotype(d.write("alone.g.vcf", "S1", alone), 0.0, 1);
    assert!(out.is_empty(), "{out:?}");
}

#[test]
fn files_that_are_not_gvcfs_of_this_reference_are_refused() {
    let d = Dir::new("refused");
    let site = |at: &str, allele: &str, info: &str, samples: &str| {
        format!("c1\t{at}\t.\tA\t{allele},<NON_REF>\t50\t.\tDP=9{info}\tGT:DP:GQ:PL\t{samples}\n")
    };
    let call = "0/1:9:50:50,0,50,60,60,70";
    let error = |samples: &str, records: String| {
        let cfg = JointConfig {
            reference: d.0.join("ref.fa"),
            inputs: vec![d.write("in.g.vcf", samples, &records)],
            output: d.0.join("joint.vcf"),
            intervals: None,
            call_conf: 0.0,
            max_alt_alleles: 6,
            priors: AfPriors::default(),
            threads: 1,
            index: false,
            progress: None,
            all_sites: false,
            ..Default::default()
        };
        run(&cfg, Some("")).unwrap_err().to_string()
    };
    let twice = error("S1\tS1", site("101", "C", "", &[call; 2].join("\t")));
    assert!(twice.contains("two columns of sample S1"));
    let short = error("S1\tS2", site("101", "C", "", call));
    assert!(short.contains("1 sample columns instead of 2"));
    let code = error("S1", site("101", "R", "", call));
    assert!(code.contains("the allele R is not made of"));
    let past = error("S1", site("2001", "C", "", call));
    assert!(past.contains("not within the 2000 bases of the contig"));
    let old = error("S1", site("101", "C", ";RAW_MQ=32400.00", call));
    assert!(old.contains("RAW_MQ in INFO and no RAW_MQandDP"));
}

/// The records of a sample over both contigs: blocks, SNPs, insertions and
/// deletions, some of them the same in other samples, and gaps.
fn random_records(rnd: &mut impl FnMut(usize) -> usize, twice: bool) -> String {
    let base = |p: usize| b"ACGT"[(p - 1) % 4] as char;
    let mut out = String::new();
    for c in ["c1", "c2"] {
        let mut p = 1 + rnd(30);
        while p < 1900 {
            let next = if rnd(8) > 0 {
                let end = p + rnd(20);
                let gq = rnd(60);
                out.push_str(&format!(
                    "{c}\t{p}\t.\t{}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t\
                     0/0:{}:{gq}:{}:0,{gq},{}\n",
                    base(p),
                    9 + rnd(9),
                    rnd(9),
                    gq * 12
                ));
                end + 1
            } else {
                // Where the sites of all samples meet.
                p = p.next_multiple_of(20);
                let long = 2 + rnd(6);
                let whole: String = (p..p + long).map(base).collect();
                let (reference, alt) = match rnd(4) {
                    0 | 1 => (base(p).to_string(), base(p + 1 + rnd(3)).to_string()),
                    2 => (
                        base(p).to_string(),
                        format!("{}{}", base(p), "GAT".repeat(1 + rnd(2))),
                    ),
                    _ => (whole, base(p).to_string()),
                };
                let (gt, pl) = match rnd(3) {
                    0 => ("1/1", "900,60,0,900,60,900"),
                    1 => ("0/1", "500,0,400,530,430,960"),
                    _ => ("0/1", "20,0,700,50,730,760"),
                };
                let (dp, mq) = (20 + rnd(9), rnd(3600 * 20));
                out.push_str(&format!(
                    "{c}\t{p}\t.\t{reference}\t{alt},<NON_REF>\t50\t.\t\
                     DP={dp};MQRankSum=0.{};RAW_MQandDP={mq},{dp}\tGT:AD:DP:GQ:PL:SB\t\
                     {gt}:9,{},0:{dp}:60:{pl}:4,5,{},{}\n",
                    rnd(900) + 100,
                    dp - 9,
                    rnd(6),
                    dp - 15
                ));
                p + reference.len()
            };
            p = if twice && rnd(50) == 0 { p } else { next };
            p += if rnd(12) == 0 { rnd(30) } else { 0 };
        }
    }
    out
}

/// GenotypeGVCFs on the GVCFs of the samples writes what it writes for the file
/// that CombineGVCFs makes of them.
#[test]
fn several_gvcfs_are_genotyped_as_when_combined_first() {
    let d = Dir::new("several");
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = |n: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % n as u64) as usize
    };
    let mut seen = 0;
    for round in 0..24 {
        // Two records at one place and a file with two samples take the
        // general way through the inputs.
        let twice = round % 6 == 5;
        let mut inputs: Vec<PathBuf> = (0..2 + rnd(5))
            .map(|s| {
                let records = random_records(&mut rnd, twice);
                d.write(&format!("S{s}.g.vcf"), &format!("S{}", 9 - s), &records)
            })
            .collect();
        if round % 6 == 4 {
            let two = [0, 1].map(|s| {
                d.write(
                    &format!("T{s}.g.vcf"),
                    &format!("T{s}"),
                    &random_records(&mut rnd, false),
                )
            });
            d.combine(&two, "two.g.vcf.gz", 1, None);
            inputs.push(d.0.join("two.g.vcf.gz"));
        } else {
            // One of them compressed and with an index.
            d.combine(&inputs[..1], "first.g.vcf.gz", 1, None);
            inputs[0] = d.0.join("first.g.vcf.gz");
        }
        let start = rnd(1500) as i64;
        let across = usize::from(rnd(2) == 0);
        let intervals = match round % 3 {
            0 => None,
            1 => Some(vec![(1, start, start + 300)]),
            _ => Some(vec![
                (0, start, start + 90),
                (0, start + 200, start + 400),
                (across, 1920, 1990),
            ]),
        };
        let cut = intervals.clone();
        d.combine(&inputs, "merged.g.vcf", 1, intervals.clone());
        let merged = vec![d.0.join("merged.g.vcf")];
        let want = d.genotype_all(merged, 10.0, 1, intervals.clone());
        let Ok(want) = want else {
            // An interval that ends within a record, and another contig after it.
            assert!(intervals.is_some_and(|v| v[0].0 != v[2].0));
            for threads in [1, 3] {
                let got = d.genotype_all(inputs.clone(), 10.0, threads, cut.clone());
                assert!(got.is_err(), "round {round}, {threads} threads");
            }
            continue;
        };
        seen += want.len();
        for threads in [1, 3] {
            let got = d.genotype_all(inputs.clone(), 10.0, threads, intervals.clone());
            assert_eq!(got.unwrap(), want, "round {round}, {threads} threads");
        }
    }
    assert!(seen > 500, "{seen}");
}

/// A sample may be spread over files, as when each has one contig.
#[test]
fn a_sample_in_several_gvcfs_is_as_in_one() {
    let d = Dir::new("parts");
    let mut rnd = 7usize;
    let mut rnd = |n: usize| {
        rnd = (rnd * 1_103_515_245 + 12_345) % (1 << 31);
        (rnd >> 8) % n
    };
    for round in 0..6 {
        let other = d.write("o.g.vcf", "O", &random_records(&mut rnd, false));
        let records = random_records(&mut rnd, false);
        let whole = d.write("w.g.vcf", "S", &records);
        let lines: Vec<&str> = records.split_inclusive('\n').collect();
        let second = lines.iter().position(|l| l.starts_with("c2")).unwrap();
        // At the end of a contig, and elsewhere.
        let at = if round % 2 == 0 {
            second
        } else {
            1 + rnd(lines.len() - 1)
        };
        let b = d.write("b.g.vcf", "S", &lines[at..].concat());
        let a = d.write("a.g.vcf", "S", &lines[..at].concat());
        let (whole, parts) = (vec![whole, other.clone()], vec![b, other, a]);
        let want = d.combine(&whole, "1.g.vcf", 1, None);
        let calls = d.genotype_all(whole, 10.0, 1, None).unwrap();
        assert!(calls.len() > 5);
        for threads in [1, 3] {
            assert!(
                d.combine(&parts, "2.g.vcf", threads, None) == want,
                "round {round}"
            );
            let got = d.genotype_all(parts.clone(), 10.0, threads, None).unwrap();
            assert!(got == calls, "round {round}");
        }
    }
}

/// With `--include-non-variant-sites` there is a record for every position with a call,
/// the same from one merged file, from the GVCFs themselves and with any threads.
#[test]
fn all_sites_do_not_depend_on_the_way_to_them() {
    let d = Dir::new("all-sites");
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut rnd = |n: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % n as u64) as usize
    };
    for round in 0..6 {
        let inputs: Vec<PathBuf> = (0..2 + rnd(4))
            .map(|s| {
                let records = random_records(&mut rnd, false);
                d.write(&format!("S{s}.g.vcf"), &format!("S{s}"), &records)
            })
            .collect();
        let merged = d.combine(&inputs, "merged.g.vcf", 1, None);
        for threads in [2, 5] {
            assert_eq!(d.combine(&inputs, "again.g.vcf", threads, None), merged);
        }
        let start = rnd(1500) as i64;
        let some = vec![(1, start, start + 90), (1, start + 120, start + 400)];
        for intervals in [None, Some(some)] {
            let want = d.all_sites(&[d.0.join("merged.g.vcf")], 1, intervals.clone());
            assert!(want.len() > if intervals.is_none() { 2_000 } else { 150 });
            let place = |l: &String| -> (String, usize) {
                let mut columns = l.split('\t');
                let contig = columns.next().unwrap().to_string();
                (contig, columns.next().unwrap().parse().unwrap())
            };
            let places: Vec<_> = want.iter().map(place).collect();
            assert!(places.is_sorted_by(|a, b| a < b));
            let differs = |got: &[String], want: &[String]| {
                let other = got.iter().zip(want).find(|(a, b)| a != b);
                other.map(|(a, b)| format!("{a}\n{b}")).or_else(|| {
                    (got.len() != want.len()).then(|| format!("{} {}", got.len(), want.len()))
                })
            };
            let merged = [d.0.join("merged.g.vcf")];
            let got = d.all_sites(&merged, 4, intervals.clone());
            assert_eq!(differs(&got, &want), None, "round {round}");
            // With -L as from a merge with the same -L.
            let alone = match &intervals {
                None => want,
                Some(_) => {
                    d.combine(&inputs, "part.g.vcf", 1, intervals.clone());
                    d.all_sites(&[d.0.join("part.g.vcf")], 1, intervals.clone())
                }
            };
            for threads in [1, 4] {
                let got = d.all_sites(&inputs, threads, intervals.clone());
                assert_eq!(differs(&got, &alone), None, "round {round}");
            }
            // An interval that cuts records, and one on the next contig.
            let cut = Some(vec![(0, start, start + 90), (1, start + 20, start + 400)]);
            d.combine(&inputs, "part.g.vcf", 1, cut.clone());
            let want = d.try_all_sites(&[d.0.join("part.g.vcf")], 1, cut.clone());
            let got = d.try_all_sites(&inputs, 2, cut);
            match (got, want) {
                (Ok(got), Ok(want)) => assert_eq!(differs(&got, &want), None, "round {round}"),
                (got, want) => assert_eq!(got.is_ok(), want.is_ok(), "round {round}"),
            }
        }
    }
}

/// Where a sample has a deletion and goes on with a block inside it, the merged GVCF has
/// the deletion at every place of the block but its first.
#[test]
fn all_sites_of_a_block_inside_a_deletion() {
    let d = Dir::new("inside");
    let block = |from: usize, to: usize, depth: usize| {
        let base = b"ACGT"[(from - 1) % 4] as char;
        format!(
            "c1\t{from}\t.\t{base}\t<NON_REF>\t.\t.\tEND={to}\tGT:DP:GQ:MIN_DP:PL\t\
             0/0:{depth}:30:{depth}:0,30,360\n"
        )
    };
    let deletion = "c1\t101\t.\tACGTACGTACGTA\tA,<NON_REF>\t50\t.\tDP=20;RAW_MQandDP=72000,20\t\
        GT:AD:DP:GQ:PL:SB\t0/1:9,11,0:20:60:500,0,400,530,430,960:4,5,6,5\n";
    let first = format!("{deletion}{}", block(105, 130, 18));
    let second = [block(95, 103, 9), block(104, 106, 12), block(107, 140, 14)].concat();
    let inputs = [
        d.write("a.g.vcf", "A", &first),
        d.write("b.g.vcf", "B", &second),
    ];
    d.combine(&inputs, "merged.g.vcf", 1, None);
    let want = d.all_sites(&[d.0.join("merged.g.vcf")], 1, None);
    let alts = want.iter().map(|l| l.split('\t').nth(4).unwrap());
    // As GATK 4.7.0.0 has them from 95 to 114.
    let found: Vec<&str> = alts.take(20).collect();
    assert_eq!(found.concat(), "......A***.*.******.");
    for threads in [1, 4] {
        assert_eq!(d.all_sites(&inputs, threads, None), want);
    }
}

#[test]
fn an_error_in_one_of_several_gvcfs_ends_the_run() {
    let d = Dir::new("several-bad");
    let mut inputs = cohort(&d)[..2].to_vec();
    inputs.push(d.write(
        "bad.g.vcf",
        "S7",
        "c1\t101\t.\tA\tR,<NON_REF>\t9\t.\tDP=9\tGT:DP:GQ:PL\t0/1:9:50:50,0,50,60,60,70\n",
    ));
    for threads in [1, 4] {
        let cfg = JointConfig {
            reference: d.0.join("ref.fa"),
            inputs: inputs.clone(),
            output: d.0.join("joint.vcf"),
            intervals: None,
            call_conf: 0.0,
            max_alt_alleles: 6,
            priors: AfPriors::default(),
            threads,
            index: false,
            progress: None,
            all_sites: false,
            ..Default::default()
        };
        let error = run(&cfg, Some("")).unwrap_err().to_string();
        assert!(error.contains("the allele R is not made of"), "{error}");
        let cfg = CombineConfig {
            reference: d.0.join("ref.fa"),
            inputs: inputs.clone(),
            output: d.0.join("merged.g.vcf"),
            intervals: None,
            threads,
            index: false,
            progress: None,
            ..Default::default()
        };
        let error = combine::run(&cfg, None).unwrap_err().to_string();
        assert!(error.contains("the allele R is not made of"), "{error}");
    }
}
