//! Which records GATK 4.7.0.0 keeps for an expression.
const RECORDS: &str = "##fileformat=VCFv4.2
##FILTER=<ID=low,Description=\"x\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"x\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"x\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"x\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##INFO=<ID=QD,Number=1,Type=Float,Description=\"x\">
##contig=<ID=1,length=1000>
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT a b c
1 10 . A C 50 PASS AC=3;AF=0.5;AN=6;DP=40;QD=12.5 GT:AD:DP:GQ 0/1:5,6:11:60 1/1:0,9:9:27 0/0:20,0:20:50
1 20 . AT A 31.5 low AC=1;AF=0.25;AN=4;DP=12;QD=1.9 GT:AD:DP:GQ ./.:.:.:. 0/1:2,3:5:20 0/0:7,0:7:21
1 30 . G T,C 90 PASS AC=1,1;AF=0.25,0.25;AN=4;DP=30 GT:AD:DP:GQ 1/2:0,5,5:10:80 0/0:10,0,0:10:30 ./.:0,0,0:0:0
1 40 . C . 15 . AN=6;DP=33 GT:DP:GQ 0/0:11:33 0/0:11:33 0/0:11:33
";

/// The positions that are kept, or the error.
fn kept(name: &str, options: &[&str]) -> Result<Vec<u32>, String> {
    let d = std::env::temp_dir().join(format!("gatkrs-select-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let (input, output) = (d.join("in.vcf"), d.join("out.vcf"));
    let split = |line: &str| match line.starts_with("##") {
        true => format!("{line}\n"),
        false => format!("{}\n", line.replace(' ', "\t")),
    };
    std::fs::write(&input, RECORDS.lines().map(split).collect::<String>()).unwrap();
    let paths = [
        "-V",
        input.to_str().unwrap(),
        "-O",
        output.to_str().unwrap(),
    ];
    let args: Vec<String> = paths.iter().chain(options).map(|x| x.to_string()).collect();
    let run = super::run(&args).map_err(|e| e.message);
    let text = run.map(|()| std::fs::read_to_string(&output).unwrap());
    std::fs::remove_dir_all(&d).unwrap();
    let records = text?;
    let records = records.lines().filter(|l| !l.starts_with('#'));
    Ok(records
        .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
        .collect())
}

#[test]
fn records_are_kept_for_an_expression() {
    // As GATK 4.7.0.0 answers; `None` where it stops with an error.
    for (options, expected) in [
        (&["-select", "QD > 2.0"][..], Some(&[10][..])),
        (
            &["-select", "QD > 2.0", "--invertSelect"],
            Some(&[20, 30, 40]),
        ),
        (
            &["-select", "QD > 2.0", "-select", "DP == 30"],
            Some(&[10, 30]),
        ),
        (
            &["-select", "TYPE == 'SNP' && vc.isBiallelic()"],
            Some(&[10]),
        ),
        (
            &["-select", "vc.isFiltered() || !vc.isVariant()"],
            Some(&[20, 40]),
        ),
        (&["-select", "vc.getGenotype('a').isHet()"], Some(&[10, 30])),
        (
            &["-select", "vc.getGenotype(\"b\").getAD().1 > 2"],
            Some(&[10, 20]),
        ),
        (
            &["-select", "vc.getGenotype('a').getDP() < 11"],
            Some(&[20, 30]),
        ),
        (
            &["-select", "hetCount == 1 && vc.getNoCallCount() == 0"],
            Some(&[10]),
        ),
        (
            &["-select", "DP > 10 && AN == 4", "-sn", "b", "-sn", "c"],
            Some(&[10, 20, 40]),
        ),
        (
            &[
                "-select",
                "DP > 10 && AN == 4",
                "-sn",
                "b",
                "-sn",
                "c",
                "-jexl-first",
            ],
            Some(&[20, 30]),
        ),
        (
            &[
                "-select",
                "AC == 1",
                "-sn",
                "a",
                "--restrict-alleles-to",
                "BIALLELIC",
            ],
            Some(&[10]),
        ),
        (
            &[
                "-select",
                "AC == 1",
                "-sn",
                "a",
                "-xl-select-type",
                "NO_VARIATION",
            ],
            None,
        ),
        (&["-select-genotype", "GQ > 55"], Some(&[10, 30])),
        (&["-select-genotype", "GQ > 55", "-sn", "b"], Some(&[])),
        (&["-select-genotype", "isNoCall == 1"], Some(&[20, 30])),
        (&["-select", "AF > 0.3"], None),
        (&["-select", "vc.getGenotype('x').isHet()"], None),
        (&["-select", "QD > 2"], None),
        (
            &["-select", "vc.isPolymorphicInSamples()", "-sn", "c"],
            Some(&[]),
        ),
    ] {
        let found = kept("site", options);
        assert_eq!(found.as_deref().ok(), expected, "{options:?}: {found:?}");
    }
    let error = kept("list", &["-select", "AF > 0.3"]).unwrap_err();
    assert!(error.contains("1:30: AF has several values"), "{error}");
    let error = kept("wrong", &["-select", "QD ~ 2.0"]).unwrap_err();
    assert!(error.contains("unexpected ~"), "{error}");
}
