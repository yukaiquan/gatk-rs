use gatk_rust::final_quality_annotations::{Sample, excess_het, qd};
fn main() {
    for k in 0..8 {
        let n = if [1, 5, 6].contains(&k) { 2 } else { 1 };
        let mut gts = Vec::new();
        let mut ads = Vec::new();
        let mut pls = Vec::new();
        for i in 0..n {
            let p = if k == 5 {
                if i == 0 { 4 } else { 6 }
            } else {
                2
            };
            let mut gt = vec![Some(0); p];
            gt[p - 1] = Some(if k == 7 { 2 } else { 1 });
            gts.push(gt);
            ads.push(if k == 2 {
                None
            } else {
                Some(if k == 3 {
                    vec![0, 0]
                } else if k == 1 && i == 0 {
                    vec![9, 1]
                } else if k == 7 {
                    vec![8, 0, 2]
                } else {
                    vec![8, 2]
                })
            });
            pls.push(if k == 7 {
                vec![80, 100, 200, 0, 200, 80]
            } else if p == 2 {
                vec![80, 0, 80]
            } else {
                vec![0; p + 1]
            });
        }
        let samples = (0..n)
            .map(|i| Sample {
                gt: &gts[i],
                ad: ads[i].as_deref(),
                dp: Some(100),
                pl: Some(&pls[i]),
            })
            .collect::<Vec<_>>();
        println!(
            "{}\t{:.2}\t{}",
            k,
            qd(100.0, &samples).unwrap().unwrap(),
            excess_het(if k == 7 { 3 } else { 2 }, &samples)
                .unwrap()
                .unwrap_or(".".into())
        );
    }
}
