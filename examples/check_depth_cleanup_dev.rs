use gatk_rust::genotype_depth_cleanup::cleanup;
fn main() {
    for k in 0..8 {
        let d = cleanup(
            if k == 5 {
                1
            } else if k == 6 {
                3
            } else {
                2
            },
            k != 5,
            if k == 0 { Some(&[7, 3]) } else { None },
            if k == 3 {
                None
            } else {
                Some(if k == 2 { 0 } else { 10 })
            },
            if k == 4 { Some(4) } else { None },
        )
        .unwrap();
        println!(
            "{k}\t{}\t{}",
            d.dp.map(|x| x.to_string()).unwrap_or(".".into()),
            d.ad.map(|a| format!("{a:?}")).unwrap_or(".".into())
        );
    }
}
