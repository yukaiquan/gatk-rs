fn main() {
    let cases = [
        vec![None],
        vec![Some([0, 0, 0, 0])],
        vec![Some([1, 0, 0, 1])],
        vec![Some([2, 0, 0, 1])],
        vec![Some([10, 0, 0, 10])],
        vec![Some([8, 7, 8, 7]), Some([8, 7, 8, 7])],
        vec![Some([1, 0, 0, 1]), Some([10, 1, 2, 8])],
        vec![Some([50, 0, 0, 50]), Some([0, 50, 50, 0])],
    ];
    for (i, c) in cases.iter().enumerate() {
        for star in [false, true] {
            match gatk_rust::sample_strand_bias::calculate(c).unwrap() {
                Some((f, s)) => println!("{i}\t{star}\t{f:.3}\t{s:.3}"),
                None => println!("{i}\t{star}\t.\t."),
            }
        }
    }
}
