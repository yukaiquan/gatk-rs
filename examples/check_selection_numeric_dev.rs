use gatk_rust::{
    mixed_af::{self, Input},
    poly_number_g,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for profile in ["both", "first", "none"] {
        let ps = [2, 4, 6];
        let mut pls = Vec::new();
        for (n, &p) in ps.iter().enumerate() {
            let one = if profile != "none" && n == 0 {
                p / 2
            } else {
                0
            };
            let two = if profile == "both" && n == 1 {
                p / 2
            } else {
                0
            };
            let mut pl = Vec::new();
            for i in 0..poly_number_g::cardinality(p, 3)? {
                let gt = poly_number_g::genotype(p, 3, i)?;
                let c1 = gt.iter().filter(|&&a| a == 1).count();
                let c2 = gt.iter().filter(|&&a| a == 2).count();
                pl.push((20 * c1.abs_diff(one) + 40 * c2.abs_diff(two)) as u32);
            }
            pls.push(pl);
        }
        let inputs: Vec<_> = ps
            .iter()
            .zip(&pls)
            .map(|(&p, pl)| Input {
                ploidy: p,
                pl: Some(pl),
            })
            .collect();
        let af = mixed_af::calculate(&inputs, &[10.0, 0.01, 0.01], None)?;
        for t in [0., 30., 1000.] {
            println!(
                "{profile}\t{t}\t{:.12}\t{:.12}\t{:?}",
                af.log10_absent[0],
                af.log10_absent[1],
                mixed_af::retained(&af, t)?
            );
        }
    }
    Ok(())
}
