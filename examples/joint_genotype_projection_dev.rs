//! Bounded sample-level projection for an independently retained joint REF+ALT SNP.
//! This module does not decide whether a site is emitted or estimate site annotations.

// Share checked Number=G recoding while retaining this profile's assignment rules.
#[allow(dead_code, clippy::duplicate_mod)]
#[path = "../src/number_g.rs"]
mod number_g;

#[derive(Clone, Copy)]
enum Evidence {
    Absent,
    ZeroDepth,
    Covered {
        dp: u16,
        pl: [u16; 6],
        ad: Option<[u16; 3]>,
    },
}

#[derive(Debug, PartialEq, Eq)]
struct Projection {
    gt: &'static str,
    fields: Option<(u16, u16, [u16; 3], [u16; 2])>, // DP, GQ, PL, AD
}

fn project(input: Evidence) -> Result<Projection, &'static str> {
    project_with_cap(input, false)
}

fn project_with_cap(input: Evidence, cap: bool) -> Result<Projection, &'static str> {
    let Evidence::Covered { dp, pl, ad } = input else {
        return Ok(Projection {
            gt: "./.",
            fields: None,
        });
    };
    let [rr, ra, aa, rn, an, nn] = pl;
    let retained: [u16; 3] = number_g::project(Some(&pl), 3, &[0, 1])?
        .ok_or("present PL lost")?
        .try_into()
        .map_err(|_| "retained PL cardinality")?;
    let mut ordered = retained;
    ordered.sort_unstable();
    if dp == 0 || ordered[0] != 0 || (!cap && ordered[1] > 99) {
        return Err("requires positive coverage, normalized retained PL, and measured GQ bounds");
    }
    let flat = retained == [0; 3];
    if (ordered[1] == 0 && !flat) || (flat && pl != [0; 6]) || (!flat && [rn, an, nn].contains(&0))
    {
        return Err("unsupported likelihood ties or symbolic best genotype");
    }
    let gt = if flat {
        "./."
    } else if rr == 0 {
        "0/0"
    } else if ra == 0 {
        "0/1"
    } else {
        "1/1"
    };
    let ad = match ad {
        Some([r, a, 0]) if r.checked_add(a) == Some(dp) => [r, a],
        None if (flat || rr == 0) && rn == ra && an == aa && nn == aa => [dp, 0],
        _ => return Err("unsupported AD evidence"),
    };
    Ok(Projection {
        gt,
        fields: Some((dp, ordered[1].min(99), retained, ad)),
    })
}

fn parse_vector<const N: usize>(value: &str) -> Result<[u16; N], String> {
    value
        .split(',')
        .map(str::parse::<u16>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "values must fit unsigned 16-bit input".to_string())?
        .try_into()
        .map_err(|_| "invalid cardinality".to_string())
}
pub fn project_fields(args: &[String]) -> Result<String, String> {
    project_fields_with_cap(args, false)
}

/// Explicit native-producer mode: VCF GQ is capped at 99, PL remains unmodified.
pub fn project_fields_capped(args: &[String]) -> Result<String, String> {
    project_fields_with_cap(args, true)
}

fn project_fields_with_cap(args: &[String], cap: bool) -> Result<String, String> {
    let [dp, gq, min_dp, pl, ad] = args else {
        return Err(
            "usage: joint_genotype_projection_dev DP GQ MIN_DP PL AD (dot for absent field)".into(),
        );
    };
    let input = if args.iter().all(|s| s == ".") {
        Evidence::Absent
    } else {
        let dp: u16 = dp.parse().map_err(|_| "DP must be present and fit u16")?;
        let gq: u16 = gq.parse().map_err(|_| "GQ must be present and fit u16")?;
        if gq > 99 {
            return Err("GQ above 99 is unverified".into());
        }
        if min_dp != "." && min_dp.parse::<u16>().ok() != Some(dp) {
            return Err("MIN_DP must be absent or equal DP".into());
        }
        let pl = parse_vector::<6>(pl)?;
        let ad = if ad == "." {
            None
        } else {
            Some(parse_vector::<3>(ad)?)
        };
        if dp == 0 {
            if gq != 0 || pl != [0; 6] || ad.is_some_and(|a| a != [0; 3]) {
                return Err("zero depth requires flat PL, zero GQ, absent/zero AD".into());
            }
            Evidence::ZeroDepth
        } else {
            let mut retained = [pl[0], pl[1], pl[2]];
            retained.sort_unstable();
            if (if cap {
                retained[1].min(99)
            } else {
                retained[1]
            }) != gq
            {
                return Err("GQ inconsistent with bounded retained likelihoods".into());
            }
            Evidence::Covered { dp, pl, ad }
        }
    };
    let p = if cap {
        project_with_cap(input, true)?
    } else {
        project(input)?
    };
    Ok(if let Some((dp, gq, pl, ad)) = p.fields {
        format!(
            "{}\t{}\t{}\t{},{},{}\t{},{}",
            p.gt, dp, gq, pl[0], pl[1], pl[2], ad[0], ad[1]
        )
    } else {
        format!("{}\t.\t.\t.\t.", p.gt)
    })
}
fn run() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    println!("{}", project_fields(&args)?);
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("joint_genotype_projection_dev: {e}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Evidence::*;

    #[test]
    fn capped_mode_preserves_likelihoods_and_old_contract() {
        for second in [98, 99, 100, 465] {
            let args = [
                "24".into(),
                second.min(99).to_string(),
                ".".into(),
                format!("{second},0,{second},501,501,1002"),
                "12,12,0".into(),
            ];
            let output = project_fields_capped(&args).unwrap();
            assert_eq!(
                output,
                format!("0/1\t24\t{}\t{second},0,{second}\t12,12", second.min(99))
            );
            assert_eq!(project_fields(&args).is_ok(), second <= 99);
            let mut bad = args.clone();
            bad[1] = "100".into();
            assert!(project_fields_capped(&bad).is_err());
            bad[1] = "97".into();
            assert!(project_fields_capped(&bad).is_err());
        }
    }

    #[test]
    fn measured_genotype_projection() {
        for (pl, ad, gt, gq, expected_ad) in [
            (
                [70, 0, 80, 90, 100, 120],
                Some([6, 6, 0]),
                "0/1",
                70,
                [6, 6],
            ),
            (
                [80, 65, 0, 100, 90, 120],
                Some([0, 12, 0]),
                "1/1",
                65,
                [0, 12],
            ),
            ([0, 30, 300, 30, 300, 300], None, "0/0", 30, [12, 0]),
            ([0, 1, 2, 1, 2, 2], None, "0/0", 1, [12, 0]),
            ([0; 6], None, "./.", 0, [12, 0]),
        ] {
            assert_eq!(
                project(Covered { dp: 12, pl, ad }),
                Ok(Projection {
                    gt,
                    fields: Some((12, gq, [pl[0], pl[1], pl[2]], expected_ad))
                })
            );
        }
        assert_eq!(project(Absent), project(ZeroDepth));
        assert_eq!(
            project(Absent),
            Ok(Projection {
                gt: "./.",
                fields: None
            })
        );
    }

    #[test]
    fn refuse_symbolic_winner_and_unmeasured_ties() {
        for pl in [
            [100, 90, 80, 0, 110, 120],
            [0, 0, 80, 90, 100, 120],
            [0, 0, 0, 1, 1, 1],
        ] {
            assert!(
                project(Covered {
                    dp: 12,
                    pl,
                    ad: Some([6, 6, 0])
                })
                .is_err()
            );
        }
    }
}
