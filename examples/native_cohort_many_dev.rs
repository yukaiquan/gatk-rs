//! Explicit bounded three-to-five-sample three-SNP workflow; no changes to earlier profiles.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if !(6..=8).contains(&args.len()) || (args[0] != "merge" && args[0] != "joint") {
        return Err("usage: native_cohort_many_dev merge|joint REF.fa NEW.vcf SAMPLE1.g.vcf SAMPLE2.g.vcf SAMPLE3.g.vcf [SAMPLE4.g.vcf] [SAMPLE5.g.vcf]".into());
    }
    let reference = native::read_small(Path::new(&args[1]))?;
    let sources = args[3..]
        .iter()
        .map(|p| native::read_small(Path::new(p)))
        .collect::<Result<Vec<_>, _>>()?;
    let borrowed: Vec<_> = sources.iter().map(String::as_str).collect();
    let merged = native::merge_cohort_many(&reference, &borrowed)?;
    let output = if args[0] == "merge" {
        merged
    } else {
        many_joint(&merged, sources.len())?
    };
    joint::publish(Path::new(&args[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_cohort_many_dev: {e}");
        std::process::exit(2);
    }
}

fn many_joint(merged: &str, count: usize) -> Result<String, Box<dyn std::error::Error>> {
    let header: String = merged
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut output = String::new();
    for row in merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
    {
        let one = format!("{header}{row}\n");
        let result = if count == 3 {
            joint::native_three_joint(&one)?
        } else {
            joint::native_cohort_joint(&one, count)?
        };
        if output.is_empty() {
            output = result;
        } else {
            for line in result.lines().filter(|l| !l.starts_with('#')) {
                output.push_str(line);
                output.push('\n');
            }
        }
    }
    if output.is_empty() {
        return Err("no SNP sites".into());
    }
    Ok(output)
}
