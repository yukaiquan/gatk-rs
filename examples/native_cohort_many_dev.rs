//! Bounded three-to-five-sample workflow: mixed one-to-five SNPs; legacy three same-ALT SNPs.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if !(6..=8).contains(&args.len())
        || !matches!(
            args[0].to_str(),
            Some("merge" | "joint" | "merge-mixed" | "joint-mixed")
        )
    {
        return Err("usage: native_cohort_many_dev merge|joint|merge-mixed|joint-mixed REF.fa NEW.vcf SAMPLE1.g.vcf SAMPLE2.g.vcf SAMPLE3.g.vcf [SAMPLE4.g.vcf] [SAMPLE5.g.vcf]".into());
    }
    let reference = native::read_small(Path::new(&args[1]))?;
    let sources = args[3..]
        .iter()
        .map(|p| native::read_small(Path::new(p)))
        .collect::<Result<Vec<_>, _>>()?;
    let borrowed: Vec<_> = sources.iter().map(String::as_str).collect();
    let mixed = args[0] == "merge-mixed" || args[0] == "joint-mixed";
    let merged = if mixed {
        native::merge_cohort_mixed(&reference, &borrowed)?
    } else {
        native::merge_cohort_many(&reference, &borrowed)?
    };
    let output = if args[0] == "merge" || args[0] == "merge-mixed" {
        merged
    } else {
        many_joint(&merged, sources.len(), mixed)?
    };
    joint::publish(Path::new(&args[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_cohort_many_dev: {e}");
        std::process::exit(2);
    }
}

fn many_joint(
    merged: &str,
    count: usize,
    mixed: bool,
) -> Result<String, Box<dyn std::error::Error>> {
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
        let allele_count = row
            .split('\t')
            .nth(4)
            .ok_or("missing ALT")?
            .split(',')
            .count();
        let result = if mixed && allele_count == 3 {
            cohort::joint_auto(&one)?
        } else if allele_count != 2 {
            return Err("unsupported site allele count".into());
        } else if count == 3 {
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

#[allow(dead_code)]
#[path = "../native-gvcf-oracle/cohort_distinct_joint.rs"]
mod cohort;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
