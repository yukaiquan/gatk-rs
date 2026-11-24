//! Bounded mixed-SNP native pipeline, sharing QD state across supported native site shapes.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [mode, r, a, b, o] = args.as_slice() else {
        return Err(
            "usage: native_many_joint_dev merge|joint REF.fa A.g.vcf B.g.vcf NEW.vcf".into(),
        );
    };
    if mode != "merge" && mode != "joint" {
        return Err("unknown mode".into());
    }
    let merged = native::merge_many(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    let output = if mode == "merge" {
        merged
    } else {
        joint_many(&merged)?
    };
    joint::publish(Path::new(o), &output)
}
fn joint_many(merged: &str) -> Result<String, Box<dyn std::error::Error>> {
    let header: String = merged
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut state = joint::qd_rng::QdStream::default();
    let mut output = String::new();
    for row in merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
    {
        let one = format!("{header}{row}\n");
        let result = if row
            .split('\t')
            .nth(4)
            .ok_or("ALT required")?
            .split(',')
            .count()
            == 3
        {
            // No-call returns before adjustment; ordinary sites do not advance the stream.
            distinct::joint_with_qd_stream(&one, &mut state)?
        } else {
            joint::joint_mode(&one, true, Some(&mut state))?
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
fn main() {
    if let Err(e) = run() {
        eprintln!("native_many_joint_dev: {e}");
        std::process::exit(2);
    }
}
