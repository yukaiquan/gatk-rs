//! Explicit profiles over existing native gVCF development paths; no inference fallback.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[path = "../native-gvcf-oracle/many_joint.rs"]
mod many;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/overlap_joint.rs"]
mod overlap;
use std::path::Path;
const USAGE: &str = "usage: native_joint_profiles_dev PROFILE REF.fa A.g.vcf B.g.vcf NEW.vcf\nPROFILE: snp | insertion | deletion | deletion-snp\nExplicit bounded development profiles; no automatic fallback or mixed-profile input.\nOutput: new plain VCF, never overwritten. See native-gvcf-oracle/NATIVE-JOINT-DEV.md.";
enum Profile {
    Snp,
    Insertion,
    Deletion,
    DeletionSnp,
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if args.len() == 1 && args[0] == "--help" {
        println!("{USAGE}");
        return Ok(());
    }
    let [profile, r, a, b, o] = args.as_slice() else {
        return Err(USAGE.into());
    };
    let profile = match profile.to_str() {
        Some("snp") => Profile::Snp,
        Some("insertion") => Profile::Insertion,
        Some("deletion") => Profile::Deletion,
        Some("deletion-snp") => Profile::DeletionSnp,
        _ => return Err(format!("unknown profile; {USAGE}").into()),
    };
    let reference = native::read_small(Path::new(r))?;
    let a = native::read_small(Path::new(a))?;
    let b = native::read_small(Path::new(b))?;
    // Choose exactly one validated path before any merge or inference; errors propagate.
    let output = match profile {
        Profile::Snp => {
            let merged = native::merge_many(&reference, &a, &b)?;
            // Select a declared evidence shape before inference, never retry a
            // failed model. Only this independent original-file entry opts in.
            let zero_depth = merged.lines().filter(|l| !l.starts_with('#')).any(|line| {
                let f: Vec<_> = line.split('\t').collect();
                if f[4] == "<NON_REF>" {
                    return false;
                }
                f[8].split(':')
                    .position(|k| k == "DP")
                    .is_some_and(|dp| f[9..].iter().any(|s| s.split(':').nth(dp) == Some("0")))
            });
            if zero_depth {
                joint::native_zero_depth_snp(&merged)?
            } else {
                many::joint(&merged)?
            }
        }
        Profile::Insertion => {
            joint::native_insertion_joint(&native::merge_insertion(&reference, &a, &b)?)?
        }
        Profile::Deletion => {
            joint::native_deletion_joint(&native::merge_deletion(&reference, &a, &b)?)?
        }
        Profile::DeletionSnp => overlap::joint(&native::merge_overlap(&reference, &a, &b)?)?,
    };
    joint::publish(Path::new(o), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_joint_profiles_dev: {e}");
        std::process::exit(2);
    }
}
