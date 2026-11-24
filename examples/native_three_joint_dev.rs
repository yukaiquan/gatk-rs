//! Three diploid native samples; one biallelic SNP with a reference-only sample; joint only.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, c, o] = args.as_slice() else {
        return Err(
            "usage: native_three_joint_dev REF.fa A.g.vcf B.g.vcf C.g.vcf NEW.vcf (joint only)"
                .into(),
        );
    };
    let reference = native::read_small(Path::new(r))?;
    let sources = [
        native::read_small(Path::new(a))?,
        native::read_small(Path::new(b))?,
        native::read_small(Path::new(c))?,
    ];
    let output = native::merge_three(&reference, [&sources[0], &sources[1], &sources[2]])?;
    joint::publish(Path::new(o), &joint::native_three_joint(&output)?)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_three_joint_dev: {e}");
        std::process::exit(2);
    }
}
