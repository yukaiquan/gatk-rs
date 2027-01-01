//! `gatkrs`: the command line. Every tool lives in `tools`.
mod bam;
mod bgzf;
mod directory_publish;
mod failure;
mod help;
mod interval;
mod options;
mod reference;
mod tools;
mod vcf;

use failure::Failure;

fn run(mut args: &[String]) -> Result<(), Failure> {
    // GATK's own `gatk` script takes the Java runtime's options before the
    // tool, which gatkrs has no use for.
    while args.first().is_some_and(|a| a == "--java-options") {
        args = args.get(2..).unwrap_or_default();
    }
    let Some((name, rest)) = args.split_first() else {
        println!("{}", help::MAIN);
        return Ok(());
    };
    if rest.is_empty() && matches!(name.as_str(), "--help" | "-h") {
        println!("{}", help::MAIN);
        return Ok(());
    }
    if rest.is_empty() && name == "--version" {
        println!(
            "gatkrs {}; compatibility target GATK 4.7.0.0",
            env!("CARGO_PKG_VERSION")
        );
        return Ok(());
    }
    let asks = |args: &[String]| args.iter().any(|a| a == "--help" || a == "-h");
    let help = help::tool(name);
    let mut rest = rest.to_vec();
    if help.is_some() && !asks(&rest) {
        rest = options::with_arguments_files(&rest)?;
    }
    if let Some(text) = help.filter(|_| asks(&rest)) {
        println!("{text}");
        return Ok(());
    }
    tools::run(name, &rest)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = run(&args) {
        eprintln!("ERROR: {}", e.message);
        std::process::exit(e.code);
    }
}
