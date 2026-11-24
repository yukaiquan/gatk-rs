//! Diagnostic raw-QD stream only, not a variant caller or VCF output command.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/depth_annotations.rs"]
mod depth;
#[path = "../native-gvcf-oracle/qd_rng.rs"]
mod rng;
use std::io::{self, BufRead};
fn main() {
    let mut state = rng::QdStream::default();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        match line.trim() {
            "SKIP" => println!("SKIP"),
            "ERROR" => {
                assert!(state.adjust(f64::NAN).is_err());
                println!("ERROR");
            }
            "RESET" => {
                state = rng::QdStream::default();
                println!("RESET");
            }
            x => match x.parse::<f64>().ok().and_then(|v| state.adjust(v).ok()) {
                Some(v) => match depth::decimal_two(v) {
                    Ok(text) => println!("{text}\t{:016x}", v.to_bits()),
                    Err(_) => println!("ERROR"),
                },
                None => println!("ERROR"),
            },
        }
    }
}
