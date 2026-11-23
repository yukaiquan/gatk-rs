//! Diagnostic block component; cannot accept or merge a whole native gVCF.
#[path = "../native-gvcf-oracle/block.rs"]
mod block;
fn run() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    let [mode, pos, info, fmt, sample, start, end] = a.as_slice() else {
        return Err("usage: native_reference_block_dev producer|combined POS INFO FORMAT SAMPLE CUT_START CUT_END".into());
    };
    let combined = match mode.as_str() {
        "producer" => false,
        "combined" => true,
        _ => return Err("unknown mode".into()),
    };
    let b = block::Block::decode(pos, info, fmt, sample, combined)?;
    let c = b.cut(
        start.parse().map_err(|_| "invalid start")?,
        end.parse().map_err(|_| "invalid end")?,
    )?;
    println!("{}", c.diagnostic());
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_reference_block_dev: {e}");
        std::process::exit(2);
    }
}
