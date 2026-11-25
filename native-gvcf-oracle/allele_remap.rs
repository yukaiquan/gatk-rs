//! Isolated diagnostic component; not connected to native merge/joint admission.
//! Pinned GATK source/limitations: DISTINCT-ALT.md.
// Path inclusion keeps standalone numerical probes usable without Cargo linkage.
#[allow(dead_code, clippy::duplicate_mod)]
#[path = "../src/number_g.rs"]
mod number_g;
pub fn remap(
    source: u8,
    target: [u8; 2],
    ad: [u32; 3],
    pl: [u32; 6],
) -> Result<([u32; 4], [u32; 10]), &'static str> {
    remap_mode(source, target, ad, pl, false)
}
pub fn remap_with_star(
    source: u8,
    target: [u8; 2],
    ad: [u32; 3],
    pl: [u32; 6],
) -> Result<([u32; 4], [u32; 10]), &'static str> {
    if target[1] != b'*' || !b"ACGT".contains(&target[0]) {
        return Err("one SNP followed by a star required");
    }
    remap_mode(source, target, ad, pl, true)
}
fn remap_mode(
    source: u8,
    target: [u8; 2],
    ad: [u32; 3],
    pl: [u32; 6],
    star: bool,
) -> Result<([u32; 4], [u32; 10]), &'static str> {
    let alphabet: &[u8] = if star { b"ACGT*" } else { b"ACGT" };
    if !alphabet.contains(&source)
        || target.iter().any(|x| !alphabet.contains(x))
        || target[0] == target[1]
        || !target.contains(&source)
        || ad[2] != 0
        || ad.iter().any(|&x| x > 1_000_000)
        || pl.iter().any(|&x| x > 10_000)
        || !pl.contains(&0)
    {
        return Err("bounded allele remap contract");
    }
    // Absent real ALT uses the input NON_REF likelihood; never invent zero PL.
    let map = [
        0,
        if target[0] == source { 1 } else { 2 },
        if target[1] == source { 1 } else { 2 },
        2,
    ];
    let depths = map.map(|i| ad[i]);
    let likelihoods = number_g::project(Some(&pl), 3, &map)?
        .ok_or("present PL lost")?
        .try_into()
        .map_err(|_| "remap cardinality")?;
    Ok((depths, likelihoods))
}
