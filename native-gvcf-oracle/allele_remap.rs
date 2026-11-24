//! Isolated diagnostic component; not connected to native merge/joint admission.
//! Pinned GATK source/limitations: DISTINCT-ALT.md.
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
    let mut likelihoods = [0; 10];
    for b in 0..4 {
        for a in 0..=b {
            let (x, y) = (map[a].min(map[b]), map[a].max(map[b]));
            likelihoods[b * (b + 1) / 2 + a] = pl[y * (y + 1) / 2 + x];
        }
    }
    Ok((depths, likelihoods))
}
