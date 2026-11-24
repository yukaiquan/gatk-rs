//! Shared automatic-retention core at fixed default confidence30; no file I/O.
#[path = "four_allele.rs"]
pub(crate) mod af;
#[path = "three_allele_projection.rs"]
pub(crate) mod projection;
pub struct Call {
    pub keep: Vec<usize>,
    pub qual: f64,
    pub mle: Vec<u32>,
    pub samples: Vec<projection::Projection>,
}
pub fn call(pl: [[u32; 10]; 2], ad: [[u32; 4]; 2]) -> Result<Option<Call>, &'static str> {
    call_mode(pl, ad, false)
}
pub fn call_star(pl: [[u32; 10]; 2], ad: [[u32; 4]; 2]) -> Result<Option<Call>, &'static str> {
    call_mode(pl, ad, true)
}
fn call_mode(
    pl: [[u32; 10]; 2],
    ad: [[u32; 4]; 2],
    star: bool,
) -> Result<Option<Call>, &'static str> {
    if ad
        .iter()
        .any(|v| v[3] != 0 || v.iter().any(|&x| x > 1000000))
    {
        return Err("retention AD contract");
    }
    let evidence = std::array::from_fn(|i| af::Evidence::Present {
        depth: ad[i].iter().sum(),
        pl: pl[i],
    });
    let p = if star {
        af::calculate_star(&evidence)?
    } else {
        af::calculate(&evidence)?
    };
    let mut keep = vec![0];
    for (i, confidence) in p.allele_qual.iter().enumerate() {
        if *confidence >= 30.0 {
            keep.push(i + 1);
        }
    }
    if keep.len() == 1 || p.qual < 30.0 {
        return Ok(None);
    }
    let samples = (0..2)
        .map(|i| projection::project(pl[i], ad[i], &keep))
        .collect::<Result<Vec<_>, _>>()?;
    let mle = keep[1..].iter().map(|&i| p.mle_snp_counts[i - 1]).collect();
    Ok(Some(Call {
        keep,
        qual: p.qual,
        mle,
        samples,
    }))
}
