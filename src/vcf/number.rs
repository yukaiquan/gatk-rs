//! Numbers in VCF text the way HTSJDK writes them.

/// Two or three decimals rounded half up, or scientific notation below 0.01.
/// The value must be finite and at most 1000 in size.
pub fn vcf_double(value: f64) -> Result<String, &'static str> {
    if !value.is_finite() || value.abs() > 1000.0 {
        return Err("annotation numeric budget");
    }
    if value.abs() < 1e-20 {
        return Ok("0.00".into());
    }
    let text = value.abs().to_string();
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    if value >= 0.01 {
        let precision = if value < 1.0 { 3 } else { 2 };
        let scale = 10_u32.pow(precision);
        let mut rounded = whole
            .parse::<u32>()
            .map_err(|_| "annotation decimal conversion")?
            * scale;
        for i in 0..precision as usize {
            rounded += u32::from(fraction.as_bytes().get(i).copied().unwrap_or(b'0') - b'0')
                * 10_u32.pow(precision - 1 - i as u32);
        }
        if fraction
            .as_bytes()
            .get(precision as usize)
            .is_some_and(|&d| d >= b'5')
        {
            rounded += 1;
        }
        return Ok(format!(
            "{}.{:0width$}",
            rounded / scale,
            rounded % scale,
            width = precision as usize
        ));
    }
    // HTSJDK deliberately uses scientific notation for all negative values.
    let digits = format!("{whole}{fraction}");
    let first = digits
        .bytes()
        .position(|b| b != b'0')
        .ok_or("zero decimal conversion")?;
    let mut exponent = whole.len() as i32 - first as i32 - 1;
    let significant = &digits.as_bytes()[first..];
    let mut mantissa = 0_u32;
    for i in 0..4 {
        mantissa = mantissa * 10 + u32::from(significant.get(i).copied().unwrap_or(b'0') - b'0');
    }
    if significant.get(4).is_some_and(|&d| d >= b'5') {
        mantissa += 1;
    }
    if mantissa == 10000 {
        mantissa = 1000;
        exponent += 1;
    }
    let sign = if value < 0.0 { "-" } else { "" };
    Ok(format!(
        "{sign}{}.{:03}e{exponent:+03}",
        mantissa / 1000,
        mantissa % 1000
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn decimal_ties() {
        assert_eq!(vcf_double(1.0 / 16.0).unwrap(), "0.063");
        assert_eq!(vcf_double(5.0 / 16.0).unwrap(), "0.313");
        assert_eq!(vcf_double(1.0 / 10.0).unwrap(), "0.100");
        assert_eq!(vcf_double(0.0).unwrap(), "0.00");
        assert_eq!(vcf_double(1.0).unwrap(), "1.00");
    }

    #[test]
    fn formatting_branches() {
        for (x, want) in [
            (-1.275, "-1.275e+00"),
            (0.0, "0.00"),
            (1.375, "1.38"),
            (-9.9995, "-1.000e+01"),
            (0.9995, "1.000"),
            (1e-21, "0.00"),
        ] {
            assert_eq!(vcf_double(x).unwrap(), want);
        }
        assert!(vcf_double(f64::NAN).is_err());
        assert!(vcf_double(1001.0).is_err());
    }
}
