//! QUAL getter and decimal display subset measured against the pinned Java runtime.
use crate::Failure;

pub(crate) fn display(raw: &str) -> Result<String, Failure> {
    let value = if raw == "." {
        -10.0
    } else {
        let parsed = raw
            .parse::<f64>()
            .map_err(|_| Failure::malformed("invalid QUAL"))?;
        if parsed == -1.0 {
            -10.0
        } else {
            (parsed / -10.0) * -10.0
        }
    };
    if value.is_nan() {
        return Ok("NaN".into());
    }
    if value.is_infinite() {
        return Ok("Infinity".into());
    }
    if value == 0.0 {
        return Ok("0.0".into());
    }
    // Java and Rust shortest-decimal algorithms differ for some subnormal values.
    if value.is_subnormal() {
        return Err("subnormal QUAL display is unsupported".into());
    }
    if value.abs() < 0.001 || value.abs() >= 10_000_000.0 {
        let text = format!("{value:e}");
        let (mantissa, exponent) = text.split_once('e').expect("scientific formatter");
        Ok(format!(
            "{}{}E{}",
            mantissa,
            if mantissa.contains('.') { "" } else { ".0" },
            exponent
        ))
    } else {
        let mut text = value.to_string();
        if !text.contains('.') {
            text.push_str(".0");
        }
        Ok(text)
    }
}
