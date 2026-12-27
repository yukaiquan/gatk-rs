//! Numbers as Java writes them, which GATK's VCF text depends on.

/// Java's `%.Nf`: rounds the shortest decimal form of the double half-up.
pub fn java_fixed(d: f64, prec: usize) -> String {
    let neg = d.is_sign_negative();
    let s = format!("{}", d.abs());
    let (ip, fp) = s.split_once('.').unwrap_or((s.as_str(), ""));
    if s.contains('e') {
        return format!("{d:.prec$}");
    }
    let mut digits: Vec<u8> = ip
        .bytes()
        .chain(fp.bytes().chain(std::iter::repeat(b'0')).take(prec))
        .collect();
    let round_up = fp.as_bytes().get(prec).is_some_and(|&c| c >= b'5');
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, b'1');
                break;
            }
            i -= 1;
            if digits[i] == b'9' {
                digits[i] = b'0';
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let n = digits.len();
    let int_part = std::str::from_utf8(&digits[..n - prec]).unwrap();
    let body = if prec == 0 {
        int_part.to_string()
    } else {
        format!(
            "{int_part}.{}",
            std::str::from_utf8(&digits[n - prec..]).unwrap()
        )
    };
    // Java's %.Nf keeps the sign even when the digits round to zero.
    if neg { format!("-{body}") } else { body }
}

/// htsjdk `VCFEncoder.formatVCFDouble`.
pub fn format_vcf_double(d: f64) -> String {
    if d.is_nan() {
        return "NaN".to_string();
    }
    if d.is_infinite() {
        return if d > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 {
                java_sci(d, 3)
            } else {
                // htsjdk prints values this close to zero, -0.0 included, as 0.00.
                "0.00".to_string()
            }
        } else {
            java_fixed(d, 3)
        }
    } else {
        java_fixed(d, 2)
    }
}

/// Java's `%.Ne`: rounds the shortest decimal form of the double half-up,
/// with at least two exponent digits.
pub fn java_sci(d: f64, prec: usize) -> String {
    let sign = if d.is_sign_negative() { "-" } else { "" };
    if d == 0.0 {
        return format!("{sign}0.{}e+00", "0".repeat(prec));
    }
    let s = format!("{:e}", d.abs());
    let (m, e) = s.split_once('e').unwrap();
    let mut exp: i32 = e.parse().unwrap();
    let mut digits: Vec<u8> = m.bytes().filter(|c| c.is_ascii_digit()).collect();
    if digits.len() > prec + 1 {
        let up = digits[prec + 1] >= b'5';
        digits.truncate(prec + 1);
        if up {
            let mut i = digits.len();
            loop {
                if i == 0 {
                    digits.insert(0, b'1');
                    digits.pop();
                    exp += 1;
                    break;
                }
                i -= 1;
                if digits[i] == b'9' {
                    digits[i] = b'0';
                } else {
                    digits[i] += 1;
                    break;
                }
            }
        }
    }
    while digits.len() < prec + 1 {
        digits.push(b'0');
    }
    let head = digits[0] as char;
    let tail = std::str::from_utf8(&digits[1..]).unwrap();
    let body = if prec == 0 {
        format!("{head}")
    } else {
        format!("{head}.{tail}")
    };
    format!(
        "{sign}{body}e{}{:02}",
        if exp < 0 { "-" } else { "+" },
        exp.abs()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_fixed_rounds_half_up_on_shortest_form() {
        // 0.125 is exact in binary; Java %.2f gives 0.13 (half-up), Rust's {:.2} gives 0.12.
        assert_eq!(java_fixed(0.125, 2), "0.13");
        // 2.675 is stored as 2.67499999...; Java rounds the shortest repr "2.675" up.
        assert_eq!(java_fixed(2.675, 2), "2.68");
        assert_eq!(java_fixed(-0.0004, 3), "-0.000");
        assert_eq!(format_vcf_double(-0.0), "0.00");
        assert_eq!(format_vcf_double(-1e-25), "0.00");
        assert_eq!(format_vcf_double(-0.0004), "-4.000e-04");
        assert_eq!(format_vcf_double(0.005), "5.000e-03");
        assert_eq!(java_sci(9.9995e-5, 3), "1.000e-04");
        assert_eq!(java_fixed(-1.9995, 3), "-2.000");
        assert_eq!(java_fixed(99.996, 2), "100.00");
        assert_eq!(java_fixed(3.0, 0), "3");
    }
}
