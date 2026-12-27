//! Derived site properties, based on the original unsplit allele set.
use crate::Failure;

pub struct Properties {
    pub kind: &'static str,
    pub event_length: i32,
    pub transition: i8,
    pub multiallelic: bool,
}
impl Properties {
    pub fn from_alleles(reference: &str, alternate: &str) -> Result<Self, Failure> {
        let reference_length = i32::try_from(reference.len())
            .map_err(|_| Failure::from("reference allele exceeds i32 length"))?;
        let mut result = Self {
            kind: "NO_VARIATION",
            event_length: 0,
            transition: -1,
            multiallelic: false,
        };
        if alternate == "." {
            return Ok(result);
        }
        let mut count = 0;
        let mut first = "";
        for allele in alternate.split(',') {
            if allele == "." {
                return Err(
                    "mixed missing ALT alleles are unsupported for derived properties".into(),
                );
            }
            if allele.contains(['[', ']']) || allele.starts_with('.') || allele.ends_with('.') {
                return Err("breakend alleles are unsupported for derived properties".into());
            }
            let symbolic = allele.starts_with('<') && allele.ends_with('>');
            let length = if symbolic {
                0
            } else {
                i32::try_from(allele.len())
                    .map_err(|_| Failure::from("alternate allele exceeds i32 length"))?
            };
            let kind = if symbolic {
                "SYMBOLIC"
            } else if length != reference_length {
                "INDEL"
            } else if length == 1 {
                "SNP"
            } else {
                "MNP"
            };
            if count == 0 {
                result.kind = kind;
                first = allele;
            } else if result.kind != kind {
                result.kind = "MIXED";
            }
            let difference = length - reference_length;
            // Equal magnitudes retain the first ALT's sign, as in the pinned getter.
            if difference.abs() > result.event_length.abs() {
                result.event_length = difference;
            }
            count += 1;
        }
        result.multiallelic = count > 1;
        if count == 1 && result.kind == "SNP" {
            result.transition = i8::from(matches!(
                (
                    reference.as_bytes()[0].to_ascii_uppercase(),
                    first.as_bytes()[0].to_ascii_uppercase()
                ),
                // GATK counts `*` as an A.
                (b'A', b'G') | (b'G', b'A' | b'*') | (b'C', b'T') | (b'T', b'C')
            ));
        }
        Ok(result)
    }
}

/// Common bounded final-VCF allele contract for subsetting and FT annotation.
/// This validates the shape; it neither normalizes nor calls variants.
pub(crate) fn supported_short_indel(reference: &str, alternate: &str) -> bool {
    let reference = reference.as_bytes();
    let alternate = alternate.as_bytes();
    !reference.is_empty()
        && !alternate.is_empty()
        && reference.len().max(alternate.len()) <= 21
        && reference.len().min(alternate.len()) == 1
        && reference.len() != alternate.len()
        && reference[0] == alternate[0]
        && reference
            .iter()
            .chain(alternate)
            .all(|b| b"ACGT".contains(b))
}

#[cfg(test)]
mod tests {
    use super::Properties;

    #[test]
    fn transitions() {
        for (reference, alternate, expected) in [
            ("G", "A", 1),
            ("G", "*", 1),
            ("A", "*", 0),
            ("G", "T", 0),
            ("G", "A,T", -1),
        ] {
            let found = Properties::from_alleles(reference, alternate).unwrap();
            assert_eq!(found.transition, expected, "{reference}>{alternate}");
        }
    }
}
