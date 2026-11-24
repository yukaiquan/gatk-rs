//! Reference-block decoding only, measured against untouched GATK 4.7.0.0.
//! This component is deliberately not connected to the merger admission path.
#[derive(Debug, PartialEq, Eq)]
pub struct Block {
    pub start: u32,
    pub end: u32,
    pub dp: u32,
    pub min_dp: u32,
    pub gq: u32,
    pub pl: [u32; 3],
}
fn number(s: &str) -> Result<u32, &'static str> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("unsigned decimal required");
    }
    s.parse().map_err(|_| "integer overflow")
}
impl Block {
    pub fn decode(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
        combined: bool,
    ) -> Result<Self, &'static str> {
        Self::decode_profile(start, info, format, sample, combined, false)
    }
    #[allow(dead_code)] // original-only diagnostic includes this file
    pub fn decode_rust(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
    ) -> Result<Self, &'static str> {
        Self::decode_profile(start, info, format, sample, false, true)
    }
    fn decode_profile(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
        combined: bool,
        rust: bool,
    ) -> Result<Self, &'static str> {
        if format != "GT:DP:GQ:MIN_DP:PL" {
            return Err("unsupported reference-block FORMAT");
        }
        let fields: Vec<_> = sample.split(':').collect();
        let [gt, dp, gq, min_dp, pl] = fields.as_slice() else {
            return Err("reference-block cardinality");
        };
        if *gt != if combined { "./." } else { "0/0" } {
            return Err("unexpected block genotype");
        }
        let start = number(start)?;
        let end = if info == "." && combined {
            start
        } else {
            number(
                info.strip_prefix("END=")
                    .ok_or("explicit END required for producer block")?,
            )?
        };
        let (dp, gq, min_dp) = (number(dp)?, number(gq)?, number(min_dp)?);
        let pl: [u32; 3] = pl
            .split(',')
            .map(number)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "three PLs required")?;
        if start == 0
            || end < start
            || end > 4096
            || dp > 1_000_000
            || min_dp > dp
            || gq > 99
            || pl.iter().any(|v| *v > 1_000_000)
            || pl[0] != 0
        {
            return Err("reference-block bounds or normalization");
        }
        // Minimum depth, not median DP, identifies the measured zero-evidence shape.
        if min_dp == 0 {
            if gq != 0 || pl != [0; 3] {
                return Err("unverified zero-minimum evidence");
            }
        } else if (gq == 0 || pl[1] == 0 || pl[2] == 0)
            && !(rust && gq == 0 && pl == [0; 3] && dp == min_dp && end - start < 10)
        {
            return Err("unverified positive-minimum evidence");
        }
        Ok(Self {
            start,
            end,
            dp,
            min_dp,
            gq,
            pl,
        })
    }
    pub fn cut(&self, start: u32, end: u32) -> Result<Self, &'static str> {
        if start < self.start || end > self.end || start > end {
            return Err("cut outside source block");
        }
        Ok(Self {
            start,
            end,
            dp: self.dp,
            min_dp: self.min_dp,
            gq: self.gq,
            pl: self.pl,
        })
    }
    pub fn diagnostic(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{},{},{}",
            self.start, self.end, self.dp, self.min_dp, self.gq, self.pl[0], self.pl[1], self.pl[2]
        )
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_depth_collapse_and_singleton_contract() {
        let b =
            Block::decode("2", "END=5", "GT:DP:GQ:MIN_DP:PL", "0/0:8:0:0:0,0,0", false).unwrap();
        let c = b.cut(3, 3).unwrap();
        assert_eq!((c.dp, c.min_dp), (8, 0));
        assert_eq!(
            Block::decode("3", ".", "GT:DP:GQ:MIN_DP:PL", "./.:8:0:0:0,0,0", true).unwrap(),
            c
        );
        assert!(Block::decode("3", ".", "GT:DP:GQ:MIN_DP:PL", "0/0:8:0:0:0,0,0", false).is_err());
        assert!(b.cut(1, 3).is_err());
    }
}
