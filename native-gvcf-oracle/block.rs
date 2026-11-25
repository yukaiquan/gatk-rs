//! Reference-block decoding only, measured against untouched GATK 4.7.0.0.
//! Merge admission uses explicit original/Rust profiles; no evidence is collapsed.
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
        Self::decode_profile(start, info, format, sample, combined, false, false, 4096)
    }
    #[allow(dead_code)] // original-only diagnostic includes this file
    pub fn decode_rust(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
    ) -> Result<Self, &'static str> {
        Self::decode_profile(start, info, format, sample, false, true, false, 4096)
    }
    // Only the original two-sample SNP merger may request this profile, for a
    // terminal reference-only block outside all concrete variant positions.
    #[allow(dead_code)] // standalone block probes intentionally retain the old profile
    pub fn decode_native_terminal(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
    ) -> Result<Self, &'static str> {
        Self::decode_profile(start, info, format, sample, false, false, true, 4096)
    }
    /// Combined reference row: caller must restrict this to a terminal reference
    /// track outside the variant; no GT/DP/PL values are rewritten.
    #[allow(dead_code)]
    pub fn decode_merged_terminal(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
    ) -> Result<Self, &'static str> {
        Self::decode_profile(start, info, format, sample, true, false, true, 4096)
    }
    /// Genotype-only absolute-coordinate validation; ordinary decoders retain 4096.
    #[allow(dead_code)]
    pub fn decode_merged_reference(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
        terminal: bool,
        length: u32,
    ) -> Result<Self, &'static str> {
        if length == 0 || length > 16384 {
            return Err("reference length budget");
        }
        Self::decode_profile(start, info, format, sample, true, false, terminal, length)
    }
    #[allow(clippy::too_many_arguments)]
    fn decode_profile(
        start: &str,
        info: &str,
        format: &str,
        sample: &str,
        combined: bool,
        rust: bool,
        native_terminal: bool,
        reference_limit: u32,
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
            || end > reference_limit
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
            && !(gq == 0
                && pl == [0; 3]
                && end - start < 10
                && ((rust && dp == min_dp) || (native_terminal && dp <= 200)))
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
    fn native_terminal_preserves_median_and_minimum_depth() {
        let f = "GT:DP:GQ:MIN_DP:PL";
        let b = Block::decode_native_terminal("552", "END=560", f, "0/0:6:0:2:0,0,0").unwrap();
        assert_eq!((b.dp, b.min_dp, b.gq, b.pl), (6, 2, 0, [0; 3]));
        assert_eq!(b.cut(555, 556).unwrap().min_dp, 2);
        assert!(Block::decode("552", "END=560", f, "0/0:6:0:2:0,0,0", false).is_err());
        assert!(Block::decode_rust("552", "END=560", f, "0/0:6:0:2:0,0,0").is_err());
        assert!(Block::decode_native_terminal("551", "END=560", f, "0/0:6:0:2:0,0,0").is_ok());
        for (start, value) in [
            ("550", "0/0:6:0:2:0,0,0"),
            ("552", "0/0:201:0:2:0,0,0"),
            ("552", "0/0:6:0:7:0,0,0"),
            ("552", "0/0:6:0:2:0,1,0"),
            ("552", "0/0:6:1:2:0,0,0"),
        ] {
            assert!(Block::decode_native_terminal(start, "END=560", f, value).is_err());
        }
    }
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
