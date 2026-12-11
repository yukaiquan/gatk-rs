//! Internal bounded mixed-ploidy FORMAT and Number=G transport.
//! Not an AF model, allele discovery, or a CLI admission rule.
#[derive(Debug, PartialEq, Eq)]
pub struct Sample {
    pub ploidy: usize,
    pub gt: Vec<Option<usize>>,
    pub ad: Option<Vec<u32>>,
    pub pl: Option<Vec<u32>>,
}
type Result<T> = std::result::Result<T, &'static str>;
fn bounds(ploidy: usize, alleles: usize) -> Result<()> {
    if ![2, 4, 6].contains(&ploidy) || !(1..=4).contains(&alleles) {
        return Err("internal mixed-ploidy budget exceeded");
    }
    Ok(())
}
pub fn cardinality(ploidy: usize, alleles: usize) -> Result<usize> {
    bounds(ploidy, alleles)?;
    crate::poly_number_g::cardinality(ploidy, alleles)
}
/// Explicit repeated source indices can encode NON_REF expansion. The caller
/// must establish allele identity and deletion span before supplying this map.
pub fn project(
    values: Option<&[u32]>,
    ploidy: usize,
    source: usize,
    map: &[usize],
) -> Result<Option<Vec<u32>>> {
    bounds(ploidy, source)?;
    bounds(ploidy, map.len())?;
    crate::poly_number_g::project(ploidy, values, source, map)
}

fn vector(value: &str) -> Result<Option<Vec<u32>>> {
    if value.len() > 1024 || value.split(',').count() > 84 {
        return Err("FORMAT vector budget exceeded");
    }
    if value == "." {
        return Ok(None);
    }
    value
        .split(',')
        .map(|x| {
            x.parse::<u32>()
                .map_err(|_| "invalid nonnegative FORMAT vector")
        })
        .collect::<Result<Vec<_>>>()
        .map(Some)
}
impl Sample {
    /// Omitted trailing FORMAT fields are missing, never zero. A lone missing
    /// GT has unknown ploidy and is deliberately rejected; './././.' retains four.
    pub fn parse(format: &str, value: &str, alleles: usize) -> Result<Self> {
        if format.len() > 256 || value.len() > 4096 {
            return Err("FORMAT text budget exceeded");
        }
        let keys: Vec<_> = format.split(':').collect();
        let vals: Vec<_> = value.split(':').collect();
        if keys.len() > 16
            || vals.len() > keys.len()
            || keys.iter().any(|x| x.is_empty())
            || vals.iter().any(|x| x.is_empty())
        {
            return Err("invalid FORMAT columns");
        }
        for (i, k) in keys.iter().enumerate() {
            if keys[..i].contains(k) {
                return Err("duplicate FORMAT field");
            }
        }
        let field = |key| {
            keys.iter()
                .position(|k| *k == key)
                .map(|i| vals.get(i).copied().unwrap_or("."))
        };
        let raw = field("GT").ok_or("missing GT schema")?;
        if raw.contains('|') {
            return Err("phased GT not covered by internal contract");
        }
        let gt = raw
            .split('/')
            .map(|x| {
                if x == "." {
                    Ok(None)
                } else {
                    x.parse::<usize>().map(Some).map_err(|_| "invalid GT")
                }
            })
            .collect::<Result<Vec<_>>>()?;
        bounds(gt.len(), alleles)?;
        if gt.iter().flatten().any(|&a| a >= alleles) {
            return Err("GT allele out of range");
        }
        let ad = vector(field("AD").unwrap_or("."))?;
        let pl = vector(field("PL").unwrap_or("."))?;
        if ad.as_ref().is_some_and(|a| a.len() != alleles) {
            return Err("AD Number=R mismatch");
        }
        if pl
            .as_ref()
            .is_some_and(|p| p.len() != cardinality(gt.len(), alleles).unwrap())
        {
            return Err("PL Number=G mismatch");
        }
        Ok(Self {
            ploidy: gt.len(),
            gt,
            ad,
            pl,
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn widths_missing_and_validation() {
        for (p, a, b) in [(2, 6, 10), (4, 15, 35), (6, 28, 84)] {
            assert_eq!(cardinality(p, 3).unwrap(), a);
            let values: Vec<_> = (0..a as u32).collect();
            assert_eq!(
                project(Some(&values), p, 3, &[0, 2, 1, 2])
                    .unwrap()
                    .unwrap()
                    .len(),
                b
            );
            assert_eq!(project(None, p, 3, &[0, 1]).unwrap(), None);
            assert!(project(Some(&values[..a - 1]), p, 3, &[0, 1]).is_err());
        }
        let s = Sample::parse("GT:AD:PL:SB", "./././.:.:0,0,0,0,0", 2).unwrap();
        assert_eq!(s.ploidy, 4);
        assert_eq!(s.ad, None);
        assert_eq!(s.pl.unwrap(), vec![0; 5]);
        assert_eq!(Sample::parse("GT:PL", "0/1", 2).unwrap().pl, None);
        for (f, v) in [
            ("GT:PL", ".:."),
            ("GT:PL", "0/1:0,1"),
            ("GT:AD", "0/1:1,.,2"),
            ("GT:AD", "0/1:-1,2"),
            ("GT:GT", "0/1:0/1"),
            ("GT", "0/2"),
            ("GT", "0/1:2"),
            ("GT:AD", "0/1:"),
            ("GT:PL", "0/1:0,1,4294967296"),
        ] {
            assert!(Sample::parse(f, v, 2).is_err(), "{v}");
        }
        assert!(project(None, 6, 3, &[0, 0]).is_err());
        assert!(cardinality(usize::MAX, 4).is_err());
    }
}
