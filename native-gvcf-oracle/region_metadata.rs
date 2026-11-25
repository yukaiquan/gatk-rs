// Pinned standard single-window view metadata; command text is never executed.
pub fn version(line: &str) -> bool {
    matches!(
        line,
        "##bcftools_viewVersion=1.21 (pysam)+htslib-1.21"
            | "##bcftools_viewVersion=1.21+htslib-1.21"
    )
}

fn plain_path(value: &str, suffix: &str) -> bool {
    !value.starts_with('-')
        && value.ends_with(suffix)
        && value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"/_-.".contains(&b))
}

pub fn command(
    line: &str,
    contig: &str,
    length: u64,
) -> Result<(u64, u64), Box<dyn std::error::Error>> {
    let value = line
        .strip_prefix("##bcftools_viewCommand=")
        .ok_or("region command")?;
    let (command, date) = value.split_once("; Date=").ok_or("region date")?;
    if date.len() != 24 || !date.is_ascii() || date.chars().any(char::is_control) {
        return Err("region date shape".into());
    }
    let args: Vec<_> = command.split_whitespace().collect();
    let tail = match args.as_slice() {
        ["view", "--threads", threads, tail @ ..] => {
            if threads.is_empty()
                || !threads.bytes().all(|b| b.is_ascii_digit())
                || threads.parse::<u32>().ok().filter(|n| *n <= 64).is_none()
            {
                return Err("region thread count outside 0..64".into());
            }
            tail
        }
        ["view", tail @ ..] => tail,
        _ => return Err("unsupported region extraction command".into()),
    };
    let ["-r", region, "-Ov", "-o", output, input] = tail else {
        return Err("unsupported region extraction command".into());
    };
    if !plain_path(output, ".gvcf") || !plain_path(input, ".g.vcf.gz") {
        return Err("ambiguous or unsupported region path".into());
    }
    let (name, span) = region.split_once(':').ok_or("region contig")?;
    let (start, end) = span.split_once('-').ok_or("single region required")?;
    let (start, end) = (start.parse::<u64>()?, end.parse::<u64>()?);
    if name != contig || start == 0 || start > end || end > length {
        return Err("region bounds".into());
    }
    Ok((start, end))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn measured_getopt_order_and_strict_tokens() {
        let end = "; Date=Wed Nov 25 15:27:48 2026";
        for n in [0, 1, 2, 4, 64] {
            let text = format!(
                "##bcftools_viewCommand=view --threads {n} -r chr1:450-550 -Ov -o out.gvcf input.g.vcf.gz{end}"
            );
            assert_eq!(command(&text, "chr1", 1000).unwrap(), (450, 550));
        }
        for argv in [
            "view --threads 65 -r chr1:450-550 -Ov -o out.gvcf input.g.vcf.gz",
            "view --threads -1 -r chr1:450-550 -Ov -o out.gvcf input.g.vcf.gz",
            "view --threads 2 -r chr1:450-550 -Ov input.g.vcf.gz -o out.gvcf",
            "view --threads 2 -r chr1:450-550 -Ov -o out;bad.gvcf input.g.vcf.gz",
            "view --threads 2 -r chr1:450-550 -Ov -o out.gvcf https://host/input.g.vcf.gz",
        ] {
            assert!(command(&format!("##bcftools_viewCommand={argv}{end}"), "chr1", 1000).is_err());
        }
        assert!(!version("##bcftools_viewVersion=1.22+htslib-1.21"));
    }
}
