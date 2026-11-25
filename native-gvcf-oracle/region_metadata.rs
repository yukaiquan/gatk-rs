// Pinned standard single-window view metadata; command text is never executed.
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
    if args.len() != 7
        || args[0] != "view"
        || args[1] != "-r"
        || args[3] != "-Ov"
        || args[4] != "-o"
        || !args[5].ends_with(".gvcf")
        || !args[6].ends_with(".g.vcf.gz")
    {
        return Err("unsupported region extraction command".into());
    }
    let (name, span) = args[2].split_once(':').ok_or("region contig")?;
    let (start, end) = span.split_once('-').ok_or("single region required")?;
    let (start, end) = (start.parse::<u64>()?, end.parse::<u64>()?);
    if name != contig || start == 0 || start > end || end > length {
        return Err("region bounds".into());
    }
    Ok((start, end))
}
