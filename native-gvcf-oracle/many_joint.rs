//! Shared bounded SNP orchestration with one QD stream per invocation.
pub fn joint(merged: &str) -> Result<String, Box<dyn std::error::Error>> {
    let header: String = merged
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut state = crate::joint::qd_rng::QdStream::default();
    let mut output = String::new();
    for row in merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
    {
        let one = format!("{header}{row}\n");
        let result = if row
            .split('\t')
            .nth(4)
            .ok_or("ALT required")?
            .split(',')
            .count()
            == 3
        {
            // No-call returns before adjustment; ordinary sites do not advance the stream.
            crate::distinct::joint_with_qd_stream(&one, &mut state)?
        } else {
            crate::joint::joint_mode(&one, true, Some(&mut state))?
        };
        if output.is_empty() {
            output = result;
        } else {
            for line in result.lines().filter(|l| !l.starts_with('#')) {
                output.push_str(line);
                output.push('\n');
            }
        }
    }
    if output.is_empty() {
        return Err("no SNP sites".into());
    }
    Ok(output)
}
