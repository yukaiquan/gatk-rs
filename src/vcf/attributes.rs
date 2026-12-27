//! The `key=value` list of a structured header line such as `##INFO=<ID=DP,...>`.

/// Split at the commas outside quotes. `None` if a quote is left open.
pub(crate) fn split(body: &str) -> Option<Vec<&str>> {
    let (mut quoted, mut escaped, mut start) = (false, false, 0);
    let mut parts = Vec::new();
    for (i, c) in body.char_indices() {
        if escaped {
            escaped = false;
        } else if quoted && c == '\\' {
            escaped = true;
        } else if c == '"' {
            quoted = !quoted;
        } else if c == ',' && !quoted {
            parts.push(&body[start..i]);
            start = i + 1;
        }
    }
    parts.push(&body[start..]);
    (!quoted && !escaped).then_some(parts)
}

#[cfg(test)]
mod tests {
    use super::split;
    #[test]
    fn commas_and_quotes() {
        assert_eq!(
            split(r#"ID=DP,Description="a, \"b\", c",N=1"#).unwrap(),
            ["ID=DP", r#"Description="a, \"b\", c""#, "N=1"]
        );
        assert_eq!(split("").unwrap(), [""]);
        assert!(split("ID=DP,Description=\"a").is_none());
        assert!(split("Description=\"a\\").is_none());
    }
}
