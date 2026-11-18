//! Local SAM and standard-BGZF BAM header slice of GATK GetSampleName.
use crate::Failure;
use std::{
    collections::HashSet,
    fs::File,
    io::{BufRead, BufReader, Write},
};
const LIMIT: u64 = 8 * 1024 * 1024;

pub fn run(args: &[String]) -> Result<(), Failure> {
    let (mut input, mut output, mut encode) = (None, None, false);
    let mut encoding_seen = false;
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        match key {
            "-I" | "--input" | "-O" | "--output" => {
                i += 1;
                let value = args
                    .get(i)
                    .filter(|s| !s.starts_with('-') && !s.is_empty())
                    .ok_or_else(|| Failure::cli("missing argument value"))?;
                let slot = if key == "-I" || key == "--input" {
                    &mut input
                } else {
                    &mut output
                };
                if slot.replace(value).is_some() {
                    return Err(Failure::cli(
                        "this slice requires exactly one input and output",
                    ));
                }
            }
            "-encode" | "--use-url-encoding" => {
                if encoding_seen {
                    return Err(Failure::cli("duplicate encoding option"));
                }
                encoding_seen = true;
                encode = true;
                if let Some(value) = args.get(i + 1)
                    && (value.eq_ignore_ascii_case("true") || value.eq_ignore_ascii_case("false"))
                {
                    encode = value.eq_ignore_ascii_case("true");
                    i += 1;
                }
            }
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported GetSampleName option: {key}"
                )));
            }
        }
        i += 1;
    }
    let input = input.ok_or_else(|| Failure::cli("input is required"))?;
    let output = output.ok_or_else(|| Failure::cli("output is required"))?;
    if input.contains("://") || output.contains("://") {
        return Err("only local paths are supported".into());
    }
    let file = File::open(input).map_err(|e| Failure::from(format!("cannot open input: {e}")))?;
    let mut reader = BufReader::new(file);
    let compressed = reader
        .fill_buf()
        .map_err(|e| e.to_string())?
        .starts_with(&[31, 139]);
    let names = if compressed {
        let bam = crate::bam::Bam::new(reader)?;
        samples(std::io::Cursor::new(bam.text.as_bytes()))?
    } else {
        samples(reader)?
    };
    if names.is_empty() {
        return Err("input has no sample names".into());
    }
    let mut rendered = Vec::new();
    for name in names {
        rendered.push(match name {
            Some(s) if encode => url_encode(&s),
            Some(s) => s,
            None if encode => {
                return Err(Failure::malformed("cannot URL-encode a missing SM value"));
            }
            None => "null".to_owned(),
        });
    }
    let text = rendered.join("\n");
    File::create(output)
        .and_then(|mut f| f.write_all(text.as_bytes()))
        .map_err(|e| Failure::from(format!("cannot write output: {e}")))?;
    Ok(())
}

pub(crate) fn samples(reader: impl BufRead) -> Result<Vec<Option<String>>, Failure> {
    let mut reader = reader.take(LIMIT + 1);
    let mut total = 0;
    let mut line = String::new();
    let mut names = Vec::new();
    let mut seen = HashSet::new();
    let mut header_seen = false;
    loop {
        // Do not decode the alignment body: upstream only opens the header.
        let prefix = reader
            .fill_buf()
            .map_err(|e| Failure::from(e.to_string()))?;
        if prefix.is_empty() {
            break;
        }
        if prefix[0] != b'@' {
            if !header_seen {
                return Err(
                    "requires a SAM text header or standard-BGZF BAM; CRAM/gzip-SAM unsupported"
                        .into(),
                );
            }
            break;
        }
        line.clear();
        total += reader
            .read_line(&mut line)
            .map_err(|e| Failure::from(e.to_string()))? as u64;
        if total > LIMIT {
            return Err("SAM header exceeds 8 MiB limit".into());
        }
        let fields: Vec<_> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        let kind = fields[0];
        if !matches!(kind, "@HD" | "@SQ" | "@RG" | "@PG" | "@CO") {
            return Err("unsupported SAM header record".into());
        }
        header_seen = true;
        if kind == "@CO" {
            continue;
        }
        let mut tags = std::collections::HashMap::new();
        for field in &fields[1..] {
            let bytes = field.as_bytes();
            if bytes.len() < 3
                || bytes[2] != b':'
                || !bytes[..2].iter().all(u8::is_ascii_alphanumeric)
            {
                return Err("malformed SAM header tag".into());
            }
            // HTSJDK's default lenient parser retains the first duplicate tag.
            tags.entry(&field[..2]).or_insert(&field[3..]);
        }
        if kind == "@RG" {
            if tags.get("ID").is_none_or(|s| s.is_empty()) {
                return Err("RG requires nonempty ID in this slice".into());
            }
            let name = tags
                .get("SM")
                .filter(|s| !s.is_empty())
                .map(|s| s.to_string());
            if seen.insert(name.clone()) {
                names.push(name);
            }
        }
        if kind == "@SQ"
            && (tags.get("SN").is_none_or(|s| s.is_empty())
                || tags
                    .get("LN")
                    .and_then(|s| s.parse::<i32>().ok())
                    .is_none_or(|n| n <= 0))
        {
            return Err("SQ requires SN and positive i32 LN".into());
        }
    }
    Ok(names)
}

fn url_encode(value: &str) -> String {
    use std::fmt::Write;
    let mut out = String::new();
    for b in value.bytes() {
        match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'*' => {
                out.push(b as char)
            }
            b' ' => out.push('+'),
            _ => write!(out, "%{b:02X}").expect("String formatting"),
        }
    }
    out
}
