//! Local SAM and standard-BGZF BAM header slice of GATK GetSampleName.
use crate::Failure;
use std::{
    fs::File,
    io::{BufRead, BufReader, Write},
};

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
        crate::bam::header::samples(std::io::Cursor::new(bam.text.as_bytes()))?
    } else {
        crate::bam::header::samples(reader)?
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
