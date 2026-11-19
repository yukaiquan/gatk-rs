//! TSV model/read/insertion qualities/deletion qualities -> repeat map and adjusted arrays.
use gatk_rust::pcr_error::{Model, adjust, tandem};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut input = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    for (n, line) in input.lines().enumerate() {
        if n >= 10000 {
            return Err("profile budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 4 {
            return Err("model/read/ins/del required".into());
        }
        let i = f[2]
            .split(',')
            .map(str::parse)
            .collect::<Result<Vec<u8>, _>>()?;
        let d = f[3]
            .split(',')
            .map(str::parse)
            .collect::<Result<Vec<u8>, _>>()?;
        let (a, b) = adjust(f[1].as_bytes(), &i, &d, Model::parse(f[0])?)?;
        let repeats = (0..f[1].len())
            .map(|p| {
                tandem(f[1].as_bytes(), p)
                    .map(|(u, n)| format!("{}:{n}", String::from_utf8_lossy(&u)))
            })
            .collect::<Result<Vec<_>, _>>()?;
        output.push_str(&format!(
            "{}\t{}\t{}\n",
            repeats.join(","),
            a.iter().map(u8::to_string).collect::<Vec<_>>().join(","),
            b.iter().map(u8::to_string).collect::<Vec<_>>().join(",")
        ));
    }
    print!("{output}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
