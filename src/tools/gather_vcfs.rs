//! Bounded ordered VCF shard gathering; no coordinate sorting or allele merging.
use crate::{
    Failure,
    vcf::scan::{VcfEvent, visit_vcf},
};
use std::{
    collections::{BTreeSet, HashMap},
    io::{BufRead, BufReader, Cursor, Read},
    path::PathBuf,
};
const LIMIT: usize = 64 * 1024 * 1024;
fn picard(message: impl Into<String>) -> Failure {
    Failure {
        code: 4,
        message: message.into(),
    }
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    let result = gather(args);
    match &result {
        Ok(()) => println!("Tool returned:\n0"),
        Err(e) if e.code == 4 => println!("Tool returned:\n1"),
        _ => {}
    }
    result
}
fn gather(args: &[String]) -> Result<(), Failure> {
    let (mut inputs, mut output, mut index) = (Vec::new(), None, None);
    let legacy = args
        .first()
        .is_some_and(|s| !s.starts_with('-') && s.contains('='));
    let mut i = 0;
    while i < args.len() {
        let (key, value) = if legacy {
            args[i]
                .split_once('=')
                .ok_or_else(|| picard("do not mix legacy and modern arguments"))?
        } else {
            let k = args[i].as_str();
            if !k.starts_with('-') {
                return Err(picard("do not mix legacy and modern arguments"));
            }
            i += 1;
            (
                k,
                args.get(i)
                    .ok_or_else(|| picard("missing argument"))?
                    .as_str(),
            )
        };
        match key {
            "-I" | "--INPUT" | "I" | "INPUT" => inputs.push(PathBuf::from(value)),
            "-O" | "--OUTPUT" | "O" | "OUTPUT" => {
                if output.replace(PathBuf::from(value)).is_some() {
                    return Err(picard("duplicate output"));
                }
            }
            "--CREATE_INDEX" | "CREATE_INDEX" => {
                let flag = match value.to_ascii_lowercase().as_str() {
                    "true" => true,
                    "false" => false,
                    _ => return Err(picard("invalid boolean")),
                };
                if index.replace(flag).is_some() {
                    return Err(picard("duplicate CREATE_INDEX"));
                }
            }
            _ => return Err(picard(format!("unsupported GatherVcfs option: {key}"))),
        }
        i += 1;
    }
    if inputs.is_empty() {
        return Err(picard("at least one input is required"));
    }
    if inputs.len() > 1024 {
        return Err(Failure::from("at most 1024 shards are supported"));
    }
    if index != Some(false) {
        return Err(Failure::from(
            "explicitly disable CREATE_INDEX (modern syntax: --CREATE_INDEX false)",
        ));
    }
    let output = output.ok_or_else(|| picard("missing output"))?;
    for input in &inputs {
        if !matches!(
            input.extension().and_then(|s| s.to_str()),
            Some("vcf" | "gz")
        ) {
            return Err(Failure::from(
                "only local .vcf/.vcf.gz inputs; list files and BCF are unsupported",
            ));
        }
        crate::vcf::output::validate(input, &output)?;
    }
    let mut result = String::new();
    let (mut expected_meta, mut expected_dict, mut expected_columns) = (None, None, None);
    let mut last_global = None;
    for (number, input) in inputs.iter().enumerate() {
        let (mut raw, compressed) = crate::vcf::input::open(input)?;
        if compressed {
            let magic = raw
                .fill_buf()
                .map_err(|e| Failure::malformed(e.to_string()))?;
            if !magic.starts_with(&[31, 139, 8, 4]) || magic.get(12..16) != Some(&[66, 67, 2, 0]) {
                return Err(Failure::from(
                    "only standard BGZF compressed shards are supported",
                ));
            }
        }
        // Indexes are optional, but an existing one is validated.
        let sidecar = |suffix: &str| {
            let mut p = input.as_os_str().to_os_string();
            p.push(suffix);
            PathBuf::from(p)
        };
        if compressed && (sidecar(".tbi").exists() || sidecar(".csi").exists()) {
            crate::vcf::input::require_index(input)?;
        } else if sidecar(".csi").exists() || (!compressed && sidecar(".idx").exists()) {
            return Err(Failure::from(
                "CSI/Tribble sidecars are unsupported for this gather slice",
            ));
        }
        let mut reader = crate::vcf::input::decode(raw, compressed);
        let mut first = String::new();
        reader
            .read_line(&mut first)
            .map_err(|e| picard(e.to_string()))?;
        if number == 0 {
            result.push_str(first.trim_end_matches(['\r', '\n']));
            result.push('\n');
        }
        let (mut metadata, mut dictionary, mut ordered) =
            (BTreeSet::new(), HashMap::new(), Vec::new());
        metadata.insert(first.trim_end_matches(['\r', '\n']).to_owned());
        let mut last_local = None;
        visit_vcf(
            BufReader::new(Cursor::new(first).chain(reader)),
            None,
            None,
            |event| {
                match event {
                    VcfEvent::Metadata(line) => {
                        if !(line.starts_with("##GATKCommandLine=")
                            || line.starts_with("##GATKCommandLine.")
                            || line.starts_with("##gatkrsCommandLine="))
                        {
                            metadata.insert(line.to_owned());
                        }
                        if line.starts_with("##contig=") {
                            let mut single = HashMap::new();
                            crate::interval::add_contig(line, &mut single)?;
                            let (name, length) = single.into_iter().next().expect("one contig");
                            if dictionary
                                .insert(name.clone(), (ordered.len(), length))
                                .is_some()
                            {
                                return Err(Failure::from("duplicate contig"));
                            }
                            ordered.push((name, length));
                        }
                        if number == 0 {
                            result.push_str(line);
                            result.push('\n');
                        }
                    }
                    VcfEvent::Header(cols) => {
                        crate::vcf::output::samples(cols)?;
                        if dictionary.is_empty() {
                            return Err(Failure::from(
                                "gather requires an ordered contig dictionary with positive lengths",
                            ));
                        }
                        let columns = cols.join("\t");
                        if number == 0 {
                            expected_meta = Some(metadata.clone());
                            expected_dict = Some(ordered.clone());
                            expected_columns = Some(columns.clone());
                            result.push_str(&columns);
                            result.push('\n');
                        } else {
                            if expected_dict.as_ref() != Some(&ordered) {
                                return Err(Failure::cli("shard dictionaries differ"));
                            }
                            if expected_columns.as_ref() != Some(&columns) {
                                return Err(picard(
                                    "shards must have identical ordered contigs and sample columns",
                                ));
                            }
                            if expected_meta.as_ref() != Some(&metadata) {
                                return Err(Failure::from(
                                    "shard metadata differs (only the command lines in the header may differ)",
                                ));
                            }
                        }
                    }
                    VcfEvent::Record(cols) => {
                        let (rank, length) = dictionary
                            .get(cols[0])
                            .ok_or_else(|| Failure::from("record contig absent from dictionary"))?;
                        let pos = cols[1]
                            .parse::<i32>()
                            .map_err(|_| picard("invalid position"))?;
                        if pos > *length {
                            return Err(Failure::from("record starts beyond contig length"));
                        }
                        let key = (*rank, pos);
                        if let Some(previous) = last_local {
                            if key < previous {
                                return Err(Failure::from(
                                    "internally unsorted shard is unsupported",
                                ));
                            }
                        } else if last_global.is_some_and(|previous| key <= previous) {
                            return Err(picard(
                                "next shard must begin strictly after the previous final position",
                            ));
                        }
                        last_local = Some(key);
                        last_global = Some(key);
                        result.push_str(&cols.join("\t"));
                        result.push('\n');
                    }
                }
                if result.len() > LIMIT {
                    return Err(Failure::from("gathered output exceeds 64 MiB limit"));
                }
                Ok(())
            },
        )?;
    }
    crate::vcf::output::publish(&output, &result)
}

#[cfg(test)]
mod tests {
    /// GenotypeGVCFs run by region leaves another command line in each part.
    #[test]
    fn parts_may_differ_in_their_command_lines() {
        let dir = std::env::temp_dir().join(format!("gatkrs-gather-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
        let part = |name: &str, extra: &str, position: u32| {
            let text = format!(
                "##fileformat=VCFv4.2\n{extra}\n##contig=<ID=1,length=100>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 1\t{position}\t.\tA\tC\t50\t.\t.\n"
            );
            std::fs::write(path(name), text).unwrap();
        };
        let line = |l: &str| format!("##gatkrsCommandLine=<ID=GenotypeGVCFs,CommandLine=\"{l}\">");
        part("a.vcf", &line("-L 1:1-50"), 10);
        part("b.vcf", &line("-L 1:51-100"), 60);
        part("c.vcf", "##source=other", 70);
        let gather = |second: &str, out: &str| {
            super::gather(
                &["-I", &path("a.vcf"), "-I", &path(second), "-O", &path(out)]
                    .into_iter()
                    .chain(["--CREATE_INDEX", "false"])
                    .map(String::from)
                    .collect::<Vec<_>>(),
            )
        };
        let good = gather("b.vcf", "ab.vcf");
        let text = std::fs::read_to_string(path("ab.vcf")).unwrap_or_default();
        let bad = gather("c.vcf", "ac.vcf");
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(good.is_ok());
        assert_eq!(text.lines().filter(|l| !l.starts_with('#')).count(), 2);
        assert_eq!(text.matches("gatkrsCommandLine").count(), 1);
        assert!(bad.is_err());
    }
}
