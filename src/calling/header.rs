//! The VCF headers of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs.
use super::gvcf::GvcfReader;
use super::io::{Contig, Error};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

/// Every field, filter and allele that one of the headers declares, as GATK words it.
const DEFINITIONS: &[&str] = &[
    "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">",
    "##FILTER=<ID=LowQual,Description=\"Low quality\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">",
    "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">",
    "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">",
    "##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)\">",
    "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">",
    "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
    "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">",
    "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">",
    "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
    "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">",
    "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
    "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">",
    "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
    "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">",
    "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">",
    "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
];

/// Definitions that htsjdk corrects on reading, beside those of `AC`, `AF`,
/// `AN`, `DP`, `END` and `MQ` in INFO and of `AD`, `DP`, `GQ`, `GT`, `PL` and
/// `PS` in FORMAT.
const MORE_STANDARD: &[&str] = &[
    "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">",
    "##FORMAT=<ID=PQ,Number=1,Type=Float,Description=\"Read-backed phasing quality\">",
    "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP Membership\">",
    "##INFO=<ID=MQ0,Number=1,Type=Integer,Description=\"Total Mapping Quality Zero Reads\">",
    "##INFO=<ID=SB,Number=1,Type=Float,Description=\"Strand Bias\">",
    "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic event\">",
];

/// The standard definition of the same field, if htsjdk has one.
fn standard(line: &str) -> Option<&'static str> {
    const NAMES: [&str; 12] = [
        "INFO=<ID=AC",
        "INFO=<ID=AF",
        "INFO=<ID=AN",
        "INFO=<ID=DP",
        "INFO=<ID=END",
        "INFO=<ID=MQ",
        "FORMAT=<ID=AD",
        "FORMAT=<ID=DP",
        "FORMAT=<ID=GQ",
        "FORMAT=<ID=GT",
        "FORMAT=<ID=PL",
        "FORMAT=<ID=PS",
    ];
    let id = line.split(',').next()?;
    if NAMES.contains(&id.strip_prefix("##")?) {
        return Some(definition(&id[2..]));
    }
    let mut more = MORE_STANDARD.iter();
    more.find(|x| x.split(',').next() == Some(id)).copied()
}

/// The value of a field of an INFO or FORMAT definition. The fields before the
/// description hold no commas.
fn field<'a>(line: &'a str, name: &str) -> &'a str {
    let mut fields = line.split(',').skip(1);
    let value = fields.find_map(|f| f.strip_prefix(name)?.strip_prefix('='));
    value.unwrap_or_default()
}

/// The header line `line` as htsjdk takes it: the standard definition of a
/// field instead of one with another number or type. `None` for a line that is
/// left out.
pub fn as_read(line: &str) -> Option<String> {
    let differs = |x: &&str| {
        ["Number", "Type"]
            .iter()
            .any(|f| field(x, f) != field(line, f))
    };
    match standard(line).filter(differs) {
        Some(x) => Some(x.to_owned()),
        None => line.contains('=').then(|| line.to_owned()),
    }
}

/// The definition of a `KIND=<ID=NAME`.
fn definition(id: &str) -> &'static str {
    DEFINITIONS
        .iter()
        .find(|line| line[2..].split(',').next() == Some(id))
        .unwrap_or_else(|| panic!("no definition of {id}"))
}

/// The line that records how a file was made.
pub fn command_line(tool: &str, command: &str) -> String {
    let command = command.replace('"', "'");
    format!("##gatkrsCommandLine=<ID={tool},CommandLine=\"{command}\">")
}

/// A header with the definition of `DB` in its place, for a run that marks known variants.
pub fn with_db(header: &str) -> String {
    let db = MORE_STANDARD
        .iter()
        .find(|x| x.starts_with("##INFO=<ID=DB,"));
    let db = *db.expect("its definition");
    if header.lines().any(|x| x == db) {
        return header.to_owned();
    }
    let mut lines: Vec<&str> = header.lines().collect();
    let after = |x: &&str| *x > db || x.starts_with("##contig") || !x.starts_with("##");
    let at = lines
        .iter()
        .skip(1)
        .position(after)
        .map_or(lines.len(), |i| i + 1);
    lines.insert(at, db);
    lines.join("\n") + "\n"
}

/// The header of HaplotypeCaller, in the order GATK writes it. `gvcf` says whether a GVCF
/// gives physical phasing, and its GQ bands; without it the output is a VCF.
pub fn haplotype_caller(
    contigs: &[Contig],
    sample: &str,
    command: Option<&str>,
    gvcf: Option<(bool, Vec<(i32, i32)>)>,
) -> String {
    let phasing = gvcf.as_ref().is_some_and(|x| x.0);
    let fields = |kind: &str, names: &[&str]| -> Vec<String> {
        // BP_RESOLUTION makes no blocks.
        let blocks = gvcf.as_ref().is_some_and(|x| !x.1.is_empty());
        let unused = |name: &&&str| {
            (phasing || !matches!(**name, "PGT" | "PID" | "PS"))
                && (blocks || !matches!(**name, "MIN_DP" | "END"))
        };
        let ids = names.iter().filter(unused);
        ids.map(|name| definition(&format!("{kind}=<ID={name}")).to_owned())
            .collect()
    };
    let mut lines = vec!["##fileformat=VCFv4.2".to_owned()];
    lines.extend(gvcf.iter().flat_map(|_| fields("ALT", &["NON_REF"])));
    lines.extend(fields("FILTER", &["LowQual"]));
    let (format, info): (&[&str], &[&str]) = match gvcf {
        Some(_) => (
            &[
                "AD", "DP", "GQ", "GT", "MIN_DP", "PGT", "PID", "PL", "PS", "SB",
            ],
            &[
                "BaseQRankSum",
                "DP",
                "END",
                "ExcessHet",
                "InbreedingCoeff",
                "MLEAC",
                "MLEAF",
                "MQRankSum",
                "RAW_MQandDP",
                "ReadPosRankSum",
            ],
        ),
        None => (
            &["AD", "DP", "GQ", "GT", "PL"],
            &[
                "AC",
                "AF",
                "AN",
                "BaseQRankSum",
                "DP",
                "ExcessHet",
                "FS",
                "InbreedingCoeff",
                "MLEAC",
                "MLEAF",
                "MQ",
                "MQRankSum",
                "QD",
                "ReadPosRankSum",
                "SOR",
            ],
        ),
    };
    lines.extend(fields("FORMAT", format));
    let bands = gvcf.iter().flat_map(|x| &x.1);
    let mut bands: Vec<String> = bands
        .map(|(a, b)| format!("##GVCFBlock{a}-{b}=minGQ={a}(inclusive),maxGQ={b}(exclusive)"))
        .collect();
    bands.sort();
    lines.extend(bands);
    lines.extend(fields("INFO", info));
    lines.extend(contigs.iter().map(contig));
    lines.extend(command.map(|c| command_line("HaplotypeCaller", c)));
    lines.push("##source=HaplotypeCaller".to_owned());
    lines.push(columns([sample].into_iter()));
    lines.join("\n") + "\n"
}

/// The header of CombineGVCFs: the lines of all inputs and what the output adds.
pub fn combine_gvcfs<'a>(
    inputs: &[GvcfReader],
    contigs: &[Contig],
    samples: impl Iterator<Item = &'a str>,
    command: Option<&str>,
) -> Result<String, Error> {
    let mut header = Header::default();
    match inputs {
        // GATK merges headers only when there are several.
        [one] => header.lines.extend(inherited(&one.meta).cloned()),
        _ => {
            let metas: Vec<&[String]> = inputs.iter().map(|x| x.meta.as_slice()).collect();
            header.lines.extend(merged(&metas)?);
        }
    }
    for id in ["ALT=<ID=NON_REF", "FORMAT=<ID=MIN_DP", "INFO=<ID=END"] {
        header.declare_missing(id);
    }
    header.declare(&["FORMAT=<ID=AD"]);
    for name in STANDARD_ANNOTATIONS {
        header.declare(&[&format!("INFO=<ID={name}")]);
    }
    let own = "##gatkrsCommandLine=<ID=CombineGVCFs,";
    header.lines.retain(|l| !l.starts_with(own));
    Ok(header.finish("CombineGVCFs", command, contigs, samples))
}

/// The header of GenotypeGVCFs: the lines of the input and what the output adds.
pub fn genotype_gvcfs<'a>(
    input: &[String],
    contigs: &[Contig],
    samples: impl Iterator<Item = &'a str>,
    command: Option<&str>,
) -> String {
    let mut header = Header::default();
    let skip = ["##GVCFBlock", "##gatkrsCommandLine=<ID=GenotypeGVCFs,"];
    for line in inherited(input) {
        if !skip.iter().any(|s| line.starts_with(s)) {
            header.lines.insert(line.clone());
        }
    }
    header.declare(&["FILTER=<ID=LowQual", "FORMAT=<ID=AD", "FORMAT=<ID=RGQ"]);
    for name in ["DP", "GQ", "GT", "PL"] {
        header.declare_missing(&format!("FORMAT=<ID={name}"));
    }
    for name in STANDARD_ANNOTATIONS.iter().chain(&["MLEAC", "MLEAF"]) {
        header.declare(&[&format!("INFO=<ID={name}")]);
    }
    header.finish("GenotypeGVCFs", command, contigs, samples)
}

/// INFO fields that GATK's standard annotations declare, filled in or not.
const STANDARD_ANNOTATIONS: [&str; 13] = [
    "AC",
    "AF",
    "AN",
    "BaseQRankSum",
    "DP",
    "ExcessHet",
    "FS",
    "InbreedingCoeff",
    "MQ",
    "MQRankSum",
    "QD",
    "ReadPosRankSum",
    "SOR",
];

/// The lines of several inputs. Of those with the same key, and ID in a
/// definition, the first counts (htsjdk `VCFUtils.smartMergeHeaders`). A field
/// with different numbers of values gets `Number=.`.
fn merged(inputs: &[&[String]]) -> Result<Vec<String>, Error> {
    let mut lines: BTreeMap<String, String> = BTreeMap::new();
    for input in inputs {
        let mut own: Vec<&String> = inherited(input).collect();
        own.sort_unstable();
        for line in own {
            let old = match lines.entry(key(line)) {
                Entry::Vacant(e) => {
                    e.insert(line.clone());
                    continue;
                }
                Entry::Occupied(e) => e.into_mut(),
            };
            let compound = line.starts_with("##INFO=<") || line.starts_with("##FORMAT=<");
            if !compound {
                continue;
            }
            let (kind, old_kind) = (field(line, "Type"), field(old, "Type"));
            if kind != old_kind {
                let numeric = |x| matches!(x, "Integer" | "Float");
                if !numeric(kind) || !numeric(old_kind) {
                    return Err(format!(
                        "the inputs define a field as {old_kind} and as {kind}, which GATK does \
                         not merge either:\n{old}\n{line}"
                    )
                    .into());
                }
            } else if field(line, "Number") != field(old, "Number") {
                *old = old.replacen(
                    &format!(",Number={},", field(old, "Number")),
                    ",Number=.,",
                    1,
                );
            }
        }
    }
    Ok(lines.into_values().collect())
}

/// Header lines in GATK's order.
#[derive(Default)]
struct Header {
    lines: BTreeSet<String>,
}

impl Header {
    /// Add this definition unless the input has one.
    fn declare_missing(&mut self, id: &str) {
        let line = definition(id);
        let key = key(line);
        if !self.lines.iter().any(|l| self::key(l) == key) {
            self.lines.insert(line.to_owned());
        }
    }

    /// Add these definitions. An input that words one of them differently keeps
    /// its own beside it, as in GATK.
    fn declare(&mut self, ids: &[&str]) {
        for line in ids.iter().map(|id| definition(id)) {
            self.lines.insert(line.to_owned());
        }
    }

    fn finish<'a>(
        mut self,
        tool: &str,
        command: Option<&str>,
        contigs: &[Contig],
        samples: impl Iterator<Item = &'a str>,
    ) -> String {
        if let Some(command) = command {
            self.lines.insert(command_line(tool, command));
        }
        self.lines.insert(format!("##source={tool}"));
        let after = self.lines.split_off("##contig");
        let mut lines = vec!["##fileformat=VCFv4.2".to_owned()];
        lines.extend(self.lines);
        lines.extend(contigs.iter().map(contig));
        lines.extend(after);
        lines.push(columns(samples));
        lines.join("\n") + "\n"
    }
}

/// The lines an output takes over from its input.
fn inherited(meta: &[String]) -> impl Iterator<Item = &String> {
    let own = |l: &&String| !l.starts_with("##fileformat") && !l.starts_with("##contig");
    meta.iter().filter(own)
}

/// What a line says something about: its key, and the ID of a definition.
fn key(line: &str) -> String {
    let kinds = ["INFO", "FORMAT", "FILTER", "ALT", "META", "SAMPLE"];
    let defines = kinds.iter().any(|k| {
        line[2..]
            .strip_prefix(k)
            .is_some_and(|l| l.starts_with("=<"))
    });
    let end = if defines { ',' } else { '=' };
    line.split(end).next().unwrap_or("").to_owned()
}

fn contig(contig: &Contig) -> String {
    let Contig { name, len, line } = contig;
    line.clone()
        .unwrap_or_else(|| format!("##contig=<ID={name},length={len}>"))
}

/// The contigs that the header lines `meta` declare. `None` if one of them has
/// no length.
pub fn contigs(meta: &[String]) -> Option<Vec<Contig>> {
    let lines = meta.iter().filter_map(|l| {
        let fields = l.strip_prefix("##contig=<")?.trim_end().strip_suffix('>')?;
        let value = |key: &str| fields.split(',').find_map(|f| f.strip_prefix(key));
        let contig = |len| Contig::new(value("ID=").unwrap_or_default(), len);
        let parsed = value("length=").and_then(|v| v.parse().ok()).map(contig);
        Some(parsed.map(|c| Contig {
            line: Some(l.clone()),
            ..c
        }))
    });
    lines.collect()
}

fn columns<'a>(samples: impl Iterator<Item = &'a str>) -> String {
    ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"]
        .into_iter()
        .chain(samples)
        .collect::<Vec<_>>()
        .join("\t")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_gvcf_of_every_position_has_no_blocks_in_its_header() {
        let has = |bands: Vec<(i32, i32)>, name: &str| {
            let contigs = [Contig::new("c1", 9)];
            haplotype_caller(&contigs, "s", None, Some((true, bands))).contains(name)
        };
        for name in ["##GVCFBlock", "ID=MIN_DP,", "INFO=<ID=END,"] {
            assert!(has(vec![(0, 20), (20, 100)], name) && !has(Vec::new(), name));
        }
    }

    #[test]
    fn definitions_of_the_tool_stay_beside_others() {
        let own = [
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"mine\">",
            "##reference=x",
        ];
        let mut header = Header {
            lines: own.map(str::to_owned).into(),
        };
        header.declare(&["INFO=<ID=DP", "INFO=<ID=AN"]);
        header.declare_missing("INFO=<ID=DP");
        let text = header.finish(
            "T",
            Some("a \"b\""),
            &[Contig::new("c1", 9)],
            ["s"].into_iter(),
        );
        let lines: Vec<_> = text.lines().collect();
        assert_eq!(lines[0], "##fileformat=VCFv4.2");
        assert!(lines[1].starts_with("##INFO=<ID=AN,"));
        assert!(lines[2].contains("\"Approximate read depth;"));
        assert!(lines[3].contains("\"mine\""));
        assert_eq!(lines[4], "##contig=<ID=c1,length=9>");
        assert_eq!(lines[5], "##gatkrsCommandLine=<ID=T,CommandLine=\"a 'b'\">");
        assert_eq!(lines[6], "##reference=x");
        assert_eq!(lines[7], "##source=T");
        assert!(lines[8].ends_with("\tFORMAT\ts") && lines.len() == 9);
    }

    #[test]
    fn several_headers_become_one() {
        let info = |id, number, kind, text| {
            format!("##INFO=<ID={id},Number={number},Type={kind},Description=\"{text}\">")
        };
        let first = [
            "##fileformat=VCFv4.2".to_owned(),
            info("A", "1", "Integer", "first"),
            info("B", "1", "Integer", "first"),
            "##contig=<ID=old,length=1>".to_owned(),
            "##reference=y".to_owned(),
            "##reference=x".to_owned(),
        ];
        let second = [
            info("A", "2", "Integer", "second"),
            info("B", "1", "Float", "second"),
            info("C", "1", "Flag", "second"),
        ];
        let expected = [
            info("A", ".", "Integer", "first"),
            info("B", "1", "Integer", "first"),
            info("C", "1", "Flag", "second"),
            "##reference=x".to_owned(),
        ];
        assert_eq!(merged(&[&first, &second]).unwrap(), expected);
        let other = [info("A", "1", "String", "third")];
        assert!(merged(&[&first, &other]).is_err());
    }

    #[test]
    fn standard_fields_are_corrected() {
        let ad =
            |number| format!("##FORMAT=<ID=AD,Number={number},Type=Integer,Description=\"d\">");
        assert_eq!(as_read(&ad("R")), Some(ad("R")));
        assert_eq!(as_read(&ad(".")).unwrap(), definition("FORMAT=<ID=AD"));
        let own = "##INFO=<ID=XY,Number=.,Type=String,Description=\"d\">";
        assert_eq!(as_read(own).unwrap(), own);
        assert_eq!(as_read("##no value"), None);
    }
}
