//! The VCF headers of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs.
use super::gvcf::GvcfReader;
use super::io::Contig;
use std::collections::BTreeSet;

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

/// The header of HaplotypeCaller's GVCF, in the order GATK writes it.
pub fn haplotype_caller(contigs: &[Contig], sample: &str, command: &str, phasing: bool) -> String {
    let fields = |kind: &str, names: &[&str]| -> Vec<String> {
        let unused = |name: &&&str| phasing || !matches!(**name, "PGT" | "PID" | "PS");
        let ids = names.iter().filter(unused);
        ids.map(|name| definition(&format!("{kind}=<ID={name}")).to_owned())
            .collect()
    };
    let mut lines = vec!["##fileformat=VCFv4.2".to_owned()];
    lines.extend(fields("ALT", &["NON_REF"]));
    lines.extend(fields("FILTER", &["LowQual"]));
    lines.extend(fields(
        "FORMAT",
        &[
            "AD", "DP", "GQ", "GT", "MIN_DP", "PGT", "PID", "PL", "PS", "SB",
        ],
    ));
    let bands =
        (0..60)
            .map(|i| (i, i + 1))
            .chain([(60, 70), (70, 80), (80, 90), (90, 99), (99, 100)]);
    let mut bands: Vec<String> = bands
        .map(|(a, b)| format!("##GVCFBlock{a}-{b}=minGQ={a}(inclusive),maxGQ={b}(exclusive)"))
        .collect();
    bands.sort();
    lines.extend(bands);
    lines.extend(fields(
        "INFO",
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
    ));
    lines.extend(contigs.iter().map(contig));
    lines.push(command_line("HaplotypeCaller", command));
    lines.push("##source=HaplotypeCaller".to_owned());
    lines.push(columns([sample].into_iter()));
    lines.join("\n") + "\n"
}

/// The header of CombineGVCFs: the lines of all inputs and what the output adds.
pub fn combine_gvcfs<'a>(
    inputs: &[GvcfReader],
    contigs: &[Contig],
    samples: impl Iterator<Item = &'a str>,
    command: &str,
) -> String {
    let mut header = Header::default();
    for reader in inputs {
        header.merge(&reader.meta);
    }
    header.declare(&["ALT=<ID=NON_REF", "FORMAT=<ID=MIN_DP"]);
    header.declare(&["INFO=<ID=DP", "INFO=<ID=END"]);
    // Standard annotations that joint genotyping fills in later.
    header.declare(&["INFO=<ID=AC", "INFO=<ID=AF", "INFO=<ID=AN", "INFO=<ID=FS"]);
    header.declare(&["INFO=<ID=MQ", "INFO=<ID=QD", "INFO=<ID=SOR"]);
    let own = "##gatkrsCommandLine=<ID=CombineGVCFs,";
    header.lines.retain(|l| !l.starts_with(own));
    header.finish("CombineGVCFs", command, contigs, samples)
}

/// The header of GenotypeGVCFs: the lines of the input and what the output adds.
pub fn genotype_gvcfs(input: &GvcfReader, contigs: &[Contig], command: &str) -> String {
    let mut header = Header::default();
    let skip = ["##GVCFBlock", "##gatkrsCommandLine=<ID=GenotypeGVCFs,"];
    for line in inherited(&input.meta) {
        if !skip.iter().any(|s| line.starts_with(s)) {
            header.lines.insert(line.clone());
        }
    }
    header.declare(&["FILTER=<ID=LowQual", "FORMAT=<ID=AD", "FORMAT=<ID=RGQ"]);
    for name in ["DP", "GQ", "GT", "PL"] {
        let name = format!("FORMAT=<ID={name}");
        if !input
            .meta
            .iter()
            .any(|l| l[2..].starts_with(&format!("{name},")))
        {
            header.declare(&[&name]);
        }
    }
    for name in [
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
    ] {
        header.declare(&[&format!("INFO=<ID={name}")]);
    }
    let samples = input.samples.iter().map(String::as_str);
    header.finish("GenotypeGVCFs", command, contigs, samples)
}

/// Header lines in GATK's order.
#[derive(Default)]
struct Header {
    lines: BTreeSet<String>,
    /// What the lines merged so far say something about.
    keys: BTreeSet<String>,
}

impl Header {
    /// Take over the lines `meta` of an input. Of the lines with the same key, and
    /// ID in a definition, the first counts (`VCFUtils.smartMergeHeaders`).
    fn merge(&mut self, meta: &[String]) {
        let mut lines: Vec<&String> = inherited(meta).collect();
        lines.sort_unstable();
        for line in lines {
            if self.keys.insert(key(line)) {
                self.lines.insert(line.clone());
            }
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
        command: &str,
        contigs: &[Contig],
        samples: impl Iterator<Item = &'a str>,
    ) -> String {
        self.lines.insert(command_line(tool, command));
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
    fn the_first_line_of_a_key_counts() {
        let meta = [
            "##fileformat=VCFv4.2",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"mine\">",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"other\">",
            "##contig=<ID=old,length=1>",
            "##reference=x",
            "##reference=y",
        ]
        .map(str::to_owned);
        let mut header = Header::default();
        header.merge(&meta);
        header.declare(&["INFO=<ID=DP", "INFO=<ID=AN"]);
        let text = header.finish("T", "a \"b\"", &[Contig::new("c1", 9)], ["s"].into_iter());
        let lines: Vec<_> = text.lines().collect();
        assert_eq!(lines[0], "##fileformat=VCFv4.2");
        assert!(lines[1].starts_with("##INFO=<ID=AN,"));
        // The definition of the tool stays beside another one.
        assert!(lines[2].contains("\"Approximate read depth;"));
        assert!(lines[3].contains("\"mine\""));
        assert_eq!(lines[4], "##contig=<ID=c1,length=9>");
        assert_eq!(lines[5], "##gatkrsCommandLine=<ID=T,CommandLine=\"a 'b'\">");
        assert_eq!(lines[6], "##reference=x");
        assert_eq!(lines[7], "##source=T");
        assert!(lines[8].ends_with("\tFORMAT\ts") && lines.len() == 9);
    }
}
