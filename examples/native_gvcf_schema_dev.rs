//! Whole-file preflight only: schema validation never means merge acceptance.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/block.rs"]
mod block;
#[allow(dead_code)]
#[path = "combine_gvcfs_dev.rs"]
mod bounded;
#[path = "../native-gvcf-oracle/schema.rs"]
mod schema;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [reference, a, b] = args.as_slice() else {
        return Err(
            "usage: native_gvcf_schema_dev REF.fa A.g.vcf B.g.vcf (diagnostic; no output VCF)"
                .into(),
        );
    };
    let fa = bounded::read_small(std::path::Path::new(reference))?;
    let (name, seq) = fa.split_once('\n').ok_or("invalid reference")?;
    let contig = name.strip_prefix('>').ok_or("invalid reference name")?;
    if contig.is_empty()
        || !contig
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_.-".contains(&c))
    {
        return Err("simple reference identifier required".into());
    }
    let bases: Vec<u8> = seq.lines().flat_map(str::bytes).collect();
    if bases.is_empty() || bases.len() > 4096 || !bases.iter().all(|b| b"ACGT".contains(b)) {
        return Err("bounded one-contig ACGT reference required".into());
    }
    let texts = [
        bounded::read_small(std::path::Path::new(a))?,
        bounded::read_small(std::path::Path::new(b))?,
    ];
    let headers = [
        schema::validate(&texts[0], contig, bases.len())?,
        schema::validate(&texts[1], contig, bases.len())?,
    ];
    if headers[0].sample == headers[1].sample {
        return Err("duplicate sample name".into());
    }
    let mut blockers = Vec::new();
    for h in &headers {
        let mut last = 0;
        for line in &h.records {
            let f: Vec<_> = line.split('\t').collect();
            if f.len() != 10 {
                return Err("producer record cardinality".into());
            }
            let pos: usize = f[1].parse()?;
            if f[0] != contig
                || pos == 0
                || pos <= last
                || pos > bases.len()
                || f[3].as_bytes() != &bases[pos - 1..pos]
            {
                return Err("record order/reference/contig boundary".into());
            }
            if f[4] == "<NON_REF>" {
                let block = block::Block::decode(f[1], f[7], f[8], f[9], false)?;
                if block.end as usize > bases.len() {
                    return Err("block outside reference".into());
                }
                last = block.end as usize;
            } else {
                last = pos;
                let info = f[7]
                    .split(';')
                    .map(|s| s.split('=').next().unwrap_or(s))
                    .collect::<Vec<_>>()
                    .join(",");
                blockers.push(format!("sample={} {}:{} SNP/variant not admitted: QUAL={} INFO=[{}] FORMAT=[{}] sample-values=[{}]; annotation/SB propagation and capped-GQ projection require implementation",h.sample,contig,pos,f[5],info,f[8],f[9]));
            }
        }
    }
    // Retain original metadata in Header.raw; no sanitized replacement or merge
    // intermediate is produced, even for an all-reference input pair.
    let metadata_lines: usize = headers.iter().map(|h| h.raw.len()).sum();
    Err(format!("producer schema validated for {} and {} ({} preserved header lines; 65 default bands each); whole-file merge NOT admitted: {}",headers[0].sample,headers[1].sample,metadata_lines,if blockers.is_empty(){"reference-only native merge wiring not enabled".into()}else{blockers.join("; ")}).into())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_gvcf_schema_dev: {e}");
        std::process::exit(2);
    }
}
