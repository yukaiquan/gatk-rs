//! A finished table row rewritten as one row per ALT allele or per value.
use super::MAX_TABLE;
use crate::Failure;

/// Match the command's observed runtime list-length rule, not VCF Number=A/R semantics.
pub(super) fn split_row(
    table: &mut String,
    start: usize,
    alt: &str,
    fields: &[String],
    genotype_fields: &[String],
    allele_depth_start: Option<usize>,
) -> Result<(), Failure> {
    let row = table.split_off(start);
    let cells = row
        .strip_suffix('\n')
        .expect("completed row")
        .split('\t')
        .collect::<Vec<_>>();
    let alternatives = if alt == "." {
        Vec::new()
    } else {
        if alt.split(',').any(|a| a == ".") {
            return Err("mixed missing ALT alleles are unsupported for split output".into());
        }
        alt.split(',')
            .map(|a| {
                if a.starts_with('<') {
                    a.to_owned()
                } else {
                    a.to_ascii_uppercase()
                }
            })
            .collect::<Vec<_>>()
    };
    let fragments = cells
        .iter()
        .map(|cell| cell.split(',').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let is_allele_depth = |i: usize| {
        i >= fields.len()
            && allele_depth_start
                .is_some_and(|start| (i - fields.len()) % genotype_fields.len() >= start)
    };
    for (i, cell) in cells.iter().enumerate() {
        if is_allele_depth(i) && *cell != "NA" && fragments[i].len() != alternatives.len() + 1 {
            return Err("-ASGF AD requires one reference depth plus one depth per ALT".into());
        }
    }
    for (allele_index, alternative) in alternatives.iter().enumerate() {
        for (i, cell) in cells.iter().enumerate() {
            if i > 0 {
                table.push('\t');
            }
            let field = if i < fields.len() {
                &fields[i]
            } else {
                &genotype_fields[(i - fields.len()) % genotype_fields.len()]
            };
            let list = if i < fields.len() {
                !field.ends_with('*')
                    && !matches!(
                        field.as_str(),
                        "CHROM" | "POS" | "ID" | "REF" | "ALT" | "FILTER" | "SAMPLE_NAME"
                    )
            } else {
                matches!(field.as_str(), "AD" | "PL")
            };
            if is_allele_depth(i) {
                if *cell == "NA" {
                    table.push_str("NA");
                } else {
                    table.push_str(fragments[i][0]);
                    table.push(',');
                    table.push_str(fragments[i][allele_index + 1]);
                }
            } else if i < fields.len() && field == "ALT" {
                table.push_str(alternative);
            } else if list && cell.contains(',') && fragments[i].len() == alternatives.len() {
                table.push_str(fragments[i][allele_index]);
            } else {
                table.push_str(cell);
            }
            if table.len() >= MAX_TABLE {
                return Err("table exceeds supported 64 MiB output limit".into());
            }
        }
        table.push('\n');
    }
    Ok(())
}

pub(super) fn molten_rows(
    table: &mut String,
    start: usize,
    record_id: i64,
    fields: &[String],
    genotype_fields: &[String],
    samples: &[(String, usize)],
) -> Result<(), Failure> {
    let rows = table.split_off(start);
    for row in rows.split_terminator('\n') {
        for (column, value) in row.split('\t').enumerate() {
            let (sample, field) = if column < fields.len() {
                ("site".to_owned(), &fields[column])
            } else {
                let offset = column - fields.len();
                (
                    samples[offset / genotype_fields.len()].0.replace(' ', "_"),
                    &genotype_fields[offset % genotype_fields.len()],
                )
            };
            table.push_str(&format!("{record_id}\t{sample}\t{field}\t{value}\n"));
            if table.len() > MAX_TABLE {
                return Err("table exceeds supported 64 MiB output limit".into());
            }
        }
    }
    Ok(())
}
